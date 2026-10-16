"""Tests for the multi-band transit search (lmc_transits.detect)."""

import numpy as np
import pytest

from lmc_transits.detect.bls import DEFAULT_BAND_FACTORS, SearchConfig, band_factor_array, multiband_bls
from lmc_transits.detect.evaluate import match_period
from lmc_transits.detect.grids import frequency_grid
from lmc_transits.detect.pipeline import process_star
from lmc_transits.detect.preprocess import prepare
from lmc_transits.detect.synthetic import make_lightcurve
from lmc_transits.detect.vetting import box_fit, phase


def test_frequency_grid_uniform_in_cube_root():
    f = frequency_grid(3650.0, 0.5, 20.0, 0.5)
    u = f ** (1 / 3)
    assert np.allclose(np.diff(u), np.diff(u)[0])
    assert 1 / f[0] == pytest.approx(20.0)
    assert 1 / f[-1] <= 0.5 + 1e-3
    assert 1e5 < len(f) < 5e5


def test_preprocess_clips_up_keeps_dips_drops_flags():
    rng = np.random.default_rng(0)
    n = 300
    t = np.sort(rng.uniform(0, 3000, n))
    band = np.where(np.arange(n) % 2, "r", "g")
    flux = 1000 * (1 + 0.01 * rng.normal(size=n)) * np.where(band == "g", 1.3, 1.0)
    err = np.full(n, 10.0) * np.where(band == "g", 1.3, 1.0)
    flux[10] *= 1.5   # upward outlier
    flux[11] *= 0.9   # 10% dip: must survive
    flag = np.zeros(n, bool)
    flag[12] = True
    lc = prepare(1, t, band, flux, err, flag)
    kept_t = set(np.round(lc.t + lc.t_ref, 8))
    assert np.round(t[10], 8) not in kept_t
    assert np.round(t[11], 8) in kept_t
    assert np.round(t[12], 8) not in kept_t
    # Per-band normalisation removes the 30% zero-point difference.
    for b in range(len(lc.bands)):
        assert abs(np.median(lc.y[lc.band == b])) < 0.003


def test_recovers_box_transit():
    rng = np.random.default_rng(42)
    df, truth = make_lightcurve(rng, 7, mag_r=20.0, kind="planet", period=3.3, depth=0.015,
                                ingress_frac=0.0)
    row = process_star(df, 20.0)
    assert match_period(row["period"], truth["period"]) == "correct"
    assert row["snr"] > 9
    assert row["depth"] == pytest.approx(0.015, rel=0.3)
    assert row["n_events"] >= 3
    assert row["disposition"] == "candidate", row["flags"]


def test_pure_noise_not_flagged():
    rng = np.random.default_rng(123)
    for i in range(6):
        df, _ = make_lightcurve(rng, i, mag_r=rng.uniform(19.5, 22.5))
        row = process_star(df, np.nan)
        assert row["disposition"] != "candidate", (i, row["snr"], row["flags"])


def test_eb_secondary_eclipse_caught():
    rng = np.random.default_rng(5)
    df, truth = make_lightcurve(rng, 1, mag_r=20.5, kind="eb", period=2.1, depth=0.06,
                                secondary_depth=0.012)
    row = process_star(df, np.nan)
    assert match_period(row["period"], truth["period"]) == "correct"
    assert row["sec_snr"] > 5
    assert "secondary" in row["flags"].split(",")
    assert row["disposition"] == "likely_eb"


def test_eb_found_at_half_period_caught_by_odd_even():
    """A deep secondary makes P/2 the best BLS period; odd/even must then fire."""
    rng = np.random.default_rng(5)
    df, truth = make_lightcurve(rng, 1, mag_r=20.5, kind="eb", period=2.1, depth=0.05,
                                secondary_depth=0.02)
    row = process_star(df, np.nan)
    assert row["period"] == pytest.approx(truth["period"] / 2, rel=1e-3)
    assert "odd_even" in row["flags"].split(",")
    assert row["disposition"] == "likely_eb"


def test_eb_odd_even_caught():
    rng = np.random.default_rng(6)
    df, truth = make_lightcurve(rng, 2, mag_r=20.5, kind="eb", period=4.4, depth=0.04,
                                odd_even_ratio=0.4)
    row = process_star(df, np.nan)
    assert match_period(row["period"], truth["period"]) == "correct"
    assert row["odd_even_sigma"] > 3
    assert "odd_even" in row["flags"].split(",")
    assert row["disposition"] == "likely_eb"


def test_multiband_beats_single_band():
    """Combining all bands recovers the period, with higher SNR than r alone at the truth."""
    rng = np.random.default_rng(9)
    df, truth = make_lightcurve(rng, 3, mag_r=20.5, kind="planet", period=2.2, depth=0.012,
                                ingress_frac=0.0)
    cfg = SearchConfig(pmin=1.5, pmax=4.0)
    full_lc = prepare(3, df.mjd, df.band, df.flux, df.flux_err, df.flag)
    full = multiband_bls(full_lc, cfg)
    assert match_period(full.peaks[0].period, truth["period"]) == "correct"

    r = df[df.band == "r"]
    r_lc = prepare(3, r.mjd, r.band, r.flux, r.flux_err, r.flag)
    snr = {}
    for name, lc in (("all", full_lc), ("r", r_lc)):
        k = band_factor_array(lc.bands, DEFAULT_BAND_FACTORS)
        intr = np.abs(phase(lc.t, truth["period"], truth["t0"] - lc.t_ref)) * truth["period"] < truth["duration"] / 2
        snr[name] = truth["depth"] / box_fit(lc, k, intr)["err"]
    assert snr["all"] > 1.25 * snr["r"]


def test_match_period_categories():
    assert match_period(3.0, 3.0) == "correct"
    assert match_period(6.0, 3.0) == "harmonic"
    assert match_period(1.5, 3.0) == "harmonic"
    assert match_period(1 / (1 / 3.0 + 1 / 0.99726957), 3.0) == "daily_alias"
    assert match_period(1 / (1 / 3.0 + 1 / 365.25), 3.0) == "yearly_alias"
    assert match_period(4.1, 3.0) == "wrong"
    assert match_period(np.nan, 3.0) == "none"
