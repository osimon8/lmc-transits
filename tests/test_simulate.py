"""Tests for lmc_transits.simulate (fast: synthetic cadence, small samples)."""

import numpy as np
import pandas as pd
import pytest

from lmc_transits import config, schema
from lmc_transits.simulate import simulate_dataset
from lmc_transits.simulate import cadence, noise, occult, signals
from lmc_transits.simulate.stars import draw_population


@pytest.fixture(scope="module")
def visits():
    return cadence.synthetic_visits(years=10, n_visits=800, seed=3)


def _sim(visits, **kw):
    kw.setdefault("n_stars", 300)
    kw.setdefault("seed", 11)
    return simulate_dataset(visits=visits, **kw)


# --- schema --------------------------------------------------------------------


def test_schema_conformance(visits, tmp_path):
    res = _sim(visits, out_dir=tmp_path)
    lc = pd.read_parquet(tmp_path / "lightcurves.parquet")
    obj = pd.read_parquet(tmp_path / "objects.parquet")
    truth = pd.read_parquet(tmp_path / "truth.parquet")

    assert list(lc.columns) == list(schema.LIGHTCURVE_COLUMNS)
    lc = schema.validate_lightcurves(lc)
    for c, dt in schema.LIGHTCURVE_COLUMNS.items():
        assert str(lc[c].dtype) == dt
    assert set(lc["band"].unique()) <= set(config.BANDS)
    assert np.all(np.isfinite(lc["flux"])) and np.all(lc["flux_err"] > 0)
    assert lc["mjd"].between(60000, 70000).all()

    for c, dt in schema.OBJECT_COLUMNS.items():
        assert str(obj[c].dtype) == dt
    for b in config.BANDS:
        assert f"mag_{b}" in obj
    assert obj["object_id"].is_unique
    assert set(lc["object_id"]) <= set(obj["object_id"])

    for c in ("object_id", "kind", "period", "t0", "depth", "duration"):
        assert c in truth
    assert truth["object_id"].tolist() == obj["object_id"].tolist()
    assert set(truth["kind"]) <= set(("none", "planet", "eb", "grazing_eb", "blend_eb", "rotator", "pulsator"))
    assert (truth["kind"] == "none").mean() > 0.5
    # reference magnitudes roughly match the median measured flux
    med = lc[lc.band == "r"].groupby("object_id")["flux"].median()
    ref = schema.mag_to_njy(obj.set_index("object_id").loc[med.index, "mag_r"])
    assert np.median(np.abs(med / ref - 1)) < 0.05
    assert res["meta"]["cadence_source"] == "synthetic"


def test_determinism(visits):
    a = _sim(visits, n_stars=150, seed=5)
    b = _sim(visits, n_stars=150, seed=5)
    c = _sim(visits, n_stars=150, seed=6)
    pd.testing.assert_frame_equal(a["lightcurves"], b["lightcurves"])
    pd.testing.assert_frame_equal(a["truth"], b["truth"])
    pd.testing.assert_frame_equal(a["objects"], b["objects"])
    assert not a["objects"]["mag_r"].equals(c["objects"]["mag_r"])


def test_mix_presets(visits):
    real = _sim(visits, n_stars=2000, mix="realistic")["truth"]
    assert (real.kind == "planet").sum() == 2
    custom = _sim(visits, n_stars=100, mix={"planet": 0.5})["truth"]
    assert (custom.kind == "planet").sum() == 50
    with pytest.raises(ValueError):
        _sim(visits, n_stars=10, mix={"comet": 0.1})


# --- noise ---------------------------------------------------------------------


def test_noise_at_m5_is_5_sigma():
    for b, g in noise.GAMMA.items():
        sm = noise.sigma_mag(24.0, 24.0, g)
        assert sm == pytest.approx(0.2, abs=0.002)
        assert noise.flux_err(1.0, 24.0, 24.0, g) == pytest.approx(0.2 * np.log(10) / 2.5, rel=0.01)
    # bright stars hit the systematic floor
    assert noise.sigma_mag(16, 24.5) == pytest.approx(noise.SIGMA_SYS, rel=0.05)


def test_noise_realisation_matches_errors(visits):
    res = _sim(visits, n_stars=200, mix="quiet", seeing_coupling=0.0, outlier_rate=0.0, flag_rate=0.0,
               visit_zp_scatter=0.0)
    lc = res["lightcurves"]
    mags = res["objects"].set_index("object_id")[[f"mag_{b}" for b in config.BANDS]]
    ref = pd.DataFrame(schema.mag_to_njy(mags.to_numpy()), index=mags.index, columns=list(config.BANDS))
    expected = ref.stack().rename("ref")
    expected.index.names = ["object_id", "band"]
    lc = lc.join(expected, on=["object_id", "band"])
    pull = (lc["flux"] - lc["ref"]) / lc["flux_err"]
    assert abs(pull.mean()) < 0.02
    assert pull.std() == pytest.approx(1.0, abs=0.02)


# --- transits ------------------------------------------------------------------


def test_occultation_against_batman():
    batman = pytest.importorskip("batman")
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0.0, 3.0, 0.12, 9.0, 88.0, 0.2, 60.0, [0.45, 0.24], "quadratic"
    t = np.linspace(-0.2, 0.2, 801)
    ref = batman.TransitModel(p, t).light_curve(p)
    z, front = occult.projected_separation(t, 0.0, 3.0, 9.0, np.radians(88.0), 0.2, np.radians(60.0))
    mine = 1 - np.where(front > 0, occult.blocked_fraction(z, 0.12, 0.45, 0.24), 0)
    assert np.max(np.abs(mine - ref)) < 5e-6


@pytest.mark.parametrize("band", ["g", "r", "z"])
def test_transit_depth_matches_radius_ratio(band):
    k = 0.11
    bi = np.full(1, config.BANDS.index(band))
    rel, intr = signals.planet_flux(np.array([0.0]), bi, np.array([5800.0]), np.array([3.0]), np.array([0.0]),
                                    np.array([k]), np.array([9.0]), np.array([90.0]), np.array([0.0]), np.array([90.0]))
    depth = 1 - rel[0]
    assert intr[0]
    # central depth of a limb-darkened star is k^2 / (1 - u1/3 - u2/6), i.e. 10-30% deeper
    assert k**2 < depth < 1.35 * k**2


def test_injected_planets_in_dataset(visits):
    res = _sim(visits, n_stars=60, seed=3, mix={"planet": 1.0}, r_min=19.0, r_max=20.0,
               blend_probability=0.0, outlier_rate=0.0, flag_rate=0.0, seeing_coupling=0.0)
    tr = res["truth"].set_index("object_id")
    full = tr[(tr.b < 0.7)]
    ratio = full.depth / full.rp_rs**2
    assert ratio.between(0.95, 1.4).all()

    # End to end: stacked observed in-transit deficit matches the noise-free model.
    lc = res["lightcurves"].join(tr, on="object_id")
    lc["bidx"] = lc["band"].map({b: i for i, b in enumerate(config.BANDS)})
    rel, intr = signals.planet_flux(
        lc.mjd.to_numpy(), lc.bidx.to_numpy(), lc.star_teff.to_numpy(), lc.period.to_numpy(), lc.t0.to_numpy(),
        lc.rp_rs.to_numpy(), lc.a_rs.to_numpy(), lc.inc.to_numpy(), lc.ecc.to_numpy(), lc.omega.to_numpy())
    lc["model_def"] = 1 - rel
    lc["intr"] = intr
    base = lc[~lc.intr].groupby(["object_id", "band"])["flux"].median().rename("base")
    lc = lc.join(base, on=["object_id", "band"])
    it = lc[lc.intr & (lc.model_def > 0.002)]
    assert len(it) > 100
    obs_def = 1 - it.flux / it.base
    w = (it.base / it.flux_err) ** 2
    obs = np.sum(w * obs_def) / np.sum(w)
    mod = np.sum(w * it.model_def) / np.sum(w)
    err = 1 / np.sqrt(np.sum(w))
    assert abs(obs - mod) < 4 * err + 0.1 * mod


# --- eclipsing binaries ---------------------------------------------------------


def test_eb_model_secondary():
    t = np.array([0.0, 1.0])  # primary and secondary conjunction (P = 2, circular)
    r = np.full(2, config.BANDS.index("r"))
    one = np.ones(2)

    def run(teff2, f2, k):
        return signals.eb_flux(t, r, 6000 * one, teff2 * one, one, f2 * one, 2.0 * one, 0 * one, k * one,
                               6.0 * one, 89.0 * one, 0 * one, 90 * one, 0.8 * one)

    flux, prim, sec = run(6000, 1.0, 1.0)  # twins: equal depths
    assert prim[0] and sec[1]
    assert 1 - flux[0] == pytest.approx(1 - flux[1], rel=1e-3)
    assert 1 - flux[0] > 0.3
    flux, prim, sec = run(4500, 0.15, 0.6)  # cooler, fainter companion: shallower secondary
    d1, d2 = 1 - flux[0], 1 - flux[1]
    assert 0.003 < d2 < 0.5 * d1


def test_ebs_in_dataset_show_secondaries(visits):
    res = _sim(visits, n_stars=80, seed=4, mix={"eb": 1.0}, r_min=19.0, r_max=21.0)
    tr = res["truth"]
    assert (tr.kind == "eb").mean() > 0.7  # giants are not given EBs and stay "none"
    tr = tr[tr.kind == "eb"]
    assert (tr.depth > 0.005).mean() > 0.9
    assert (tr.depth_secondary > 0.001).mean() > 0.5
    assert (tr.n_in_secondary > 0).mean() > 0.7
    # Observed: points flagged as in secondary eclipse are fainter than the median
    lc = res["lightcurves"].join(tr.set_index("object_id"), on="object_id")
    deep = lc[(lc.depth_secondary > 0.05)]
    ph = ((deep.mjd - deep.t0) / deep.period) % 1
    circ = deep.ecc == 0
    near_sec = circ & (np.abs(ph - 0.5) < 0.2 * deep.duration / deep.period)
    med = deep.groupby(["object_id", "band"])["flux"].transform("median")
    assert near_sec.sum() > 10
    assert (deep.flux[near_sec] / med[near_sec]).median() < 0.97


def test_blend_eb_is_diluted(visits):
    tr = _sim(visits, n_stars=50, seed=8, mix={"blend_eb": 1.0})["truth"]
    assert tr.depth.between(1e-4, 0.05).all()
    assert (tr.contaminant_mag_r > tr.star_mag_r).mean() > 0.8


# --- population and cadence ---------------------------------------------------


def test_population_ranges():
    pop = draw_population(5000, np.random.default_rng(0))
    assert pop.mag_r.between(19, 24.5).all()
    lmc = pop[pop.population == "lmc"]
    dwarfs = lmc[lmc.phase == "ms"]
    assert dwarfs.radius.between(0.6, 3.0).all()
    assert 0.7 < dwarfs.radius.median() < 1.3
    assert (pop.phase.isin(["ms", "sg"])).mean() > 0.9
    # a Sun-like LMC dwarf should be around r ~ 23-24
    sun_like = lmc[(lmc.teff.between(5600, 6000)) & (lmc.phase == "ms")]
    assert 23.0 < sun_like.mag_r.median() < 24.2


def test_synthetic_cadence(visits):
    assert len(visits) == 800
    assert visits.attrs["source"] == "synthetic"
    # Cerro Pachon (UTC-4.7) astronomical night spans at most ~22h-11h UTC
    hour = (visits.mjd % 1) * 24
    assert ((hour > 21.5) | (hour < 11.6)).all()
    assert ((hour > 14) & (hour < 20)).sum() == 0
    counts = cadence.per_band_counts(visits)
    assert counts["r"] > counts["u"]
    assert visits.mjd.max() - visits.mjd.min() > 9 * 365


def test_opsim_cadence_if_cached():
    path = cadence._cache_path(cadence.DEFAULT_OPSIM)
    if not path.exists():
        pytest.skip("OpSim visit cache not built (run scripts/simulate.py --cadence-summary)")
    v = cadence.visits_for_position(config.LMC_RA_DEG, config.LMC_DEC_DEG)
    counts = cadence.per_band_counts(v)
    assert 400 < len(v) < 1500
    assert all(counts[b] > 20 for b in config.BANDS)
    assert v.m5.between(19, 27).all()
