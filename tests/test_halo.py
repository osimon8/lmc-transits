"""Track A pieces: TESS-style search, gap trimming, halo classification, GPU kernel parity."""

import numpy as np
import pandas as pd
import pytest

from lmc_transits.halo.gaia import classify
from lmc_transits.halo.search import TessSearchConfig, after_gaps, bin_lightcurve, inject_box, search


def _sectors(rng, n_sectors=3, sigma=1e-3, cadence_min=10.0):
    out = []
    for k in range(n_sectors):
        t0 = 1500.0 + 60.0 * k
        t = np.arange(t0, t0 + 26.0, cadence_min / 1440.0)
        t = t[(t < t0 + 12.5) | (t > t0 + 13.5)]           # mid-sector downlink gap
        f = 1.0 + rng.normal(0, sigma, len(t)) + 2e-3 * np.sin(2 * np.pi * t / 5.0)   # slow variability
        out.append((10 + k, t, f, np.full(len(t), sigma), cadence_min * 60))
    return out


def test_tess_search_recovers_injected_transit():
    rng = np.random.default_rng(1)
    secs = inject_box(_sectors(rng), period=3.217, t0=1501.3, depth=2e-3, duration=0.11)
    row, lc, res = search(123, secs, {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9))
    assert abs(row["period"] - 3.217) / 3.217 < 1e-3
    assert row["disposition"] == "candidate", row["flags"]
    assert row["depth"] == pytest.approx(2e-3, rel=0.25)


def test_null_invert_turns_a_transit_into_a_bump():
    rng = np.random.default_rng(1)
    secs = inject_box(_sectors(rng), period=3.217, t0=1501.3, depth=2e-3, duration=0.11)
    row, _, _ = search(123, secs, {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9, null="invert"))
    assert row["disposition"] == "noise" and row["snr"] < 9


def test_tess_search_quiet_star_is_noise():
    rng = np.random.default_rng(2)
    row, _, _ = search(124, _sectors(rng), {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9))
    assert row["disposition"] == "noise"


def test_after_gaps_masks_ramps():
    t = np.r_[np.arange(0, 5, 0.01), np.arange(6, 10, 0.01)]
    m = after_gaps(t, 0.25)
    assert m[t < 0.25].all() and m[(t >= 6) & (t < 6.25)].all()
    assert not m[(t > 0.3) & (t < 5)].any()


def test_bin_lightcurve_weighted_mean():
    t = np.arange(0, 1, 2 / 1440)
    f = np.ones_like(t)
    tb, fb, eb = bin_lightcurve(t, f, np.full_like(t, 1e-3), 10)
    assert len(tb) == pytest.approx(len(t) / 5, abs=2)
    assert np.allclose(fb, 1) and np.allclose(eb, 1e-3 / np.sqrt(5), rtol=0.01)


def test_classify_halo_and_chemistry():
    df = pd.DataFrame({
        "v_toomre": [100, 300, 300, 300], "ecc": [0.2, 0.9, 0.3, 0.3], "lz": [1800, 100, 900, 900],
        "mh_gspspec": [np.nan, np.nan, -1.0, -1.0], "alphafe_gspspec": [np.nan, np.nan, 0.05, 0.35],
        "flags_gspspec": ["", "", "0000000000000", "0000000000000"],
        "phot_g_mean_mag": [10, 11, 12, 12], "parallax": [5, 2, 1, 1]})
    out = classify(df)
    assert list(out["population"]) == ["disc", "accreted", "accreted", "in_situ"]
    assert list(out["chem"]) == ["", "", "low_alpha", "high_alpha"]


def test_gpu_kernel_matches_cpu():
    from lmc_transits.detect import gpu
    if not gpu.available():
        pytest.skip("no CUDA GPU")
    from lmc_transits.detect import SearchConfig, multiband_bls, prepare_frame, synthetic
    rng = np.random.default_rng(3)
    df, _ = synthetic.make_lightcurve(rng, object_id=1, mag_r=20.0, kind="planet", depth=0.02)
    lc = prepare_frame(df)
    a = multiband_bls(lc, SearchConfig(backend="cpu"))
    b = multiband_bls(lc, SearchConfig(backend="gpu"))
    assert [round(p.period, 6) for p in a.peaks] == [round(p.period, 6) for p in b.peaks]
    rel = np.abs(a.power - b.power) / np.maximum(a.power, 1e-9)
    assert np.median(rel) < 1e-3


def test_s3_keys_for_tess_products():
    from lmc_transits.halo.tess import s3_key
    assert s3_key("mast:HLSP/qlp/s0038/0000/0000/0000/6174/hlsp_qlp_tess_ffi_s0038-0000000000006174_tess_v01_llc.fits") == \
        "mast/hlsp/qlp/s0038/0000/0000/0000/6174/hlsp_qlp_tess_ffi_s0038-0000000000006174_tess_v01_llc.fits"
    assert s3_key("mast:TESS/product/tess2025099153000-s0091-0000000000705264-0288-s_lc.fits") == \
        "tess/public/tid/s0091/0000/0000/0070/5264/tess2025099153000-s0091-0000000000705264-0288-s_lc.fits"
    assert s3_key("mast:JWST/product/x.fits") is None


def test_gap_fraction_and_gap_aware_peak_choice():
    from lmc_transits.detect.pipeline import gap_fraction
    t = np.r_[np.arange(0, 12, 0.01), np.arange(14, 26, 0.01)]
    # transits at 11.9 and 14.05 hug the gap; at 3.0 and 6.0 they don't
    assert gap_fraction(t, 13.7, 11.9 - 13.7, 0.1) > 0.5
    assert gap_fraction(t, 3.0, 3.0, 0.1) < 0.3


def test_search_with_builtin_null():
    rng = np.random.default_rng(1)
    secs = inject_box(_sectors(rng), period=3.217, t0=1501.3, depth=2e-3, duration=0.11)
    row, _, _ = search(123, secs, {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9, with_null=True, max_gap_frac=0.5))
    assert row["disposition"] == "candidate"
    assert "null_snr" in row and row["null_snr"] < row["snr"] / 2


def test_masked_search_finds_second_planet():
    from lmc_transits.halo.search import search_masked
    rng = np.random.default_rng(7)
    secs = inject_box(_sectors(rng), period=3.217, t0=1501.3, depth=3e-3, duration=0.11)
    secs = inject_box(secs, period=5.731, t0=1502.1, depth=2e-3, duration=0.13)
    star = {"rad": 0.9, "mass": 0.85}
    first, _, _ = search(123, secs, star, TessSearchConfig(snr_min=9))
    assert abs(first["period"] - 3.217) < 0.01
    star["mask"] = [{"period": first["period"], "t0": first["t0"], "duration": first["duration"]}]
    row, _, _ = search_masked(123, secs, star, TessSearchConfig(snr_min=9, multi=2))
    assert abs(row["period"] - 5.731) < 0.02
    assert row["relation"] == "independent" and row["disposition"] == "candidate"
    assert row["signals"][0]["relation"] == "independent"


def test_masked_search_flags_secondary_eclipse():
    from lmc_transits.halo.search import relation
    m = [{"period": 2.0, "t0": 60000.0, "duration": 0.1}]
    assert relation({"period": 2.0001, "t0": 60001.0}, m) == "secondary_eclipse"
    assert relation({"period": 1.0, "t0": 60000.3}, m) == "harmonic_x2"
    assert relation({"period": 3.01, "t0": 60000.3}, m) == "independent"     # 3:2-ish resonance is real


def _one_dip(secs, tc, depth, dur):
    return [(s, t, f * np.where(np.abs(t - tc) < dur / 2, 1 - depth, 1.0), e, x) for s, t, f, e, x in secs]


def test_single_event_search_finds_one_transit():
    from lmc_transits.halo.search import BTJD_TO_MJD, search_single
    rng = np.random.default_rng(3)
    secs = _one_dip(_sectors(rng), 1566.4, 3e-3, 4 / 24)
    cfg = TessSearchConfig(mode="single", window_days=1.5)
    row, _, _ = search_single(1, secs, {"rad": 1.0}, cfg)
    assert row["disposition"] == "single_event", row
    assert abs(row["t0"] - (1566.4 + BTJD_TO_MJD)) < 0.1
    assert 0.08 < row["duration"] < 0.3


def test_single_event_search_quiet_star():
    from lmc_transits.halo.search import search_single
    rng = np.random.default_rng(4)
    row, _, _ = search_single(2, _sectors(rng), {"rad": 1.0}, TessSearchConfig(mode="single", window_days=1.5))
    assert row["disposition"] == "noise", row


def test_refresh_new_sectors(monkeypatch):
    import json as _json
    import pandas as _pd
    from lmc_transits.halo import refresh
    inv = {"old": _pd.DataFrame({"tic": [1, 2], "sectors": [_json.dumps([{"sector": 5}]), _json.dumps([{"sector": 7}])]}),
           "new": _pd.DataFrame({"tic": [1, 2, 3], "sectors": [_json.dumps([{"sector": 5}, {"sector": 92}]),
                                                              _json.dumps([{"sector": 7}]), _json.dumps([{"sector": 92}])]})}
    monkeypatch.setattr(refresh, "job_results", lambda job, columns=None: inv[job])
    assert refresh.new_sectors("old", "new") == {1: [92], 3: [92]}


def test_gaia_epoch_check():
    import pandas as _pd
    from lmc_transits.halo.gaia_epoch import check
    rng = np.random.default_rng(9)
    t = np.sort(rng.uniform(-1000, 0, 140))
    P, t0, dur = 2.3, -500.05, 0.12
    dt = (t - t0 + 0.5 * P) % P - 0.5 * P
    t = np.r_[t, t0 + P * np.arange(-40, 40, 9)]          # make sure some epochs fall in transit
    dt = (t - t0 + 0.5 * P) % P - 0.5 * P
    f = 1e5 * (1 + rng.normal(0, 1e-3, len(t)))
    on = f * np.where(np.abs(dt) < dur / 2, 0.98, 1.0)
    lc = lambda flux: _pd.DataFrame({"t_btjd": t, "flux": flux, "err": np.full(len(t), 100.0)})
    assert check(lc(on), P, t0, dur, 0.02)["verdict"] == "pass"
    assert check(lc(f), P, t0, dur, 0.02)["verdict"] == "fail"        # TESS dip not on this star
    assert check(None, P, t0, dur, 0.02)["verdict"] == "n/a"


def test_mlvet_features_from_report():
    from lmc_transits.halo.mlvet import features
    rep = {"tests": [{"test": "events", "verdict": "pass", "chi2": 20.0, "dof": 10, "n_events": 10, "n_near_gaps": 2,
                      "n_negative": 0, "snr_events": 15.0, "snr_clean": 12.0, "scatter_frac": 0.1},
                     {"test": "physics", "verdict": "pass", "rho_ratio": 0.5, "rp_rjup": 1.1, "b": 0.3, "p": 0.1},
                     {"test": "gaia_rv", "verdict": "pass", "rv_chisq_pvalue": 0.0, "ruwe": 1.0},
                     {"test": "shape", "verdict": "pass", "t14_days": 0.1, "depth": 0.01}]}
    f = features(rep, 3.0)
    assert f["events_chi2_dof"] == 2.0 and abs(f["events_clean_frac"] - 0.8) < 1e-9
    assert abs(f["log_rho_ratio"] - np.log10(0.5)) < 1e-9 and f["rv_logp"] == 30.0
    assert abs(f["duty_cycle"] - 0.1 / 3.0) < 1e-12
    assert np.isnan(f["centroid_sigma"]) and "log_period" not in f       # missing test -> NaN; no catalogue prior


def test_alias_refit_recovers_true_period():
    from types import SimpleNamespace
    from lmc_transits.detect.pipeline import _alias_refit
    from lmc_transits.detect.vetting import vet
    from lmc_transits.halo.search import build_frame, pipeline_config
    from lmc_transits.detect.pipeline import prepare_frame, band_factor_array
    rng = np.random.default_rng(5)
    P = 5.104
    secs = inject_box(_sectors(rng), period=P, t0=1501.7, depth=3e-3, duration=0.12)
    cfg = TessSearchConfig(snr_min=9, alias_refit=0.05)
    df = build_frame(1, secs, cfg)
    pcfg = pipeline_config(cfg, df)
    lc = prepare_frame(df, pcfg.prep)
    k = band_factor_array(lc.bands, pcfg.search.band_factors)
    from lmc_transits.halo.search import BTJD_TO_MJD
    t0 = 1501.7 + BTJD_TO_MJD - lc.t_ref
    half = SimpleNamespace(period=P / 2, t0=t0, duration=0.12)
    m = vet(lc, k, P / 2, t0, 0.12, np.nan, pcfg.vet)
    Pa, ta, fac, ma = _alias_refit(lc, k, half, m, np.nan, pcfg, None, None)
    assert abs(Pa - P) < 1e-6 and fac == 2.0 and "alias_x2" in ma["flags"]
    assert ma["snr"] > m["snr"]


def test_scramble_breaks_ephemeris_keeps_noise():
    from lmc_transits.halo.search import scramble_orbits
    rng = np.random.default_rng(8)
    secs = inject_box(_sectors(rng, n_sectors=3), period=3.217, t0=1501.3, depth=3e-3, duration=0.11)
    sc = scramble_orbits(secs, seed=1)
    assert len(sc) == 6                                     # 3 sectors x 2 orbits
    t = np.concatenate([x[1] for x in sc])
    assert np.all(np.diff(np.sort(t)) > 0)                  # no overlapping segments
    row, _, _ = search(123, secs, {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9))
    assert row["disposition"] == "candidate"
    srow, _, _ = search(123, secs, {"rad": 0.9, "mass": 0.85}, TessSearchConfig(snr_min=9, null="scramble"))
    assert srow["disposition"] != "candidate" or abs(srow["period"] - 3.217) > 0.01


def test_ephemeris_matching():
    import pandas as _pd
    from lmc_transits.halo.ephem import match
    cand = _pd.DataFrame([{"tic": 1, "period": 3.0, "t0_btjd": 2000.0, "duration": 0.1, "depth": 1e-3, "ra": 10.0, "dec": -20.0}])
    pool = _pd.DataFrame([
        {"tic": 2, "name": "src", "source": "x", "disposition": "EB", "period": 3.0003, "t0_btjd": 2000.0 + 300 * 3.0003 + 0.02,
         "duration": 0.12, "depth": 0.3, "ra": 10.1, "dec": -20.0, "g": 9.0},           # same ephemeris: match
        {"tic": 3, "name": "half", "source": "x", "disposition": "EB", "period": 6.0, "t0_btjd": 2003.0,
         "duration": 0.1, "depth": 0.3, "ra": 10.1, "dec": -20.0, "g": 9.0},            # 2:1, aligned: match
        {"tic": 4, "name": "long", "source": "x", "disposition": "EB", "period": 3.0, "t0_btjd": 2000.0,
         "duration": 0.4, "depth": 0.3, "ra": 10.1, "dec": -20.0, "g": 9.0},            # duration 4x: no
        {"tic": 5, "name": "offphase", "source": "x", "disposition": "EB", "period": 3.0, "t0_btjd": 2001.5,
         "duration": 0.1, "depth": 0.3, "ra": 10.1, "dec": -20.0, "g": 9.0},            # half a period off: no
    ])
    m = match(cand, pool)
    assert set(m["match"]) == {"src", "half"}


def test_pink_snr_penalises_red_noise():
    from lmc_transits.detect.pipeline import pink_snr
    from types import SimpleNamespace
    rng = np.random.default_rng(3)
    t = np.arange(0, 54, 10 / 1440)
    P, t0, dur, depth = 3.1, 0.7, 0.12, 2e-3
    box = np.where(np.abs((t - t0 + 0.5 * P) % P - 0.5 * P) < dur / 2, -depth, 0.0)
    white = rng.normal(0, 1e-3, len(t))
    red = white + 1e-3 * np.convolve(rng.normal(0, 1, len(t)), np.ones(17) / np.sqrt(17), "same")   # ~3-h correlated noise
    s_white, _, sr_w = pink_snr(SimpleNamespace(t=t, y=box + white), P, t0, dur, depth)
    s_red, _, sr_r = pink_snr(SimpleNamespace(t=t, y=box + red), P, t0, dur, depth)
    assert sr_w < 2e-4 < sr_r                      # red-noise term only when the noise is correlated
    assert s_red < 0.6 * s_white


def test_occurrence_recovers_rate():
    import pandas as _pd
    from lmc_transits.halo.occurrence import rates, ratio, transit_probability
    rng = np.random.default_rng(4)
    pops = {}
    for name in ("halo", "disc"):
        stars = _pd.DataFrame({"rad": rng.uniform(0.8, 1.1, 20000), "mass": rng.uniform(0.8, 1.0, 20000)})
        inj = _pd.DataFrame({"rp_rearth": rng.uniform(14, 22, 4000), "period": np.exp(rng.uniform(np.log(1), np.log(3), 4000))})
        inj["recovered"] = (rng.random(4000) < 0.8).astype(int)
        # true rate 1% of stars host a 14-22 Re planet at 1-3 d; detected with p_tr * 0.8
        ptr = transit_probability(np.sqrt(3.0), stars["rad"].values, stars["mass"].values)
        n_det = rng.binomial(1, 0.01 * ptr * 0.8).sum()
        planets = _pd.DataFrame({"rp_rearth": np.full(n_det, 15.0), "period": np.full(n_det, 2.0), "weight": 1.0})
        pops[name] = {"stars": stars, "inj": inj, "planets": planets}
    tab = rates(pops)
    cell = tab[(tab.R_earth == "14-22") & (tab.P_days == "1-3")]
    for _, r in cell.iterrows():
        assert r.rate_lo < 0.01 * 1.6 and r.rate_hi > 0.01 / 1.6, r
    rr = ratio(tab, "halo", "disc")
    x = rr[(rr.R_earth == "14-22") & (rr.P_days == "1-3")].iloc[0]
    assert 0.025 < x.p_a_lower < 0.975          # same true rate: no significant difference


def test_drop_bad_times():
    from lmc_transits.halo.search import drop_bad_times
    t = np.arange(0, 10, 0.1)
    secs = [(1, t, np.ones_like(t), np.ones_like(t), 600.0)]
    out = drop_bad_times(secs, [[2.0, 3.0], [7.05, 7.25]])
    tt = out[0][1]
    assert not ((tt >= 2.0) & (tt <= 3.0)).any() and not ((tt >= 7.05) & (tt <= 7.25)).any()
    assert len(tt) == len(t) - 11 - 2


def test_light_curve_features_flag_a_dipper():
    from lmc_transits.halo.features import light_curve_features
    rng = np.random.default_rng(6)
    quiet = _sectors(rng)
    dipper = [(s, t, f * np.where(np.abs(t - (t[0] + 7.3)) < 0.3, 0.9, 1.0), e, x) for s, t, f, e, x in _sectors(rng)]
    fq, fd = light_curve_features(quiet), light_curve_features(dipper)
    assert fd["min_1h_sigma"] < -20 < fq["min_1h_sigma"]
    assert fd["n_dip_events"] >= 3 and fq["n_dip_events"] == 0         # one dip per sector
    assert fd["flat_skew"] < fq["flat_skew"]


def test_search_batch_survives_one_bad_star(monkeypatch, tmp_path):
    from lmc_transits.cluster.tasks import TaskContext
    from lmc_transits.halo import handlers, tess
    rng = np.random.default_rng(2)
    good = _sectors(rng)
    def fake_download(uri, cache_dir, retries=4):
        if "bad" in uri:
            raise OSError("simulated network failure")
        return uri
    monkeypatch.setattr(tess, "download", fake_download)
    monkeypatch.setattr(tess, "prefetch", lambda *a, **k: None)
    monkeypatch.setattr(tess, "read_lightcurve", lambda path, prov: (good[int(path[-1])][1], good[int(path[-1])][2], good[int(path[-1])][3]))
    star = lambda tic, uri: {"tic": tic, "sectors": [{"uri": f"{uri}{k}", "provenance": "QLP", "sector": 10 + k, "exptime": 600.0} for k in range(3)]}
    payload = {"stars": [star(1, "ok"), star(2, "bad"), star(3, "ok")]}
    ctx = TaskContext("t", "t", {"snr_min": 9.0, "backend": "cpu"}, tmp_path)
    r = handlers.tess_search(payload, ctx)
    df = r.table.to_pandas()
    assert set(df["tic"]) == {1, 2, 3} and (df.set_index("tic").loc[2, "disposition"] == "error")
    assert r.summary["n_errors"] == 1


def test_features_skip_empty_sector():
    """An all-flagged (empty) sector once crashed 471 feature tasks of 20 stars each."""
    import numpy as np

    from lmc_transits.halo.features import light_curve_features
    rng = np.random.default_rng(0)
    t = np.arange(0, 25, 2 / 1440)
    f = 1 + 1e-3 * rng.standard_normal(len(t))
    empty = np.array([], float)
    feats = light_curve_features([(1, empty, empty, empty, 120.0), (2, t, f, np.full(len(t), 1e-3), 120.0)])
    assert feats is not None and feats["n_sectors"] == 1


def test_capable_neighbours_selection():
    """Faint but capable neighbours are kept (nearest first); incapable ones are dropped;
    named stars are kept wherever they are."""
    import pandas as pd

    from lmc_transits.halo.ground import capable_neighbours
    nb = pd.DataFrame({"sid": [1] * 9, "source_id": list(range(100, 109)),
                       "sep": [5, 10, 12, 14, 16, 18, 17, 25, 90],
                       "g": [13.0, 13.5, 14.0, 14.5, 15.0, 15.5, 19.1, 24.0, 20.0]})
    got = capable_neighbours(nb, 1, 13.3, 0.002, named={"108"}, max_n=10)
    ids = list(got["source_id"])
    assert 106 in ids               # G=19.1 at 17": needs ~41%, possible (was 7th by brightness)
    assert 107 not in ids           # G=24: would need > 100%
    assert 108 in ids               # named by the pixel test, 90" away
    assert ids[1:] == sorted(ids[1:], key=lambda i: nb.set_index("source_id").loc[i, "sep"])


def test_leo_verdict_mapping():
    from lmc_transits.halo.leo import verdict
    assert verdict(None)["verdict"] == "n/a"
    assert verdict({"disposition": "PC", "fa_failed": [], "fp_failed": []})["verdict"] == "pass"
    v = verdict({"disposition": "FP", "fa_failed": [], "fp_failed": ["odd_even: FP: odd-even transit differences"]})
    assert v["verdict"] == "warn"
    v = verdict({"disposition": "FP", "fa_failed": [], "fp_failed": ["odd_even: FP: odd-even transit differences",
                                                                     "large: FP: radius too large"]})
    assert v["verdict"] == "fail" and "radius too large" in v["reason"]


def test_leo_nan_secondary_not_unphysical():
    from lmc_transits.halo.leo import verdict
    m = {"transit_aRs": 8.0, "aRs": 7.0, "q": 0.05, "trap_qtran": 0.06, "sig_sec": None}
    e = {"disposition": "FA", "fa_failed": ["unphysical_duration: FA: unphysical transit orbit"], "fp_failed": [], "metrics": m}
    assert verdict(e)["verdict"] == "pass"
    e["metrics"] = dict(m, aRs=1.5)
    assert verdict(e)["verdict"] == "fail"


def test_deblend_recheck_unphysical():
    from lmc_transits.halo.deblend import recheck
    t = {"test": "deblend", "verdict": "fail", "reason": "x", "culprits": [{"depth": 8.0}]}
    assert recheck(t)["verdict"] == "n/a"
    t["culprits"] = [{"depth": 8.0}, {"depth": 0.1}]
    assert recheck(t)["verdict"] == "fail"


def test_red_noise_eb_metrics_only_weakens():
    import numpy as np

    from lmc_transits.detect.pipeline import red_noise_eb_metrics
    m = {"n_events": 4, "sec_depth": 3e-4, "sec_snr": 4.0, "sec_scan_depth": 4e-4, "sec_scan_snr": 6.0,
         "depth_odd": 2.0e-3, "depth_even": 1.6e-3, "odd_even_sigma": 4.0}
    r = red_noise_eb_metrics(m, 2e-4)
    assert r["sec_snr"] < 4.0 and r["sec_scan_snr"] < 6.0 and r["odd_even_sigma"] < 4.0
    # white-noise error 7.5e-5; red adds 2e-4/sqrt(4) = 1e-4 in quadrature -> 1.25e-4
    assert np.isclose(r["sec_snr"], 3e-4 / 1.25e-4)
    assert red_noise_eb_metrics(m, np.nan)["sec_snr"] == 4.0


def test_search_v5_config_round_trip():
    from lmc_transits.halo.jobs import SEARCH_V5
    from lmc_transits.halo.search import TessSearchConfig
    cfg = TessSearchConfig.from_dict(SEARCH_V5)
    assert cfg.remask_eb and cfg.bad_times and cfg.alias_refit == 0.05


def test_repack_leaves_job_active(monkeypatch):
    from lmc_transits.halo import jobs

    class Resp:
        def __init__(self, d):
            self.d = d

        def json(self):
            return self.d

    class FakeCoord:
        def __init__(self):
            self.actions = []

        def get(self, path, **kw):
            return Resp({"counts": {"pending": 5}, "config": {}, "priority": 2, "description": "x"})

        def post(self, path, json=None, **kw):
            self.actions.append(json["action"])
            return Resp({"ok": True})
    monkeypatch.setattr(jobs, "submit_search", lambda *a, **k: {"added": 2})
    c = FakeCoord()
    jobs.repack(c, "j", "inv", log=lambda *a: None)
    assert c.actions.index("resume") > c.actions.index("cancel")


def test_yield_models_reproduce_papers():
    import numpy as np

    from lmc_transits.halo.yields import howard_density

    def integral(r, p):
        R, P = np.geomspace(*r, 120), np.geomspace(*p, 400)
        Rg, Pg = np.meshgrid(R, P, indexing="ij")
        return (howard_density(Rg, Pg) * np.gradient(np.log(R))[:, None] * np.gradient(np.log(P))[None, :]).sum()
    assert abs(integral((2, 4), (0.5, 50)) - 0.130) < 0.01           # Howard et al. 2012: 0.130 +- 0.008
    assert abs(integral((8, 32), (0.5, 10)) - 0.004) < 0.001         # hot Jupiters: 0.004 +- 0.001


def test_density_scaled_search_settings():
    from lmc_transits.halo.search import TessSearchConfig, duration_scale, scaled_window
    assert abs(duration_scale({"rad": 1.0, "mass": 1.0}) - 1.0) < 1e-9
    assert duration_scale({"rad": 3.0, "mass": 1.0}) == 3.0
    assert duration_scale({}) > 1.0                                   # missing: R=1, M=0.9
    cfg = TessSearchConfig()
    assert scaled_window(cfg, 1.0) == cfg.window_days                 # solar-type: unchanged
    assert scaled_window(cfg, 3.0) > 1.5                              # subgiant: >= 3x its transits


def test_finite_json_nullable_values():
    import json
    import numpy as np
    import pandas as pd
    from lmc_transits.halo.calibrate import _finite_json
    row = pd.DataFrame({"n": pd.array([3, None], dtype="Int64"), "x": [1.0, np.nan]}).to_dict("records")
    out = _finite_json({"gaia": row, "t": pd.NaT, "i": np.int64(7)})
    assert out == {"gaia": [{"n": 3, "x": 1.0}, {"n": None, "x": None}], "t": None, "i": 7}
    json.dumps(out)
