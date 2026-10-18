"""ZTF ground-based check (halo/ground.py) on synthetic light curves."""

import numpy as np
import pandas as pd

from lmc_transits.halo import ground


def _lc(rng, depth, P=3.0, t0=59000.3, dur=0.1, n=1500, sigma=0.01, oid=1):
    t = np.sort(rng.uniform(58300, 60800, n))
    x = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    f = 1 - depth * (np.abs(x) < dur / 2) + rng.normal(0, sigma, n)
    return pd.DataFrame({"oid": oid, "mjd": t, "mag": -2.5 * np.log10(f) + 15, "magerr": sigma, "catflags": 0, "filtercode": "zr"})


def test_ztf_finds_the_eclipsing_neighbour(monkeypatch):
    rng = np.random.default_rng(0)
    lcs = {(10.0, 20.0): _lc(rng, 0.0), (10.001, 20.0): _lc(rng, 0.08, oid=2)}
    monkeypatch.setattr(ground, "ztf_lightcurve", lambda ra, dec, refresh=False: lcs[(round(ra, 3), round(dec, 3))])
    v = ground.ztf_test((10.0, 20.0), [{"source_id": "N", "ra": 10.001, "dec": 20.0, "g": 15.0, "sep": 3.4}],
                        3.0, 59000.3, 0.1, 0.012, 13.0)
    assert v["verdict"] == "fail" and "N" in v["reason"]


def test_ztf_sees_a_deep_dip_on_the_target(monkeypatch):
    rng = np.random.default_rng(1)
    lcs = {(10.0, 20.0): _lc(rng, 0.02), (10.001, 20.0): _lc(rng, 0.0, oid=2)}
    monkeypatch.setattr(ground, "ztf_lightcurve", lambda ra, dec, refresh=False: lcs[(round(ra, 3), round(dec, 3))])
    v = ground.ztf_test((10.0, 20.0), [{"source_id": "N", "ra": 10.001, "dec": 20.0, "g": 15.0, "sep": 3.4}],
                        3.0, 59000.3, 0.1, 0.02, 13.0)
    assert v["verdict"] == "pass"


def test_ztf_south_is_not_covered():
    assert ground.ztf_test((10.0, -45.0), [], 3.0, 59000.3, 0.1, 0.02, 13.0)["verdict"] == "n/a"


def test_ztf_frame_systematics_cancel_with_comparison_stars(monkeypatch):
    rng = np.random.default_rng(2)
    t = np.sort(rng.uniform(58300, 60800, 1500))
    bad = rng.random(1500) < 0.03            # 3% of exposures with a bad zero point
    def lc(oid):
        f = 1 + rng.normal(0, 0.01, 1500) - 0.05 * bad
        return pd.DataFrame({"oid": oid, "mjd": t, "mag": -2.5 * np.log10(f) + 15, "magerr": 0.01, "catflags": 0, "filtercode": "zr"})
    lcs = {k: lc(i) for i, k in enumerate([(10.0, 20.0), (10.01, 20.0), (10.02, 20.0), (10.03, 20.0)])}
    raw = ground._prepare(lcs[(10.0, 20.0)])
    common = ground.common_mode([lcs[(10.02, 20.0)], lcs[(10.03, 20.0)]])
    cor = ground._prepare(lcs[(10.0, 20.0)], common)
    assert raw["f"].values[bad].mean() < 0.96          # the bad exposures look like a 5% dip...
    assert abs(cor["f"].values[bad].mean() - 1) < 0.01   # ...until divided by the comparison stars


def test_ztf_target_ruled_out(monkeypatch):
    rng = np.random.default_rng(3)
    lcs = {(10.0, 20.0): _lc(rng, 0.0, n=3000, sigma=0.005)}
    monkeypatch.setattr(ground, "ztf_lightcurve", lambda ra, dec, refresh=False: lcs[(round(ra, 3), round(dec, 3))])
    v = ground.ztf_test((10.0, 20.0), [], 3.0, 59000.3, 0.1, 0.03, 13.0)
    assert v["verdict"] == "fail" and "rules out" in v["reason"]


def test_atlas_layout_clips_spikes_but_keeps_dips():
    from lmc_transits.halo import atlas
    rng = np.random.default_rng(5)
    n = 600
    mjd = np.sort(rng.uniform(59000, 60000, n))
    flux = 20000 * (1 + rng.normal(0, 0.01, n))
    flux[10] = 3e12                      # absurd spike
    flux[20] = 20000 * 0.9               # a 10% dip
    rows = ["###MJD m dm uJy duJy F err chi/N RA Dec x y maj min phi apfit mag5sig Sky Obs"]
    for i in range(n):
        rows.append(f"{mjd[i]:.6f} 13.0 0.01 {flux[i]:.0f} 200 o 0 5.0 10 10 1 1 3 3 0 -0.4 18.5 19 02a{int(mjd[i])}o0001o")
    df = atlas.to_ztf_layout("\n".join(rows))
    assert df["catflags"].iloc[10] == 1 and df["catflags"].iloc[20] == 0
    assert (df["catflags"] == 0).sum() > n - 20
