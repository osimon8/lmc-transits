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
