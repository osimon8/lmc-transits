"""Known-object check: matching rules, period pile-ups, id precision, caching."""

import numpy as np
import pandas as pd
import pytest

from lmc_transits.halo import known
from lmc_transits.halo.known import _status, period_ratio, systematic_periods, to_j2000


def test_period_ratio_aliases():
    assert period_ratio(3.0, 3.0, 0.003) == "1:1"
    assert period_ratio(1.5, 3.0, 0.003) == "1:2"
    assert period_ratio(6.0, 3.0, 0.003) == "2:1"
    assert period_ratio(3.0 * 1.002, 3.0, 0.003) == "1:1"
    assert period_ratio(3.0 * 1.01, 3.0, 0.003) is None
    assert period_ratio(3.0, np.nan, 0.003) is None
    assert period_ratio(3.0, 0.0, 0.003) is None


def _m(catalog, relation="same", ratio="1:1", disposition=""):
    return {"catalog": catalog, "relation": relation, "ratio": ratio, "disposition": disposition}


def test_status_precedence():
    assert _status(3.0, [], []) == "new"
    assert _status(3.0, [_m("NASA Exoplanet Archive")], []) == "known_planet"
    assert _status(3.0, [_m("TOI", disposition="KP")], []) == "known_planet"
    assert _status(3.0, [_m("TOI", disposition="FP")], []) == "known_fp"
    assert _status(3.0, [_m("TOI", disposition="PC")], []) == "toi"
    # a known planet at a *different* period: possibly a new planet in a known system
    assert _status(3.0, [_m("NASA Exoplanet Archive", ratio=None)], []) == "known_host"
    assert _status(3.0, [_m("TESS EB (Prša+2022)", ratio=None)], []) == "known_eb"
    assert _status(3.0, [_m("VSX", disposition="EA")], []) == "known_eb"
    assert _status(3.0, [_m("VSX", disposition="RRAB", ratio=None)], []) == "known_variable"
    assert _status(3.0, [_m("Gaia DR3 EB", relation="neighbour")], []) == "contaminated"
    # same-star EB outranks a contaminating neighbour; planet outranks everything
    assert _status(3.0, [_m("Gaia DR3 EB", relation="neighbour"), _m("TESS EB (Prša+2022)")], []) == "known_eb"
    assert _status(3.0, [_m("TESS EB (Prša+2022)"), _m("NASA Exoplanet Archive")], []) == "known_planet"
    # pile-up periods only matter when nothing else applies
    assert _status(13.5, [], [(13.0, 14.0, 9.0, 100)]) == "systematic"
    assert _status(12.0, [], [(13.0, 14.0, 9.0, 100)]) == "new"


def test_systematic_periods_finds_pileup_not_smooth_rise():
    rng = np.random.default_rng(0)
    # log-uniform background rising toward short periods (like BLS noise peaks)...
    base = np.exp(rng.uniform(np.log(0.5), np.log(20), 20000)) ** 1.0
    short = 0.5 + rng.exponential(0.4, 4000)
    # ...plus a narrow pile-up at the TESS orbital period
    pile = rng.normal(13.7, 0.25, 1500)
    ranges = systematic_periods(np.r_[base, short, pile])
    assert ranges, "pile-up not found"
    assert all(lo < 14.5 and hi > 12.9 for lo, hi, *_ in ranges if lo > 5)
    assert not any(hi < 2 for lo, hi, *_ in ranges), f"smooth short-period rise flagged: {ranges}"


def test_to_j2000_moves_star_back_along_proper_motion():
    ra, dec = to_j2000(np.array([10.0]), np.array([0.0]), np.array([1000.0]), np.array([-500.0]))
    assert ra[0] == pytest.approx(10.0 - 16 * 1000 / 3.6e6)
    assert dec[0] == pytest.approx(0.0 + 16 * 500 / 3.6e6)


def test_records_keep_gaia_ids_exact():
    # Guard against the float64 rounding that broke two cross-matches: 19-digit ids in a
    # frame with float columns must survive the row loop the check uses.
    sid = 6789553609405358976
    df = pd.DataFrame({"sid": np.array([sid], dtype=np.int64), "period": [1.23]})
    assert int(next(iter(df.to_dict("records")))["sid"]) == sid
    assert int(next(df.iterrows())[1]["sid"]) != sid      # why iterrows() is banned here


def test_cached_neighbours_only_queries_new_stars(tmp_path, monkeypatch):
    monkeypatch.setattr(known, "CAT_DIR", tmp_path)
    calls = []

    def fetch(ix):
        calls.append(list(ix))
        return pd.DataFrame({"sid": sids[ix], "name": [f"v{i}" for i in ix]})
    sids = np.array([10**18 + 1, 10**18 + 2, 10**18 + 3], dtype=np.int64)
    pos = np.zeros(3)
    a = known.cached_neighbours("t", sids[:2], pos, pos, 150, lambda ix: fetch(ix), log=lambda *_: None)
    assert len(a) == 2 and calls == [[0, 1]]
    b = known.cached_neighbours("t", sids, pos, pos, 150, lambda ix: fetch(np.array(ix) + 0), log=lambda *_: None)
    assert calls[-1] == [2] and len(b) == 3
