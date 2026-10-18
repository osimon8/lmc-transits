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


def _m(kind, relation="same", ratio="1:1", catalog="x"):
    return {"catalog": catalog, "kind": kind, "relation": relation, "ratio": ratio}


def test_status_precedence():
    assert _status(3.0, [], []) == "new"
    assert _status(3.0, [_m("planet")], []) == "known_planet"
    assert _status(3.0, [_m("fp")], []) == "known_fp"
    assert _status(3.0, [_m("toi")], []) == "toi"
    assert _status(3.0, [_m("pc")], []) == "known_pc"
    # a known planet / candidate at a *different* period: possibly a new planet in a known system
    assert _status(3.0, [_m("planet", ratio=None)], []) == "known_host"
    assert _status(3.0, [_m("pc", ratio=None)], []) == "known_host"
    assert _status(3.0, [_m("planet_lit", ratio=None)], []) == "known_host"
    assert _status(3.0, [_m("eb", ratio=None)], []) == "known_eb"
    assert _status(3.0, [_m("binary", ratio=None)], []) == "known_binary"
    assert _status(3.0, [_m("variable", ratio=None)], []) == "known_variable"
    assert _status(3.0, [_m("eb", relation="neighbour")], []) == "contaminated"
    # a neighbour's planet candidate at our period is contamination too (one of them is wrong)
    assert _status(3.0, [_m("pc", relation="neighbour")], []) == "contaminated"
    # same-star EB outranks a contaminating neighbour; planet outranks everything
    assert _status(3.0, [_m("eb", relation="neighbour"), _m("eb", ratio=None)], []) == "known_eb"
    assert _status(3.0, [_m("eb"), _m("planet")], []) == "known_planet"
    # pile-up periods only matter when nothing else applies
    assert _status(13.5, [], [(13.0, 14.0, 9.0, 100)]) == "systematic"
    assert _status(13.5, [_m("variable", ratio=None)], [(13.0, 14.0, 9.0, 100)]) == "known_variable"
    assert _status(12.0, [], [(13.0, 14.0, 9.0, 100)]) == "new"


def test_catalogue_kinds():
    assert known._pc_kind("FP") == "fp" and known._pc_kind("pFP") == "fp" and known._pc_kind("FALSE POSITIVE") == "fp"
    assert known._pc_kind("KP") == "planet" and known._pc_kind("CONFIRMED") == "planet"
    assert known._pc_kind("PC") == "pc" and known._pc_kind("") == "pc" and known._pc_kind("CANDIDATE") == "pc"
    assert known._is_eclipsing_type("EA") and known._is_eclipsing_type("EW|EA") and known._is_eclipsing_type("E:")
    assert not known._is_eclipsing_type("EP") and not known._is_eclipsing_type("ROT") and not known._is_eclipsing_type("RRAB")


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
