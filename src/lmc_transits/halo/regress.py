"""Regression suite for the deep vetting: known cases that every rule change must still get
right (tests/golden/vet_cases.json). Runs tess_vet locally from the cached data.

    lmc halo regress            # all cases; exit code 1 if any outcome changed
"""

from __future__ import annotations

import json
from pathlib import Path

from .. import config

CASES = Path(__file__).resolve().parents[3] / "tests" / "golden" / "vet_cases.json"


def _payload(case, cache):
    if case["source"] == "halo":
        from .jobs import vet_payloads
        key = (case["source"], case["job"])
        if key not in cache:
            cache[key] = {}
        pl = vet_payloads(case["job"], tics=[case["tic"]], log=lambda *a: None)
        return pl[0] if pl else None
    if case["source"] == "inject":
        from .injectvet import payloads
        key = ("inject", case["seed"])
        if key not in cache:
            cache[key] = payloads(max(4, case["index"] + 1), seed=case["seed"], log=lambda *a: None)
        return cache[key][case["index"]]
    if case["source"] == "calib":
        from .calibrate import vet_payloads
        key = ("calib",)
        if key not in cache:
            cache[key] = {p["star"]["tic"]: p for p in vet_payloads(log=lambda *a: None)}
        return cache[key].get(case["tic"])
    raise ValueError(case["source"])


def run(log=print):
    from ..cluster.tasks import TaskContext
    from .calibrate import _finite_json
    from .vet import tess_vet
    cases = json.loads(CASES.read_text())["cases"]
    cache, bad = {}, []
    for c in cases:
        pl = _payload(c, cache)
        if pl is None:
            log(f"  ?    {c['name']}: no payload (data missing)")
            bad.append(c["name"])
            continue
        r = tess_vet(_finite_json(pl), TaskContext("regress", "regress", {}, config.DATA_DIR / "cache"))
        rep = r.results[0]["extra"]["report"]
        v = rep["verdict"]
        failed = [t["test"] for t in rep["tests"] if t["verdict"] == "fail"]
        ok = {"not_fail": v != "fail", "fail": v == "fail", "warn_or_fail": v in ("warn", "fail")}[c["expect"]]
        if c.get("fail_test") and c["fail_test"] not in failed:
            ok = False
        log(f"  {'ok  ' if ok else 'FAIL'} {c['name']}: {v}" + (f" (failed: {', '.join(failed)})" if failed else ""))
        if not ok:
            bad.append(c["name"])
    log(f"{len(cases) - len(bad)}/{len(cases)} regression cases as expected")
    return not bad
