"""New TESS data: find the halo stars that gained sectors since the last inventory and search
them again (``lmc halo refresh``, run weekly by deploy/systemd/lmc-refresh.timer).

Each run is a small state machine (state in <data>/jobs/refresh_state.json), so the timer can
fire as often as it likes:
1. no refresh in progress: submit a fresh inventory job ``halo-inventory-r<date>``;
2. that inventory still running: nothing to do;
3. it's done: compare each star's sectors with the previous inventory, and submit a search
   job ``halo-search-v2-r<date>`` (the v2 config) over the stars with new sectors, with all
   their data; that inventory becomes the new baseline.

4. a later run, once that search has finished: the known-object check and the deep vetting
   of its candidates (``<search>-vet``); the coordinator's alerts announce any candidate
   that survives.
"""
from __future__ import annotations

import json
import time

from .. import config
from .jobs import SEARCH_V5, job_results, submit_inventory, submit_search

STATE = config.DATA_DIR / "jobs" / "refresh_state.json"
BASELINE = "halo-inventory-v2"
MIN_INTERVAL_D = 6.0


def _load():
    try:
        return json.loads(STATE.read_text())
    except (OSError, ValueError):
        return {"baseline": BASELINE, "pending": None, "last": 0.0, "history": []}


def _save(st):
    STATE.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATE.with_suffix(".tmp")
    tmp.write_text(json.dumps(st, indent=1))
    tmp.replace(STATE)


def sectors_by_tic(inventory_job):
    inv = job_results(inventory_job, columns=["tic", "sectors"])
    out = {}
    for r in inv.dropna(subset=["tic"]).to_dict("records"):
        secs = json.loads(r["sectors"]) if isinstance(r["sectors"], str) else []
        out[int(r["tic"])] = {int(s["sector"]) for s in secs}
    return out


def new_sectors(old_job, new_job):
    """{tic: [sectors new in new_job]} for stars that gained TESS sectors."""
    old, new = sectors_by_tic(old_job), sectors_by_tic(new_job)
    return {t: sorted(s - old.get(t, set())) for t, s in new.items() if s - old.get(t, set())}


def _follow_up_searches(coord, st, log):
    """Known-object check + deep vetting of finished refresh searches (step 4)."""
    from .jobs import known_check, submit_vet
    for h in st["history"]:
        job = h.get("search_job")
        if not job or h.get("vetted"):
            continue
        j = coord.get(f"/api/jobs/{job}").json()
        if j["counts"].get("pending") or j["counts"].get("leased"):
            log(f"{job}: {j['counts'].get('done', 0)}/{j['total']} searched; waiting")
            continue
        if known_check(coord, job) is None:
            # nothing above threshold: there is nothing to vet
            h["vetted"] = time.time()
            h["candidates"] = 0
            _save(st)
            log(f"{job}: no candidates above threshold; nothing to vet")
            continue
        submit_vet(coord, job, f"{job}-vet", h["inventory"])
        h["vetted"] = time.time()
        _save(st)
        log(f"{job}: known-object check done, vetting submitted as {job}-vet")


def refresh(coord, force=False, log=print):
    st = _load()
    now = time.time()
    _follow_up_searches(coord, st, log)
    if st["pending"] is None:
        if not force and now - st["last"] < MIN_INTERVAL_D * 86400:
            log(f"last refresh {(now - st['last']) / 86400:.1f} days ago; nothing to do")
            return st
        tag = time.strftime("r%Y%m%d", time.gmtime(now))
        job = f"halo-inventory-{tag}"
        submit_inventory(coord, job, log=log)
        st.update(pending={"inventory": job, "tag": tag, "submitted": now})
        _save(st)
        log(f"submitted {job}; the next run compares it with {st['baseline']}")
        return st
    inv = st["pending"]["inventory"]
    j = coord.get(f"/api/jobs/{inv}").json()
    c = j["counts"]
    if c.get("pending") or c.get("leased"):
        log(f"{inv}: {c.get('done', 0)}/{j['total']} done; waiting")
        return st
    gained = new_sectors(st["baseline"], inv)
    tag = st["pending"]["tag"]
    entry = {"tag": tag, "inventory": inv, "baseline": st["baseline"], "stars_with_new_sectors": len(gained),
             "new_sectors": sorted({x for v in gained.values() for x in v}), "finished": now}
    if gained:
        job = f"halo-search-v2-{tag}"
        submit_search(coord, inv, job, SEARCH_V5, description=f"v5 search of halo stars with new TESS sectors ({tag})",
                      log=log, tics=list(gained))
        entry["search_job"] = job
        log(f"{len(gained)} stars gained sectors {entry['new_sectors']}: submitted {job}")
    else:
        log("no new sectors since the last inventory")
    st["history"].append(entry)
    st.update(baseline=inv, pending=None, last=now)
    _save(st)
    return st
