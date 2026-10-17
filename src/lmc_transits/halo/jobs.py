"""Submit and collect Track A jobs. Everything here is safe to re-run: task ids are derived
from payloads, so re-submitting only adds what's missing."""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from .. import config
from .gaia import build_targets
from .handlers import STAR_EXTRA

POP_PRIORITY = {"accreted": 2, "unclassified": 1, "in_situ": 0}


def job_results(job_id):
    """All result parquet files of a job, concatenated."""
    files = sorted((config.DATA_DIR / "jobs" / job_id / "results").glob("*.parquet"))
    if not files:
        return pd.DataFrame()
    return pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)


def submit_inventory(coord, job_id="halo-inventory-v2", batch=200, log=print):
    targets = build_targets(log=log)
    if not pd.api.types.is_integer_dtype(targets["dr2_source_id"]):
        raise ValueError("targets.parquet has float DR2 ids (precision lost); rebuild with `lmc halo targets --refresh`")
    t = targets[targets["dwarf_or_subgiant"] & targets["dr2_source_id"].notna()].sort_values("source_id")
    stars = [{"source_id": int(a), "dr2_source_id": int(b)} for a, b in zip(t["source_id"], t["dr2_source_id"])]
    payloads = [{"stars": stars[i:i + batch]} for i in range(0, len(stars), batch)]
    r = coord.submit(job_id, "tess_inventory", payloads, description=f"TIC + TESS light-curve inventory, {len(stars)} halo dwarfs/subgiants",
                     config={"batch": batch}, max_attempts=6)
    log(f"{job_id}: {r['submitted']} tasks ({r['added']} new) for {len(stars)} stars")
    return r


def search_targets(inventory_job):
    inv = job_results(inventory_job)
    if inv.empty:
        return inv
    inv = inv[inv["n_sectors"] > 0].drop_duplicates("source_id")
    targets = build_targets()
    m = inv.merge(targets, on="source_id", how="left", suffixes=("", "_gaia"))
    return m


def submit_search(coord, inventory_job="halo-inventory-v2", job_id="halo-search-v1", search_config=None,
                  prefers_gpu=True, log=print):
    m = search_targets(inventory_job)
    if m.empty:
        log("no inventory results yet")
        return None
    cfg = {"window_days": 0.75, "bin_minutes": 10.0, "pmin": 0.5, "pmax": 20.0, "snr_min": 9.0,
           "backend": "auto", **(search_config or {})}
    total = added = 0
    for pop, prio in POP_PRIORITY.items():
        sub = m[m["population"] == pop]
        payloads = []
        for _, r in sub.sort_values("tic").iterrows():
            star = {"tic": int(r["tic"]), "sectors": json.loads(r["sectors"])}
            for k in STAR_EXTRA:
                if k in r and pd.notna(r[k]):
                    v = r[k]
                    star[k] = v.item() if isinstance(v, np.generic) else v
            payloads.append({"stars": [star]})
        if not payloads:
            continue
        res = coord.submit(job_id, "tess_search", payloads, description="BLS search of halo stars in TESS",
                           config=cfg, priority=prio, prefers_gpu=prefers_gpu, max_attempts=4)
        total += res["submitted"]
        added += res["added"]
        log(f"{job_id}: {pop}: {res['submitted']} stars ({res['added']} new)")
    return {"submitted": total, "added": added}


def wait_for_job(coord, job_id, poll=30, log=print):
    while True:
        j = coord.get(f"/api/jobs/{job_id}").json()
        c = j["counts"]
        left = c.get("pending", 0) + c.get("leased", 0)
        log(f"{job_id}: {c.get('done', 0)}/{j['total']} done, {left} left, {c.get('failed', 0)} failed")
        if left == 0:
            return j
        time.sleep(poll)
