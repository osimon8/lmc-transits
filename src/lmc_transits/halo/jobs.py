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


def job_results(job_id, columns=None):
    """All result parquet files of a job, concatenated (read in parallel: a search job has
    one small file per star)."""
    from concurrent.futures import ThreadPoolExecutor

    import pyarrow.parquet as pq
    files = sorted((config.DATA_DIR / "jobs" / job_id / "results").glob("*.parquet"))
    if not files:
        return pd.DataFrame()

    def read(f):
        t = pq.read_table(f)
        if columns:
            t = t.select([c for c in columns if c in t.column_names])
        return t.to_pandas()
    with ThreadPoolExecutor(16) as ex:
        parts = list(ex.map(read, files))
    return pd.concat(parts, ignore_index=True)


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
                  prefers_gpu=True, description="BLS search of halo stars in TESS", log=print):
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
        # to_dict("records") keeps each column's dtype; iterrows() can upcast a row to float64,
        # which silently rounds 19-digit Gaia ids.
        for r in sub.sort_values("tic").to_dict("records"):
            star = {"tic": int(r["tic"]), "sectors": json.loads(r["sectors"])}
            for k in STAR_EXTRA:
                if k in r and pd.notna(r[k]):
                    v = r[k]
                    star[k] = v.item() if isinstance(v, np.generic) else v
            payloads.append({"stars": [star]})
        if not payloads:
            continue
        res = coord.submit(job_id, "tess_search", payloads, description=description,
                           config=cfg, priority=prio, prefers_gpu=prefers_gpu, max_attempts=4)
        total += res["submitted"]
        added += res["added"]
        log(f"{job_id}: {pop}: {res['submitted']} stars ({res['added']} new)")
    return {"submitted": total, "added": added}


def submit_null(coord, real_job="halo-search-v1", job_id=None, mode="invert", inventory_job="halo-inventory-v2",
                log=print):
    """Null-test twin of a search job: the same stars and the same config, plus ``null=mode``
    (see TessSearchConfig.null). Default id: ``<real_job>-null-<mode>``."""
    real = coord.get(f"/api/jobs/{real_job}").json()
    job_id = job_id or f"{real_job}-null-{mode}"
    cfg = {**real["config"], "null": mode}
    return submit_search(coord, inventory_job, job_id, cfg, description=f"null test ({mode}) of {real_job}", log=log)


def wait_for_job(coord, job_id, poll=30, log=print):
    while True:
        j = coord.get(f"/api/jobs/{job_id}").json()
        c = j["counts"]
        left = c.get("pending", 0) + c.get("leased", 0)
        log(f"{job_id}: {c.get('done', 0)}/{j['total']} done, {left} left, {c.get('failed', 0)} failed")
        if left == 0:
            return j
        time.sleep(poll)


def fetch_results(coord, job_id, page=5000):
    """Every result row the coordinator holds for a job (non-noise stars, plus plotted ones)."""
    rows, offset = [], 0
    while True:
        d = coord.get("/api/results", params={"job": job_id, "limit": page, "offset": offset}).json()
        rows += d["rows"]
        offset += page
        if offset >= d["total"]:
            return rows


def known_check(coord, job_id="halo-search-v1", refresh=False, log=print, **cfg):
    """Run the known-object check (halo/known.py) on a search job and store the results as
    'known' annotations on the coordinator, plus DATA_DIR/jobs/<job>/known.parquet.

    Runs on the coordinator host (it needs the halo target list and the job's result
    files). Safe to re-run at any time; each run replaces the previous annotations.
    """
    from . import known
    rows = fetch_results(coord, job_id)
    if not rows:
        log(f"{job_id}: no results yet")
        return None
    res = pd.DataFrame({"object_id": [r["object_id"] for r in rows],
                        "source_id": [int(r["extra"]["gaia_dr3"]) if r["extra"].get("gaia_dr3") else None for r in rows],
                        "period": [r["period"] for r in rows], "disposition": [r["disposition"] for r in rows]})
    res["source_id"] = res["source_id"].astype("Int64")
    stars = build_targets(log=log)
    log(f"{job_id}: reading every star's best period (for period pile-ups)…")
    allp = job_results(job_id, columns=["period"])["period"].values
    kc = known.KnownConfig(**cfg)
    out = known.check(res, stars, allp, kc, refresh=refresh, log=log)
    ranges = out.attrs["systematic_ranges"]
    for lo, hi, sig, n in ranges:
        log(f"  period pile-up: {lo:.3f}-{hi:.3f} d ({n} stars, {sig:.0f} sigma)")
    payload = [{"object_id": int(o), "status": st, "detail": {"matches": m}}
               for o, st, m in zip(out["object_id"], out["status"], out["matches"])]
    for i in range(0, len(payload), 1000):
        coord.post(f"/api/jobs/{job_id}/annotations", json={"kind": "known", "rows": payload[i:i + 1000]})
    d = config.DATA_DIR / "jobs" / job_id
    d.mkdir(parents=True, exist_ok=True)
    flat = out.assign(matches=out["matches"].map(json.dumps), disposition=res["disposition"].values,
                      period=res["period"].values)
    flat.to_parquet(d / "known.parquet")
    catalogs = {p.stem.replace(".meta", ""): json.loads(p.read_text()) for p in known.CAT_DIR.glob("*.meta.json")}
    (d / "known_meta.json").write_text(json.dumps({"ran": time.time(), "config": out.attrs["config"],
                                                  "systematic_ranges": ranges, "catalogs": catalogs}, indent=1))
    summary = flat.groupby(["disposition", "status"]).size().unstack(fill_value=0)
    log(summary.to_string())
    return flat


VET_STATUSES = ("new", "known_host", "known_pc", "known_binary", "known_variable", "toi", "known_planet", "known_fp",
                "contaminated", "systematic", "known_eb")


def submit_vet(coord, search_job="halo-search-v1", job_id=None, inventory_job="halo-inventory-v2", statuses=VET_STATUSES,
               dispositions=("candidate",), log=print):
    """Deep vetting (halo/vet.py) of a search job's candidates, one task per candidate.

    Needs the known-object check to have run (it selects by status and reuses its Gaia
    cache). Every status is vetted by default: the already-explained ones (TOIs, known false
    positives, contaminated) are the controls that show whether each test works.
    """
    from . import known
    from .search import BTJD_TO_MJD
    job_id = job_id or f"{search_job}-vet-v1"
    kn = pd.read_parquet(config.DATA_DIR / "jobs" / search_job / "known.parquet")
    kn = kn[kn["status"].isin(statuses) & kn["disposition"].isin(dispositions)]
    full = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth", "snr", "disposition"])
    full = full.rename(columns={"disposition": "disp_full"}).drop_duplicates("object_id")
    c = kn[["object_id", "source_id", "status"]].merge(full, on="object_id", how="left")
    m = search_targets(inventory_job).drop_duplicates("tic").set_index("tic")
    targets = build_targets(log=log).set_index("source_id")
    sids = c["source_id"].astype("int64").values
    ra = targets.loc[sids, "ra"].values
    dec = targets.loc[sids, "dec"].values
    nb = known.gaia_neighbours(sids, ra, dec, 126.0, log=log)
    info = known.gaia_star_info(sids, log=log)
    src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
    payloads = []
    for r in c.to_dict("records"):
        tic, sid = int(r["object_id"]), int(r["source_id"])
        inv = m.loc[tic]
        star = {"tic": tic, "source_id": str(sid), "sectors": json.loads(inv["sectors"])}
        for k in ("rad", "mass", "contratio", "Tmag"):
            v = inv.get(k)
            if v is not None and pd.notna(v):
                star[k] = float(v)
        t = targets.loc[sid]
        gaia = {"ra": float(t["ra"]), "dec": float(t["dec"]), "pmra": float(t["pmra"]), "pmdec": float(t["pmdec"]),
                "g": float(t["phot_g_mean_mag"])}
        if sid in src.index:
            for k, v in src.loc[sid].items():
                if k in ("item",) or v is None:
                    continue
                v = v.item() if isinstance(v, np.generic) else v
                if isinstance(v, float) and not np.isfinite(v):
                    continue
                gaia[k] = v
        near = nb[nb["sid"].astype("int64") == sid]
        neighbours = [{"source_id": str(int(n["source_id"])), "ra": float(n["ra"]), "dec": float(n["dec"]),
                       "pmra": None if pd.isna(n["pmra"]) else float(n["pmra"]),
                       "pmdec": None if pd.isna(n["pmdec"]) else float(n["pmdec"]),
                       "g": None if pd.isna(n["g"]) else float(n["g"]), "sep": float(n["sep"])}
                      for n in near.sort_values("sep").to_dict("records")]
        cand = {"period": float(r["period"]), "t0_btjd": float(r["t0"]) - BTJD_TO_MJD, "duration": float(r["duration"]),
                "depth": float(r["depth"]), "snr": float(r["snr"]), "known_status": r["status"]}
        payloads.append({"star": star, "cand": cand, "gaia": gaia, "neighbours": neighbours})
    res = coord.submit(job_id, "tess_vet", payloads, description=f"deep vetting of {search_job} candidates",
                       config={"cutout_size": 11, "max_pixel_sectors": 4}, priority=3, max_attempts=4)
    log(f"{job_id}: {res['submitted']} candidates ({res['added']} new)")
    return res
