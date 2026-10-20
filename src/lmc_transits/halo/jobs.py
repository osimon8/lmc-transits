"""Submit and collect Track A jobs. Everything here is safe to re-run: task ids are derived
from payloads, so re-submitting only adds what's missing."""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from .. import config
from .gaia import all_targets, build_targets
from .handlers import STAR_EXTRA

POP_PRIORITY = {"accreted": 2, "unclassified": 1, "in_situ": 0, "thin_disc": 1, "thick_disc": 1}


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


def submit_inventory(coord, job_id="halo-inventory-v2", batch=200, log=print, targets=None):
    targets = build_targets(log=log) if targets is None else targets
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
    targets = all_targets(log=lambda *a: None)
    m = inv.merge(targets, on="source_id", how="left", suffixes=("", "_gaia"))
    return m


def submit_search(coord, inventory_job="halo-inventory-v2", job_id="halo-search-v1", search_config=None,
                  prefers_gpu=True, description="BLS search of halo stars in TESS", log=print, tics=None,
                  per_task=None, skip_done=False):
    """per_task: stars per task. Each task has ~1 s of fixed cost (claim, result packaging,
    upload); with parallel cached downloads a star's work is ~1-4 s, so one star per task
    wasted a large share of the cluster. Default: 10 for the single-transit search, 4 for
    BLS. skip_done: leave out stars the job already has results for (see repack)."""
    m = search_targets(inventory_job)
    if m.empty:
        log("no inventory results yet")
        return None
    if tics is not None:
        m = m[m["tic"].isin(set(int(t) for t in tics))]
    if skip_done:
        done = job_results(job_id, columns=["object_id"])
        if len(done):
            m = m[~m["tic"].isin(set(done["object_id"].astype("int64")))]
    cfg = {"window_days": 0.75, "bin_minutes": 10.0, "pmin": 0.5, "pmax": 20.0, "snr_min": 9.0,
           "backend": "auto", **(search_config or {})}
    if per_task is None:
        per_task = 10 if cfg.get("mode") == "single" else 4
    total = added = 0
    from . import badtimes
    bad_tab = pd.read_parquet(badtimes.OUT) if cfg.get("bad_times") and badtimes.OUT.exists() else None
    # Every population present (halo, control, calibration...); POP_PRIORITY only sets the order.
    pops = sorted(m["population"].dropna().unique(), key=lambda p: -POP_PRIORITY.get(p, 1))
    for pop in pops:
        prio = POP_PRIORITY.get(pop, 1)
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
            if cfg.get("bad_times") and pd.notna(r.get("ra")):
                star["bad_times"] = badtimes.windows_for(star["sectors"], float(r["ra"]), float(r["dec"]), table=bad_tab)
            if payloads and len(payloads[-1]["stars"]) < per_task:
                payloads[-1]["stars"].append(star)
            else:
                payloads.append({"stars": [star]})
        if not payloads:
            continue
        res = coord.submit(job_id, "tess_search", payloads, description=description,
                           config=cfg, priority=prio, prefers_gpu=prefers_gpu, max_attempts=4)
        total += res["submitted"]
        added += res["added"]
        log(f"{job_id}: {pop}: {res['submitted']} stars ({res['added']} new)")
    return {"submitted": total, "added": added}


def submit_multi(coord, search_job="halo-search-v2", inventory_job="halo-inventory-v2", job_id=None,
                 dispositions=("candidate",), multi=2, log=print):
    """Multi-planet search: re-search the stars whose first signal is planet-like, with that
    signal's transits masked (TessSearchConfig.multi / search_masked). Only those stars, so it
    costs a few percent of the full search. Default id: ``<search_job>-multi``."""
    job_id = job_id or f"{search_job}-multi"
    real = coord.get(f"/api/jobs/{search_job}").json()
    cfg = {**real["config"], "multi": int(multi), "with_null": False}
    res = job_results(search_job)
    first = res[res["disposition"].isin(dispositions)].drop_duplicates("tic").set_index("tic")
    m = search_targets(inventory_job)
    m = m[m["tic"].isin(first.index)]
    payloads = []
    for r in m.sort_values("tic").to_dict("records"):
        f = first.loc[r["tic"]]
        star = {"tic": int(r["tic"]), "sectors": json.loads(r["sectors"]),
                "mask": [{"period": float(f["period"]), "t0": float(f["t0"]), "duration": float(f["duration"])}]}
        for k in STAR_EXTRA:
            if k in r and pd.notna(r[k]):
                v = r[k]
                star[k] = v.item() if isinstance(v, np.generic) else v
        payloads.append({"stars": [star]})
    if not payloads:
        log("no stars to search")
        return None
    r = coord.submit(job_id, "tess_search", payloads, description=f"multi-planet search: {search_job} candidates, "
                     "first signal masked", config=cfg, priority=2, prefers_gpu=True, max_attempts=4)
    log(f"{job_id}: {r['submitted']} stars ({r['added']} new)")
    return r


def multi_report(search_job="halo-search-v2", job_id=None, log=print):
    """Second signals found after masking the first: independent ones (possible second
    planets), secondary eclipses (evidence the first is an EB) and harmonics (aliases)."""
    job_id = job_id or f"{search_job}-multi"
    res = job_results(job_id)
    if res.empty:
        log("no results yet")
        return res
    first = job_results(search_job).drop_duplicates("tic").set_index("tic")
    res = res[res["disposition"].isin(["candidate", "likely_eb", "insufficient_events"])].copy()
    res["P1"] = res["tic"].map(first["period"])
    res["ratio"] = res["period"] / res["P1"]
    # Not second planets: within 15% of the masked period (leftovers of an imperfectly masked
    # first signal, e.g. a slightly wrong period), or near TESS's 13.7-day orbit or its half
    # (scattered light and pointing systematics repeat with it). Found in halo-search-v2-multi:
    # a cluster of "independent" 13-16 d signals at ratio 0.9-1.2.
    orbit = lambda P: any(abs(P / x - 1) < 0.06 for x in (13.7, 6.85, 27.4))
    res["note"] = ""
    res.loc[(res["ratio"] - 1).abs() < 0.15, "note"] = "residual of masked"
    res.loc[res["period"].map(orbit) & (res["note"] == ""), "note"] = "TESS orbit"
    for rel, g in res.groupby("relation"):
        log(f"{rel}: {len(g)}" + (f" ({(g['note'] != '').sum()} residual/orbit)" if rel == "independent" else ""))
    ind = res[(res["relation"] == "independent") & (res["disposition"] == "candidate") & (res["note"] == "")]
    log(f"possible second planets (independent, candidate, not residual/orbit): {len(ind)}")
    for r in ind.sort_values("snr", ascending=False).to_dict("records")[:30]:
        log(f"  TIC {r['tic']}: P1 {r['P1']:.4f} d, P2 {r['period']:.4f} d (ratio {r['ratio']:.3f}), "
            f"depth {1e6 * r['depth']:.0f} ppm, SNR {r['snr']:.1f}")
    return res


def submit_single(coord, inventory_job="halo-inventory-v2", job_id="halo-single-v1", log=print):
    """Single-transit search (TessSearchConfig.mode="single"): individual dips, for planets
    with periods too long for BLS. CPU only, no BLS, so it's cheap. A 1.5-day detrending
    window keeps dips up to ~12 h."""
    return submit_search(coord, inventory_job, job_id, {"mode": "single", "window_days": 1.5, "backend": "cpu"},
                         prefers_gpu=False, description="single-transit search (long periods)", log=log)


def single_report(job_id="halo-single-v1", periodic_job="halo-search-v2", min_stars=3, window_d=0.25, log=print):
    """Single events that survive the cross-star check: a dip seen in >= ``min_stars`` stars
    within +-window_d days is spacecraft systematics (momentum dumps, scattered light), not a
    transit. Also drops events explained by the star's periodic BLS signal."""
    res = job_results(job_id)
    if res.empty:
        log("no results yet")
        return pd.DataFrame()
    ev = []
    for r in res.to_dict("records"):
        evs = r.get("single_events")
        evs = json.loads(evs) if isinstance(evs, str) else (evs or [])
        for k, e in enumerate(evs):
            ev.append({"tic": int(r["tic"]), "rank": k, "disposition": r["disposition"], "flags": r.get("flags") or "",
                       "bump_snr": r.get("bump_snr"), **e})
    ev = pd.DataFrame(ev)
    if ev.empty:
        log("no single events")
        return ev
    # Cross-star coincidences, counted over every star's events (noisy stars included).
    ev = ev.sort_values("t").reset_index(drop=True)
    t, tics = ev["t"].values, ev["tic"].values
    lo, hi = np.searchsorted(t, t - window_d), np.searchsorted(t, t + window_d)
    ev["n_stars_same_time"] = [len(np.unique(tics[a:b])) for a, b in zip(lo, hi)]
    best = ev[(ev["rank"] == 0) & (ev["disposition"] == "single_event")].copy()
    best["systematic"] = best["n_stars_same_time"] >= min_stars
    per = job_results(periodic_job).drop_duplicates("tic").set_index("tic")
    def periodic(r):
        if r["tic"] not in per.index:
            return False
        p = per.loc[r["tic"]]
        if p["disposition"] not in ("candidate", "likely_eb") or not np.isfinite(p["period"]):
            return False
        dt = (r["t"] - p["t0"] + 0.5 * p["period"]) % p["period"] - 0.5 * p["period"]
        return abs(dt) < max(p["duration"], r["duration"])
    best["periodic"] = best.apply(periodic, axis=1)
    keep = best[~best["systematic"] & ~best["periodic"]].sort_values("snr", ascending=False)
    log(f"{job_id}: {len(res)} stars, {len(best)} with a single event; {int(best['systematic'].sum())} at "
        f"times shared with >= {min_stars} stars (systematics), {int(best['periodic'].sum())} part of a "
        f"periodic signal; {len(keep)} left")
    for r in keep.head(30).to_dict("records"):
        log(f"  TIC {r['tic']}: BTJD {r['t'] - 2457000.0 + 2400000.5:.3f}, {24 * r['duration']:.1f} h, "
            f"{1e6 * r['depth']:.0f} ppm, SNR {r['snr']:.1f} (largest bump {r['bump_snr']:.1f})")
    out = config.DATA_DIR / "jobs" / job_id / "single_events.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    keep.to_parquet(out)
    return keep


def repack(coord, job_id, inventory_job, per_task=None, log=print):
    """Re-chunk a search job's remaining work: cancel its pending one-star tasks and resubmit
    the stars it has no results for, several per task (same config; running tasks finish
    normally). See submit_search(per_task)."""
    real = coord.get(f"/api/jobs/{job_id}").json()
    before = real["counts"].get("pending", 0)
    coord.post(f"/api/jobs/{job_id}/action", json={"action": "cancel"})
    r = submit_search(coord, inventory_job, job_id, real["config"], description=real.get("description") or job_id,
                      log=log, per_task=per_task, skip_done=True, prefers_gpu=True)
    # Cancelling cleared the pending tasks but also marked the *job* cancelled, and tasks of a
    # cancelled job are never claimed: the first repack (2026-10-18) stalled four jobs for 21 h.
    coord.post(f"/api/jobs/{job_id}/action", json={"action": "resume"})
    pri = real.get("priority")
    if pri is not None:
        coord.post(f"/api/jobs/{job_id}/action", json={"action": "priority", "priority": pri})
    log(f"{job_id}: {before} pending one-star tasks -> {r['added'] if r else 0} batched tasks")
    return r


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
    stars = all_targets(log=log)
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


def vet_payloads(search_job="halo-search-v1", inventory_job="halo-inventory-v2", statuses=VET_STATUSES,
                 dispositions=("candidate",), tics=None, gaia_info=True, log=print, rows=None):
    """One tess_vet payload per selected candidate (see submit_vet). ``rows``: an explicit
    candidate table (object_id, period, t0 [MJD], duration, depth, snr; optional status)
    instead of the search job's known-object selection, e.g. a null job's signals."""
    from . import known
    from .search import BTJD_TO_MJD
    m = search_targets(inventory_job).drop_duplicates("tic").set_index("tic")
    if rows is not None:
        c = rows.copy()
        c["source_id"] = [m.loc[int(t), "source_id"] for t in c["object_id"]]
        if "status" not in c:
            c["status"] = None
    else:
        kn = pd.read_parquet(config.DATA_DIR / "jobs" / search_job / "known.parquet")
        kn = kn[kn["status"].isin(statuses) & kn["disposition"].isin(dispositions)]
        if tics is not None:
            kn = kn[kn["object_id"].isin(tics)]
        full = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth", "snr", "disposition"])
        full = full.rename(columns={"disposition": "disp_full"}).drop_duplicates("object_id")
        c = kn[["object_id", "source_id", "status"]].merge(full, on="object_id", how="left")
    targets = all_targets(log=log).set_index("source_id")
    sids = c["source_id"].astype("int64").values
    ra = targets.loc[sids, "ra"].values
    dec = targets.loc[sids, "dec"].values
    nb = known.gaia_neighbours(sids, ra, dec, 160.0, log=log)
    if gaia_info:
        info = known.gaia_star_info(sids, log=log)
        src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
        flame = known.gaia_flame(sids, log=log).drop_duplicates("sid").set_index("sid")
        src = src.join(flame, how="outer", rsuffix="_ap")
    else:
        src = pd.DataFrame()
    payloads = []
    for r in c.to_dict("records"):
        tic, sid = int(r["object_id"]), int(r["source_id"])
        inv = m.loc[tic]
        star = {"tic": tic, "source_id": str(sid), "sectors": json.loads(inv["sectors"]),
                "population": inv.get("population") if isinstance(inv.get("population"), str) else None}
        for k in ("rad", "mass", "contratio", "Tmag", "Teff"):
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
    return payloads


def submit_vet(coord, search_job="halo-search-v1", job_id=None, inventory_job="halo-inventory-v2", statuses=VET_STATUSES,
               dispositions=("candidate",), log=print):
    """Deep vetting (halo/vet.py) of a search job's candidates, one task per candidate.

    Needs the known-object check to have run (it selects by status and reuses its Gaia
    cache). Every status is vetted by default: the already-explained ones (TOIs, known false
    positives, contaminated) are the controls that show whether each test works.
    """
    job_id = job_id or f"{search_job}-vet-v2"
    from .calibrate import _finite_json
    payloads = [_finite_json(p) for p in vet_payloads(search_job, inventory_job, statuses, dispositions, log=log)]
    what = "candidates" if tuple(dispositions) == ("candidate",) else "/".join(dispositions) + " signals"
    res = coord.submit(job_id, "tess_vet", payloads, description=f"deep vetting of {search_job} {what}",
                       config={"cutout_size": 15, "max_pixel_sectors": 4}, priority=3, max_attempts=4)
    log(f"{job_id}: {res['submitted']} candidates ({res['added']} new)")
    return res


SNR_BINS = [9, 10, 12, 15, 20, 30, 50, 1e9]
PERIOD_BINS = [0.5, 1, 2, 5, 10, 15.2, 20.01]


def null_stats(real_job="halo-search-v1", null_job=None, log=print):
    """Compare a search job with its null-test twin (inverted light curves).

    Both jobs searched the same stars with the same settings; every "candidate" in the
    null job is noise or systematics. Counts are compared in SNR x period bins, outside
    the period pile-ups flagged by the known-object check (the same ranges for both):

        reliability(bin) = 1 - N_null(bin) / N_real(bin)     (clipped to 0..1)

    the Kepler DR25 definition (Thompson et al. 2018). Inverted light curves reproduce
    noise and systematics that are symmetric in flux; dip-only artefacts aren't, so this
    reliability is an upper limit. Returns (per-bin table, null results by TIC, ranges).
    """
    null_job = null_job or f"{real_job}-null-invert"
    meta = json.loads((config.DATA_DIR / "jobs" / real_job / "known_meta.json").read_text())
    ranges = [tuple(r[:2]) for r in meta["systematic_ranges"]]
    cols = ["object_id", "snr", "period", "disposition"]
    real = job_results(real_job, columns=cols + ["null_snr", "null_period", "null_disposition"]).drop_duplicates("object_id")
    null = job_results(null_job, columns=cols).drop_duplicates("object_id")
    if null.empty and "null_snr" in real:
        # v2 searches run the inverted search in the same task (with_null): use those columns.
        log(f"null test: using {real_job}'s built-in per-star null search")
        null = real[["object_id", "null_snr", "null_period", "null_disposition"]].rename(
            columns={"null_snr": "snr", "null_period": "period", "null_disposition": "disposition"})
    real = real[cols]
    common = set(real["object_id"]) & set(null["object_id"])
    real, null = real[real["object_id"].isin(common)], null[null["object_id"].isin(common)]
    log(f"null test: {len(common)} stars searched in both jobs")

    def bins(df):
        d = df[df["disposition"] == "candidate"].copy()
        d["pileup"] = [any(lo <= p < hi for lo, hi in ranges) for p in d["period"]]
        d = d[~d["pileup"]]
        d["snr_bin"] = pd.cut(d["snr"], SNR_BINS, right=False)
        d["p_bin"] = pd.cut(d["period"], PERIOD_BINS, right=False)
        return d.groupby(["snr_bin", "p_bin"], observed=False).size()
    tab = pd.DataFrame({"real": bins(real), "null": bins(null)})
    tab["reliability"] = (1 - tab["null"] / tab["real"].where(tab["real"] > 0)).clip(0, 1)
    return tab, null.set_index("object_id"), ranges, len(common)


# A bin's reliability is a population statistic. As a veto at < 0.5 it rejected 8.4% of
# confirmed planets but only 4.8% more false positives (calib-vet-v3, our own SNR): worse
# than useless. Below 0.3 it fails; 0.3-0.9 is a warning that stays visible.
NULL_FAIL_RELIABILITY = 0.3


VETTED_SNR_BINS = [9, 12, 20, 1e9]


def vetted_reliability(real_vet_job, null_vet_job):
    """Kepler DR25 reliability (Thompson et al. 2018) of the candidates that survive vetting:
    R = 1 - (N_FP / N_PC) (1 - E) / E per SNR bin, with E the share of inverted-light-curve
    signals the same vetting rejects. Our first null test compared *unvetted* signals in fine
    SNR x period bins (inverted curves gave 278 candidates vs 281 real: reliability ~0
    everywhere) and failed whatever fell in a bad bin; that alone rejected 18 confirmed
    planets in calib-vet-v6. Returns {bin: (R, n_real_survivors, n_null_survivors, E)}."""
    def verdicts(job):
        out = []
        for x in job_results(job).to_dict("records"):
            rep = json.loads(x["report"])
            tests = vet_mod.reapply([t for t in rep["tests"] if t["test"] not in ("null", "ztf", "atlas", "leo", "triceratops",
                                                                                  "ephem", "badtimes")])
            out.append(((rep.get("cand") or {}).get("snr"), vet_mod.combine(tests)))
        return pd.DataFrame(out, columns=["snr", "v"])
    from . import vet as vet_mod
    real, null = verdicts(real_vet_job), verdicts(null_vet_job)
    res = {}
    for lo, hi in zip(VETTED_SNR_BINS[:-1], VETTED_SNR_BINS[1:]):
        r = real[(real.snr >= lo) & (real.snr < hi)]
        n = null[(null.snr >= lo) & (null.snr < hi)]
        if not len(r) or not len(n):
            continue
        e = float(np.mean(n.v == "fail"))
        npc, nfp = int((r.v != "fail").sum()), int((r.v == "fail").sum())
        rel = float(np.clip(1 - (nfp / max(npc, 1)) * (1 - e) / e, 0, 1)) if e > 0 else 0.0
        res[(lo, hi)] = (rel, npc, int((n.v != "fail").sum()), e)
    return res


def vetted_null_verdict(snr, rel, own_snr=None):
    """The null test from vetted_reliability: a warning with the reliability at this SNR,
    never a failure on its own (reliability describes the group, not this candidate)."""
    from .vet import _verdict
    b = next(((lo, hi) for (lo, hi) in rel if lo <= (snr or 0) < hi), None)
    if b is None:
        return _verdict("null", "n/a", "no vetted null signals at this SNR")
    r, npc, nnull, e = rel[b]
    nums = dict(reliability=r, n_real_survivors=npc, n_null_survivors=nnull, vetter_effectiveness=e)
    txt = (f"reliability {r:.2f} at SNR {b[0]:g}-{b[1]:g} (DR25: {nnull} inverted-light-curve signals survive the "
           f"same vetting vs {npc} real; vetting rejects {100 * e:.0f}% of noise)")
    if own_snr is not None and np.isfinite(own_snr) and own_snr >= 0.8 * (snr or 0):
        return _verdict("null", "warn", f"this star's inverted light curve gives a comparable signal (SNR {own_snr:.1f}); {txt}", **nums)
    if r < 0.5:
        return _verdict("null", "warn", f"low-confidence: {txt}", **nums)
    return _verdict("null", "pass", txt, **nums)


def null_verdict(snr, period, tic, tab, null_by_tic, ranges):
    """The null test for one candidate: reliability of its SNR x period bin, and what the
    star's own inverted light curve produced."""
    from .vet import _verdict
    sb = pd.cut([snr], SNR_BINS, right=False)[0]
    pb = pd.cut([period], PERIOD_BINS, right=False)[0]
    row = tab.loc[(sb, pb)] if (sb, pb) in tab.index else None
    rel = float(row["reliability"]) if row is not None and pd.notna(row["reliability"]) else np.nan
    n_null = int(row["null"]) if row is not None else 0
    n_real = int(row["real"]) if row is not None else 0
    own = null_by_tic.loc[tic] if tic in null_by_tic.index else None
    own_snr = float(own["snr"]) if own is not None and pd.notna(own["snr"]) else np.nan
    own_disp = str(own["disposition"]) if own is not None else None
    in_pileup = any(lo <= period < hi for lo, hi in ranges)
    nums = dict(reliability=rel, n_null_bin=n_null, n_real_bin=n_real, snr_bin=str(sb), period_bin=str(pb),
                own_null_snr=own_snr, own_null_disposition=own_disp, in_pileup=in_pileup)
    if np.isfinite(rel) and rel < NULL_FAIL_RELIABILITY:
        return _verdict("null", "fail", f"noise alone gives {n_null} such signals for our {n_real} in this SNR/period "
                        f"bin (reliability {rel:.2f})", **nums)
    own_bad = np.isfinite(own_snr) and own_snr >= 0.8 * snr and own_disp in ("candidate", "likely_eb")
    if in_pileup:
        # A pile-up range raises the odds of a systematic but doesn't prove one (TOI-324.01
        # sits in the 5.25-7.25 d range); the other tests catch the systematics themselves.
        return _verdict("null", "warn", "period inside an instrumental pile-up range (outside it, "
                        f"reliability {rel:.2f})" if np.isfinite(rel) else "period inside an instrumental pile-up range", **nums)
    if own_bad:
        return _verdict("null", "warn", f"this star's inverted light curve gives a comparable signal (SNR {own_snr:.1f})", **nums)
    if np.isfinite(rel) and rel < 0.9:
        return _verdict("null", "warn", f"reliability {rel:.2f} in this SNR/period bin ({n_null} null vs {n_real} real)", **nums)
    return _verdict("null", "pass", f"reliability {rel:.2f} in this bin ({n_null} null vs {n_real} real); "
                    f"own inverted light curve SNR {own_snr:.1f}", **nums)


def vet_report(coord, search_job="halo-search-v1", vet_job=None, null_job=None, log=print):
    """Combine the deep-vetting job and the null test into one verdict per candidate, store
    it as 'vet' annotations on the search job, and write jobs/<search_job>/vetting.parquet
    and null_test.csv."""
    from . import vet
    from .vet import combine
    vet_job = vet_job or f"{search_job}-vet-v2"
    rows = fetch_results(coord, vet_job)
    log(f"{vet_job}: {len(rows)} vetted candidates")
    try:
        tab, null_by_tic, ranges, n_common = null_stats(search_job, null_job, log)
    except Exception as e:      # no null job yet
        log(f"null test unavailable: {e}")
        tab = None
    kn = pd.read_parquet(config.DATA_DIR / "jobs" / search_job / "known.parquet").set_index("object_id")
    vrel = None
    null_vet = f"{search_job}-null-invert-vet-v1"
    if (config.DATA_DIR / "jobs" / null_vet / "results").exists():
        vrel = vetted_reliability(vet_job, null_vet)
        log("vetted null test (DR25): " + "; ".join(f"SNR {lo:g}-{hi:g}: R {v[0]:.2f} ({v[1]} real vs {v[2]} null survivors, "
                                                    f"E {v[3]:.3f})" for (lo, hi), v in vrel.items()))
    zp = config.DATA_DIR / "jobs" / search_job / "ztf.json"
    ztf = json.loads(zp.read_text()) if zp.exists() else {}
    ap = config.DATA_DIR / "jobs" / search_job / "atlas.json"
    atl = json.loads(ap.read_text()) if ap.exists() else {}
    from .ephem import verdicts as ephem_verdicts
    eph = ephem_verdicts(search_job)          # lmc halo ephem (Coughlin+2014 ephemeris matching)
    # External vetters, run outside the vetting job (separate venvs): TRICERATOPS (published
    # FPP/NFPP thresholds) and LEO-Vetter (halo/leo.py FAIL_REASONS).
    from . import leo as leo_mod
    tp = config.DATA_DIR / "jobs" / "triceratops.json"
    tri = {k: v["verdict"] for k, v in json.loads(tp.read_text()).items()} if tp.exists() else {}
    lp = config.DATA_DIR / "jobs" / search_job / "leo.json"
    leo = {k: leo_mod.verdict(v) for k, v in json.loads(lp.read_text()).items()} if lp.exists() else {}
    from . import badtimes
    bad_tab = pd.read_parquet(badtimes.OUT) if badtimes.OUT.exists() else None
    from .gaia import all_targets
    pos = all_targets(log=lambda *a: None).set_index("source_id")[["ra", "dec"]]
    out, ann = [], []
    for r in rows:
        rep = r["extra"]["report"]
        tests = [t for t in rep["tests"] if t["test"] != "null"]
        # Rules refined after the vetting job ran are re-applied here (vet.py applies them too).
        tests = vet.reapply(tests)
        pix = next((t for t in tests if t["test"] == "pixels"), None)
        if pix is not None:
            new = vet.pixel_offset_rule(pix)
            tests = [new if t is pix else t for t in tests]
            nb = next((t for t in tests if t["test"] == "neighbours"), None)
            if nb is not None and new is not pix and nb["verdict"] == "warn" and "the pixel test decides" in nb["reason"]:
                tests = [dict(nb, verdict="pass", reason=nb["reason"].rsplit(", but it was", 1)[0]
                              + ": it puts the source elsewhere (see pixels)") if t is nb else t for t in tests]
        for extra in (ztf, atl, eph, tri, leo):
            z = extra.get(str(int(r["object_id"])))
            if z is not None:
                tests.append(z)
        if vrel:
            own = null_by_tic["snr"].get(int(r["object_id"])) if tab is not None and "snr" in null_by_tic else None
            tests.append(vetted_null_verdict(r["snr"], vrel, own))
        elif tab is not None:
            tests.append(null_verdict(r["snr"], r["period"], int(r["object_id"]), tab, null_by_tic, ranges))
        sid = int(rep.get("source_id") or 0)
        if bad_tab is not None and sid in pos.index:          # lmc halo badtimes (camera-wide systematics)
            tests.append(badtimes.verdict(rep.get("events") or [], *pos.loc[sid], table=bad_tab))
        verdict = combine(tests)
        status = kn["status"].get(int(r["object_id"]))
        out.append({"object_id": int(r["object_id"]), "known": status, "verdict": verdict, "snr": r["snr"], "period": r["period"],
                    "depth": r["depth"], **{f"{t['test']}": t["verdict"] for t in tests},
                    "reasons": " | ".join(f"{t['test']}: {t['reason']}" for t in tests if t["verdict"] in ("fail", "warn"))})
        ann.append({"object_id": int(r["object_id"]), "status": verdict,
                    "detail": {"tests": tests, "files": rep.get("files", []), "vet_job": vet_job, "events": rep.get("events", [])}})
    for i in range(0, len(ann), 500):
        coord.post(f"/api/jobs/{search_job}/annotations", json={"kind": "vet", "rows": ann[i:i + 500]})
    df = pd.DataFrame(out)
    d = config.DATA_DIR / "jobs" / search_job
    df.to_parquet(d / "vetting.parquet")
    if tab is not None:
        tab.to_csv(d / "null_test.csv")
        log("null test (candidates outside pile-ups), real vs null by SNR and period:")
        log(tab.to_string())
    if len(df):
        log(df.groupby(["known", "verdict"]).size().unstack(fill_value=0).to_string())
        ledger(search_job, log=log)
    return df


# Order in which a failed test is reported as *the* reason a candidate was rejected: the
# most decisive evidence first (the dip is on another star), then the light curve itself.
REJECT_ORDER = ["ztf", "atlas", "triceratops", "deblend", "pixels", "products", "aperture", "centroid", "gaia_rv", "events", "halves", "detrending",
                "null", "ephem", "badtimes", "leo", "physics", "timing", "single_event", "asymmetry", "model_fit", "shape", "neighbours"]
EXPLAINED = {"known_planet": "already a confirmed planet", "toi": "already a TOI", "known_fp": "already a TOI false positive",
             "known_pc": "already a candidate elsewhere (CTOI / published list)", "known_eb": "catalogued eclipsing binary",
             "contaminated": "neighbour with the same period", "known_binary": "catalogued binary",
             "known_variable": "catalogued variable", "systematic": "period in an instrumental pile-up"}


def ledger(search_job="halo-search-v1", out=None, log=print):
    """Write the candidate ledger (docs/candidates.md by default): how the candidate list
    was refined stage by stage, every rejected candidate with the reason, and the shortlist.
    Generated from jobs/<search_job>/known.parquet and vetting.parquet, so it is always
    reproducible; re-run after any stage changes (``lmc halo ledger``)."""
    from pathlib import Path

    from ..version import code_version
    d = config.DATA_DIR / "jobs" / search_job
    kn = pd.read_parquet(d / "known.parquet")
    vt = pd.read_parquet(d / "vetting.parquet") if (d / "vetting.parquet").exists() else pd.DataFrame()
    full = job_results(search_job, columns=["object_id", "disposition", "snr", "period", "depth", "duration", "rp_rjup", "flags"]
                       ).drop_duplicates("object_id")
    n_searched = len(full)
    c = kn[kn["disposition"] == "candidate"][["object_id", "source_id", "status"]].merge(
        full[["object_id", "snr", "period", "depth", "duration", "rp_rjup"]], on="object_id", how="left")
    tests = [t for t in REJECT_ORDER]
    if len(vt):
        c = c.merge(vt.drop(columns=["known", "snr", "period", "depth"], errors="ignore"), on="object_id", how="left")
    for t in tests + ["verdict", "reasons"]:
        if t not in c:
            c[t] = None
    vet_only = [t for t in tests if t != "null"]

    def worst(r, ts):
        vs = [r[t] for t in ts if isinstance(r[t], str)]
        return "fail" if "fail" in vs else "warn" if "warn" in vs else ("pass" if vs else None)
    c["vet_only"] = c.apply(lambda r: worst(r, vet_only), axis=1)
    c["final"] = c.apply(lambda r: worst(r, tests), axis=1)
    c["first_fail"] = c.apply(lambda r: next((t for t in tests if r[t] == "fail"), None), axis=1)

    # Human reviews (dashboard Review tab), from the coordinator's annotations.
    import sqlite3
    try:
        db = sqlite3.connect(f"file:{config.DATA_DIR}/cluster/coordinator.sqlite?mode=ro", uri=True)
        rv = {int(o): (st, json.loads(dt or "{}")) for o, st, dt in
              db.execute("SELECT object_id, status, detail FROM annotations WHERE job_id=? AND kind='review'", (search_job,))}
    except Exception:
        rv = {}
    c["review"] = c["object_id"].map(lambda o: rv.get(int(o), (None, {}))[0])
    c["review_by"] = c["object_id"].map(lambda o: rv.get(int(o), (None, {}))[1].get("reviewer"))
    unexplained = c[c["status"].isin(["new", "known_host"])]
    after_vet = unexplained[unexplained["vet_only"].isin(["pass", "warn"])]
    after_null = after_vet[after_vet["final"].isin(["pass", "warn"])]
    nullmeta = ""
    null_dir = config.DATA_DIR / "jobs" / f"{search_job}-null-invert" / "results"
    n_null = len(list(null_dir.glob("*.parquet"))) if null_dir.exists() else 0
    if n_null < n_searched:
        nullmeta = (f" **The null test is still running ({n_null:,} of {n_searched:,} stars):** its verdicts "
                    "rest on part of the sample and will change when it finishes.")

    L = []
    L.append(f"# Candidate ledger: {search_job}\n")
    L.append("How the candidate list was refined, every candidate that was rejected and why, and what is left. "
             f"Generated by `lmc halo ledger` from `jobs/{search_job}/known.parquet` and `vetting.parquet` "
             f"(code {code_version()}, {time.strftime('%Y-%m-%d %H:%M %Z')}); do not edit by hand. Methods: "
             "[known-objects.md](known-objects.md), [vetting.md](vetting.md). History: [run-log.md](run-log.md)."
             + nullmeta + "\n")
    L.append("## The funnel\n")
    L.append("| Stage | Removed | Left | What removed them |")
    L.append("|---|---|---|---|")
    L.append(f"| Search ({n_searched:,} stars) | | {len(c)} | SNR ≥ 9 and passed the search's own vetting (odd/even, secondary, "
             f"ellipsoidal, duration, size): {int((full['disposition'] == 'likely_eb').sum()):,} likely EBs and "
             f"{int((full['disposition'] == 'insufficient_events').sum())} with too few transits were set aside before this |")
    expl = c[~c["status"].isin(["new", "known_host"])]["status"].value_counts()
    L.append(f"| 1. Known-object check | {len(c) - len(unexplained)} | {len(unexplained)} | "
             + "; ".join(f"{n} {EXPLAINED.get(k, k)}" for k, n in expl.items()) + " |")
    if len(vt):
        ff = unexplained[unexplained["vet_only"] == "fail"]
        why = ff.apply(lambda r: next(t for t in vet_only if r[t] == "fail"), axis=1).value_counts()
        L.append(f"| 2. Deep vetting | {len(ff)} | {len(after_vet)} | first failed test: "
                 + "; ".join(f"{n} {k}" for k, n in why.items()) + " |")
        L.append(f"| 3. Null test | {len(after_vet) - len(after_null)} | {len(after_null)} | since 2026-10-19 a warning with the "
                 "reliability at the candidate's SNR (Kepler DR25: inverted-light-curve signals vetted like real ones), never a "
                 "rejection on its own |")
        L.append(f"| **Shortlist** | | **{len(after_null)}** | {int((after_null['final'] == 'pass').sum())} pass every test, "
                 f"{int((after_null['final'] == 'warn').sum())} with warnings |")
    L.append("")
    if len(vt):
        L.append("## Shortlist\n")
        L.append("Candidates that are in no catalogue and failed no test. **None of these is a planet yet**: see "
                 "[vetting.md](vetting.md#stage-5-what-this-project-cannot-do) for what comes next.\n")
        L.append(_md_table(after_null.sort_values("snr", ascending=False), detail=True))
        L.append("\n## Controls: candidates the catalogues had already explained\n")
        L.append("The deep vetting ran on these too, to check that it catches what it should "
                 "(contaminated signals should fail the pixel or aperture test; TOIs should not fail).\n")
        L.append("| Known status | Candidates | Vetting fail | warn | pass | Most common failed test |")
        L.append("|---|---|---|---|---|---|")
        for st, g in c[~c["status"].isin(["new", "known_host"])].groupby("status"):
            ft = g["first_fail"].dropna().value_counts()
            L.append(f"| {st} | {len(g)} | {int((g['vet_only'] == 'fail').sum())} | {int((g['vet_only'] == 'warn').sum())} | "
                     f"{int((g['vet_only'] == 'pass').sum())} | {ft.index[0] + f' ({ft.iloc[0]})' if len(ft) else '–'} |")
        L.append("\nTOIs and known false positives individually:\n")
        L.append(_md_table(c[c["status"].isin(["toi", "known_fp", "known_pc", "known_planet"])], detail=True))
    L.append("\n## Rejected candidates\n")
    L.append("Every candidate removed at some stage, with the reason. Rejected means *not believable as a planet "
             "on this star with the data we have*, not proven false.\n")
    rej = c[~c["object_id"].isin(after_null["object_id"])].copy() if len(vt) else c[~c["status"].isin(["new", "known_host"])].copy()
    rej["stage"] = rej.apply(lambda r: "1. known" if r["status"] not in ("new", "known_host")
                             else ("2. vetting" if r["vet_only"] == "fail" else "3. null test"), axis=1)
    rej["reason"] = rej.apply(_reject_reason, axis=1)
    L.append("| TIC | Gaia DR3 | P (d) | SNR | Depth (ppt) | Stage | Reason |")
    L.append("|---|---|---|---|---|---|---|")
    for r in rej.sort_values(["stage", "snr"], ascending=[True, False]).to_dict("records"):
        L.append(f"| {r['object_id']} | {r['source_id']} | {r['period']:.5f} | {r['snr']:.1f} | {r['depth'] * 1e3:.2f} | "
                 f"{r['stage']} | {str(r['reason']).replace('|', '/')} |")
    text = "\n".join(L) + "\n"
    name = "candidates.md" if search_job == "halo-search-v1" else f"candidates-{search_job}.md"
    out = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / name
    out.write_text(text)
    log(f"ledger: {len(c)} candidates, {len(unexplained)} unexplained, "
        + (f"{len(after_vet)} after vetting, {len(after_null)} after the null test" if len(vt) else "not vetted") + f" -> {out}")
    return c


def _reject_reason(r):
    if r["status"] not in ("new", "known_host"):
        return f"{r['status']}: {EXPLAINED.get(r['status'], '')}"
    reasons = str(r.get("reasons") or "")
    for part in reasons.split(" | "):
        if part.startswith(f"{r['first_fail']}:"):
            return part
    return r["first_fail"] or reasons


def _md_table(df, detail=False):
    if not len(df):
        return "_(none)_\n"
    rows = ["| TIC | Gaia DR3 | Known | P (d) | SNR | Depth (ppt) | Rp (R_J) | Verdict | Human review | Warnings and failures |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for r in df.to_dict("records"):
        rp = f"{r['rp_rjup']:.2f}" if pd.notna(r.get("rp_rjup")) else "–"
        rows.append(f"| {r['object_id']} | {r['source_id']} | {r['status']} | {r['period']:.5f} | {r['snr']:.1f} | "
                    f"{r['depth'] * 1e3:.2f} | {rp} | {r.get('final') or '–'} | "
                    f"{(str(r['review']) + ' (' + str(r.get('review_by') or '?') + ')') if r.get('review') else '–'} | "
                    f"{str(r.get('reasons') or '').replace('|', '/')} |")
    return "\n".join(rows) + "\n"


SEARCH_V2 = {"window_days": 0.75, "bin_minutes": 10.0, "pmin": 0.5, "pmax": 20.0, "snr_min": 9.0, "backend": "auto",
             "with_null": True, "max_gap_frac": 0.5}
# v3 (docs/literature-comparison.md): period-alias refits (P/3..3P, Bashi+2026), and the
# signal-to-pink-noise recorded for every signal (snr_pink; its threshold is chosen from the
# null tests and injections afterwards rather than guessed now).
SEARCH_V3 = {**SEARCH_V2, "alias_refit": 0.05}
# v4: v3 plus camera-wide bad times masked before the search (halo/badtimes.py).
SEARCH_V4 = {**SEARCH_V3, "bad_times": True}
# v5: v4 plus the search-stage EB decision confirmed on a transit-masked, red-noise re-detrend
# (TessSearchConfig.remask_eb; docs/audit-2026-10-19.md).
SEARCH_V5 = {**SEARCH_V4, "remask_eb": True}
# v6: v5 plus trial durations and detrending window scaled to the star's density (TessSearchConfig.density_scaled).
SEARCH_V6 = {**SEARCH_V5, "density_scaled": True}


def submit_control(coord, inventory_job="control-inventory-v1", search_job="control-search-v2", log=print):
    """Inventory, then (once the inventory has finished) the v2 search, for the disc control
    samples in control_targets.parquet. Re-run to submit the search after the inventory."""
    ctrl = pd.read_parquet(config.DATA_DIR / "halo" / "control_targets.parquet")
    submit_inventory(coord, inventory_job, log=log, targets=ctrl)
    j = coord.get(f"/api/jobs/{inventory_job}").json()
    if (j["counts"].get("done", 0)) < j["total"]:
        log(f"{inventory_job}: {j['counts'].get('done', 0)}/{j['total']} done; re-run to submit {search_job} when it finishes")
        return
    submit_search(coord, inventory_job, search_job, SEARCH_V2, description="v2 BLS search of the disc control samples", log=log)


def submit_inject(coord, job_id="inject-v2", inventory_jobs=("halo-inventory-v2", "control-inventory-v1"),
                  stars_per_population=2000, planets_per_star=4, seed=1, log=print, search_config=None,
                  rp_range=(0.3, 2.0), priority=0, min_rad=None):
    """Injection-recovery: ``stars_per_population`` random searched stars of each population
    (halo: accreted / unclassified / in_situ; control: thin_disc / thick_disc), each with
    ``planets_per_star`` synthetic planets (halo/inject.py), searched with the v2 config."""
    from .inject import draw
    rng = np.random.default_rng(seed)
    parts = []
    for inv in inventory_jobs:
        m = search_targets(inv)
        if len(m):
            parts.append(m)
    m = pd.concat(parts, ignore_index=True).drop_duplicates("tic")
    payloads = []
    if min_rad is not None:          # e.g. evolved hosts only
        m = m[pd.to_numeric(m["rad"], errors="coerce") >= min_rad]
    for pop, g in m.groupby("population"):
        g = g.sample(min(stars_per_population, len(g)), random_state=int(rng.integers(1 << 31)))
        for r in g.sort_values("tic").to_dict("records"):
            star = {"tic": int(r["tic"]), "sectors": json.loads(r["sectors"])}
            for k in STAR_EXTRA:
                if k in r and pd.notna(r[k]):
                    v = r[k]
                    star[k] = v.item() if isinstance(v, np.generic) else v
            days = len({int(s["sector"]) for s in star["sectors"]}) * 27.0
            pmax = float(min(20.0, max(1.0, days / 3.0)))
            payloads.append({"star": star, "planets": draw(rng, planets_per_star, 0.5, pmax, rp_min=rp_range[0], rp_max=rp_range[1])})
        log(f"  {pop}: {min(stars_per_population, len(g))} stars")
    cfg = {k: v for k, v in (search_config or SEARCH_V2).items() if k != "with_null"}
    res = coord.submit(job_id, "tess_inject", payloads, description="injection-recovery (completeness) on real light curves",
                       config=cfg, priority=priority, prefers_gpu=True, max_attempts=4)
    log(f"{job_id}: {res['submitted']} stars ({res['added']} new), {planets_per_star} planets each")
    return res


def completeness(job_id="inject-v2", log=print):
    """Recovered fraction by population, period and planet size (writes jobs/<job>/completeness.csv)."""
    df = job_results(job_id)
    if df.empty:
        log("no injection results yet")
        return df
    df["P_bin"] = pd.cut(df["inj_period"], [0.5, 1, 2, 5, 10, 20.01], right=False)
    df["R_bin"] = pd.cut(df["inj_rp_rjup"], [0.3, 0.5, 0.8, 1.2, 2.01], right=False)
    tab = df.groupby(["population", "R_bin", "P_bin"], observed=False)["recovered"].agg(["mean", "size"]).unstack("P_bin")
    out = config.DATA_DIR / "jobs" / job_id / "completeness.csv"
    tab.to_csv(out)
    log(df.groupby("population")["recovered"].agg(["mean", "size"]).to_string())
    log(tab.to_string())
    return tab


def submit_halo_v2(coord, inventory_job="halo-inventory-v2", job_id="halo-search-v2", log=print):
    """The halo search again with the v2 search (built-in null, gap-aware peaks), so halo and
    disc control samples are searched by identical code and settings."""
    return submit_search(coord, inventory_job, job_id, SEARCH_V2, description="v2 BLS search of halo stars", log=log)
