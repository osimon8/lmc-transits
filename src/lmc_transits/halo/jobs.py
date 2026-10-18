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


def vet_payloads(search_job="halo-search-v1", inventory_job="halo-inventory-v2", statuses=VET_STATUSES,
                 dispositions=("candidate",), tics=None, gaia_info=True, log=print):
    """One tess_vet payload per selected candidate (see submit_vet)."""
    from . import known
    from .search import BTJD_TO_MJD
    kn = pd.read_parquet(config.DATA_DIR / "jobs" / search_job / "known.parquet")
    kn = kn[kn["status"].isin(statuses) & kn["disposition"].isin(dispositions)]
    if tics is not None:
        kn = kn[kn["object_id"].isin(tics)]
    full = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth", "snr", "disposition"])
    full = full.rename(columns={"disposition": "disp_full"}).drop_duplicates("object_id")
    c = kn[["object_id", "source_id", "status"]].merge(full, on="object_id", how="left")
    m = search_targets(inventory_job).drop_duplicates("tic").set_index("tic")
    targets = build_targets(log=log).set_index("source_id")
    sids = c["source_id"].astype("int64").values
    ra = targets.loc[sids, "ra"].values
    dec = targets.loc[sids, "dec"].values
    nb = known.gaia_neighbours(sids, ra, dec, 160.0, log=log)
    if gaia_info:
        info = known.gaia_star_info(sids, log=log)
        src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
    else:
        src = pd.DataFrame()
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
    return payloads


def submit_vet(coord, search_job="halo-search-v1", job_id=None, inventory_job="halo-inventory-v2", statuses=VET_STATUSES,
               dispositions=("candidate",), log=print):
    """Deep vetting (halo/vet.py) of a search job's candidates, one task per candidate.

    Needs the known-object check to have run (it selects by status and reuses its Gaia
    cache). Every status is vetted by default: the already-explained ones (TOIs, known false
    positives, contaminated) are the controls that show whether each test works.
    """
    job_id = job_id or f"{search_job}-vet-v2"
    payloads = vet_payloads(search_job, inventory_job, statuses, dispositions, log=log)
    res = coord.submit(job_id, "tess_vet", payloads, description=f"deep vetting of {search_job} candidates",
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
    real = job_results(real_job, columns=cols).drop_duplicates("object_id")
    null = job_results(null_job, columns=cols).drop_duplicates("object_id")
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
    if np.isfinite(rel) and rel < 0.5:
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
    out, ann = [], []
    for r in rows:
        rep = r["extra"]["report"]
        tests = [t for t in rep["tests"] if t["test"] != "null"]
        if tab is not None:
            tests.append(null_verdict(r["snr"], r["period"], int(r["object_id"]), tab, null_by_tic, ranges))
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
    return df
