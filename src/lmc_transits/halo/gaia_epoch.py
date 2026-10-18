"""Gaia epoch photometry as an independent, *resolved* check of a TESS signal.

Gaia separates stars ~0.4" apart (TESS pixels are 21"), so a dip in the target's own Gaia
G-band light curve at the TESS ephemeris puts the eclipse on the target. Its absence, when
the expected depth is well above Gaia's precision, says the TESS dip comes from elsewhere.

- **Gaia DR3** (now) published epoch photometry only for ~11.7 million variables
  (``has_epoch_photometry``): most catalogued EBs, none of our new halo EBs.
- **Gaia DR4** (expected 2 December 2026) publishes it for every source, ~5.5 years and
  ~140 epochs per star. Set ``RELEASE = "Gaia DR4"`` (or pass ``release=``) once it's out;
  check the DataLink column names against ``COLUMNS`` (they were stable DR2 -> DR3).

Time: ``g_transit_time`` is barycentric JD (TCB) - 2455197.5; TCB-TDB (~20 s) is negligible
here. BTJD = time + 2455197.5 - 2457000.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config

RELEASE = "Gaia DR3"
COLUMNS = {"t": "g_transit_time", "flux": "g_transit_flux", "err": "g_transit_flux_error",
           "reject": ("variability_flag_g_reject", "rejected_by_photometry")}
GAIA_TO_BTJD = 2455197.5 - 2457000.0
CACHE = config.DATA_DIR / "gaia_epoch"


def has_epoch_photometry(source_ids, release=RELEASE):
    from astroquery.gaia import Gaia
    table = "gaiadr3.gaia_source" if release == "Gaia DR3" else "gaiadr4.gaia_source"
    out = {}
    ids = [int(s) for s in source_ids]
    for i in range(0, len(ids), 500):
        q = f"SELECT source_id, has_epoch_photometry FROM {table} WHERE source_id IN ({','.join(map(str, ids[i:i + 500]))})"
        r = Gaia.launch_job(q).get_results()
        for sid, h in zip(r["source_id"], r["has_epoch_photometry"]):
            out[int(sid)] = str(h).lower() == "true"
    return out


def fetch(source_ids, release=RELEASE, log=print):
    """{source_id: DataFrame(t_btjd, flux, err)} of G-band epochs (cached per release)."""
    from astroquery.gaia import Gaia
    cache = CACHE / release.replace(" ", "_")
    cache.mkdir(parents=True, exist_ok=True)
    out, todo = {}, []
    for sid in map(int, source_ids):
        f = cache / f"{sid}.parquet"
        if f.exists():
            out[sid] = pd.read_parquet(f)
        else:
            todo.append(sid)
    for i in range(0, len(todo), 100):        # DataLink allows a few hundred ids per call
        chunk = todo[i:i + 100]
        d = Gaia.load_data(ids=chunk, data_release=release, retrieval_type="EPOCH_PHOTOMETRY",
                           data_structure="DATAMODEL_STANDARD", format="votable")
        got = set()
        for name, items in d.items():
            sid = int(name.split("_")[-1].split(".")[0])
            t = items[0].to_table()
            df = to_frame(t)
            df.to_parquet(cache / f"{sid}.parquet")
            out[sid] = df
            got.add(sid)
        for sid in set(chunk) - got:          # no epoch photometry: cache the absence too
            pd.DataFrame({"t_btjd": [], "flux": [], "err": []}).to_parquet(cache / f"{sid}.parquet")
            out[sid] = pd.read_parquet(cache / f"{sid}.parquet")
        log(f"  gaia epoch photometry: {min(i + 100, len(todo))}/{len(todo)}")
    return out


def to_frame(t):
    """DataLink table -> clean G-band epochs."""
    df = t.to_pandas() if hasattr(t, "to_pandas") else pd.DataFrame(t)
    ok = np.isfinite(df[COLUMNS["t"]]) & np.isfinite(df[COLUMNS["flux"]]) & (df[COLUMNS["flux"]] > 0)
    for c in COLUMNS["reject"]:
        if c in df:
            ok &= ~df[c].astype(str).str.lower().isin(["true", "1"])
    d = df[ok]
    return pd.DataFrame({"t_btjd": d[COLUMNS["t"]].astype(float) + GAIA_TO_BTJD,
                         "flux": d[COLUMNS["flux"]].astype(float),
                         "err": d[COLUMNS["err"]].astype(float)}).reset_index(drop=True)


def check(lc, period, t0_btjd, duration, depth, min_in=2):
    """Gaia's view of a TESS signal: mean relative flux in transit (|phase| < 0.4 duration)
    vs out of it (> 1 duration away), errors scaled to the out-of-transit scatter.

    - pass: a dip >= 3 sigma, deeper than a third of the TESS depth (Gaia isn't diluted by
      neighbours, so it may well be deeper);
    - fail: the TESS depth would be >= 5 sigma in Gaia, and Gaia sees < 1/3 of it (so the
      TESS dip is on another star);
    - n/a: too few epochs in transit, or not enough precision to tell.
    """
    if lc is None or len(lc) < 10:
        return {"verdict": "n/a", "reason": "no Gaia epoch photometry", "n_epochs": 0 if lc is None else len(lc)}
    t, f, e = lc["t_btjd"].values, lc["flux"].values, lc["err"].values
    dt = (t - t0_btjd + 0.5 * period) % period - 0.5 * period
    inn, out = np.abs(dt) < 0.4 * duration, np.abs(dt) > duration
    nums = {"n_epochs": int(len(t)), "n_in": int(inn.sum()), "n_out": int(out.sum())}
    if inn.sum() < min_in or out.sum() < 8:
        return {"verdict": "n/a", "reason": f"{int(inn.sum())} Gaia epochs in transit (need {min_in})", **nums}
    base = np.median(f[out])
    y, s = f / base - 1, e / base
    scatter = 1.4826 * np.median(np.abs(y[out] - np.median(y[out])))
    s = np.maximum(s, scatter)                  # honest errors: no better than the observed scatter
    w = 1 / s**2
    d = float(np.sum(w[out] * y[out]) / w[out].sum() - np.sum(w[inn] * y[inn]) / w[inn].sum())
    err = float(np.sqrt(1 / w[inn].sum() + 1 / w[out].sum()))
    nums.update(gaia_depth=d, gaia_depth_err=err, tess_depth=float(depth), expected_sigma=float(depth / err))
    if d / err >= 3 and d > depth / 3:
        return {"verdict": "pass", "reason": f"Gaia sees the dip on the target: {1e3 * d:.1f} +- {1e3 * err:.1f} ppt "
                f"(TESS {1e3 * depth:.1f}) in {int(inn.sum())} epochs", **nums}
    if depth / err >= 5 and d < depth / 3:
        return {"verdict": "fail", "reason": f"Gaia doesn't see it: {1e3 * d:.1f} +- {1e3 * err:.1f} ppt in "
                f"{int(inn.sum())} epochs where TESS says {1e3 * depth:.1f} (resolved: not this star)", **nums}
    return {"verdict": "n/a", "reason": f"inconclusive: {1e3 * d:.1f} +- {1e3 * err:.1f} ppt (TESS {1e3 * depth:.1f})", **nums}


def check_rows(rows, release=RELEASE, out=None, log=print):
    """rows: dicts with source_id, period, t0_btjd, duration, depth (and tic). Returns
    {tic: verdict}; written to ``out`` (json) if given."""
    rows = list(rows)
    lcs = fetch([r["source_id"] for r in rows], release=release, log=log)
    res = {}
    for r in rows:
        v = check(lcs.get(int(r["source_id"])), r["period"], r["t0_btjd"], r["duration"], r["depth"])
        res[str(r.get("tic", r["source_id"]))] = v
    if out:
        Path(out).write_text(json.dumps(res, indent=1, default=float))
    return res
