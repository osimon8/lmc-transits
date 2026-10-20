"""Task handlers for Track A (halo stars x TESS)."""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
import pyarrow as pa

from ..cluster.tasks import TaskResult
from . import tess
from .search import TessSearchConfig, diagnostic_png, drop_bad_times, search, search_masked, search_single

STAR_EXTRA = ["source_id", "population", "chem", "gse_kin", "retro_kin", "mh_gspspec", "alphafe_gspspec",
              "v_toomre", "lz", "ecc", "phot_g_mean_mag", "Tmag", "Teff", "rad", "mass", "contratio"]


def tess_inventory(payload, ctx):
    """payload: {"stars": [{"source_id", "dr2_source_id"}, ...]}

    Output: one row per star that has a TIC entry: TIC parameters plus the list of TESS
    light curves (one per sector).
    """
    stars = payload["stars"]
    dr2 = [s["dr2_source_id"] for s in stars if s.get("dr2_source_id")]
    tics = tess.tic_for_gaia_dr2(dr2) if dr2 else []
    by_dr2 = {str(int(t["GAIA"])): t for t in tics if t.get("GAIA") is not None and t["GAIA"] == t["GAIA"]}
    inv = tess.lightcurve_inventory([t["ID"] for t in tics]) if tics else {}
    rows = []
    for s in stars:
        t = by_dr2.get(str(int(s["dr2_source_id"]))) if s.get("dr2_source_id") else None
        if t is None:
            rows.append({"source_id": int(s["source_id"]), "tic": None, "n_sectors": 0, "sectors": "[]"})
            continue
        lcs = inv.get(str(int(t["ID"])), [])
        rows.append({"source_id": int(s["source_id"]), "tic": int(t["ID"]),
                     "Tmag": t.get("Tmag"), "Teff": t.get("Teff"), "logg": t.get("logg"), "rad": t.get("rad"),
                     "mass": t.get("mass"), "contratio": t.get("contratio"),
                     "n_sectors": len(lcs), "sectors": json.dumps(lcs)})
    df = pd.DataFrame(rows)
    for c in ("Tmag", "Teff", "logg", "rad", "mass", "contratio"):
        if c not in df:
            df[c] = np.nan
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["tic"] = df["tic"].astype("Int64")
    return TaskResult(table=pa.Table.from_pandas(df, preserve_index=False),
                      summary={"n_objects": len(stars), "n_tic": len(tics),
                               "n_with_lc": int((df["n_sectors"] > 0).sum())})


def tess_search(payload, ctx):
    """payload: {"stars": [{"tic", "sectors": [...], + STAR_EXTRA fields}, ...]}"""
    cfg = TessSearchConfig.from_dict(ctx.job_config)
    if ctx.gpu and ctx.job_config.get("backend", "auto") in ("auto", "gpu"):
        cfg.backend = "gpu"
    rows, results, files = [], [], {}
    t_dl = t_search = 0.0
    n_errors = 0
    for star in payload["stars"]:
        tic = int(star["tic"])
        sectors = []
        t0 = time.time()
        try:
            tess.prefetch(star["sectors"], ctx.cache_dir)          # parallel; the loop below hits the cache
            for s in star["sectors"]:
                path = tess.download(s["uri"], ctx.cache_dir)
                t, f, e = tess.read_lightcurve(path, s["provenance"])
                sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
            t_dl += time.time() - t0
            t0 = time.time()
            if cfg.bad_times and star.get("bad_times"):
                sectors = drop_bad_times(sectors, star["bad_times"])
            if cfg.mode == "single":
                row, lc, res = search_single(tic, sectors, star, cfg)
            elif star.get("mask"):
                row, lc, res = search_masked(tic, sectors, star, cfg)
            else:
                row, lc, res = search(tic, sectors, star, cfg)
        except Exception as e:
            if len(payload["stars"]) == 1:
                raise                   # a one-star task: fail and be retried as before
            # In a batch, one bad star mustn't sink (and retry) the others.
            ctx.log(f"TIC {tic}: {type(e).__name__}: {str(e)[:150]}")
            n_errors += 1
            rows.append({"object_id": tic, "tic": tic, "disposition": "error", "flags": f"{type(e).__name__}: {str(e)[:150]}"})
            continue
        t_search += time.time() - t0
        extra = {k: star.get(k) for k in STAR_EXTRA if k in star}
        extra["tic"] = tic
        extra["gaia_dr3"] = star.get("source_id")
        extra["n_sectors"] = row.get("n_sectors")
        extra["provenances"] = ",".join(sorted({s["provenance"] for s in star["sectors"]}))
        for k in ("rp_rjup", "sde", "n_events", "odd_even_sigma", "sec_snr", "rho_star_implied",
                  "null_snr", "null_period", "null_disposition", "peak_rank", "gap_frac",
                  "relation", "frac_masked", "n_masked", "signals", "bump_snr", "single_events", "t0", "alias_factor",
                  "snr_pink", "sigma_white", "sigma_red", "flags", "disposition_red", "flags_red", "sec_scan_snr",
                  "sec_snr_red", "sec_scan_snr_red", "odd_even_sigma_red", "disposition_white", "flags_white", "disposition_masked",
                  "flags_masked", "disposition_masked_white", "disposition_masked_red", "sec_snr_masked", "depth_masked",
                  "disposition_unmasked", "flags_unmasked", "null_snr_pink"):
            if k in row:
                extra[k] = row[k]
        plot = None
        if lc is not None and row.get("disposition") in ("candidate", "likely_eb") and \
                (row.get("snr") or 0) >= cfg.plot_snr_min:
            plot = f"tic{tic}.png"
            files[plot] = diagnostic_png(row, lc, res, title=f"TIC {tic} ({star.get('population', '')})")
        row.update({f"star_{k}": v for k, v in extra.items() if k != "tic"})
        row["tic"] = tic
        rows.append(row)
        if row.get("disposition") != "noise" or plot:
            results.append({"object_id": tic, "disposition": row.get("disposition"), "snr": row.get("snr"),
                            "period": row.get("period"), "depth": row.get("depth"),
                            "duration": row.get("duration"), "flags": row.get("flags"),
                            "extra": _clean(extra), "plot": plot})
    df = pd.DataFrame(rows)
    for c in df.columns:
        if df[c].dtype == object and df[c].map(lambda v: isinstance(v, (list, tuple))).any():
            df[c] = df[c].map(lambda v: json.dumps(list(v)) if isinstance(v, (list, tuple)) else v)
        elif df[c].dtype == object:
            df[c] = df[c].map(lambda v: None if v is None else str(v))
    return TaskResult(table=pa.Table.from_pandas(df, preserve_index=False), results=results, files=files,
                      summary={"n_objects": len(rows), "download_s": t_dl, "search_s": t_search,
                               "backend": cfg.backend, "n_errors": n_errors})


def _clean(d):
    out = {}
    for k, v in d.items():
        if isinstance(v, (np.floating, float)):
            out[k] = None if not np.isfinite(v) else float(v)
        elif isinstance(v, (np.integer,)):
            out[k] = int(v)
        elif isinstance(v, (np.bool_,)):
            out[k] = bool(v)
        else:
            out[k] = v
    return out
