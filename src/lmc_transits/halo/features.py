"""Looking for what we aren't looking for: light-curve features for every star, and an
anomaly ranking over them.

The transit search answers one question (is there a periodic box-shaped dip?). Unusual
objects can fail it while being far more interesting: dippers, disintegrating planets,
eclipsing white dwarfs, one-off occultations, flare stars, strange variability. Each worker
task (kind ``tess_features``) computes ~20 descriptive numbers per star from its light
curves; ``rank()`` then scores every star with an isolation forest (Liu, Ting & Zhou 2008;
scikit-learn) and lists the strangest for a human look.

    lmc halo features --submit [--inventory halo-inventory-v2]
    lmc halo features --rank        -> <data>/jobs/<job>/anomalies.parquet + plots
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
import pyarrow as pa

from .. import config

JOB = "halo-features-v1"


def _stats(y):
    from scipy import stats
    med = np.median(y)
    mad = 1.4826 * np.median(np.abs(y - med))
    return med, mad, float(stats.skew(y)), float(stats.kurtosis(y))


def light_curve_features(sectors):
    """Features from [(sector, t, f, e, exptime)]: raw (variability) and detrended (events)."""
    from astropy.timeseries import LombScargle

    from .search import after_gaps, bin_lightcurve, detrend
    ts, raw, flat, sec_meds, sec_mads = [], [], [], [], []
    for sector, t, f, e, exptime in sectors:
        if len(t) < 200:                       # empty or near-empty sector (all flagged)
            continue
        o = np.argsort(t)
        t, f, e = t[o], f[o], e[o]
        keep = np.isfinite(f) & np.isfinite(t) & ~after_gaps(t, 0.25)
        t, f, e = t[keep], f[keep], e[keep]
        if len(t) < 200:
            continue
        f = f / np.median(f)
        if exptime < 600 * 0.75:
            t, f, e = bin_lightcurve(t, f, e, 10.0)
        ok, fl = detrend(t, f, 2.0)              # long window: keep day-long dips (a transit search uses 0.75 d)
        ts.append(t[ok]); raw.append(f[ok]); flat.append(fl[ok])
        sec_meds.append(np.median(f)); sec_mads.append(1.4826 * np.median(np.abs(f - np.median(f))))
    if not ts:
        return None
    t, r, d = np.concatenate(ts), np.concatenate(raw) - 1, np.concatenate(flat) - 1
    _, r_mad, r_skew, r_kurt = _stats(r)
    _, d_mad, d_skew, d_kurt = _stats(d)
    d_mad = max(d_mad, 1e-6)
    z = d / d_mad
    # one-hour bins: depth of the deepest and highest excursions, and how many separate dips
    tb, yb, _ = bin_lightcurve(t, d, np.full(len(d), d_mad), 60.0)
    zb = yb / (d_mad / np.sqrt(6))
    dips = np.flatnonzero(zb < -5)
    n_dip_events = int(len(dips) and 1 + np.sum(np.diff(tb[dips]) > 0.5))
    # periodicity of the raw (undetrended) flux: rotation, pulsation, ellipsoidal variation
    try:
        tb2, rb2, _ = bin_lightcurve(t, r, np.full(len(r), max(r_mad, 1e-6)), 30.0)
        freq, power = LombScargle(tb2, rb2).autopower(minimum_frequency=1 / 30, maximum_frequency=24, samples_per_peak=5)
        k = int(np.argmax(power))
        ls_period, ls_power = float(1 / freq[k]), float(power[k])
    except Exception:
        ls_period = ls_power = np.nan
    # red noise: von Neumann ratio of the detrended flux (2 for white noise, << 2 correlated)
    eta = float(np.sum(np.diff(d) ** 2) / np.sum((d - d.mean()) ** 2)) if len(d) > 10 else np.nan
    return {
        "n_points": int(len(t)), "n_sectors": len(ts), "baseline_d": float(t.max() - t.min()),
        "raw_mad": float(r_mad), "raw_skew": r_skew, "raw_kurt": r_kurt,
        "raw_range": float(np.percentile(r, 99) - np.percentile(r, 1)),
        "flat_mad": float(d_mad), "flat_skew": d_skew, "flat_kurt": d_kurt,
        "frac_below_5sig": float(np.mean(z < -5)), "frac_above_5sig": float(np.mean(z > 5)),
        "min_1h_sigma": float(zb.min()) if len(zb) else np.nan, "max_1h_sigma": float(zb.max()) if len(zb) else np.nan,
        "n_dip_events": n_dip_events, "ls_period": ls_period, "ls_power": ls_power, "von_neumann": eta,
        "sector_level_scatter": float(np.std(sec_meds)) if len(sec_meds) > 1 else 0.0,
        "sector_noise_ratio": float(max(sec_mads) / max(min(sec_mads), 1e-6)) if len(sec_mads) > 1 else 1.0,
    }


def tess_features(payload, ctx):
    """payload: {"stars": [search-payload star, ...]} -> one feature row per star."""
    from ..cluster.tasks import TaskResult
    from . import tess
    rows = []
    t0 = time.time()
    for star in payload["stars"]:
        sectors = []
        tess.prefetch(star["sectors"], ctx.cache_dir)          # parallel; the loop below hits the cache
        for s in star["sectors"]:
            try:
                path = tess.download(s["uri"], ctx.cache_dir)
                t, f, e = tess.read_lightcurve(path, s["provenance"])
                sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
            except Exception as ex:          # one bad sector shouldn't lose the star
                ctx.log(f"TIC {star['tic']} sector {s.get('sector')}: {ex}")
        try:
            feats = light_curve_features(sectors) if sectors else None
        except Exception as ex:              # one odd star mustn't lose the other 19
            ctx.log(f"TIC {star['tic']}: features failed: {type(ex).__name__}: {ex}")
            feats = None
        row = {"tic": int(star["tic"]), "source_id": str(star.get("source_id")), "population": star.get("population")}
        row.update(feats or {"n_points": 0})
        rows.append(row)
    df = pd.DataFrame(rows)
    return TaskResult(table=pa.Table.from_pandas(df, preserve_index=False),
                      summary={"n_objects": len(rows), "runtime_s": time.time() - t0})


def submit(coord, inventory_jobs=("halo-inventory-v2", "control-inventory-v1"), job_id=JOB, per_task=20, log=print):
    from .handlers import STAR_EXTRA
    from .jobs import search_targets
    payloads = []
    for inv in inventory_jobs:
        m = search_targets(inv)
        stars = []
        for r in m.drop_duplicates("tic").sort_values("tic").to_dict("records"):
            star = {"tic": int(r["tic"]), "sectors": json.loads(r["sectors"])}
            for k in ("source_id", "population"):
                v = r.get(k)
                if v is not None and pd.notna(v):
                    star[k] = str(v) if k == "source_id" else v
            stars.append(star)
        payloads += [{"stars": stars[i:i + per_task]} for i in range(0, len(stars), per_task)]
        log(f"  {inv}: {len(stars)} stars")
    r = coord.submit(job_id, "tess_features", payloads, description="light-curve features for anomaly detection",
                     config={}, priority=1, max_attempts=4)
    log(f"{job_id}: {r['submitted']} tasks ({r['added']} new)")
    return r


FEATURES = ["raw_mad", "raw_skew", "raw_kurt", "raw_range", "flat_mad", "flat_skew", "flat_kurt", "frac_below_5sig",
            "frac_above_5sig", "min_1h_sigma", "max_1h_sigma", "n_dip_events", "ls_power", "von_neumann",
            "sector_level_scatter", "sector_noise_ratio"]


def rank(job_id=JOB, top=100, log=print):
    """Isolation-forest anomaly score per star (higher = stranger), with the features that
    make each one unusual (largest robust z-scores)."""
    from sklearn.ensemble import IsolationForest

    from .jobs import job_results
    df = job_results(job_id)
    df = df[df["n_points"] > 0].drop_duplicates("tic").reset_index(drop=True)
    X = df[FEATURES].astype(float)
    # symmetric log for heavy-tailed features, then robust standardisation
    Xt = np.sign(X) * np.log1p(np.abs(X) / X.abs().median().clip(lower=1e-9))
    med = Xt.median()
    mad = (1.4826 * (Xt - med).abs().median()).replace(0, 1.0)
    Z = ((Xt - med) / mad).fillna(0).clip(-50, 50)
    forest = IsolationForest(n_estimators=500, contamination="auto", random_state=0).fit(Z.values)
    df["anomaly_score"] = -forest.score_samples(Z.values)
    df["why"] = [", ".join(f"{c} {Z.iloc[i][c]:+.0f}σ" for c in Z.columns[np.argsort(-np.abs(Z.iloc[i].values))[:3]])
                 for i in range(len(df))]
    out = df.sort_values("anomaly_score", ascending=False)
    p = config.DATA_DIR / "jobs" / job_id / "anomalies.parquet"
    p.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(p)
    log(f"{len(df)} stars ranked -> {p}")
    for r in out.head(25).to_dict("records"):
        log(f"  TIC {r['tic']:<10} {str(r.get('population')):<12} score {r['anomaly_score']:.3f}: {r['why']}")
    return out.head(top)
