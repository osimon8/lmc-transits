"""Periods for TESS single transits from ZTF (and TESS's own coverage).

A full joint TESS+ZTF search isn't worth it: ZTF scatters ~1.1-1.3% per point on our stars,
so a Jupiter at P = 20-100 d reaches only SNR 2-3 in ZTF alone (docs/methodology-review.md).
A single TESS transit fixes the epoch, duration and depth, which leaves one free parameter:
the period. ZTF's 5-7-year baseline then tests each period directly, and TESS's own data
rule out every period whose other transits would have landed in observed, flat data.

For each candidate:
- trial periods P_min..P_max with steps small enough that the predicted transit drifts by
  < D/4 over the whole baseline (epoch fixed at the TESS transit);
- TESS: a period is excluded if any other predicted transit falls in TESS data that shows
  less than half the depth at > 3 sigma;
- ZTF (common-mode corrected with comparison stars, as halo/ground.py): box depth at the
  predicted transits, its SNR, and the number of distinct nights in transit.

A period counts as supported when ZTF gives SNR >= SNR_MIN from >= MIN_NIGHTS distinct nights,
with a depth 0.4-2.5x the TESS depth. With the epoch fixed there are ~1e4-1e5 independent
periods, so SNR 6 corresponds to a global false-alarm probability of a few percent for white
noise; red noise makes it worse, hence the nights requirement and a by-eye look.

Result (2026-10-20): **no evidence.** 85 giant-sized halo single transits north of dec -31;
ZTF "supported" a period for 12 of 66 testable real epochs (18%) and for 24 of 198 fake
epochs (12%; 3 random epochs per star): the same rate at every SNR cut (>= 15: 1.5% real,
2.0% fake). The strongest real matches came from stars whose ZTF light curves give even
stronger matches at fake epochs (TIC 172227956: SNR 9.7 real, 34 fake): variability and
ZTF systematics, not transits. At ~1.2% per point ZTF can't confirm single-transit periods;
any reuse needs a per-star null (real SNR against that star's fake-epoch SNRs).
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .. import config
from .search import BTJD_TO_MJD

SNR_MIN = 6.0
MIN_NIGHTS = 3
P_MIN, P_MAX = 5.0, 1500.0


def tess_flat_mask(sectors, t0_btjd, dur, depth, bin_d=1 / 48):
    """(bin centres, excluded) in BTJD: bins where TESS has data and the flux rules out a
    dip of half the TESS depth (> 3 sigma), excluding the detected transit itself."""
    from .search import detrend
    ts, ys = [], []
    for _, t, f, e, _ in sectors:
        ok = np.isfinite(t) & np.isfinite(f)
        t, f = t[ok], f[ok] / np.nanmedian(f[ok])
        if len(t) < 100:
            continue
        good, fl = detrend(t, f, max(0.75, 3 * dur))
        ts.append(t[good])
        ys.append(fl[good] - 1)
    if not ts:
        return np.array([]), np.array([], bool)
    t, y = np.concatenate(ts), np.concatenate(ys)
    sig = 1.4826 * np.median(np.abs(y - np.median(y)))
    w = 0.7 * dur                                         # in-transit window for a box
    edges = np.arange(t.min(), t.max() + bin_d, bin_d)
    centres = 0.5 * (edges[:-1] + edges[1:])
    k = np.searchsorted(np.sort(t), centres - w / 2), np.searchsorted(np.sort(t), centres + w / 2)
    order = np.argsort(t)
    cs = np.r_[0, np.cumsum(y[order])]
    n = k[1] - k[0]
    mean = np.where(n > 0, (cs[k[1]] - cs[k[0]]) / np.maximum(n, 1), np.nan)
    err = sig / np.sqrt(np.maximum(n, 1))
    # excluded: enough points, and the mean is above -depth/2 by > 3 sigma (no dip there)
    excl = (n >= 5) & (mean > -0.5 * depth + 3 * err) & (np.abs(centres - t0_btjd) > 2 * dur)
    return centres, excl


def period_scan(t0_btjd, dur, depth, ztf, tess_centres, tess_excl, p_min=P_MIN, p_max=P_MAX):
    """ZTF SNR for every allowed trial period (epoch fixed). ztf: prepared DataFrame (mjd, f, s).
    Returns a DataFrame of trial periods with snr, depth, nights in transit, allowed."""
    t = ztf["mjd"].values - BTJD_TO_MJD
    y = ztf["f"].values - 1.0
    s = ztf["s"].values
    w = 1 / s**2
    night = np.floor(t + 0.3).astype(np.int64)
    span = max(np.abs(t - t0_btjd).max(), np.abs(tess_centres - t0_btjd).max() if len(tess_centres) else 0.0, 1.0)
    # geometric grid: dP/P = dur / (4 span)
    n_trials = int(np.ceil(np.log(p_max / p_min) / (dur / (4 * span))))
    P = p_min * np.exp(np.arange(n_trials) * dur / (4 * span))
    rows = []
    half = 0.35 * dur
    tess_t = tess_centres[tess_excl] if len(tess_centres) else np.array([])
    for chunk in np.array_split(P, max(1, len(P) // 2000)):
        x = ((t[None, :] - t0_btjd + 0.5 * chunk[:, None]) % chunk[:, None]) - 0.5 * chunk[:, None]
        inn = np.abs(x) < half
        out = np.abs(x) > dur
        wi, wo = (inn * w).sum(1), (out * w).sum(1)
        yi, yo = (inn * w * y).sum(1), (out * w * y).sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            d = yo / wo - yi / wi
            e = np.sqrt(1 / wi + 1 / wo)
        nights = np.array([len(np.unique(night[m])) for m in inn])
        if len(tess_t):
            xt = ((tess_t[None, :] - t0_btjd + 0.5 * chunk[:, None]) % chunk[:, None]) - 0.5 * chunk[:, None]
            allowed = ~(np.abs(xt) < 0.5 * dur).any(1)
        else:
            allowed = np.ones(len(chunk), bool)
        rows.append(pd.DataFrame({"period": chunk, "depth": d, "err": e, "snr": d / e, "nights": nights, "allowed": allowed}))
    return pd.concat(rows, ignore_index=True)


def ztf_prepared(ra, dec, pmra, pmdec, sid, g, nb):
    """Common-mode-corrected ZTF light curve of a target (as in ground.ztf_check)."""
    from .ground import _prepare, common_mode, ztf_lightcurve
    dt = 5.5
    num = lambda v: float(v) if v is not None and pd.notna(v) else 0.0      # missing proper motions -> 0
    cosd = np.cos(np.radians(dec))
    ra2 = ra + num(pmra) * dt / 3.6e6 / cosd
    dec2 = dec + num(pmdec) * dt / 3.6e6
    comp = nb[(nb["sid"] == sid) & (nb["sep"] > 60) & ((nb["g"] - g).abs() < 2)].sort_values("sep").head(6)
    comps = [ztf_lightcurve(float(c["ra"]) + num(c["pmra"]) * dt / 3.6e6 / np.cos(np.radians(c["dec"])),
                            float(c["dec"]) + num(c["pmdec"]) * dt / 3.6e6) for c in comp.to_dict("records")]
    return _prepare(ztf_lightcurve(ra2, dec2), common_mode(comps))


def run(cands, inventory_job="halo-inventory-v2", log=print, workers=4, fake_epochs=0, seed=0, out_name="single_periods.parquet"):
    """cands: DataFrame with object_id, star_source_id, single_events (TESS), depth, duration."""
    from concurrent.futures import ThreadPoolExecutor

    from . import tess
    from .gaia import all_targets
    from .jobs import search_targets
    targets = all_targets(log=lambda *a: None).set_index("source_id")
    inv = search_targets(inventory_job).drop_duplicates("tic").set_index("tic")
    nb = pd.read_parquet(config.DATA_DIR / "catalogs" / "near_gaia_all_r160.parquet")
    cache = config.DATA_DIR / "cache"

    def one(x):
        tic = int(x["object_id"])
        try:
            evs = json.loads(x["single_events"]) if isinstance(x["single_events"], str) else x["single_events"]
            ev = max(evs, key=lambda e: e["snr"])
            t0 = float(ev["t"]) - BTJD_TO_MJD
            if fake_epochs:          # null test: an epoch where nothing was seen (row k of this star)
                rng = np.random.default_rng(seed + tic + 7919 * int(x.get("_k", 0)))
                t0 = t0 + rng.uniform(3.0, 400.0) * rng.choice([-1, 1])
            dur, depth = float(x["duration"]), float(x["depth"])
            sid = int(x["star_source_id"])
            st = targets.loc[sid]
            sectors = []
            for s in json.loads(inv.loc[tic, "sectors"]):
                p = tess.download(s["uri"], cache)
                tt, f, e = tess.read_lightcurve(p, s["provenance"])
                sectors.append((int(s["sector"]), tt, f, e, float(s["exptime"])))
            tc, te = tess_flat_mask(sectors, t0, dur, depth)
            z = ztf_prepared(float(st["ra"]), float(st["dec"]), st["pmra"], st["pmdec"], sid,
                             float(st["phot_g_mean_mag"]), nb)
            if z is None or len(z) < 100:
                return {"tic": tic, "status": "no ZTF data"}
            scan = period_scan(t0, dur, depth, z, tc, te)
            a = scan[scan["allowed"]]
            good = a[(a["snr"] >= SNR_MIN) & (a["nights"] >= MIN_NIGHTS) & (a["depth"] > 0.4 * depth) & (a["depth"] < 2.5 * depth)]
            best = (good if len(good) else a).sort_values("snr", ascending=False).iloc[0] if len(a) else None
            return {"tic": tic, "k": int(x.get("_k", 0)), "status": "ok", "t0_btjd": t0, "dur": dur, "depth": depth, "n_ztf": len(z),
                    "frac_allowed": float(scan["allowed"].mean()), "n_trials": len(scan),
                    "best_period": float(best["period"]) if best is not None else np.nan,
                    "best_snr": float(best["snr"]) if best is not None else np.nan,
                    "best_nights": int(best["nights"]) if best is not None else 0,
                    "best_depth": float(best["depth"]) if best is not None else np.nan,
                    "supported": bool(len(good)), "n_supported_periods": int(len(good))}
        except Exception as e:                     # one bad star mustn't stop the batch
            return {"tic": tic, "status": f"{type(e).__name__}: {str(e)[:100]}"}
    recs = cands.to_dict("records")
    if fake_epochs:
        recs = [dict(r, _k=k) for r in recs for k in range(fake_epochs)]
    with ThreadPoolExecutor(workers) as ex:
        rows = list(ex.map(one, recs))
    df = pd.DataFrame(rows)
    out = config.DATA_DIR / "jobs" / "halo-single-v1" / out_name
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out)
    log(f"{len(df)} single transits scanned; ZTF supports a period for {int(df.get('supported', pd.Series(dtype=bool)).fillna(False).sum())}")
    return df
