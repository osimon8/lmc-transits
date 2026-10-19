"""Per-star search + vetting, and the parallel driver that writes the candidate table."""

from __future__ import annotations

import multiprocessing as mp
import os
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config
from .bls import SearchConfig, band_factor_array, multiband_bls
from .io import iter_objects, load_magnitudes
from .preprocess import PrepConfig, prepare_frame
from .vetting import VetConfig, disposition, vet


@dataclass
class PipelineConfig:
    prep: PrepConfig = field(default_factory=PrepConfig)
    search: SearchConfig = field(default_factory=SearchConfig)
    vet: VetConfig = field(default_factory=VetConfig)
    min_points: int = 50
    # Skip BLS peaks whose transits mostly sit next to data gaps (a common instrumental
    # signal, e.g. TESS's 13.7-day orbit): choose the next peak instead. None = off.
    max_gap_frac: float | None = None
    gap_days: float = 0.5           # a gap is a break in the data longer than this
    near_gap_days: float = 0.5      # a transit this close to a gap edge counts as "at a gap"
    # Re-evaluate the chosen peak at P/3, P/2, 2P, 3P (every phase for the longer ones) and
    # keep the most significant (Bashi et al. 2026). Without it a planet found at half its
    # period shows "odd/even" differences and is called an EB (TIC 263176654). 0 = off;
    # otherwise the minimum SNR gain (fraction) to switch.
    alias_refit: float = 0.0
    # Signal-to-pink-noise (Pont et al. 2006; Hartman & Bakos 2016; as in QLP and LEO-Vetter):
    # signals below this become "noise" with flag low_pink_snr. 0 = only record snr_pink.
    pink_snr_min: float = 0.0
    # Decide the EB tests (secondary eclipse, eccentric secondary, odd/even) with red noise
    # included in their errors (red_noise_eb_metrics). The red-noise decision is always
    # recorded (disposition_red, flags_red); this switch makes it the one used.
    red_noise_eb: bool = False


def red_noise_eb_metrics(m, sig_r):
    """Copy of the vetting metrics with the secondary-eclipse and odd/even significances
    recomputed with red noise: each box average over N transits gets sigma_r^2 / N added to
    its white-noise variance (the pink-noise model of Pont et al. 2006, as in pink_snr).
    The white-noise versions call 9% of injected planets "likely EB" overall, and 27-47% on
    hosts above 1.6 R_sun (inject-v2; 754 'secondary', 688 'secondary_eccentric' flags, on
    planets that have no secondary eclipse at all)."""
    r = dict(m)
    if not (np.isfinite(sig_r) and sig_r > 0):
        return r
    n = max(int(m.get("n_events") or 0), 1)

    def deflate(depth, snr, extra_var):
        if not (np.isfinite(depth) and np.isfinite(snr)) or snr == 0:
            return snr
        err_w = abs(depth / snr)
        return float(depth / np.sqrt(err_w**2 + extra_var))
    r["sec_snr"] = deflate(m.get("sec_depth", np.nan), m.get("sec_snr", np.nan), sig_r**2 / n)
    r["sec_scan_snr"] = deflate(m.get("sec_scan_depth", np.nan), m.get("sec_scan_snr", np.nan), sig_r**2 / n)
    diff = m.get("depth_odd", np.nan) - m.get("depth_even", np.nan)
    oe = m.get("odd_even_sigma", np.nan)
    if np.isfinite(diff) and np.isfinite(oe) and oe > 0:
        r["odd_even_sigma"] = abs(deflate(diff, oe, sig_r**2 * 4 / n))   # odd and even each have ~N/2 transits
    return r


def revet(df, period, t0_abs, duration, cfg: PipelineConfig, rstar=None, mstar=None):
    """The vetting metrics and disposition of a known signal on a light curve detrended with
    its transits masked (``df`` already detrended that way). Returns the vet() dict with
    snr_pink/sigma_red and the red-noise decision, as process_star records them."""
    lc = prepare_frame(df, cfg.prep)
    if lc.n < cfg.min_points:
        return None
    k = band_factor_array(lc.bands, cfg.search.band_factors)
    m = vet(lc, k, period, t0_abs - lc.t_ref, duration, np.nan, cfg.vet, rstar=rstar, mstar=mstar)
    snr_pink, sig_w, sig_r = pink_snr(lc, period, t0_abs - lc.t_ref, duration, m.get("depth"))
    m["snr_pink"], m["sigma_white"], m["sigma_red"] = snr_pink, sig_w, sig_r
    mr = red_noise_eb_metrics(m, sig_r)
    m["flags_red"], m["disposition_red"] = disposition(mr, cfg.vet)
    return m


def _empty_row(object_id, n_raw, n_used, reason):
    row = {c: np.nan for c in FLOAT_COLUMNS}
    row.update(object_id=int(object_id), n_points=int(n_raw), n_used=int(n_used), n_bands=0,
               n_in=0, n_events=0, n_events_dip=0, n_bands_in=0, chrom_dof=0, alias_1d=False,
               top_periods=[], top_dchi2=[], flags=reason, disposition="noise")
    return row


FLOAT_COLUMNS = (
    ["baseline", "period", "t0", "duration", "depth", "depth_err", "dchi2", "snr", "dchi2_free",
     "sde", "power_median", "power_std", "max_event_frac", "depth_odd", "depth_even",
     "odd_even_sigma", "sec_depth", "sec_snr", "sec_scan_snr", "sec_scan_phase", "sec_scan_depth", "sec_scan_event_frac", "chrom_chi2", "chrom_frac",
     "chrom_p", "ellip_amp", "ellip_snr", "ellip2_amp", "ellip2_snr", "sin_p_amp", "sin_p_snr", "half_period_ratio",
     "double_period_ratio", "rho_star_implied", "mag_ref", "rstar_ms", "mstar_ms",
     "duration_ratio", "rp_rjup", "rp_rjup_min", "depth_min", "runtime_s", "gap_frac"]
    + [f"depth_{b}" for b in config.BANDS] + [f"depth_err_{b}" for b in config.BANDS]
    + [f"err_scale_{b}" for b in config.BANDS]
)
INT_COLUMNS = ["object_id", "n_points", "n_used", "n_bands", "n_in", "n_events", "n_events_dip",
               "n_bands_in", "chrom_dof"]


def process_star(df, mag_r=np.nan, cfg: PipelineConfig | None = None, return_details=False,
                 rstar=None, mstar=None):
    """Search and vet one star's light curve (DataFrame, schema layout). Returns a dict row.

    rstar/mstar override the magnitude-based stellar radius/mass used in vetting."""
    cfg = cfg or PipelineConfig()
    t_start = time.perf_counter()
    lc = prepare_frame(df, cfg.prep)
    if lc.n < cfg.min_points or lc.baseline < 2 * cfg.search.pmax:
        row = _empty_row(lc.object_id, lc.n_raw, lc.n, "too_few_points")
        return (row, lc, None) if return_details else row

    res = multiband_bls(lc, cfg.search)
    k = band_factor_array(lc.bands, cfg.search.band_factors)
    if not res.peaks:
        row = _empty_row(lc.object_id, lc.n_raw, lc.n, "no_peak")
        row["runtime_s"] = time.perf_counter() - t_start
        return (row, lc, res) if return_details else row

    best, rank, gap_frac = res.peaks[0], 0, np.nan
    if cfg.max_gap_frac is not None:
        for i, pk in enumerate(res.peaks):
            gap_frac = gap_fraction(lc.t, pk.period, pk.t0, pk.duration, cfg.gap_days, cfg.near_gap_days)
            if gap_frac <= cfg.max_gap_frac:
                best, rank = pk, i
                break
        else:
            best, rank = res.peaks[0], 0
            gap_frac = gap_fraction(lc.t, best.period, best.t0, best.duration, cfg.gap_days, cfg.near_gap_days)
    m = vet(lc, k, best.period, best.t0, best.duration, mag_r, cfg.vet, rstar=rstar, mstar=mstar)
    period, t0, alias = best.period, best.t0, 1.0
    if cfg.alias_refit:
        period, t0, alias, m = _alias_refit(lc, k, best, m, mag_r, cfg, rstar, mstar)
    snr_pink, sig_w, sig_r = pink_snr(lc, period, t0, best.duration, m.get("depth"))
    m["snr_pink"], m["sigma_white"], m["sigma_red"] = snr_pink, sig_w, sig_r
    mr = red_noise_eb_metrics(m, sig_r)
    m["flags_red"], m["disposition_red"] = disposition(mr, cfg.vet)
    m["sec_snr_red"], m["sec_scan_snr_red"], m["odd_even_sigma_red"] = mr["sec_snr"], mr["sec_scan_snr"], mr["odd_even_sigma"]
    if cfg.red_noise_eb:
        m["flags_white"], m["disposition_white"] = m["flags"], m["disposition"]
        m["flags"], m["disposition"] = m["flags_red"], m["disposition_red"]
    if cfg.pink_snr_min and np.isfinite(snr_pink) and snr_pink < cfg.pink_snr_min and m.get("disposition") != "noise":
        m["disposition"] = "noise"
        m["flags"] = ",".join([f for f in m["flags"].split(",") if f] + ["low_pink_snr"])
    row = {
        "object_id": lc.object_id, "n_points": lc.n_raw, "n_used": lc.n, "n_bands": len(lc.bands),
        "baseline": lc.baseline, "period": period, "t0": t0 + lc.t_ref, "alias_factor": alias,
        "duration": best.duration, "sde": res.sde, "power_median": res.power_median,
        "power_std": res.power_std,
        "peak_rank": rank, "gap_frac": gap_frac,
        "top_periods": [float(p.period) for p in res.peaks],
        "top_dchi2": [float(p.dchi2) for p in res.peaks],
    }
    if cfg.max_gap_frac is not None and np.isfinite(gap_frac) and gap_frac > cfg.max_gap_frac:
        # Every peak hugs the data gaps: keep the best, but say so.
        m["flags"] = ",".join([f for f in m["flags"].split(",") if f] + ["gap_dominated"])
    depth_b, err_b = m.pop("depth_b"), m.pop("depth_err_b")
    row.update(m)
    for b in config.BANDS:
        if b in lc.bands:
            i = lc.bands.index(b)
            row[f"depth_{b}"], row[f"depth_err_{b}"] = float(depth_b[i]), float(err_b[i])
            row[f"err_scale_{b}"] = lc.err_scale[b]
        else:
            row[f"depth_{b}"] = row[f"depth_err_{b}"] = row[f"err_scale_{b}"] = np.nan
    row["runtime_s"] = time.perf_counter() - t_start
    return (row, lc, res) if return_details else row


def pink_snr(lc, period, t0, duration, depth):
    """Signal-to-pink-noise: depth / sqrt(sigma_w^2 / n_in + sigma_r^2 / N_tr), with sigma_w
    the out-of-transit scatter and sigma_r^2 = sigma_bin^2 - sigma_w^2 / n_per_bin from the
    residuals binned to the transit duration (Pont et al. 2006; Hartman & Bakos 2016)."""
    if depth is None or not np.isfinite(depth) or duration <= 0:
        return np.nan, np.nan, np.nan
    ph = (lc.t - t0 + 0.5 * period) % period - 0.5 * period
    intr = np.abs(ph) < duration / 2
    out = np.abs(ph) > duration
    if intr.sum() < 3 or out.sum() < 50:
        return np.nan, np.nan, np.nan
    y = lc.y[out]
    sig_w = float(1.4826 * np.median(np.abs(y - np.median(y))))
    k = np.floor((lc.t[out] - lc.t[out].min()) / duration).astype(np.int64)
    uk, inv, cnt = np.unique(k, return_inverse=True, return_counts=True)
    means = np.bincount(inv, weights=y) / cnt
    good = cnt >= max(3, 0.5 * np.median(cnt))
    if good.sum() < 10:
        return np.nan, sig_w, np.nan
    sig_bin = float(np.std(means[good]))
    n_bin = float(np.median(cnt[good]))
    sig_r2 = max(sig_bin**2 - sig_w**2 / n_bin, 0.0)
    n_in = int(intr.sum())
    n_tr = len(np.unique(np.round((lc.t[intr] - t0) / period)))
    noise = np.sqrt(sig_w**2 / n_in + sig_r2 / max(n_tr, 1))
    return float(depth / noise) if noise > 0 else np.nan, sig_w, float(np.sqrt(sig_r2))


def _alias_refit(lc, k, best, m, mag_r, cfg, rstar, mstar):
    """The most significant of the peak's period aliases (see PipelineConfig.alias_refit)."""
    P, t0 = best.period, best.t0
    cands = [(f, P / f, t0) for f in (2, 3)]
    cands += [(1 / f, P * f, t0 + j * P) for f in (2, 3) for j in range(f)]
    choice = (P, t0, 1.0, m)
    base = m.get("snr") or 0.0
    for fac, Pa, ta in cands:
        if not (cfg.search.pmin <= Pa <= cfg.search.pmax):
            continue
        ma = vet(lc, k, Pa, ta, best.duration, mag_r, cfg.vet, rstar=rstar, mstar=mstar)
        if (ma.get("n_events") or 0) < 2:
            continue
        if (ma.get("snr") or 0) > (choice[3].get("snr") or 0) and (ma.get("snr") or 0) > base * (1 + cfg.alias_refit):
            choice = (Pa, ta, float(Pa / P), ma)
    if choice[2] != 1.0:
        mm = choice[3]
        mm["flags"] = ",".join([f for f in mm["flags"].split(",") if f] + [f"alias_x{choice[2]:.3g}"])
    return choice


def gap_fraction(t, period, t0, duration, gap_days=0.5, near_days=0.5):
    """Fraction of the transits (epochs with in-transit data) whose centre lies within
    ``near_days`` of an edge of the data (start, end, or either side of a gap)."""
    t = np.sort(t)
    gaps = np.flatnonzero(np.diff(t) > gap_days)
    edges = np.r_[t[0], t[gaps], t[gaps + 1], t[-1]]
    ph = (t - t0) / period
    ep = np.round(ph)
    intr = np.abs(ph - ep) * period < duration / 2
    eps = np.unique(ep[intr])
    if not len(eps):
        return np.nan
    centres = t0 + eps * period
    near = np.min(np.abs(centres[:, None] - edges[None, :]), axis=1) < near_days
    return float(near.mean())


def rows_to_table(rows):
    df = pd.DataFrame(rows)
    for c in FLOAT_COLUMNS:
        if c not in df:
            df[c] = np.nan
        df[c] = df[c].astype("float64")
    for c in INT_COLUMNS:
        df[c] = df[c].astype("int64")
    df["alias_1d"] = df["alias_1d"].astype(bool)
    df["flags"] = df["flags"].astype(str)
    df["disposition"] = df["disposition"].astype(str)
    cols = INT_COLUMNS[:4] + ["disposition", "flags"] + FLOAT_COLUMNS + INT_COLUMNS[4:] + [
        "alias_1d", "top_periods", "top_dchi2"]
    df = df[cols]
    schema = pa.schema([(c, pa.int64()) for c in INT_COLUMNS[:4]]
                       + [("disposition", pa.string()), ("flags", pa.string())]
                       + [(c, pa.float64()) for c in FLOAT_COLUMNS]
                       + [(c, pa.int64()) for c in INT_COLUMNS[4:]]
                       + [("alias_1d", pa.bool_()), ("top_periods", pa.list_(pa.float64())),
                          ("top_dchi2", pa.list_(pa.float64()))])
    return pa.Table.from_pandas(df, schema=schema, preserve_index=False)


# ---------------------------------------------------------------- parallel driver

_WORKER_CFG = None


def _init_worker(cfg):
    global _WORKER_CFG
    os.environ.setdefault("NUMBA_NUM_THREADS", "1")
    _WORKER_CFG = cfg


def _work(task):
    out = []
    for df, mag in task:
        try:
            out.append(process_star(df, mag, _WORKER_CFG))
        except Exception as exc:  # keep the run going; record the failure
            row = _empty_row(int(df["object_id"].iloc[0]), len(df), 0, f"error:{type(exc).__name__}")
            out.append(row)
    return out


def _tasks(lc_path, mags, limit, per_task):
    task = []
    for g in iter_objects(lc_path, limit=limit):
        oid = int(g["object_id"].iloc[0])
        task.append((g.reset_index(drop=True), mags.get(oid, np.nan)))
        if len(task) >= per_task:
            yield task
            task = []
    if task:
        yield task


def run_search(dataset, out, workers=None, limit=None, cfg: PipelineConfig | None = None,
               per_task=16, write_every=2000, progress=True):
    """Search every star in ``dataset/lightcurves.parquet`` and write a parquet candidate table."""
    cfg = cfg or PipelineConfig()
    dataset, out = Path(dataset), Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    mags = load_magnitudes(dataset / "objects.parquet")
    workers = workers or os.cpu_count()
    writer, buf, n_done = None, [], 0
    t0 = time.time()
    tasks = _tasks(dataset / "lightcurves.parquet", mags, limit, per_task)

    def flush():
        nonlocal writer, buf
        if not buf:
            return
        tab = rows_to_table(buf)
        if writer is None:
            writer = pq.ParquetWriter(out, tab.schema)
        writer.write_table(tab)
        buf = []

    ctx = mp.get_context("spawn")
    if workers == 1:
        _init_worker(cfg)
        results = map(_work, tasks)
        pool = None
    else:
        pool = ctx.Pool(workers, initializer=_init_worker, initargs=(cfg,))
        results = pool.imap(_work, tasks)
    try:
        for rows in results:
            buf.extend(rows)
            n_done += len(rows)
            if len(buf) >= write_every:
                flush()
                if progress:
                    el = time.time() - t0
                    print(f"{n_done} stars, {el:.0f} s, {el / n_done:.3f} s/star", flush=True)
        flush()
    finally:
        if pool is not None:
            pool.close()
            pool.join()
        if writer is not None:
            writer.close()
    elapsed = time.time() - t0
    meta = {"n_stars": n_done, "elapsed_s": elapsed, "workers": workers,
            "config": repr(asdict(cfg))}
    if progress:
        print(f"done: {n_done} stars in {elapsed:.1f} s ({elapsed / max(n_done, 1):.3f} s/star wall)")
    return meta
