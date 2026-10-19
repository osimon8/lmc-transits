"""Deep vetting of one candidate: the checks a TESS follow-up team runs before believing a
transit signal, done with public data only.

Each test returns a verdict (pass / warn / fail / n/a), the numbers behind it and a one-line
reason. The search's own vetting (odd/even, secondary eclipse, ellipsoidal, duration, size)
already ran; these tests look at what the search could not:

events       every individual transit: depth, SNR, coverage, distance to data gaps.
             Are the transits mutually consistent (chi-square)? Does the signal survive
             without the events next to gaps and momentum dumps?
halves       depth in the first and second half of the events (a real transit doesn't
             change; a drifting systematic does)
shape        trapezoid fit: V-shaped (grazing eclipse) or flat-bottomed (planet)
aperture     QLP light curves come in three apertures. A contaminating neighbour's dip
             gets deeper in a larger aperture; the target's stays the same.
centroid     SPOC light curves: flux-weighted centroid shift in transit, and the source
             offset it implies
pixels       TESScut difference images (out-of-transit minus in-transit), fitted with a PSF
             at the target and at every Gaia neighbour: which star actually dims?
neighbours   Gaia neighbours bright enough to produce the observed depth if they were
             eclipsing binaries (and how deep their eclipses would have to be)
gaia_rv      Gaia DR3 binarity: RUWE (unresolved companion), RV variability, and an
             approximate upper limit on a companion's mass from the RV scatter

The null-test comparison (how often noise alone produces such a signal) needs the whole
null job and is added afterwards by ``halo.jobs.vet_report``.
"""

from __future__ import annotations

import io
import os
import time
from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats

from .search import after_gaps, bin_lightcurve, detrend

PIXEL_ARCSEC = 21.0
UNRESOLVED_ARCSEC = 10.5   # half a pixel: closer neighbours can't be separated in TESS images
G_SI = 6.674e-11
MSUN_KG = 1.989e30
MJUP_KG = 1.898e27


@dataclass
class VetTaskConfig:
    cutout_size: int = 15            # TESScut cutout, pixels (+-147")
    max_pixel_sectors: int = 4       # difference images for at most this many sectors
    neighbour_radius_arcsec: float = 160.0   # Gaia neighbours passed in (covers the cutout)
    max_eclipse_depth: float = 0.5   # deepest plausible eclipse for a contaminating EB
    window_days: float = 0.75
    bin_minutes: float = 10.0


def _verdict(name, verdict, reason, **numbers):
    clean = {}
    for k, v in numbers.items():
        if isinstance(v, (np.floating, float)):
            clean[k] = None if not np.isfinite(v) else float(v)
        elif isinstance(v, np.integer):
            clean[k] = int(v)
        elif isinstance(v, np.bool_):
            clean[k] = bool(v)
        else:
            clean[k] = v
    return {"test": name, "verdict": verdict, "reason": reason, **clean}


def epochs_in(t, period, t0):
    return np.round((t - t0) / period).astype(np.int64)


# ---------------------------------------------------------------- light-curve tests

def transit_mask(t, ephem, widths=1.0):
    """True within +-widths durations of each transit of ephem = (period, t0, duration)."""
    if ephem is None:
        return None
    P, t0, dur = ephem
    return np.abs((t - t0 + 0.5 * P) % P - 0.5 * P) < widths * dur


def prepare(sectors, cfg: VetTaskConfig, ephem=None):
    """Detrended, binned light curve like the search's, plus per-sector gap edges from the
    unbinned data (momentum dumps show up as short gaps once flagged cadences are dropped)."""
    ts, ys, es, sec_of, edges, texps = [], [], [], [], [], []
    for sector, t, f, e, exptime in sectors:
        if len(t) < 100:
            continue
        o = np.argsort(t)
        t, f, e = t[o], f[o], e[o]
        keep = ~after_gaps(t, 0.25)
        t, f, e = t[keep], f[keep], e[keep]
        if len(t) < 100:
            continue
        cad = np.median(np.diff(t))
        gap = np.flatnonzero(np.diff(t) > max(3 * cad, 20 / 1440))
        edges.append(np.r_[t[0], t[gap], t[gap + 1], t[-1]])
        # With the candidate's ephemeris, its transits are masked out of the trend: the
        # biweight otherwise shaves part of the depth off (and more off long transits).
        mask = transit_mask(t, ephem)
        # The window must be >= 3 transit durations or the biweight eats long transits
        # (an 11-h, 5000 ppm transit came out at 550 ppm with the 0.75-d window).
        window = max(cfg.window_days, 3 * ephem[2]) if ephem is not None else cfg.window_days
        ok, flat = detrend(t, f, window, mask=mask)
        if mask is not None and (~ok & mask).any():
            # A long transit can fill a whole window, leaving no unmasked point to fit the
            # trend there: use the unmasked detrend for those points rather than lose them.
            ok0, flat0 = detrend(t, f, window)
            fill = ~ok & ok0
            flat = np.where(fill, flat0, flat)
            ok = ok | fill
        t, f, e = t[ok], flat[ok], e[ok]
        texp = exptime / 86400
        if exptime < cfg.bin_minutes * 60 * 0.75:
            t, f, e = bin_lightcurve(t, f, e, cfg.bin_minutes)
            texp = cfg.bin_minutes / 1440
        y = f - 1.0
        # Honest errors: scale to the robust scatter (red noise and underestimated errors).
        scale = 1.4826 * np.median(np.abs(y - np.median(y))) / max(np.median(e), 1e-12)
        e = e * max(scale, 1.0)
        ts.append(t)
        ys.append(y)
        es.append(e)
        sec_of.append(np.full(len(t), sector))
        texps.append(np.full(len(t), texp))
    if not ts:
        return None
    t = np.concatenate(ts)
    o = np.argsort(t)
    return {"t": t[o], "y": np.concatenate(ys)[o], "e": np.concatenate(es)[o],
            "sector": np.concatenate(sec_of)[o], "edges": np.sort(np.concatenate(edges)),
            "texp": np.concatenate(texps)[o]}


def _local_depth(t, y, e, tc, dur):
    """Depth of one event: weighted mean of a local baseline (0.75-2 durations from the
    centre) minus the in-transit mean."""
    dt = np.abs(t - tc)
    inn = dt < 0.4 * dur
    out = (dt > 0.75 * dur) & (dt < 0.75 * dur + max(dur, 0.1))
    if inn.sum() < 2 or out.sum() < 3:
        return np.nan, np.nan, int(inn.sum())
    # Drop single-point outliers (cosmic rays, scattered-light glitches; 30-min FFI data has
    # 25% "dips"), judged against the local scatter: a weighted mean let one such point set
    # an event's depth, and constant injected transits failed the consistency tests
    # (inject-vet-v2). A real transit is many points at a similar level and survives.
    scale = max(1.4826 * np.median(np.abs(y[out] - np.median(y[out]))), float(np.median(e[out])))
    for sel in (inn, out):
        idx = np.flatnonzero(sel)
        bad = np.abs(y[idx] - np.median(y[idx])) > 5 * scale
        if bad.any() and (~bad).sum() >= (2 if sel is inn else 3):
            sel[idx[bad]] = False
    w = 1 / e**2
    mi, mo = np.sum(w[inn] * y[inn]) / w[inn].sum(), np.sum(w[out] * y[out]) / w[out].sum()
    err = np.sqrt(1 / w[inn].sum() + 1 / w[out].sum())
    return mo - mi, err, int(inn.sum())


def red_noise_beta(lc, period, t0, dur, n=80, seed=0, sector=None):
    """Correlated noise makes the white-noise error of a transit-length box depth too small.
    Measure the same box depth at out-of-transit times; beta = robust scatter of depth/err
    (1 for white noise). Without it, constant injected transits failed the consistency
    tests at chi2/dof 2-4 (inject-vet-v1)."""
    t, y, e = lc["t"], lc["y"], lc["e"]
    if sector is not None:          # per sector: one bad sector's noise hides in an all-data beta
        m = lc["sector"] == sector
        t, y, e = t[m], y[m], e[m]
    rng = np.random.default_rng(seed)
    ph = ((t - t0) / period + 0.5) % 1 - 0.5
    pool = t[np.abs(ph * period) > 2 * dur]
    if len(pool) < 50:
        return 1.0
    z = []
    for tc in rng.choice(pool, size=min(n * 3, len(pool)), replace=False):
        if np.abs(((tc - t0) / period + 0.5) % 1 - 0.5) * period < 2.5 * dur:
            continue
        d, err, _ = _local_depth(t, y, e, tc, dur)
        if np.isfinite(d) and err > 0:
            z.append(d / err)
        if len(z) >= n:
            break
    if len(z) < 20:
        return 1.0
    z = np.asarray(z)
    return float(np.clip(1.4826 * np.median(np.abs(z - np.median(z))), 1.0, 5.0))


def event_table(lc, period, t0, dur):
    t, y, e = lc["t"], lc["y"], lc["e"]
    ep = epochs_in(t, period, t0)
    betas = {}
    rows = []
    for n in np.unique(ep[np.abs(t - (t0 + ep * period)) < dur]):
        tc = t0 + n * period
        d, err, nin = _local_depth(t, y, e, tc, dur)
        if not np.isfinite(d):
            continue
        sector = int(lc["sector"][np.argmin(np.abs(t - tc))])
        if sector not in betas:
            betas[sector] = red_noise_beta(lc, period, t0, dur, sector=sector)
        beta = betas[sector]
        err *= beta
        expected = max(1, int(round(0.8 * dur / np.median(np.diff(t[np.abs(t - tc) < 2]))))) if (np.abs(t - tc) < 2).sum() > 3 else 1
        gap_dist = float(np.min(np.abs(lc["edges"] - tc)))
        rows.append({"epoch": int(n), "t": float(tc), "sector": sector,
                     "depth": float(d), "err": float(err), "snr": float(d / err), "n_in": nin,
                     "coverage": float(min(1.0, nin / expected)), "gap_dist_d": gap_dist, "beta": beta})
    return rows


def test_events(events, depth, dur):
    if len(events) < 2:
        return _verdict("events", "n/a", "fewer than 2 transits with data"), np.nan
    d = np.array([r["depth"] for r in events])
    s = np.array([r["err"] for r in events])
    w = 1 / s**2
    mean = np.sum(w * d) / w.sum()
    chi2 = float(np.sum(((d - mean) / s) ** 2))
    dof = len(d) - 1
    p = float(stats.chi2.sf(chi2, dof))
    # Scatter of the event depths beyond what their errors explain, as a fraction of the depth.
    excess = np.sum(w * (d - mean) ** 2) / w.sum() - len(d) / w.sum()
    frac_rms = float(np.sqrt(max(excess, 0)) / abs(mean)) if mean else np.inf
    near = np.array([r["gap_dist_d"] < max(dur, 0.1) or r["coverage"] < 0.5 for r in events])
    clean = ~near
    snr_all = float(mean * np.sqrt(w.sum()))
    snr_clean = float(np.sum(w[clean] * d[clean]) / np.sqrt(w[clean].sum())) if clean.any() else 0.0
    n_neg = int(np.sum(d < 0))
    nums = dict(n_events=len(d), chi2=chi2, dof=dof, p=p, scatter_frac=frac_rms, n_near_gaps=int(near.sum()),
                snr_events=snr_all, snr_clean=snr_clean, n_negative=n_neg)
    # A weak signal has a low clean-transit SNR anyway: fail only if dropping the transits next
    # to gaps costs a big part of the signal.
    if clean.sum() < 2 or (snr_clean < 5 and snr_clean < 0.6 * snr_all):
        return _verdict("events", "fail", f"signal relies on transits next to data gaps: SNR {snr_clean:.1f} "
                        f"from the {int(clean.sum())} clean transits", **nums), mean
    if p < 1e-3 and frac_rms > 0.5:
        # One noisy sector (scattered light, a poor 30-min FFI sector) can make constant
        # transits look inconsistent on its own; an EB with changing depths or a signal built
        # from systematics stays inconsistent without it. Fail only if it survives dropping
        # the worst sector (inject-vet-v2: most false rejections were one bad sector).
        worst, rest = _without_worst_sector(events, d, s, w)
        if worst is not None and not (rest["p"] < 1e-3 and rest["frac"] > 0.5) and rest["snr"] > 0.5 * snr_all:
            nums.update(worst_sector=worst, p_without_worst=rest["p"], scatter_without_worst=rest["frac"])
            return _verdict("events", "warn", f"sector {worst} disagrees (chi2 {chi2:.0f} for {dof} dof); the other "
                            f"sectors are consistent (p={rest['p']:.2g})", **nums), mean
        return _verdict("events", "fail", f"transits inconsistent (chi2 {chi2:.0f} for {dof} dof; depth scatter "
                        f"{100 * frac_rms:.0f}%)", **nums), mean
    # Size threshold as in the search's vetting: at high SNR, percent-level depth differences
    # (red noise, imperfect detrending) are "significant" without meaning anything.
    if (p < 1e-3 and frac_rms > 0.2) or near.sum() > len(d) / 2 or n_neg > len(d) / 3:
        return _verdict("events", "warn", f"chi2 {chi2:.0f}/{dof}, {int(near.sum())} of {len(d)} next to gaps, "
                        f"{n_neg} with negative depth", **nums), mean
    return _verdict("events", "pass", f"{len(d)} consistent transits (p={p:.2f}); clean-transit SNR {snr_clean:.1f}",
                    **nums), mean


def _without_worst_sector(events, d, s, w):
    """The sector contributing most to the depth chi2, and the consistency of the rest."""
    sec = np.array([r["sector"] for r in events])
    if len(np.unique(sec)) < 3:
        return None, None
    mean = np.sum(w * d) / w.sum()
    contrib = {k: float(np.sum(((d[sec == k] - mean) / s[sec == k]) ** 2)) for k in np.unique(sec)}
    worst = max(contrib, key=contrib.get)
    m = sec != worst
    if m.sum() < 3:
        return None, None
    dm, sm, wm = d[m], s[m], w[m]
    mm = np.sum(wm * dm) / wm.sum()
    chi2 = float(np.sum(((dm - mm) / sm) ** 2))
    excess = np.sum(wm * (dm - mm) ** 2) / wm.sum() - len(dm) / wm.sum()
    return int(worst), {"p": float(stats.chi2.sf(chi2, len(dm) - 1)),
                        "frac": float(np.sqrt(max(excess, 0)) / abs(mm)) if mm else np.inf,
                        "snr": float(mm * np.sqrt(wm.sum()))}


def test_halves(events):
    if len(events) < 4:
        return _verdict("halves", "n/a", "fewer than 4 transits")
    d = np.array([r["depth"] for r in events])
    s = np.array([r["err"] for r in events])
    h = len(d) // 2
    parts = []
    for sel in (slice(0, h), slice(h, None)):
        w = 1 / s[sel] ** 2
        parts.append((np.sum(w * d[sel]) / w.sum(), 1 / np.sqrt(w.sum())))
    (d1, e1), (d2, e2) = parts
    z = abs(d1 - d2) / np.hypot(e1, e2)
    nums = dict(depth_first=d1, err_first=e1, depth_second=d2, err_second=e2, sigma=z)
    if z > 4 and abs(d1 - d2) > 0.3 * max(abs(d1), abs(d2)):
        return _verdict("halves", "fail", f"depth changes between halves ({d1 * 1e6:.0f} vs {d2 * 1e6:.0f} ppm, {z:.1f} sigma)", **nums)
    if z > 3:
        return _verdict("halves", "warn", f"depth differs between halves at {z:.1f} sigma", **nums)
    if min(d1 / e1, d2 / e2) < 3:
        return _verdict("halves", "warn", f"one half alone is weak (SNR {d1 / e1:.1f} / {d2 / e2:.1f})", **nums)
    return _verdict("halves", "pass", f"both halves detected (SNR {d1 / e1:.1f} / {d2 / e2:.1f}), consistent", **nums)


def trapezoid(x, depth, t14, frac):
    """Symmetric trapezoid of total duration t14 with ingress = frac * t14 (frac 0.5 = V)."""
    ax = np.abs(x)
    tin = max(frac * t14, 1e-6)
    flat = t14 / 2 - tin
    m = np.where(ax <= flat, 1.0, np.clip((t14 / 2 - ax) / tin, 0, 1))
    return -depth * m


def test_shape(lc, period, t0, dur):
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 2.5 * dur
    x, y, w = x[z], lc["y"][z], 1 / lc["e"][z] ** 2
    if len(x) < 30:
        return _verdict("shape", "n/a", "too few points near transit")
    grid_t = dur * np.linspace(0.7, 1.6, 19)
    best = min((_shape_chi2(x, y, w, f, t), f, t) for f in np.linspace(0.02, 0.5, 13) for t in grid_t)
    best = (*best, _shape_fit(x, y, w, best[1], best[2]))
    # Best flat-bottomed (frac <= 0.25) and best V (frac = 0.5).
    chi_u = min(_shape_chi2(x, y, w, f, t) for f in np.linspace(0.02, 0.25, 6) for t in grid_t)
    chi_v = min(_shape_chi2(x, y, w, 0.5, t) for t in grid_t)
    dchi = chi_v - chi_u        # > 0: U-shape preferred
    nums = dict(ingress_frac=best[1], t14_days=best[2], depth=float(best[3][1]), dchi2_v_minus_u=dchi)
    if best[1] >= 0.4 and dchi < -9:
        return _verdict("shape", "warn", f"V-shaped (ingress {100 * best[1]:.0f}% of duration; V preferred by "
                        f"dchi2 {-dchi:.0f}): grazing eclipse or grazing planet", **nums)
    if dchi > 9:
        return _verdict("shape", "pass", f"flat-bottomed (U preferred by dchi2 {dchi:.0f})", **nums)
    return _verdict("shape", "pass" if best[1] < 0.4 else "warn",
                    f"shape not well constrained (ingress {100 * best[1]:.0f}% of duration, dchi2 V-U {-dchi:.1f})", **nums)


def _shape_fit(x, y, w, frac, t14):
    """Depth of the best linear fit y = c + depth * trapezoid."""
    m = trapezoid(x, 1.0, t14, frac)
    A = np.c_[np.ones_like(m), m]
    return np.linalg.pinv(A.T @ (A * w[:, None])) @ (A.T @ (w * y))


def _shape_chi2(x, y, w, frac, t14):
    m = trapezoid(x, 1.0, t14, frac)
    A = np.c_[np.ones_like(m), m]
    return float(np.sum(w * (y - A @ _shape_fit(x, y, w, frac, t14)) ** 2))


# ---------------------------------------------------------------- aperture and centroid

def read_extra(path, provenance):
    """Extra columns of one sector file: QLP aperture fluxes or SPOC centroids."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        cols = d.columns.names
        t = np.asarray(d["TIME"], float)
        q = np.asarray(d["QUALITY"]) if "QUALITY" in cols else np.zeros(len(t), int)
        good = np.isfinite(t) & (q == 0)
        out = {"t": t}
        if provenance == "QLP":
            for k, c in (("sml", "KSPSAP_FLUX_SML"), ("mid", "KSPSAP_FLUX"), ("lag", "KSPSAP_FLUX_LAG")):
                if c in cols:
                    out[k] = np.asarray(d[c], float)
        else:
            for k in ("MOM_CENTR1", "MOM_CENTR2", "PDCSAP_FLUX"):
                if k in cols:
                    out[k] = np.asarray(d[k], float)
    for k in list(out):
        out[k] = out[k][good]
    return out


def _depth_fixed(t, f, period, t0, dur, window):
    """Detrend one flux series and measure the depth at the fixed ephemeris (all events)."""
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    if len(t) < 100:
        return np.nan, np.nan
    f = f / np.nanmedian(f)
    keep = ~after_gaps(t, 0.25)
    t, f = t[keep], f[keep]
    okd, flat = detrend(t, f, window)
    t, y = t[okd], flat[okd] - 1
    x = (t - t0 + 0.5 * period) % period - 0.5 * period
    inn = np.abs(x) < 0.4 * dur
    out = (np.abs(x) > 0.75 * dur) & (np.abs(x) < 3 * dur)
    if inn.sum() < 3 or out.sum() < 10:
        return np.nan, np.nan
    sig = 1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2)
    return float(np.mean(y[out]) - np.mean(y[inn])), float(sig * np.sqrt(1 / inn.sum() + 1 / out.sum()))


def _depth_at(sectors, period, t0, dur, method="biweight", window=0.75):
    """Depth and error at a fixed ephemeris, each sector normalised, gap-trimmed and
    detrended separately with ``method``/``window`` (wotan), then combined."""
    from wotan import flatten
    ts, ys = [], []
    for _, t, f, e, _ in sectors:
        ok = np.isfinite(t) & np.isfinite(f)
        t, f = t[ok], f[ok]
        if len(t) < 100:
            continue
        o = np.argsort(t)
        t, f = t[o], f[o] / np.nanmedian(f[o])
        keep = ~after_gaps(t, 0.25)
        t, f = t[keep], f[keep]
        try:
            flat = flatten(t, f, method=method, window_length=window, edge_cutoff=0.0, break_tolerance=0.5)
        except Exception:
            continue
        good = np.isfinite(flat)
        ts.append(t[good])
        ys.append(flat[good] - 1)
    if not ts:
        return np.nan, np.nan
    t, y = np.concatenate(ts), np.concatenate(ys)
    x = (t - t0 + 0.5 * period) % period - 0.5 * period
    inn = np.abs(x) < 0.4 * dur
    out = (np.abs(x) > 0.75 * dur) & (np.abs(x) < 3 * dur)
    if inn.sum() < 3 or out.sum() < 10:
        return np.nan, np.nan
    sig = 1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2)
    return float(np.mean(y[out]) - np.mean(y[inn])), float(sig * np.sqrt(1 / inn.sum() + 1 / out.sum()))


DETRENDINGS = [("biweight", 0.75), ("biweight", 0.5), ("biweight", 1.5), ("median", 0.75), ("hspline", 1.0)]


def test_detrending(sectors, period, t0, dur):
    """Is the signal an artefact of our processing? Measure it with several detrendings
    (window widths and filters); a transit keeps its SNR, a processing artefact doesn't."""
    res = []
    for method, w in DETRENDINGS:
        if w < 2.5 * dur:                 # a window shorter than ~2.5 transit durations eats the transit
            continue
        d, e = _depth_at(sectors, period, t0, dur, method, w)
        if np.isfinite(d) and e > 0:
            res.append({"method": f"{method} {w} d", "depth": d, "snr": d / e})
    if len(res) < 2:
        return _verdict("detrending", "n/a", "too few usable detrendings")
    snrs = np.array([r["snr"] for r in res])
    ref = snrs[0]
    nums = dict(methods=[r["method"] for r in res], snrs=[float(x) for x in snrs], depths=[float(r["depth"]) for r in res])
    lo = float(snrs.min())
    if ref > 7 and lo < 0.5 * ref and lo < 5:
        worst = res[int(np.argmin(snrs))]["method"]
        return _verdict("detrending", "fail", f"signal depends on the detrending: SNR {ref:.1f} with ours, {lo:.1f} with {worst}", **nums)
    if lo < 0.7 * ref:
        return _verdict("detrending", "warn", f"SNR varies with the detrending ({lo:.1f}-{snrs.max():.1f})", **nums)
    return _verdict("detrending", "pass", f"same signal with {len(res)} detrendings (SNR {lo:.1f}-{snrs.max():.1f})", **nums)


def test_products(tic, used, period, t0, dur, events, cache_dir, window=0.75, max_sectors=4, log=print, invert=False):
    """Is the dip in other, independent reductions of the same data? For the sectors with
    the most transits, measure the dip in every other available product (TGLC, TESS-SPOC,
    QLP, SPOC) and compare with the product the search used. TGLC fits and subtracts
    neighbours' light using Gaia: a dip that largely vanishes there comes from a neighbour."""
    from . import tess
    try:
        prods = tess.all_products(tic)
    except Exception as e:
        return _verdict("products", "n/a", f"MAST query failed: {str(e)[:60]}")
    used_uri = {u["uri"] for u in used}
    counts = {}
    for r in events:
        counts[r["sector"]] = counts.get(r["sector"], 0) + 1
    sectors = sorted(counts, key=lambda s: -counts[s])[:max_sectors]
    by_prov = {}
    for sec in sectors:
        prim = [u for u in used if int(u["sector"]) == sec]
        alts = [p for p in prods if p["sector"] == sec and p["uri"] not in used_uri]
        if not prim or not alts:
            continue
        def depth(prod):
            path = tess.download(prod["uri"], cache_dir)
            t, f, e = tess.read_lightcurve(path, prod["provenance"])
            if invert:
                f = mirror(f)
            return _depth_at([(sec, t, f, e, prod["exptime"])], period, t0, dur, "biweight", window)
        try:
            d0, e0 = depth(prim[0])
        except Exception:
            continue
        if not (np.isfinite(d0) and e0 > 0):
            continue
        for a in alts:
            try:
                d1, e1 = depth(a)
            except Exception as ex:
                log(f"products: {a['provenance']} s{sec}: {ex}")
                continue
            if np.isfinite(d1) and e1 > 0:
                by_prov.setdefault(a["provenance"], []).append((d0, e0, d1, e1))
    if not by_prov:
        return _verdict("products", "n/a", "no other reduction of the transit sectors")
    summary, verdict, reasons = {}, "pass", []
    for prov, rows in by_prov.items():
        d0, e0, d1, e1 = (np.array(x) for x in zip(*rows))
        w0, w1 = 1 / e0**2, 1 / e1**2
        D0, D1 = np.sum(w0 * d0) / w0.sum(), np.sum(w1 * d1) / w1.sum()
        E0, E1 = 1 / np.sqrt(w0.sum()), 1 / np.sqrt(w1.sum())
        ratio = D1 / D0 if D0 > 0 else np.nan
        z = (D0 - D1) / np.hypot(E0, E1)
        summary[prov] = {"ratio": float(ratio), "sigma": float(z), "depth": float(D1), "err": float(E1), "n_sectors": len(rows)}
        if D1 / E1 < 3 and D0 / E0 > 6 and z > 3:
            verdict = "fail"
            reasons.append(f"absent in {prov} ({1e6 * D1:.0f} +- {1e6 * E1:.0f} ppm vs {1e6 * D0:.0f})")
        elif prov == "TGLC" and ratio < 0.4 and z > 3:
            verdict = "fail"
            reasons.append(f"mostly gone in Gaia-deblended TGLC photometry ({ratio:.2f}x): light from a neighbour")
        elif ratio < 0.6 and z > 3 and verdict != "fail":
            verdict = "warn"
            reasons.append(f"shallower in {prov} ({ratio:.2f}x, {z:.1f} sigma)")
    if verdict == "pass":
        reasons.append("dip present in " + ", ".join(f"{p} ({v['ratio']:.2f}x)" for p, v in summary.items()))
    return _verdict("products", verdict, "; ".join(reasons), products=summary)


def test_aperture(extras, period, t0, dur, window):
    """QLP small / default / large apertures: depths at the fixed ephemeris, combined over sectors."""
    acc = {k: [] for k in ("sml", "mid", "lag")}
    for ex in extras:
        if "sml" not in ex or "lag" not in ex:
            continue
        for k in acc:
            if k in ex:
                d, e = _depth_fixed(ex["t"], ex[k], period, t0, dur, window)
                if np.isfinite(d) and np.isfinite(e) and e > 0:
                    acc[k].append((d, e))
    if not acc["sml"] or not acc["lag"]:
        return _verdict("aperture", "n/a", "no QLP multi-aperture light curves")
    comb = {}
    for k, v in acc.items():
        if v:
            d, e = np.array(v).T
            w = 1 / e**2
            comb[k] = (float(np.sum(w * d) / w.sum()), float(1 / np.sqrt(w.sum())))
    (ds, es), (dl, el) = comb["sml"], comb["lag"]
    # The apertures share most pixels, so their errors are correlated; treating them as
    # independent makes this test conservative (harder to fail).
    z = (dl - ds) / np.hypot(es, el)
    ratio = dl / ds if ds > 0 else np.inf
    nums = dict(depth_small=ds, err_small=es, depth_default=comb.get("mid", (np.nan,))[0], depth_large=dl, err_large=el,
                ratio_large_small=ratio, sigma=z, n_sectors=len(acc["sml"]))
    if z > 3 and ratio > 1.3:
        return _verdict("aperture", "fail", f"deeper in the large aperture ({ratio:.2f}x, {z:.1f} sigma): light from a neighbour", **nums)
    if z > 2 and ratio > 1.15:
        return _verdict("aperture", "warn", f"somewhat deeper in the large aperture ({ratio:.2f}x, {z:.1f} sigma)", **nums)
    if ds / es < 3:
        return _verdict("aperture", "n/a", "signal too weak in the small aperture to compare", **nums)
    return _verdict("aperture", "pass", f"same depth in small and large apertures (ratio {ratio:.2f}, {z:+.1f} sigma)", **nums)


def test_centroid(extras, period, t0, dur, depth):
    """SPOC flux-weighted centroids: in-transit shift, and the source offset it implies
    (offset ~ shift / depth for a target that dominates the aperture)."""
    shifts = []
    for ex in extras:
        if "MOM_CENTR1" not in ex:
            continue
        t = ex["t"]
        x = (t - t0 + 0.5 * period) % period - 0.5 * period
        inn = np.abs(x) < 0.4 * dur
        out = (np.abs(x) > 0.75 * dur) & (np.abs(x) < 3 * dur)
        if inn.sum() < 3 or out.sum() < 10:
            continue
        sh = []
        for c in ("MOM_CENTR1", "MOM_CENTR2"):
            v = ex[c]
            ok = np.isfinite(v)
            if ok.sum() < 50:          # (almost) no centroid data in this sector
                break
            # Remove slow drifts with a running median before comparing.
            from scipy.ndimage import median_filter
            vv = v[ok] - median_filter(v[ok], size=min(len(v[ok]) // 2 * 2 - 1, 361), mode="nearest")
            i, o = inn[ok], out[ok]
            if i.sum() < 3 or o.sum() < 10:
                break
            sig = 1.4826 * np.median(np.abs(np.diff(vv))) / np.sqrt(2)
            sh.append((np.mean(vv[i]) - np.mean(vv[o]), sig * np.sqrt(1 / i.sum() + 1 / o.sum())))
        if len(sh) == 2:
            shifts.append(sh)
    if not shifts:
        return _verdict("centroid", "n/a", "no SPOC centroids")
    s = np.array(shifts)            # (n_sectors, 2 axes, (value, err))
    w = 1 / s[:, :, 1] ** 2
    m = np.sum(w * s[:, :, 0], 0) / w.sum(0)
    e = 1 / np.sqrt(w.sum(0))
    shift_px = float(np.hypot(*m))
    sig = float(np.sqrt(np.sum((m / e) ** 2)))
    offset = shift_px / max(depth, 1e-6) * PIXEL_ARCSEC
    offset_err = float(np.hypot(*e)) / max(depth, 1e-6) * PIXEL_ARCSEC
    nums = dict(shift_px=shift_px, shift_sigma=sig, offset_arcsec=offset, offset_err_arcsec=offset_err, n_sectors=len(s))
    if sig > 4 and offset > 10 and offset > 3 * offset_err:
        return _verdict("centroid", "fail", f"centroid moves in transit ({sig:.1f} sigma): source ~{offset:.0f}\" "
                        f"+- {offset_err:.0f}\" from the target", **nums)
    if offset_err > 30:
        return _verdict("centroid", "n/a", f"centroids too noisy to locate the source (+-{offset_err:.0f}\")", **nums)
    return _verdict("centroid", "pass", f"no significant centroid shift ({sig:.1f} sigma); source within "
                    f"~{max(offset, 0) + 2 * offset_err:.0f}\" of the target", **nums)


# ---------------------------------------------------------------- difference images

def _psf(nx, ny, x0, y0, sigma):
    yy, xx = np.mgrid[0:ny, 0:nx]
    g = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sigma**2))
    return g / g.sum() if g.sum() > 0 else g


def epoch_year(btjd):
    return 2000.0 + (btjd + 2457000.0 - 2451545.0) / 365.25


def star_pixels(wcs, stars, year):
    """Pixel positions of Gaia stars (epoch 2016.0) moved to ``year`` along their proper motion."""
    dt = year - 2016.0
    dec = stars["dec"] + np.nan_to_num(stars["pmdec"]) * dt / 3.6e6
    ra = stars["ra"] + np.nan_to_num(stars["pmra"]) * dt / 3.6e6 / np.cos(np.radians(stars["dec"]))
    x, y = wcs.world_to_pixel_values(ra, dec)
    return np.asarray(x), np.asarray(y)


def difference_image(cube_t, cube, quality, period, t0, dur):
    """Mean over transits of (local out-of-transit mean - in-transit mean), per pixel, with
    per-pixel errors from the frame-to-frame scatter. Returns (diff, err, direct, n_events)."""
    good = (quality == 0) & np.isfinite(cube_t) & np.all(np.isfinite(cube), axis=(1, 2))
    t, c = cube_t[good], cube[good]
    if len(t) < 50:
        return None
    direct = np.median(c, axis=0)
    cad = np.median(np.diff(t))
    sig = 1.4826 * np.median(np.abs(np.diff(c, axis=0)), axis=0) / np.sqrt(2)
    diffs, vars_ = [], []
    for n in np.unique(epochs_in(t, period, t0)):
        tc = t0 + n * period
        dt = np.abs(t - tc)
        inn = dt < 0.4 * dur
        out = (dt > 0.75 * dur) & (dt < 0.75 * dur + max(dur, 3 * cad))
        if inn.sum() < 1 or out.sum() < 2:
            continue
        diffs.append(c[out].mean(0) - c[inn].mean(0))
        vars_.append(sig**2 * (1 / inn.sum() + 1 / out.sum()))
    if not diffs:
        return None
    n = len(diffs)
    return np.mean(diffs, 0), np.sqrt(np.sum(vars_, 0)) / n, direct, n


def fit_direct(direct, xs, ys, fluxes):
    """Fit the direct image with Gaussian PSFs at the catalogue positions of the brightest
    stars, with a shared shift (corrects the cutout WCS) and width. Returns (dx, dy, sigma)."""
    ny, nx = direct.shape
    keep = np.argsort(-fluxes)[:6]
    keep = keep[(xs[keep] > -1) & (xs[keep] < nx) & (ys[keep] > -1) & (ys[keep] < ny)]
    if not len(keep):
        return 0.0, 0.0, 0.9

    def resid(p):
        dx, dy, s = p
        cols = [_psf(nx, ny, xs[k] + dx, ys[k] + dy, s).ravel() for k in keep] + [np.ones(nx * ny)]
        A = np.array(cols).T
        a, *_ = np.linalg.lstsq(A, direct.ravel(), rcond=None)
        return direct.ravel() - A @ a
    r = optimize.least_squares(resid, [0.0, 0.0, 0.9], bounds=([-1.5, -1.5, 0.5], [1.5, 1.5, 2.0]))
    return float(r.x[0]), float(r.x[1]), float(r.x[2])


def locate_source(diff, err, xs, ys, sigma):
    """Fit the difference image with one PSF (plus a constant) at each candidate position.
    Returns chi2 and amplitude (+-err) per candidate, and a free-position centroid."""
    ny, nx = diff.shape
    w = 1 / np.maximum(err, np.nanmedian(err) * 0.1) ** 2
    d, w = diff.ravel(), w.ravel()
    out = []
    for x0, y0 in zip(xs, ys):
        A = np.c_[_psf(nx, ny, x0, y0, sigma).ravel(), np.ones(nx * ny)]
        cov = np.linalg.pinv(A.T @ (A * w[:, None]))
        a = cov @ (A.T @ (w * d))
        out.append((float(np.sum(w * (d - A @ a) ** 2)), float(a[0]), float(np.sqrt(cov[0, 0]))))

    def resid(p):
        A = np.c_[_psf(nx, ny, p[0], p[1], sigma).ravel(), np.ones(nx * ny)]
        a = np.linalg.lstsq(A * np.sqrt(w)[:, None], d * np.sqrt(w), rcond=None)[0]
        return (d - A @ a) * np.sqrt(w)
    j = int(np.argmin([o[0] for o in out]))
    try:
        r = optimize.least_squares(resid, [xs[j], ys[j]], bounds=([-1, -1], [nx, ny]))
        J = r.jac
        cov = np.linalg.pinv(J.T @ J) * max(2 * r.cost / max(len(d) - 4, 1), 1.0)
        A = np.c_[_psf(nx, ny, r.x[0], r.x[1], sigma).ravel(), np.ones(nx * ny)]
        cv = np.linalg.pinv(A.T @ (A * w[:, None]))
        amp = cv @ (A.T @ (w * d))
        free = (float(r.x[0]), float(r.x[1]), float(np.sqrt(abs(cov[0, 0]))), float(np.sqrt(abs(cov[1, 1]))),
                float(amp[0] / np.sqrt(cv[0, 0])))           # last: dimming SNR at the fitted position
    except Exception:
        free = (np.nan, np.nan, np.nan, np.nan, np.nan)
    return out, free


TESSCUT_PARALLEL = 3   # concurrent TESScut downloads per machine; more and MAST drops connections


class TesscutUnavailable(RuntimeError):
    """TESScut kept failing: the task must fail (and be retried), not record n/a."""


def cloud_cutout(coord, size, sector, log=print, attempts=2):
    """TESScut-format cutout from the AWS-hosted FFI cube (astrocut), or [] on any failure
    (the caller falls back to the TESScut service)."""
    try:
        from astrocut import TessFootprintCutout
    except Exception:
        return []
    for attempt in range(attempts):
        try:
            res = TessFootprintCutout(coord, cutout_size=size, sequence=int(sector)).tpf_cutouts
            if res:
                return list(res)
        except Exception as e:
            msg = str(e)
            if "No TESS" in msg or "not" in msg.lower() and "found" in msg.lower():
                return []
            log(f"cloud cutout sector {sector}: {type(e).__name__}: {msg[:100]}")
    return []


def tesscut(coord, size, sector, cache_dir, log=print, attempts=5):
    """One TESScut cutout (list of HDULists, empty if the sector has none for this position).

    At most TESSCUT_PARALLEL downloads run at once per machine (file locks in the cache
    directory, shared by all task processes). Network errors are retried with backoff and
    finally *raised*, so the task fails and is retried later rather than silently losing
    the sector (which once turned pixel tests into n/a).

    First choice: the same cutout cut straight from the FFI cube in the AWS open-data bucket
    with astrocut (range requests; no TESScut service, no throttle). Checked 2026-10-18:
    bit-identical frames, times, fluxes and WCS, in ~2-3 s per sector."""
    hl = cloud_cutout(coord, size, sector, log)
    if hl:
        return hl
    from astroquery.mast import Tesscut
    from filelock import FileLock, Timeout
    lockdir = cache_dir / "tesscut" / ".locks"
    lockdir.mkdir(parents=True, exist_ok=True)
    locks = [FileLock(str(lockdir / f"slot{i}.lock")) for i in range(TESSCUT_PARALLEL)]
    for attempt in range(attempts):
        held = None
        while held is None:
            for lk in locks:
                try:
                    lk.acquire(timeout=0)
                    held = lk
                    break
                except Timeout:
                    pass
            if held is None:
                time.sleep(1.0)
        try:
            return Tesscut.get_cutouts(coordinates=coord, size=size, sector=sector) or []
        except Exception as e:
            msg = str(e)
            if "No data" in msg or "not observed" in msg.lower() or "404" in msg:
                return []
            log(f"TESScut sector {sector}: attempt {attempt + 1}/{attempts} failed: {msg[:120]}")
            if attempt == attempts - 1:
                raise TesscutUnavailable(f"TESScut unavailable for sector {sector}: {msg[:200]}") from e
        finally:
            held.release()
        time.sleep(min(120, 10 * 2 ** attempt))


def pixel_test(tic, ra, dec, gaia_target, neighbours, sector_list, period, t0, dur, depth, cfg: VetTaskConfig, cache_dir, log=print,
               inject=None, invert=False):
    """TESScut difference images for the sectors with the most transits. Returns (verdict,
    figure data per sector)."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.wcs import WCS

    stars = [{"source_id": gaia_target["source_id"], "ra": ra, "dec": dec, "pmra": gaia_target.get("pmra"),
              "pmdec": gaia_target.get("pmdec"), "g": gaia_target.get("g"), "target": True}]
    stars += [{**n, "target": False} for n in neighbours]
    st = {k: np.array([s.get(k) if s.get(k) is not None else np.nan for s in stars], float) for k in ("ra", "dec", "pmra", "pmdec", "g")}
    g_t = st["g"][0] if np.isfinite(st["g"][0]) else 12.0
    rel_flux = 10 ** (-0.4 * (np.nan_to_num(st["g"], nan=25.0) - g_t))
    panels, per_sector = [], []
    coord = SkyCoord(ra * u.deg, dec * u.deg)
    for sector in sector_list[:cfg.max_pixel_sectors]:
        path = cache_dir / "tesscut" / f"tic{tic}_s{sector:03d}_{cfg.cutout_size}.fits"
        if path.exists():
            try:
                os.utime(path)        # "recently used", for the worker's cache trimming
            except OSError:
                pass
        else:
            hl = tesscut(coord, cfg.cutout_size, sector, cache_dir, log)
            if not hl:
                continue        # no cutout exists for this sector (e.g. off-chip): genuinely no data
            path.parent.mkdir(parents=True, exist_ok=True)
            hl[0].writeto(path, overwrite=True)
        with fits.open(path, memmap=False) as h:
            d = h[1].data
            cube_t = np.asarray(d["TIME"], float)
            cube = np.asarray(d["FLUX"], float)
            q = np.asarray(d["QUALITY"])
            wcs = WCS(h[2].header)
        if inject:
            cube = _inject_cube(cube, cube_t, q, wcs, ra, dec, gaia_target, inject, neighbours)
        if invert:
            cube = mirror_cube(cube, q)
        res = difference_image(cube_t, cube, q, period, t0, dur)
        if res is None:
            continue
        diff, err, direct, n_ev = res
        year = epoch_year(np.nanmedian(cube_t))
        xs, ys = star_pixels(wcs, st, year)
        ny, nx = diff.shape
        # Stars just outside the cutout still put PSF wings into it, and an eclipsing star at
        # the edge must be allowed to win the fit.
        inside = (xs > -2) & (xs < nx + 1) & (ys > -2) & (ys < ny + 1)
        dx, dy, sigma = fit_direct(direct, xs[inside], ys[inside], rel_flux[inside])
        cand = np.flatnonzero(inside | (np.arange(len(xs)) == 0))
        fits_, free = locate_source(diff, err, xs[cand] + dx, ys[cand] + dy, sigma)
        chi = np.array([f[0] for f in fits_])
        amp = np.array([f[1] for f in fits_])
        aerr = np.array([f[2] for f in fits_])
        # A source is only possible if its implied eclipse depth is physical.
        f_t = None
        try:
            A = np.c_[_psf(nx, ny, xs[0] + dx, ys[0] + dy, sigma).ravel(), np.ones(nx * ny)]
            f_t = float(np.linalg.lstsq(A, direct.ravel(), rcond=None)[0][0])
        except Exception:
            pass
        flux_c = rel_flux[cand] * (f_t or 1.0)
        implied = np.where(flux_c > 0, amp / flux_c, np.inf)
        # A source must dim significantly (a brightening or noise lowers chi2 too) and be bright
        # enough to make the dip with an eclipse shallower than 100%.
        possible = ((implied < 1.0) & (amp > 3 * aerr)) | (cand == 0)
        expected = depth * (f_t or 0.0)                 # target's flux in the PSF fit x the light-curve depth
        per_sector.append({"sector": int(sector), "n_events": int(n_ev), "chi2": chi, "amp": amp, "aerr": aerr,
                           "expected_amp": expected,
                           "xy": (xs + dx, ys + dy),
                           "cand": cand, "possible": possible, "implied_depth": implied, "free": free,
                           "target_xy": (float(xs[0] + dx), float(ys[0] + dy)), "sigma": sigma,
                           "snr_target": float(amp[0] / aerr[0]) if aerr[0] > 0 else np.nan,
                           "snr_any": float(np.nanmax(np.where(aerr > 0, amp / np.where(aerr > 0, aerr, 1), -np.inf)))})
        panels.append({"sector": int(sector), "direct": direct, "diff": diff, "err": err, "xs": xs + dx, "ys": ys + dy,
                       "g": st["g"], "free": free})
    if not per_sector:
        return _verdict("pixels", "n/a", "no usable TESScut cutouts"), panels
    # Combine sectors: each star's chi2 improvement over the target, summed over the sectors
    # where it is in the cutout (a star at the edge can drop out of some sectors' cutouts).
    gain = {0: 0.0}
    for s in per_sector:
        c_t = s["chi2"][list(s["cand"]).index(0)]
        for k, c, ok in zip(s["cand"], s["chi2"], s["possible"]):
            if ok and k != 0:
                gain[int(k)] = gain.get(int(k), 0.0) + (c_t - c)
    n_sec = len(per_sector)
    best = max(gain, key=gain.get)
    dchi = gain[best]
    # Is a dip there at all? The strongest source among *all* candidate stars, not just the
    # target: an eclipse wholly on a neighbour leaves the target's amplitude at ~0, and this
    # gate used to call such a difference image "too faint" (found by the NEB injections).
    snr = float(np.sqrt(np.nansum([max(s.get("snr_any", s["snr_target"]), 0) ** 2 for s in per_sector])))
    nums_snr_target = float(np.sqrt(np.nansum([max(s["snr_target"], 0) ** 2 for s in per_sector])))
    # Free-centroid offset from the target, weighted over sectors. Errors get a 0.1 px floor:
    # a Gaussian is not TESS's real PSF, and the cutout WCS is good to ~0.1 px at best.
    offs = []
    for s in per_sector:
        if np.isfinite(s["free"][0]):
            d = np.hypot(s["free"][0] - s["target_xy"][0], s["free"][1] - s["target_xy"][1])
            e = np.hypot(np.hypot(s["free"][2], s["free"][3]), 0.1)
            offs.append((d, e))
    if offs:
        w = np.array([1 / o[1] ** 2 for o in offs])
        off_px = float(np.sum(w * [o[0] for o in offs]) / w.sum())
        off_err_px = float(1 / np.sqrt(w.sum()))
    else:
        off_px = off_err_px = np.nan
    off, off_err = off_px * PIXEL_ARCSEC, off_err_px * PIXEL_ARCSEC
    best_star = stars[best]
    best_sep = float(best_star.get("sep", 0.0) or 0.0)
    nums = dict(n_sectors=n_sec, diff_snr=snr, target_diff_snr=nums_snr_target, best_source=str(best_star["source_id"]), best_is_target=best == 0,
                dchi2_target_minus_best=float(dchi), centroid_offset_arcsec=off, centroid_offset_err_arcsec=off_err,
                best_sep_arcsec=best_sep, best_g=float(st["g"][best]) if np.isfinite(st["g"][best]) else None,
                sectors=[s["sector"] for s in per_sector])
    if snr < 4:
        return _verdict("pixels", "n/a", f"difference image too faint to locate the source (SNR {snr:.1f})", **nums), panels
    # Does the target itself dim by as much as the light curve says? (amplitude of its PSF in
    # the difference image vs depth x its flux in the direct image, combined over sectors)
    num = den = 0.0
    for s_ in per_sector:
        e_, a_, x_ = s_["aerr"][0], s_["amp"][0], s_["expected_amp"]
        if x_ > 0 and e_ > 0 and np.isfinite(a_):
            num += a_ * x_ / e_**2
            den += x_**2 / e_**2
    tgt_ratio = num / den if den > 0 else np.nan
    tgt_err = 1 / np.sqrt(den) if den > 0 else np.nan
    nums["target_dim_ratio"], nums["target_dim_ratio_err"] = tgt_ratio, tgt_err
    on_target = np.isfinite(tgt_ratio) and tgt_ratio > 0.5 and tgt_ratio > 3 * tgt_err
    free_snr = float(np.nanmax([s["free"][4] for s in per_sector])) if per_sector else np.nan
    nums["free_snr"] = free_snr
    # The fitted source position only means something if the dip is clearly there (noise blobs
    # in a weak difference image can pull a free centroid anywhere).
    displaced = np.isfinite(off_px) and off_px > 3 * off_err_px and np.isfinite(free_snr) and free_snr >= 6
    nearest = None
    ps = [s for s in per_sector if np.isfinite(s["free"][0])]
    if ps:
        # Gaia star nearest the fitted source position (in the sector with the best-measured centroid).
        s0 = min(ps, key=lambda s: np.hypot(s["free"][2], s["free"][3]))
        x_all, y_all = s0["xy"]
        nearest = int(np.argmin(np.hypot(x_all - s0["free"][0], y_all - s0["free"][1])))
        nums["nearest_to_centroid"] = str(stars[nearest]["source_id"])
        nums["nearest_to_centroid_sep_arcsec"] = float(stars[nearest].get("sep", 0.0) or 0.0)
    if on_target and best != 0 and dchi > 9:
        why = ("too close for TESS to separate: the dip may be on either star" if best_sep < UNRESOLVED_ARCSEC
               else "other variability in the field")
        return _verdict("pixels", "warn", f"the target dims as the light curve says ({tgt_ratio:.2f} +- {tgt_err:.2f} of the "
                        f"expected depth), but Gaia DR3 {best_star['source_id']} ({best_sep:.0f}\" away) fits the difference "
                        f"image better: {why}", **nums), panels
    if displaced and off_px > 0.5 and best != 0 and dchi > 9 and best_sep > 0.5 * PIXEL_ARCSEC and not on_target:
        near = ""
        if nearest is not None and nearest not in (0, best):
            near = f"; the Gaia star nearest the fitted position is {stars[nearest]['source_id']} ({nums['nearest_to_centroid_sep_arcsec']:.0f}\" away)"
        return _verdict("pixels", "fail", f"the dimming star is Gaia DR3 {best_star['source_id']} ({best_sep:.0f}\" away, "
                        f"G={st['g'][best]:.1f}), not the target: centroid offset {off:.0f}\" +- {off_err:.0f}\"{near}", **nums), panels
    if displaced and off_px > 0.25:
        return _verdict("pixels", "warn", f"difference-image centroid offset {off:.0f}\" +- {off_err:.0f}\" from the target", **nums), panels
    close = [n for n in stars[1:] if (n.get("sep") or 999) < 0.5 * PIXEL_ARCSEC]
    note = f"; {len(close)} Gaia star(s) within 10\" are unresolved by TESS" if close else ""
    return _verdict("pixels", "pass", f"difference image centred on the target (SNR {snr:.1f}; offset {off:.0f}\" +- "
                    f"{off_err:.0f}\"){note}", **nums), panels


def pixel_offset_rule(pv):
    """A difference-image centroid more than a pixel from the target, at > 5 sigma, means
    the dip is not on the target, even when no Gaia star in the cutout fits better (the
    source can be off the cutout's edge, or a star missing from the neighbour list)."""
    off, err = pv.get("centroid_offset_arcsec"), pv.get("centroid_offset_err_arcsec")
    if off is None or err is None or not (np.isfinite(off) and np.isfinite(err)):
        return pv
    # A neighbour closer than half a pixel can't be *excluded*, but the data can still point
    # at it: the PSF fit prefers it clearly and the centroid has moved off the target.
    if (pv["verdict"] == "pass" and not pv.get("best_is_target", True) and (pv.get("dchi2_target_minus_best") or 0) > 25
            and off > 3 * err):
        return dict(pv, verdict="warn", reason=f"the difference image points at Gaia DR3 {pv.get('best_source')} "
                    f"({pv.get('best_sep_arcsec', 0):.0f}\" away, G={pv.get('best_g') or float('nan'):.1f}) rather than the target: "
                    f"centroid {off:.1f}\" +- {err:.1f}\" off, dchi2 {pv['dchi2_target_minus_best']:.0f}. Too close for TESS to "
                    "be sure; ground-based photometry can tell")
    if pv["verdict"] != "warn":
        return pv
    r, re_ = pv.get("target_dim_ratio"), pv.get("target_dim_ratio_err")
    if r is not None and re_ is not None and np.isfinite(r) and np.isfinite(re_) and r > 0.5 and r > 3 * re_:
        return pv                     # the target itself dims as expected: not off-target
    if off > PIXEL_ARCSEC and off > 5 * err and (pv.get("free_snr") is None or pv.get("free_snr") >= 6):
        pv = dict(pv, verdict="fail", reason=f"difference-image centroid {off:.0f}\" +- {err:.0f}\" from the target: "
                  "the dip is on another star (none of the Gaia stars in the cutout fits it; the source may be "
                  "off the cutout's edge)")
    return pv


def pixels_vs_lightcurve(pv, events, snr_lc):
    """A real transit on the target shows up in the difference image with roughly the
    light curve's SNR (scaled to the transits in the sectors used, and somewhat lower: a
    PSF fit to a cutout is cruder than the pipelines' photometry). Much less than that
    means the dip isn't where the light curve says it is."""
    if pv["verdict"] not in ("n/a", "pass") or not events or not snr_lc or pv.get("diff_snr") is None:
        return pv
    used = set(pv.get("sectors") or [])
    w_all = sum(1 / r["err"] ** 2 for r in events)
    w_used = sum(1 / r["err"] ** 2 for r in events if r["sector"] in used)
    expected = float(snr_lc * np.sqrt(w_used / w_all)) if w_all > 0 else np.nan
    pv = dict(pv, expected_diff_snr=expected)
    if np.isfinite(expected) and expected >= 10 and pv["diff_snr"] < 0.3 * expected:
        pv["verdict"] = "warn"
        pv["reason"] = (f"the dip barely shows in the pixels: difference-image SNR {pv['diff_snr']:.1f} where the light "
                        f"curve implies ~{expected:.0f}. A systematic in the light-curve pipeline, or the source is "
                        f"outside the cutout")
    return pv


def inject_model(t, inj):
    """Relative flux of an injected transit (limb-darkened model) at times t (BTJD).
    inj: {period, t0_btjd, p (Rp/R*), a (a/R*), b}."""
    return transit_model(np.asarray(t, float), inj["t0_btjd"], inj["period"], inj["p"], inj["a"], inj["b"])


def mirror_cube(cube, q):
    """Each pixel's time series mirrored about its median over good frames (see mirror)."""
    good = (q == 0) & np.all(np.isfinite(cube), axis=(1, 2))
    if good.sum() < 10:
        return cube
    return 2.0 * np.median(cube[good], axis=0)[None, :, :] - cube


def _inject_cube(cube, cube_t, q, wcs, ra, dec, gaia_target, inj, neighbours=None):
    """Put an injected on-target transit into a TESScut cube: each frame loses the target's
    own light (its PSF times its flux) times the dip. With inj["host"] (a neighbour: ra, dec,
    pmra, pmdec), the same amount of light is taken from the *neighbour's* PSF instead: a
    nearby eclipsing binary making the same light-curve dip (halo/injectvet.py, kind "neb").

    The target's flux, the PSF width and the WCS shift come from the same joint forced-PSF
    fit the deblending uses (halo/deblend.py), so injection and measurement agree. A
    target-only fit (before 2026-10-18) was pulled to its bounds by neighbours in crowded
    fields: in 2 of 5 cutouts checked the target's flux came out negative and injected
    transits *added* light; a first joint fit still put it ~60x too low. Injection-vetting
    runs before inject-vet-v6 carry this flaw in their pixel-level tests."""
    from .deblend import _stars, deblend_sector
    good = (q == 0) & np.all(np.isfinite(cube), axis=(1, 2))
    if good.sum() < 50:
        return cube
    g_t = gaia_target.get("g") if gaia_target.get("g") is not None else 12.0
    stars = _stars(ra, dec, gaia_target, neighbours or [])
    res = deblend_sector(cube_t, cube, q, wcs, stars, g_t)
    if res is None:
        return cube
    t, amps, chosen, x, y, sigma, merged = res
    amp = float(np.median(amps[:, 0]))              # the target's flux in PSF units
    if not amp > 0:
        return cube
    ny, nx = cube.shape[1:]
    host = inj.get("host")
    if host:
        pm = lambda v: float(v) if v is not None and np.isfinite(v) else 0.0
        sh = {k: np.array([v], float) for k, v in (("ra", host["ra"]), ("dec", host["dec"]),
                                                     ("pmra", pm(host.get("pmra"))), ("pmdec", pm(host.get("pmdec"))))}
        hx, hy = star_pixels(wcs, sh, epoch_year(np.nanmedian(cube_t)))
        # same WCS shift as the target's fitted position
        st0 = {k: np.array([v], float) for k, v in (("ra", ra), ("dec", dec), ("pmra", pm(gaia_target.get("pmra"))),
                                                      ("pmdec", pm(gaia_target.get("pmdec"))))}
        tx, ty = star_pixels(wcs, st0, epoch_year(np.nanmedian(cube_t)))
        px, py = hx[0] + (x[0] - tx[0]), hy[0] + (y[0] - ty[0])
    else:
        px, py = x[0], y[0]
    psf = _psf(nx, ny, px, py, sigma)
    dip = 1 - inject_model(np.nan_to_num(cube_t), inj)          # fractional loss per frame
    return cube - dip[:, None, None] * amp * psf[None, :, :]


def pixel_figure(tic, panels, verdict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(panels)
    fig, axes = plt.subplots(2, n, figsize=(3.2 * n + 0.4, 6.6), squeeze=False, constrained_layout=True)
    for j, p in enumerate(panels):
        for i, (img, title) in enumerate(((p["direct"], f"S{p['sector']} direct"), (p["diff"], f"S{p['sector']} out − in"))):
            ax = axes[i, j]
            v = np.nanpercentile(np.abs(img), 99) if i else None
            ax.imshow(img, origin="lower", cmap="viridis" if i == 0 else "RdBu_r",
                      vmin=None if i == 0 else -v, vmax=None if i == 0 else v)
            g = np.nan_to_num(p["g"], nan=20)
            ms = np.clip(17 - g, 1.0, 9.0) * 2.2
            ax.scatter(p["xs"][1:], p["ys"][1:], s=ms[1:] ** 2, facecolors="none", edgecolors="w", lw=0.8)
            ax.plot(p["xs"][0], p["ys"][0], "+", color="#00e5ff", ms=12, mew=2)
            if i and np.isfinite(p["free"][0]):
                ax.plot(p["free"][0], p["free"][1], "x", color="#ff3b3b", ms=10, mew=2)
            ax.set_xlim(-0.5, img.shape[1] - 0.5)
            ax.set_ylim(-0.5, img.shape[0] - 0.5)
            ax.set_title(title, fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
    fig.suptitle(f"TIC {tic}: cyan + target, circles Gaia neighbours (size ~ brightness), red x difference-image centroid\n"
                 f"{verdict['verdict'].upper()}: {verdict['reason']}", fontsize=8.5)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=90)
    plt.close(fig)
    return buf.getvalue()


def events_figure(tic, lc, events, period, t0, dur, shape):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), constrained_layout=True)
    ax = axes[0]
    if events:
        e = np.array([r["epoch"] for r in events])
        d = np.array([r["depth"] for r in events]) * 1e6
        s = np.array([r["err"] for r in events]) * 1e6
        near = np.array([r["gap_dist_d"] < max(dur, 0.1) or r["coverage"] < 0.5 for r in events])
        ax.errorbar(e[~near], d[~near], s[~near], fmt="o", ms=4, color="#2a6fdb", label="clean")
        ax.errorbar(e[near], d[near], s[near], fmt="o", ms=4, color="#d68a45", label="next to a gap")
        w = 1 / s**2
        ax.axhline(np.sum(w * d) / w.sum(), color="#1d2330", lw=0.8)
        ax.axhline(0, color="#9aa3b5", lw=0.6, ls=":")
        ax.legend(fontsize=7)
    ax.set_xlabel("transit number")
    ax.set_ylabel("depth (ppm)")
    ax.set_title("individual transits", fontsize=9)
    ax = axes[1]
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 2.5 * dur
    hrs = x[z] * 24
    ax.plot(hrs, lc["y"][z] * 1e6, ".", ms=1.2, color="#9aa3b5")
    if z.sum() > 40:
        edges = np.linspace(hrs.min(), hrs.max(), 61)
        i = np.clip(np.digitize(hrs, edges) - 1, 0, 59)
        c = np.bincount(i, minlength=60)
        m = np.bincount(i, weights=lc["y"][z] * 1e6, minlength=60) / np.maximum(c, 1)
        ax.plot(0.5 * (edges[1:] + edges[:-1])[c > 0], m[c > 0], "o", ms=3, color="#1d2330")
    if shape.get("t14_days"):
        xx = np.linspace(hrs.min(), hrs.max(), 400)
        ax.plot(xx, trapezoid(xx / 24, shape["depth"], shape["t14_days"], shape["ingress_frac"]) * 1e6, color="#d64545", lw=1)
    ax.set_xlabel("hours from mid-transit")
    ax.set_title(f"trapezoid fit: ingress {100 * (shape.get('ingress_frac') or 0):.0f}% of duration", fontsize=9)
    fig.suptitle(f"TIC {tic}  P={period:.5f} d", fontsize=9)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=90)
    plt.close(fig)
    return buf.getvalue()


# ---------------------------------------------------------------- catalogue-based tests

def neighbour_test(neighbours, g_target, depth, contratio, cfg: VetTaskConfig):
    """Returns verdict "resolved" when only neighbours >= 10" away could mimic the signal;
    ``settle_neighbours`` turns that into pass/warn once the pixel test has run."""
    neighbours = [n for n in neighbours if n.get("sep", 0) <= 126.0]     # 6 pixels
    """Which Gaia neighbours could produce the observed depth if they were eclipsing
    binaries? A neighbour's light reaches the aperture with a weight that falls with
    distance (Gaussian PSF of ~1 pixel, aperture ~2 pixels); its eclipse would have to be
    depth * (total flux) / (its flux in the aperture) deep."""
    if not neighbours:
        return _verdict("neighbours", "pass", "no Gaia neighbours within 6 pixels (126\")", n_neighbours=0, n_can_mimic=0, can_mimic=[])
    f_t = 1.0
    rows = []
    # (A star Gaia doesn't resolve from the target is not in the list; RUWE flags those.)
    for n in neighbours:
        if n.get("g") is None or not np.isfinite(n["g"]):
            continue
        f = 10 ** (-0.4 * (n["g"] - g_target))
        r = n["sep"] / PIXEL_ARCSEC
        weight = 1.0 if r < 2 else float(np.exp(-((r - 2) ** 2) / (2 * 1.0**2)))
        rows.append({"source_id": str(n["source_id"]), "sep_arcsec": float(n["sep"]), "g": float(n["g"]),
                     "flux_ratio": f, "weight": weight})
    total = f_t + sum(r["flux_ratio"] * r["weight"] for r in rows)
    mimic = []
    for r in rows:
        if r["weight"] <= 0:
            continue
        need = depth * total / (r["flux_ratio"] * r["weight"])
        r["eclipse_depth_needed"] = float(need)
        if need < cfg.max_eclipse_depth:
            mimic.append(r)
    mimic.sort(key=lambda r: r["eclipse_depth_needed"])
    unresolved = [r for r in mimic if r["sep_arcsec"] < UNRESOLVED_ARCSEC]
    nums = dict(n_neighbours=len(rows), n_can_mimic=len(mimic), n_unresolved=len(unresolved),
                can_mimic=(unresolved + [r for r in mimic if r not in unresolved])[:6], dilution=float(1 / total),
                tic_contratio=contratio)
    if not mimic:
        return _verdict("neighbours", "pass", f"no neighbour is bright enough to make a {depth * 1e6:.0f} ppm dip "
                        f"(would need > {100 * cfg.max_eclipse_depth:.0f}% eclipses)", **nums)
    if unresolved:
        b = unresolved[0]
        return _verdict("neighbours", "warn", f"{len(unresolved)} neighbour(s) within {UNRESOLVED_ARCSEC:.0f}\" (unresolved by "
                        f"TESS) could mimic it: G={b['g']:.1f} at {b['sep_arcsec']:.0f}\" needs {100 * b['eclipse_depth_needed']:.1f}% "
                        f"eclipses. Only ground-based photometry can clear it.", **nums)
    b = mimic[0]
    return _verdict("neighbours", "resolved", f"{len(mimic)} neighbour(s) 10\"+ away could mimic it (most capable: G={b['g']:.1f} "
                    f"at {b['sep_arcsec']:.0f}\", {100 * b['eclipse_depth_needed']:.1f}% eclipses); the pixel test decides", **nums)


def settle_neighbours(nt, pt):
    """The neighbours test needs the pixel test: resolved neighbours that could mimic the
    signal are cleared by a pixel test that puts the source on the target (pass), and left
    open when the pixel test couldn't locate the source (warn)."""
    if nt["verdict"] != "resolved":
        return nt
    nt = dict(nt)
    if pt["verdict"] == "pass":
        nt["verdict"] = "pass"
        nt["reason"] += ": it puts the source on the target"
    elif pt["verdict"] == "fail":
        nt["verdict"] = "pass"
        nt["reason"] += ": it puts the source on a neighbour (see pixels)"
    else:
        nt["verdict"] = "warn"
        nt["reason"] += f", but it was {pt['verdict']}"
    return nt


SATURATION_G = 9.0


def settle_centroid(tests, pt):
    """The SPOC centroid offset assumes the target dominates the aperture; in a crowded one,
    a dip on the target also moves the centroid by ~depth x (target - light centre), which
    reads as "source 10-40" away". The pixel test fits every Gaia star in the cutout, so
    when it puts the dip on the target, a centroid fail becomes a warning (calib-vet-v3:
    6 confirmed planets saved, no false positive lost)."""
    out = []
    for t in tests:
        if t["test"] == "centroid" and t["verdict"] == "fail" and pt["verdict"] in ("pass", "warn") \
                and pt.get("best_is_target", True):
            t = {**t, "verdict": "warn", "reason": t["reason"] + "; but the pixel test puts the dip on the target "
                 "(a crowded aperture moves the centroid)"}
        out.append(t)
    return out


def saturation_rule(pt, g):
    """Bleed columns of saturated stars (G < ~9) shift the difference-image centroid; a pixel
    fail on such a star is a warning (calib-vet-v3: 1 planet saved, no false positive lost)."""
    if pt["verdict"] == "fail" and g is not None and np.isfinite(g) and g < SATURATION_G:
        return {**pt, "verdict": "warn", "reason": pt["reason"] + f"; but the star is saturated (G = {g:.1f}), "
                "which distorts difference images"}
    return pt


def gaia_rv_test(g, period, mstar):
    """Gaia DR3 binarity indicators for the target."""
    if not g:
        return _verdict("gaia_rv", "n/a", "no Gaia DR3 information")
    ruwe = g.get("ruwe")
    p = g.get("rv_chisq_pvalue")
    gof = g.get("rv_renormalised_gof")
    ntr = g.get("rv_nb_transits") or 0
    rv_err = g.get("radial_velocity_error")
    nums = {k: g.get(k) for k in ("ruwe", "rv_chisq_pvalue", "rv_renormalised_gof", "rv_nb_transits", "rv_amplitude_robust",
                                  "radial_velocity_error", "ipd_frac_multi_peak", "non_single_star")}
    # Epoch RV precision from the combined error (median of N epochs: err = sigma*sqrt(pi/2N)).
    m2 = np.nan
    if rv_err and ntr and np.isfinite(rv_err) and ntr >= 2 and mstar and np.isfinite(mstar):
        sig_epoch = rv_err * np.sqrt(2 * ntr / np.pi)
        k_max = 3.0 * sig_epoch / np.sqrt(ntr / 2.0) * 1e3      # m/s; ~3-sigma for a sinusoid
        m2 = k_max * (period * 86400 / (2 * np.pi * G_SI)) ** (1 / 3) * (mstar * MSUN_KG) ** (2 / 3) / MJUP_KG
    nums["companion_mass_limit_mjup"] = m2
    # p < 0.01 and gof > 4 (Katz et al. 2023) detects RV *variability*; that alone failed 10 of
    # 299 confirmed planets (calib-vet-v6, gof 5-9: activity, rotation, wide companions; a planet
    # orbiting one star of a binary is still a planet). Their variable false positives mostly
    # sit at gof 9-32: fail above GAIA_RV_GOF_FAIL (1/299 planets, 49/344 false positives), warn below.
    variable = p is not None and np.isfinite(p) and p < 0.01 and gof is not None and gof > 4 and ntr >= 10
    if variable and gof > GAIA_RV_GOF_FAIL:
        return _verdict("gaia_rv", "fail", f"Gaia RVs vary strongly (p={p:.1e}, gof {gof:.1f}, {ntr} epochs): spectroscopic binary", **nums)
    if variable:
        return _verdict("gaia_rv", "warn", f"Gaia RVs vary (p={p:.1e}, gof {gof:.1f}, {ntr} epochs): a companion or "
                        "activity; not enough on its own to reject", **nums)
    if ruwe is not None and np.isfinite(ruwe) and ruwe > 1.4:
        return _verdict("gaia_rv", "warn", f"RUWE {ruwe:.2f} > 1.4: likely an unresolved companion (blend risk)", **nums)
    lim = f"; companions above ~{m2:.0f} M_J at this period ruled out (approx.)" if np.isfinite(m2) else ""
    return _verdict("gaia_rv", "pass", f"RUWE {ruwe:.2f}, no RV variability detected{lim}" if ruwe else f"no RV variability detected{lim}", **nums)


def _deblend(tic, gaia, star, g_t, nb, order, P, t0, dur, depth, cfg, ctx, inj, inv=False):
    """Deblended per-star light curves (halo/deblend.py) from the cutouts the pixel test cached."""
    from astropy.io import fits
    from astropy.wcs import WCS

    from .deblend import deblend_test
    ra, dec = gaia.get("ra", star.get("ra")), gaia.get("dec", star.get("dec"))
    target = {"source_id": star.get("source_id"), "pmra": gaia.get("pmra"), "pmdec": gaia.get("pmdec"), "g": g_t}
    cubes = []
    try:
        for sector in order[:cfg.max_pixel_sectors]:
            path = ctx.cache_dir / "tesscut" / f"tic{tic}_s{sector:03d}_{cfg.cutout_size}.fits"
            if not path.exists():
                continue
            with fits.open(path, memmap=False) as h:
                d = h[1].data
                ct, cube, q, wcs = (np.asarray(d["TIME"], float), np.asarray(d["FLUX"], float),
                                    np.asarray(d["QUALITY"]), WCS(h[2].header))
            if inj:
                cube = _inject_cube(cube, ct, q, wcs, ra, dec, target, inj, nb)
            if inv:
                cube = mirror_cube(cube, q)
            cubes.append((int(sector), ct, cube, q, wcs))
        v, rows = deblend_test(tic, ra, dec, target, nb, cubes, P, t0, dur, depth)
    except Exception as e:          # a new test must never sink the whole vetting task
        return _verdict("deblend", "n/a", f"deblending failed: {type(e).__name__}: {str(e)[:80]}")
    return v


def combine(tests):
    v = [t["verdict"] for t in tests]
    if "fail" in v:
        return "fail"
    if "warn" in v:
        return "warn"
    return "pass"


# ---------------------------------------------------------------- task handler

def mirror(x):
    """A series mirrored about its median: dips become brightenings and vice versa. Vetting
    with payload["invert"] applies it to everything a test reads (light curves, aperture
    fluxes, centroids, other products, pixel cubes), so the inverted light curves' search
    signals go through exactly the vetting real ones do: the null test's vetter
    effectiveness E (Thompson et al. 2018, Kepler DR25)."""
    x = np.asarray(x, float)
    return 2.0 * np.nanmedian(x) - x


def tess_vet(payload, ctx):
    """payload: {"star": search payload star + gaia fields, "cand": {period, t0_btjd, duration,
    depth, snr}, "gaia": {...}, "neighbours": [...]}"""
    import pandas as pd
    import pyarrow as pa

    from ..cluster.tasks import TaskResult
    from . import tess
    cfg = VetTaskConfig(**{k: v for k, v in (ctx.job_config or {}).items() if k in VetTaskConfig.__dataclass_fields__})
    star, cand = payload["star"], payload["cand"]
    tic = int(star["tic"])
    P, t0, dur, depth = float(cand["period"]), float(cand["t0_btjd"]), float(cand["duration"]), float(cand["depth"])
    inj = payload.get("inject")            # injection-recovery of the vetting (see inject_model)
    inv = bool(payload.get("invert"))      # null test: vet a signal found in the inverted light curve
    sectors, extras = [], []
    tess.prefetch(star["sectors"], ctx.cache_dir)          # parallel; the loop below hits the cache
    for s in star["sectors"]:
        path = tess.download(s["uri"], ctx.cache_dir)
        t, f, e = tess.read_lightcurve(path, s["provenance"])
        if inj:
            f = f * inject_model(t, inj)
        if inv:
            f = mirror(f)
        sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
        try:
            ex = read_extra(path, s["provenance"])
            if inv:
                for k in ex:
                    if k != "t":
                        ex[k] = mirror(ex[k])
            if inj:
                m = inject_model(ex["t"], inj)
                for k in ("sml", "mid", "lag"):          # an on-target dip: same fraction in every aperture
                    if k in ex:
                        ex[k] = ex[k] * m
            extras.append(ex)
        except Exception:
            pass
    lc = prepare(sectors, cfg, ephem=(P, t0, dur))
    tests = []
    files = {}
    if lc is None:
        tests.append(_verdict("events", "n/a", "no usable light curve"))
        events, shape = [], {}
    else:
        events = event_table(lc, P, t0, dur)
        v, _ = test_events(events, depth, dur)
        tests.append(v)
        tests.append(test_halves(events))
        shape = test_shape(lc, P, t0, dur)
        tests.append(shape)
        files[f"tic{tic}_events.png"] = events_figure(tic, lc, events, P, t0, dur, shape)
    tests.append(test_aperture(extras, P, t0, dur, cfg.window_days))
    tests.append(test_centroid(extras, P, t0, dur, depth))
    if lc is not None:
        tests.append(test_detrending(sectors, P, t0, dur))
        tests.append(test_products(tic, star["sectors"], P, t0, dur, events, ctx.cache_dir, cfg.window_days, log=ctx.log,
                                   invert=inv))
    gaia = payload.get("gaia") or {}
    nb = payload.get("neighbours") or []
    g_t = gaia.get("g")
    nt = neighbour_test(nb, g_t if g_t is not None else 12.0, depth, star.get("contratio"), cfg)
    tests.append(gaia_rv_test(gaia, P, star.get("mass")))
    if lc is not None:
        # Stellar radius/mass: Gaia FLAME where available (metal-poor stars), else the TIC's.
        def fin(x):
            return x is not None and isinstance(x, (int, float)) and np.isfinite(x) and x > 0
        rstar = gaia.get("radius_flame") if fin(gaia.get("radius_flame")) else star.get("rad")
        mstar = gaia.get("mass_flame") if fin(gaia.get("mass_flame")) else star.get("mass")
        teff = star.get("Teff") if fin(star.get("Teff")) else gaia.get("teff_gspphot")
        try:
            fit = fit_transit(lc, P, t0, dur, teff)
        except Exception:
            fit = None
        cons = None
        if fit is not None and fin(rstar) and fin(mstar):
            try:
                cons = density_consistency(lc, P, t0, dur, teff, 1.41 * mstar / rstar**3, fit)
            except Exception:
                cons = None
        phys = test_physics(fit, rstar if fin(rstar) else None, mstar if fin(mstar) else None, depth, nt.get("dilution"), P,
                            consistency=cons)
        phys["stellar_params"] = "Gaia FLAME" if fin(gaia.get("radius_flame")) else "TIC"
        tests.append(phys)
        tests.append(test_timing(lc, P, t0, dur))
        ev_t = next((x for x in tests if x["test"] == "events"), {})
        tests.append(test_single_event(events, ev_t.get("snr_events")))
        # Centred on the fitted mid-time: a few minutes' epoch error makes a deep, symmetric
        # transit look lopsided (TOI-6342.01: 3.6 min off, 9 sigma "asymmetric").
        tests.append(test_asymmetry(lc, P, fit["t0"] if fit else t0, dur, depth))
        tests.append(test_model_fit(lc, P, t0, dur, fit, len(events)))
    # Difference images for the sectors with the most transits.
    counts = {}
    for r in events:
        counts[r["sector"]] = counts.get(r["sector"], 0) + 1
    order = sorted(counts, key=lambda s: -counts[s])
    try:
        pv, panels = pixel_test(tic, gaia.get("ra", star.get("ra")), gaia.get("dec", star.get("dec")),
                                {"source_id": star.get("source_id"), "pmra": gaia.get("pmra"), "pmdec": gaia.get("pmdec"),
                                 "g": g_t}, nb, order, P, t0, dur, depth, cfg, ctx.cache_dir, ctx.log, inject=inj, invert=inv)
    except TesscutUnavailable:
        raise
    except Exception as e:
        pv, panels = _verdict("pixels", "n/a", f"pixel analysis failed: {type(e).__name__}: {str(e)[:80]}"), []
    pv = saturation_rule(pixel_offset_rule(pixels_vs_lightcurve(pv, events, cand.get("snr"))), g_t)
    tests = settle_centroid(tests, pv)
    tests.append(pv)
    tests.append(settle_neighbours(nt, pv))
    tests.append(_deblend(tic, gaia, star, g_t, nb, order, P, t0, dur, depth, cfg, ctx, inj, inv))
    if panels:
        files[f"tic{tic}_pixels.png"] = pixel_figure(tic, panels, pv)
    verdict = combine(tests)
    report = {"tic": tic, "source_id": str(star.get("source_id")), "verdict": verdict, "tests": tests,
              "events": events, "cand": cand, "files": sorted(files)}
    row = {"object_id": tic, "verdict": verdict, "report": _json(report)}
    for t in tests:
        row[f"{t['test']}_verdict"] = t["verdict"]
    table = pa.Table.from_pandas(pd.DataFrame([row]), preserve_index=False)
    result = {"object_id": tic, "disposition": verdict, "snr": cand.get("snr"), "period": P, "depth": depth,
              "duration": dur, "flags": ",".join(f"{t['test']}:{t['verdict']}" for t in tests),
              "extra": {"report": _finite(report)}, "plot": f"tic{tic}_pixels.png" if panels else (f"tic{tic}_events.png" if files else None)}
    return TaskResult(table=table, results=[result], files=files, summary={"n_objects": 1, "verdict": verdict})


def _json(x):
    import json
    return json.dumps(_finite(x), default=lambda o: o.tolist() if isinstance(o, np.ndarray) else str(o))


def _finite(x):
    if isinstance(x, dict):
        return {k: _finite(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x



# ---------------------------------------------------------------- transit physics (step 3)

def _occulted_flux_loop(z, p, u1, u2, nr):
    """The same annulus integration as occulted_flux, as plain loops (compiled by numba)."""
    n = z.shape[0]
    out = np.empty(n)
    dr = 1.0 / nr
    total = 0.0
    for j in range(nr):
        r = (j + 0.5) / nr
        mu = np.sqrt(1 - r * r)
        total += (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * 2 * np.pi * r * dr
    for i in range(n):
        zi = z[i]
        blocked = 0.0
        for j in range(nr):
            r = (j + 0.5) / nr
            if zi >= p + r:
                continue
            if zi <= abs(p - r):
                if p > r:
                    ang = np.pi
                else:
                    continue
            else:
                c = (r * r + zi * zi - p * p) / (2 * r * max(zi, 1e-12))
                ang = np.arccos(min(1.0, max(-1.0, c)))
            mu = np.sqrt(1 - r * r)
            blocked += (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * 2 * ang * r * dr
        out[i] = 1 - blocked / total
    return out


try:        # ~5x faster than the array version, which was ~45% of a vetting task's compute
    from numba import njit
    _occulted_flux_fast = njit(cache=True)(_occulted_flux_loop)
except Exception:          # numba missing or failing: the array version below
    _occulted_flux_fast = None


def occulted_flux(z, p, u1=0.4, u2=0.25, nr=300):
    """Relative flux of a quadratically limb-darkened star occulted by a dark disk of radius
    p (stellar radii) at projected separation z, by direct integration over the stellar
    disk in annuli (accurate to ~1e-4 for nr=300; avoids a compiled dependency)."""
    z = np.atleast_1d(np.asarray(z, float))
    if _occulted_flux_fast is not None:
        return _occulted_flux_fast(z, float(p), float(u1), float(u2), int(nr))
    r = (np.arange(nr) + 0.5) / nr                          # annulus mid-radii
    dr = 1.0 / nr
    mu = np.sqrt(1 - r**2)
    I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
    total = np.sum(I * 2 * np.pi * r * dr)
    zz = z[:, None]
    # arc length of the annulus r inside the occulting disk
    with np.errstate(invalid="ignore", divide="ignore"):
        c = (r[None, :] ** 2 + zz**2 - p**2) / (2 * r[None, :] * np.maximum(zz, 1e-12))
    ang = np.where(zz <= np.abs(p - r[None, :]),
                   np.where(p > r[None, :], np.pi, 0.0),       # annulus fully inside / outside
                   np.arccos(np.clip(c, -1, 1)))
    ang = np.where(zz >= p + r[None, :], 0.0, ang)
    blocked = np.sum(I[None, :] * 2 * ang * r[None, :] * dr, axis=1)
    return 1 - blocked / total


def transit_model(t, t0, period, p, a, b, u1=0.4, u2=0.25):
    """Circular-orbit transit light curve (relative flux) at times t."""
    ph = 2 * np.pi * (((t - t0) / period + 0.5) % 1.0 - 0.5)
    inc = np.arccos(np.clip(b / a, -1, 1))
    x = a * np.sin(ph)
    y = a * np.cos(ph) * np.cos(inc)
    z = np.hypot(x, y)
    z = np.where(np.cos(ph) > 0, z, 10.0)                    # behind the star: no transit
    out = np.ones_like(t)
    near = z < 1 + p
    if near.any():
        out[near] = occulted_flux(z[near], p, u1, u2)
    return out


def limb_darkening(teff, logg=4.4):
    """Rough quadratic TESS-band limb darkening by temperature (Claret 2017 trend for dwarfs)."""
    if teff is None or not np.isfinite(teff):
        return 0.40, 0.25
    t = np.clip(teff, 3500, 7000)
    u1 = float(np.interp(t, [3500, 4500, 5500, 6500, 7000], [0.20, 0.42, 0.40, 0.30, 0.26]))
    u2 = float(np.interp(t, [3500, 4500, 5500, 6500, 7000], [0.40, 0.25, 0.22, 0.27, 0.29]))
    return u1, u2


def fit_transit(lc, period, t0, dur, teff=None):
    """Least-squares limb-darkened fit near transit. Returns dict with p (Rp/R*), a (a/R*), b,
    t0, their errors, chi2 and the stellar density implied by the transit (g/cm^3)."""
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 3 * dur
    t, y, e = lc["t"][z], lc["y"][z], lc["e"][z]
    if len(t) < 30:
        return None
    # Average the model over each exposure (10-min bins, 30-min FFIs): an unsmeared model
    # fitted to smeared ingress/egress gives too long a transit and too low a stellar
    # density (10 confirmed planets failed the density test that way, calib-vet-v3).
    texp = lc["texp"][z] if "texp" in lc else np.zeros(len(t))
    nsub = 7
    sub = ((np.arange(nsub) + 0.5) / nsub - 0.5)
    tt = (t[:, None] + sub[None, :] * texp[:, None]).ravel()

    def model(tt0, p, a, b):
        return transit_model(tt, tt0, period, p, a, b, u1, u2).reshape(len(t), nsub).mean(axis=1)
    u1, u2 = limb_darkening(teff)
    depth0 = max(-np.median(y[np.abs(x[z]) < 0.3 * dur]), 1e-4)
    p0 = np.sqrt(depth0)
    a0 = max(period / (np.pi * dur) * np.sqrt((1 + p0) ** 2 - 0.25), 1.5)

    def resid(q):
        tt0, p, la, b, off = q
        return (y - (model(tt0, p, np.exp(la), b) - 1 + off)) / e
    lo = [t0 - 0.5 * dur, 0.003, np.log(1.05), 0.0, -0.01]
    hi = [t0 + 0.5 * dur, 0.9, np.log(300.0), 1.5, 0.01]
    best = None
    for b0 in (0.1, 0.5, 0.85):
        q0 = [t0, min(p0, 0.85), np.log(a0), b0, 0.0]
        try:
            r = optimize.least_squares(resid, q0, bounds=(lo, hi), x_scale=[dur / 10, 0.01, 0.1, 0.1, 1e-4])
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return None
    J = best.jac
    try:
        cov = np.linalg.pinv(J.T @ J) * max(2 * best.cost / max(len(t) - 5, 1), 1.0)
        err = np.sqrt(np.abs(np.diag(cov)))
    except Exception:
        err = np.full(5, np.nan)
    tt0, p, la, b, _ = best.x
    a = float(np.exp(la))
    G = 6.674e-8
    rho = 3 * np.pi * a**3 / (G * (period * 86400) ** 2)       # g/cm^3, circular orbit
    rho_err = rho * 3 * err[2]
    return {"p": float(p), "p_err": float(err[1]), "a": a, "a_err": float(a * err[2]), "b": float(b), "b_err": float(err[3]),
            "t0": float(tt0), "rho_fit": float(rho), "rho_fit_err": float(rho_err), "u1": u1, "u2": u2,
            "chi2": float(2 * best.cost), "n": int(len(t))}


GAIA_RV_GOF_FAIL = 10.0
RHO_TOLERANCE = 5.0      # stellar density allowed within this factor: e <~ 0.6 and ~50% mass errors (FLAME's
                         # solar-metallicity masses run ~1.5x high for halo stars)
RHO_DCHI2_FAIL = 25.0    # ~5 sigma, after scaling by the fit's chi2/dof


def density_consistency(lc, period, t0, dur, teff, rho_star, fit, tol=RHO_TOLERANCE):
    """How much worse the transit fits when a/R* is held to what the star allows (density
    within ``tol`` either way, circular orbit) than in the free fit: (dchi2 scaled by the free
    fit's chi2/dof, a/R* of the constrained fit). Asks "is there any transit across *this*
    star that fits?" instead of comparing point estimates: the free fit's density is
    degenerate with b, and a point-estimate rule (ratio < 0.1 or > 10) rejected 15
    confirmed planets in calib-vet-v6 on its own."""
    if fit is None or not (rho_star and np.isfinite(rho_star) and rho_star > 0):
        return np.nan, np.nan
    G = 6.674e-8
    a_star = (G * rho_star * (period * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    a_lo, a_hi = a_star * tol ** (-1 / 3), a_star * tol ** (1 / 3)
    if a_lo <= fit["a"] <= a_hi:
        return 0.0, fit["a"]
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 3 * dur
    t, y, e = lc["t"][z], lc["y"][z], lc["e"][z]
    texp = lc["texp"][z] if "texp" in lc else np.zeros(len(t))
    nsub = 7
    sub = ((np.arange(nsub) + 0.5) / nsub - 0.5)
    tt = (t[:, None] + sub[None, :] * texp[:, None]).ravel()
    u1, u2 = fit["u1"], fit["u2"]

    def resid(q):
        tt0, p, la, b, off = q
        m = transit_model(tt, tt0, period, p, np.exp(la), b, u1, u2).reshape(len(t), nsub).mean(axis=1)
        return (y - (m - 1 + off)) / e
    lo = [t0 - 0.5 * dur, 0.003, np.log(max(a_lo, 1.01)), 0.0, -0.01]
    hi = [t0 + 0.5 * dur, 0.9, np.log(max(a_hi, 1.02)), 1.5, 0.01]
    best = None
    for b0 in (0.1, 0.5, 0.85, 1.0):
        q0 = [fit["t0"], min(max(fit["p"], 0.004), 0.85), np.clip(np.log(a_star), lo[2], hi[2]), b0, 0.0]
        try:
            r = optimize.least_squares(resid, q0, bounds=(lo, hi), x_scale=[dur / 10, 0.01, 0.1, 0.1, 1e-4])
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return np.nan, np.nan
    scale = max(fit["chi2"] / max(fit["n"] - 5, 1), 1.0)
    return float((2 * best.cost - fit["chi2"]) / scale), float(np.exp(best.x[2]))


def test_physics(fit, rstar, mstar, depth, dilution, period, consistency=None):
    """Transit model vs the star: stellar density from the transit shape vs from the star's
    mass and radius (circular orbits; eccentric ones shift it by factors of ~3 at most for
    e < 0.5), Rp/R*, and the planet radius corrected for neighbours' diluting light."""
    if fit is None:
        return _verdict("physics", "n/a", "transit model fit failed")
    nums = dict(fit)
    if not (rstar and mstar and np.isfinite(rstar) and np.isfinite(mstar)):
        return _verdict("physics", "n/a", "no stellar mass/radius to compare with", **nums)
    rho_star = 1.41 * mstar / rstar**3
    ratio = fit["rho_fit"] / rho_star
    # The light curves (SPOC/TESS-SPOC PDCSAP, TGLC) are already corrected for neighbours'
    # light, so the fitted Rp/R* is the radius; dividing by our neighbour-model dilution
    # again double-counted it (injected 1 R_J planets came out "3 R_J stars", inject-vet-v1).
    # The neighbour-model value is kept as an upper bound, for information.
    dil = dilution if dilution and np.isfinite(dilution) and dilution > 0 else 1.0
    rp_rj = fit["p"] * rstar * 9.731
    nums.update(rho_star=rho_star, rho_ratio=ratio, rp_rjup=rp_rj, rp_rjup_undiluted=rp_rj,
                rp_rjup_if_diluted=rp_rj / np.sqrt(dil), dilution=dil)
    sig = fit["rho_fit_err"] / rho_star if np.isfinite(fit["rho_fit_err"]) else np.inf
    reasons, verdict = [], "pass"
    if fit["b"] + fit["p"] > 1.0 and fit["p"] > 0.2:
        verdict = "warn"
        reasons.append(f"grazing (b + Rp/R* = {fit['b'] + fit['p']:.2f})")
    if rp_rj > 2.2 and fit["p_err"] < 0.3 * fit["p"]:
        verdict = "fail"
        reasons.append(f"companion {rp_rj:.1f} R_J: a star, not a planet")
    if consistency is not None:
        dchi2 = consistency[0]
        nums.update(density_dchi2=dchi2, a_constrained=consistency[1])
        density_fail = np.isfinite(dchi2) and dchi2 > RHO_DCHI2_FAIL
    else:
        density_fail = ((ratio < 0.1 or ratio > 10) and abs(np.log(ratio)) > 2 * sig / max(ratio, 1e-9) + 1e-9
                        and sig < 0.5 * max(ratio, 1))
    if density_fail:
        verdict = "fail"
        extra = (f"; held within {RHO_TOLERANCE:g}x of the star's density it fits worse by dchi2 {consistency[0]:.0f}"
                 if consistency is not None else "")
        reasons.append(f"the transit implies a star {ratio:.2g}x as dense as this one (from the fit: {fit['rho_fit']:.2g} g/cc; "
                       f"star: {rho_star:.2g}){extra}: the eclipse is not on this star, or not a planet")
    elif ratio < 0.33 or ratio > 3:
        if verdict == "pass":
            verdict = "warn"
        reasons.append(f"implied stellar density {ratio:.2g}x the star's (eccentric orbit or blend)")
    if verdict == "pass":
        reasons.append(f"consistent: density ratio {ratio:.2g}, Rp/R* {fit['p']:.3f}, b {fit['b']:.2f}, "
                       f"Rp {rp_rj:.2f} R_J")
    return _verdict("physics", verdict, "; ".join(reasons), **nums)


def test_single_event(events, snr_all):
    """Single-event domination (LEO-Vetter, Kunimoto et al. 2025): with few transits, one
    event carrying most of the SNR is a scattered-light ramp or an outlier, not a transit."""
    if len(events) < 2 or not (snr_all and np.isfinite(snr_all) and snr_all > 0):
        return _verdict("single_event", "n/a", "fewer than 2 transits")
    smax = max(r["snr"] for r in events)
    frac = float(smax / snr_all)
    nums = dict(max_event_snr=float(smax), max_event_frac=frac, n_events=len(events))
    if len(events) <= 10 and frac > 0.8:
        return _verdict("single_event", "fail", f"one transit carries most of the signal (SNR {smax:.1f} of {snr_all:.1f})", **nums)
    if len(events) <= 10 and frac > 0.6:
        return _verdict("single_event", "warn", f"one transit carries {100 * frac:.0f}% of the SNR", **nums)
    return _verdict("single_event", "pass", f"no single transit dominates (largest {100 * frac:.0f}% of the SNR)", **nums)


def test_asymmetry(lc, period, t0, dur, depth):
    """Transit asymmetry (after LEO-Vetter's ASYM): the folded dip's left and right halves,
    mirrored, should agree. Scattered-light ramps and systematics are lopsided."""
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 0.9 * dur
    if z.sum() < 30:
        return _verdict("asymmetry", "n/a", "too few points near transit")
    u, y, w = np.abs(x[z]) / dur, lc["y"][z], 1 / lc["e"][z] ** 2
    left = x[z] < 0
    edges = np.linspace(0, 0.9, 7)
    k = np.digitize(u, edges) - 1
    dif, var = [], []
    for i in range(6):
        a, b = (k == i) & left, (k == i) & ~left
        if a.sum() < 2 or b.sum() < 2:
            continue
        dif.append(np.sum(w[a] * y[a]) / w[a].sum() - np.sum(w[b] * y[b]) / w[b].sum())
        var.append(1 / w[a].sum() + 1 / w[b].sum())
    if len(dif) < 3:
        return _verdict("asymmetry", "n/a", "transit not covered on both sides")
    dif, var = np.array(dif), np.array(var)
    chi2 = float(np.sum(dif**2 / var))
    sig = float(stats.norm.isf(max(stats.chi2.sf(chi2, len(dif)), 1e-300)))
    rel = float(np.max(np.abs(dif)) / max(abs(depth), 1e-6))
    nums = dict(asym_sigma=sig, asym_max_frac=rel, asym_bins=len(dif))
    if sig > 8 and rel > 0.3:
        return _verdict("asymmetry", "fail", f"lopsided dip: the two halves differ by up to {100 * rel:.0f}% of the depth "
                        f"({sig:.0f} sigma): a ramp or systematic, not a transit", **nums)
    if sig > 5 and rel > 0.2:
        return _verdict("asymmetry", "warn", f"somewhat lopsided ({sig:.1f} sigma, {100 * rel:.0f}% of the depth)", **nums)
    return _verdict("asymmetry", "pass", f"symmetric ({sig:.1f} sigma)", **nums)


def test_model_fit(lc, period, t0, dur, fit, n_events):
    """A transit model must beat a straight line (LEO-Vetter's model-fit test): ΔAIC > 60 with
    <= 10 transits, > 30 otherwise, over the data within 3 durations of the transits."""
    if fit is None:
        return _verdict("model_fit", "fail", "the transit model could not be fitted")
    x = (lc["t"] - t0 + 0.5 * period) % period - 0.5 * period
    z = np.abs(x) < 3 * dur
    y, e, xx = lc["y"][z], lc["e"][z], x[z]
    A = np.c_[np.ones_like(xx), xx] / e[:, None]
    coef = np.linalg.lstsq(A, y / e, rcond=None)[0]
    chi2_line = float(np.sum((y / e - A @ coef) ** 2))
    daic = (chi2_line + 2 * 2) - (fit["chi2"] + 2 * 5)
    need = 60 if (n_events or 0) <= 10 else 30
    nums = dict(delta_aic=float(daic), aic_threshold=need)
    if daic < need:
        return _verdict("model_fit", "fail", f"a transit barely beats a straight line (ΔAIC {daic:.0f} < {need})", **nums)
    return _verdict("model_fit", "pass", f"transit model preferred over a line (ΔAIC {daic:.0f})", **nums)


def test_timing(lc, period, t0, dur):
    """Transit times: fit each transit's mid-time (grid search of a box) and compare with
    the linear ephemeris. Real planets keep time (TTVs of minutes); noise and systematics
    stitched into a 'period' scatter by a good fraction of the duration."""
    t, y, e = lc["t"], lc["y"], lc["e"]
    ep = epochs_in(t, period, t0)
    oc, err, epn = [], [], []
    shifts = np.linspace(-0.6 * dur, 0.6 * dur, 49)
    for n in np.unique(ep):
        tc = t0 + n * period
        m = np.abs(t - tc) < 2 * dur
        if m.sum() < 10:
            continue
        tt, yy, ww = t[m], y[m], 1 / e[m] ** 2
        snr = []
        for s in shifts:
            inn = np.abs(tt - tc - s) < dur / 2
            if inn.sum() < 2 or (~inn).sum() < 3:
                snr.append(-np.inf)
                continue
            d = np.sum(ww[~inn] * yy[~inn]) / ww[~inn].sum() - np.sum(ww[inn] * yy[inn]) / ww[inn].sum()
            snr.append(d / np.sqrt(1 / ww[inn].sum() + 1 / ww[~inn].sum()))
        snr = np.array(snr)
        k = int(np.argmax(snr))
        if snr[k] < 4:
            continue
        # A box's best shift wanders within a flat-topped SNR plateau, so its timing error is
        # floored at a few grid steps rather than taken from the SNR alone.
        oc.append(shifts[k])
        err.append(max(dur / (2 * snr[k]), 3 * (shifts[1] - shifts[0])))
        epn.append(int(n))
    if len(oc) < 3:
        return _verdict("timing", "n/a", "fewer than 3 individually detected transits")
    oc, err = np.array(oc), np.array(err)
    chi2 = float(np.sum((oc - np.average(oc, weights=1 / err**2)) ** 2 / err**2))
    dof = len(oc) - 1
    rms = float(np.std(oc))
    nums = dict(n_transits=len(oc), oc_rms_min=rms * 1440, chi2=chi2, dof=dof)
    # Odd vs even transit times (LEO-Vetter's OE_T, Kunimoto et al. 2025): an eccentric EB
    # found at half its period has primary and secondary eclipses at different phases.
    odd = np.array(epn) % 2 == 1
    if odd.sum() >= 2 and (~odd).sum() >= 2:
        w = 1 / err**2
        mo, me = np.average(oc[odd], weights=w[odd]), np.average(oc[~odd], weights=w[~odd])
        so, se = 1 / np.sqrt(w[odd].sum()), 1 / np.sqrt(w[~odd].sum())
        dt, sig = float(mo - me), float(abs(mo - me) / np.hypot(so, se))
        nums.update(oe_dt_min=dt * 1440, oe_sigma=sig)
        if sig > 10 and abs(dt) > 0.1 * dur:
            return _verdict("timing", "fail", f"odd and even transits arrive {abs(dt) * 1440:.0f} min apart ({sig:.0f} sigma): "
                            "an eclipsing binary with an eccentric orbit, at half its period", **nums)
        if sig > 4 and abs(dt) > 0.1 * dur:
            return _verdict("timing", "warn", f"odd and even transits {abs(dt) * 1440:.0f} min apart ({sig:.1f} sigma): "
                            "possibly an eccentric EB at half its period", **nums)
    if rms > 0.25 * dur and stats.chi2.sf(chi2, dof) < 1e-3:
        return _verdict("timing", "fail", f"transit times scatter by {rms * 1440:.0f} min ({100 * rms / dur:.0f}% of the duration): "
                        "not a strictly periodic transit", **nums)
    if rms > 0.15 * dur and stats.chi2.sf(chi2, dof) < 1e-3:
        return _verdict("timing", "warn", f"timing variations ({rms * 1440:.0f} min rms, {100 * rms / dur:.0f}% of the duration)", **nums)
    return _verdict("timing", "pass", f"{len(oc)} transits on schedule ({rms * 1440:.0f} min rms)", **nums)


def reapply(tests):
    """Re-apply rules revised after a vetting job ran to its stored test results, so reports
    (vet_report, calibration, injection) judge old and new jobs alike: deblend culprits must
    be physical (2026-10-19); Gaia RV variability fails only above GAIA_RV_GOF_FAIL (2026-10-19)."""
    from .deblend import recheck
    out = []
    for t in tests:
        if t["test"] == "deblend":
            t = recheck(t)
        elif t["test"] == "gaia_rv" and t["verdict"] == "fail" and "RVs vary" in t.get("reason", ""):
            gof = t.get("rv_renormalised_gof")
            if gof is not None and np.isfinite(gof) and gof <= GAIA_RV_GOF_FAIL:
                t = dict(t, verdict="warn", reason=t["reason"].replace("spectroscopic binary", "a companion or activity; "
                         "not enough on its own to reject"))
        out.append(t)
    return out
