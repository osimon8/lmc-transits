"""Vetting metrics for one detection (exact multi-band box fits).

All fits use the same model as the search (per-band offsets profiled out,
shared depth scaled by per-band factors k_b) but on arbitrary subsets of
points, so odd/even, secondary and per-band depths are directly comparable.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from . import stellar
from .bls import exact_stat

SIDEREAL_DAY = 0.99726957


@dataclass
class VetConfig:
    snr_min: float = 8.0             # detection threshold on sqrt(dchi2); see docs/detection.md
    n_events_min: int = 3
    max_event_frac: float = 0.6      # one epoch carrying more of the signal -> not trusted
    odd_even_sigma_max: float = 3.0
    secondary_snr_max: float = 3.0   # at phase 0.5
    secondary_scan_snr_max: float = 5.0  # anywhere else (eccentric orbits), look-elsewhere
    chromatic_p_min: float = 1e-3
    ellipsoidal_snr_max: float = 4.0
    duration_ratio_max: float = 2.0  # observed / max for a main-sequence host
    rp_max_rjup: float = 2.2
    # Where the hosts are, for the stellar radius from the magnitude (None: the LMC's,
    # stellar.ms_star_from_mag's defaults). omega Cen: 13.67 / 0.27; Sgr dSph: 17.13 / 0.34.
    distance_modulus: float | None = None
    a_r: float | None = None
    depth_max_nomag: float = 0.04
    alias_tol_freq: float = 0.004    # c/d, for the 1-day alias flag
    # Minimum *size* (fraction of the transit depth) for an EB test to fire, on top of its
    # significance threshold. 0 = significance only (right for noisy Rubin data); TESS uses
    # ~0.1: at SNR in the hundreds, percent-level model mismatch is "significant", and real
    # planets can show small secondaries / ellipsoidal signals (e.g. WASP-18 b).
    odd_even_frac_min: float = 0.0
    secondary_frac_min: float = 0.0
    chromatic_frac_min: float = 0.0
    ellipsoidal_frac_min: float = 0.0


def phase(t, period, t0):
    """Phase in [-0.5, 0.5) with transit at 0."""
    ph = (t - t0) / period
    return ph - np.floor(ph + 0.5)


def box_fit(lc, k, in_mask, use=None):
    """Exact shared-depth and per-band-depth fit of a box on the points ``use``.

    Returns depth (positive = dip), its error, dchi2, per-band depths/errors
    (NaN where a band has no in-transit point), n_in, and the free-depth dchi2.
    """
    nb = len(lc.bands)
    use = np.ones(lc.n, bool) if use is None else use
    w, y, band = lc.w[use], lc.y[use], lc.band[use]
    inm = in_mask[use]
    Wb = np.bincount(band, weights=w, minlength=nb)
    Yb = np.bincount(band, weights=w * y, minlength=nb)
    rb = np.bincount(band[inm], weights=w[inm], minlength=nb)
    sb_raw = np.bincount(band[inm], weights=(w * y)[inm], minlength=nb)
    with np.errstate(invalid="ignore", divide="ignore"):
        ybar = np.where(Wb > 0, Yb / Wb, 0.0)
        sb = sb_raw - rb * ybar
        Qb = np.where(Wb > 0, rb * (1 - rb / Wb), 0.0)
        num = np.sum(k * sb)
        den = np.sum(k * k * Qb)
        has = Qb > 0
        depth_b = np.where(has, -sb / Qb, np.nan)
        err_b = np.where(has, 1 / np.sqrt(Qb), np.nan)
    if den <= 0:
        return dict(depth=np.nan, err=np.nan, dchi2=0.0, depth_b=depth_b, err_b=err_b,
                    n_in=int(inm.sum()), dchi2_free=0.0)
    return dict(depth=-num / den, err=1 / np.sqrt(den), dchi2=num * num / den,
                depth_b=depth_b, err_b=err_b, n_in=int(inm.sum()),
                dchi2_free=float(np.nansum(sb[has] ** 2 / Qb[has])))


def _scan_secondary(lc, k, period, t0, duration, primary):
    """Best dip over trial secondary phases outside the primary.

    Returns (snr, phase, depth, max_event_frac); the last is the share of the dip carried by
    its strongest single orbit, so one-off instrumental glitches can be told apart from a
    repeating secondary eclipse.
    """
    step = duration / (2 * period)
    centres = np.arange(0.0, 1.0, step)
    centres = centres[(centres > duration / period) & (centres < 1 - duration / period)]
    if len(centres) == 0:
        return np.nan, np.nan, np.nan, np.nan
    use = ~primary
    ph = phase(lc.t[use], period, t0) % 1.0
    w, y, band = lc.w[use], lc.y[use], lc.band[use]
    nb = len(lc.bands)
    onehot = np.zeros((len(w), nb))
    onehot[np.arange(len(w)), band] = 1.0
    Wb = (w[:, None] * onehot).sum(0)
    ybar = np.where(Wb > 0, (w * y) @ onehot / np.where(Wb > 0, Wb, 1), 0.0)
    yc = y - ybar[band]
    half = duration / (2 * period)
    d = np.abs(((ph[None, :] - centres[:, None]) + 0.5) % 1.0 - 0.5)
    M = (d < half).astype(float)                      # (ncentre, npoint)
    rb = M @ (w[:, None] * onehot)
    sb = M @ ((w * yc)[:, None] * onehot)
    Qb = rb * (1 - rb / np.where(Wb > 0, Wb, 1))
    num = sb @ k
    den = Qb @ k**2
    ok = (den > 0) & (M.sum(1) >= 3)
    snr = np.where(ok, -num / np.sqrt(np.where(den > 0, den, 1)), -np.inf)
    i = int(np.argmax(snr))
    if not np.isfinite(snr[i]):
        return np.nan, np.nan, np.nan, np.nan
    inside = M[i] > 0
    epoch = np.floor((lc.t[use][inside] - t0) / period - centres[i] + 0.5).astype(np.int64)
    contrib = (k[band] * w * yc)[inside]
    _, inv = np.unique(epoch, return_inverse=True)
    S_e = np.bincount(inv, weights=contrib)
    frac = float(S_e.min() / S_e.sum()) if S_e.sum() < 0 else 1.0
    return float(snr[i]), float(centres[i]), float(-num[i] / den[i]), frac


def _harmonic_fit(lc, period, t0, use):
    """Weighted LSQ: per-band offsets + cos/sin at P/2 and P. Returns coeffs, errors."""
    nb = len(lc.bands)
    t, y, w, band = lc.t[use], lc.y[use], lc.w[use], lc.band[use]
    ph = 2 * np.pi * (t - t0) / period
    X = np.zeros((len(t), nb + 4))
    X[np.arange(len(t)), band] = 1.0
    X[:, nb:] = np.column_stack([np.cos(2 * ph), np.sin(2 * ph), np.cos(ph), np.sin(ph)])
    X = X[:, np.r_[np.flatnonzero(X[:, :nb].sum(0) > 0), nb:nb + 4]]
    sw = np.sqrt(w)
    A = X * sw[:, None]
    try:
        cov = np.linalg.inv(A.T @ A)
    except np.linalg.LinAlgError:
        return np.full(4, np.nan), np.full(4, np.nan)
    coef = cov @ (A.T @ (y * sw))
    return coef[-4:], np.sqrt(np.diag(cov))[-4:]


def vet(lc, k, period, t0, duration, mag_r=np.nan, cfg: VetConfig | None = None, rstar=None, mstar=None):
    """Compute vetting metrics and flags for a detection. t0 is relative to lc.t_ref.

    rstar/mstar (solar units) override the main-sequence estimate from mag_r, e.g. with
    catalogue values for nearby stars.
    """
    cfg = cfg or VetConfig()
    out = {}
    ph = phase(lc.t, period, t0)
    intr = np.abs(ph) * period < duration / 2
    main = box_fit(lc, k, intr)
    out.update(depth=main["depth"], depth_err=main["err"], dchi2=main["dchi2"],
               snr=float(np.sqrt(max(main["dchi2"], 0))) * np.sign(main["depth"] if np.isfinite(main["depth"]) else 0),
               dchi2_free=main["dchi2_free"], n_in=main["n_in"])
    out["depth_b"], out["depth_err_b"] = main["depth_b"], main["err_b"]
    out["n_bands_in"] = int(np.sum(np.isfinite(main["depth_b"])))

    # Distinct transit events and how much the strongest one carries.
    epoch = np.round((lc.t - t0) / period).astype(np.int64)
    ev = epoch[intr]
    out["n_events"] = int(len(np.unique(ev)))
    if intr.any():
        Wb = np.bincount(lc.band, weights=lc.w, minlength=len(lc.bands))
        ybar = np.bincount(lc.band, weights=lc.w * lc.y, minlength=len(lc.bands)) / Wb
        contrib = (k[lc.band] * lc.w * (lc.y - ybar[lc.band]))[intr]
        uev, inv = np.unique(ev, return_inverse=True)
        S_e = np.bincount(inv, weights=contrib)
        S = S_e.sum()
        out["max_event_frac"] = float(S_e.min() / S) if S < 0 else 1.0
        out["n_events_dip"] = int(np.sum(S_e < 0))
    else:
        out["max_event_frac"], out["n_events_dip"] = np.nan, 0

    # Odd / even.
    odd = (epoch % 2) == 1
    fo = box_fit(lc, k, intr & odd, use=~(intr & ~odd))
    fe = box_fit(lc, k, intr & ~odd, use=~(intr & odd))
    out["depth_odd"], out["depth_even"] = fo["depth"], fe["depth"]
    if np.isfinite(fo["depth"]) and np.isfinite(fe["depth"]):
        out["odd_even_sigma"] = float(abs(fo["depth"] - fe["depth"]) / np.hypot(fo["err"], fe["err"]))
    else:
        out["odd_even_sigma"] = np.nan

    # Secondary eclipse at phase 0.5 and anywhere else.
    sec_in = np.abs(np.abs(ph) - 0.5) * period < duration / 2
    fs = box_fit(lc, k, sec_in & ~intr, use=~intr)
    out["sec_depth"] = fs["depth"]
    out["sec_snr"] = float(fs["depth"] / fs["err"]) if np.isfinite(fs["depth"]) else np.nan
    (out["sec_scan_snr"], out["sec_scan_phase"], out["sec_scan_depth"],
     out["sec_scan_event_frac"]) = _scan_secondary(lc, k, period, t0, duration, intr)

    # Chromaticity: per-band depths vs the k_b-scaled shared depth.
    d_b, e_b = main["depth_b"], main["err_b"]
    has = np.isfinite(d_b)
    if has.sum() >= 2 and np.isfinite(main["depth"]):
        chi2 = float(np.sum(((d_b[has] - k[has] * main["depth"]) / e_b[has]) ** 2))
        out["chrom_chi2"], out["chrom_dof"] = chi2, int(has.sum() - 1)
        out["chrom_p"] = float(stats.chi2.sf(chi2, has.sum() - 1))
        # Size of the band-to-band depth differences, as a fraction of the depth
        # (inverse-variance weighted RMS), so very high-SNR signals aren't flagged for
        # percent-level differences that a box model can't fit anyway.
        ref = k[has] * main["depth"]
        wts = 1.0 / e_b[has] ** 2
        out["chrom_frac"] = float(np.sqrt(np.sum(wts * ((d_b[has] - ref) / ref) ** 2) / np.sum(wts)))
    else:
        out["chrom_chi2"], out["chrom_dof"], out["chrom_p"], out["chrom_frac"] = np.nan, 0, np.nan, np.nan

    # Ellipsoidal (cos 4 pi phi, minima at conjunctions) and P-periodic sinusoid.
    oot = ~intr & ~sec_in
    if oot.sum() > len(lc.bands) + 8:
        c, e = _harmonic_fit(lc, period, t0, oot)
        out["ellip_amp"] = float(-c[0])
        out["ellip_snr"] = float(-c[0] / e[0])
        # If the true period is 2P (equal-eclipse EB found at half period), its
        # ellipsoidal signal is a cos(2 pi phi) term with minima at "transit".
        out["ellip2_amp"] = float(-c[2])
        out["ellip2_snr"] = float(-c[2] / e[2])
        out["sin_p_amp"] = float(np.hypot(c[2], c[3]))
        out["sin_p_snr"] = float(np.sqrt((c[2] / e[2]) ** 2 + (c[3] / e[3]) ** 2))
    else:
        out["ellip_amp"] = out["ellip_snr"] = out["ellip2_amp"] = out["ellip2_snr"] = out["sin_p_amp"] = out["sin_p_snr"] = np.nan

    # Aliases and harmonics.
    f = 1.0 / period
    n1 = max(1, round(f * SIDEREAL_DAY))
    out["alias_1d"] = bool(min(abs(f - n1 / SIDEREAL_DAY), abs(f - max(1, round(f)))) < cfg.alias_tol_freq)
    Wb = np.bincount(lc.band, weights=lc.w, minlength=len(lc.bands)).astype(float)
    base = max(main["dchi2"], 1e-9)
    h, _ = exact_stat(lc.t, lc.y, lc.w, lc.band, k, Wb, 2 * f, t0, duration, 3)
    d1, _ = exact_stat(lc.t, lc.y, lc.w, lc.band, k, Wb, f / 2, t0, duration, 3)
    d2, _ = exact_stat(lc.t, lc.y, lc.w, lc.band, k, Wb, f / 2, t0 + period, duration, 3)
    out["half_period_ratio"] = float(h / base)
    out["double_period_ratio"] = float(max(d1, d2) / base)

    # Stellar plausibility.
    out["rho_star_implied"] = float(stellar.implied_density(period, duration))
    if rstar is None or mstar is None or not (np.isfinite(rstar) and np.isfinite(mstar)):
        kw = {k: v for k, v in (("distance_modulus", cfg.distance_modulus), ("a_r", cfg.a_r)) if v is not None}
        rstar, mstar = stellar.ms_star_from_mag(mag_r, **kw)
    rstar, mstar = float(rstar), float(mstar)
    out["mag_ref"], out["rstar_ms"], out["mstar_ms"] = float(mag_r), rstar, mstar
    dep = main["depth"] if np.isfinite(main["depth"]) else np.nan
    dep_lo = max(dep - 2 * main["err"], 0.0) if np.isfinite(dep) else np.nan
    if np.isfinite(rstar):
        kk = np.sqrt(max(dep, 0)) if np.isfinite(dep) else 0.0
        tmax = stellar.max_duration(period, rstar, mstar, kk)
        out["duration_ratio"] = float(duration / tmax)
        out["rp_rjup"] = float(np.sqrt(max(dep, 0)) * rstar * stellar.RSUN_PER_RJUP) if np.isfinite(dep) else np.nan
        out["rp_rjup_min"] = float(np.sqrt(dep_lo) * rstar * stellar.RSUN_PER_RJUP) if np.isfinite(dep_lo) else np.nan
    else:
        out["duration_ratio"] = out["rp_rjup"] = out["rp_rjup_min"] = np.nan
    out["depth_min"] = dep_lo
    out["flags"], out["disposition"] = disposition(out, cfg)
    return out


def disposition(m, cfg: VetConfig):
    """Return (comma-separated flags, disposition string)."""
    flags = []
    if not (m["snr"] >= cfg.snr_min):
        flags.append("low_snr")
    if m["n_events"] < cfg.n_events_min:
        flags.append("few_events")
    if m["max_event_frac"] > cfg.max_event_frac:
        flags.append("single_event_dominated")
    eb = []
    depth = abs(m["depth"]) if np.isfinite(m["depth"]) and m["depth"] != 0 else np.inf

    def big(x, frac):
        return frac <= 0 or (np.isfinite(x) and abs(x) / depth > frac)

    if m["odd_even_sigma"] > cfg.odd_even_sigma_max and big(m["depth_odd"] - m["depth_even"], cfg.odd_even_frac_min):
        eb.append("odd_even")
    if m["sec_snr"] > cfg.secondary_snr_max and big(m["sec_depth"], cfg.secondary_frac_min):
        eb.append("secondary")
    if (m["sec_scan_snr"] > cfg.secondary_scan_snr_max and big(m.get("sec_scan_depth", np.nan), cfg.secondary_frac_min)
            and not m.get("sec_scan_event_frac", 0) > cfg.max_event_frac):
        eb.append("secondary_eccentric")
    if m["chrom_p"] < cfg.chromatic_p_min and (cfg.chromatic_frac_min <= 0 or m.get("chrom_frac", 0) > cfg.chromatic_frac_min):
        eb.append("chromatic")
    if m["ellip_snr"] > cfg.ellipsoidal_snr_max and big(m["ellip_amp"], cfg.ellipsoidal_frac_min):
        eb.append("ellipsoidal")
    if m["ellip2_snr"] > cfg.ellipsoidal_snr_max and big(m["ellip2_amp"], cfg.ellipsoidal_frac_min):
        eb.append("ellipsoidal_2p")
    if m["duration_ratio"] > cfg.duration_ratio_max:
        eb.append("too_long")
    if m["rp_rjup_min"] > cfg.rp_max_rjup:
        eb.append("too_large")
    if not np.isfinite(m["rstar_ms"]) and m["depth_min"] > cfg.depth_max_nomag:
        eb.append("too_deep")
    flags += eb
    if m["alias_1d"]:
        flags.append("alias_1d")
    if "low_snr" in flags or "single_event_dominated" in flags:
        disp = "noise"
    elif "few_events" in flags:
        disp = "insufficient_events"
    elif eb:
        disp = "likely_eb"
    else:
        disp = "candidate"
    return ",".join(flags), disp
