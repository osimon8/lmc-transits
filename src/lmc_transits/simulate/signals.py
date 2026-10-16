"""Injected signals: transiting planets, eclipsing binaries, variable stars.

Each ``draw_*`` function returns a DataFrame of per-star parameters (one row
per star it was given, same index). Each ``*_flux`` function evaluates the
noise-free model for a set of (star, time, band) points; parameters are
passed as per-point arrays (already gathered with the point's star index),
so all stars of a kind are evaluated in one vectorised call.

Physical constants are in solar units: a[AU] = (M[Msun] P[yr]^2)^(1/3).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config
from . import occult
from .stars import apparent_mags, evolve

BANDS = config.BANDS
BAND_INDEX = {b: i for i, b in enumerate(BANDS)}
RSUN_PER_AU = 215.032
RJUP_PER_RSUN = 0.10045  # 1 R_Jup (equatorial) / 1 R_sun

# --- Limb darkening ---------------------------------------------------------
# Quadratic coefficients at Teff = 5800 K, logg 4.5, roughly matching
# Claret (2013, 2017) tables for SDSS/LSST-like filters, with a linear
# Teff dependence of u1 (darkening weakens for hotter stars). Approximate.
_LD_U1 = np.array([0.75, 0.60, 0.45, 0.35, 0.28, 0.24])
_LD_U2 = np.array([0.10, 0.17, 0.24, 0.27, 0.28, 0.28])


def ld_coeffs(teff, band_idx):
    teff = np.asarray(teff, float)
    band_idx = np.asarray(band_idx)
    u1 = np.clip(_LD_U1[band_idx] * (1 - 0.22 * (teff - 5800) / 1000), 0.05, 0.95)
    u2 = np.clip(_LD_U2[band_idx], 0, 1 - u1)
    return u1, u2


# --- Orbits -----------------------------------------------------------------


def semi_major_axis_rsun(m_total, period_d):
    return RSUN_PER_AU * (m_total * (period_d / 365.25) ** 2) ** (1 / 3)


def _inc_from_b(b, a, ecc, omega):
    cosi = b * (1 + ecc * np.sin(omega)) / (a * (1 - ecc**2))
    return np.arccos(np.clip(cosi, 0, 1))


# --- Planets ----------------------------------------------------------------


def draw_planets(hosts: pd.DataFrame, rng, t_start: float) -> pd.DataFrame:
    """Hot/warm Jupiters for the given host stars (circular below P=5 d)."""
    n = len(hosts)
    m, rs = hosts["mass"].to_numpy(), hosts["radius"].to_numpy()

    def draw_period(k):
        hot = rng.random(k) < 0.6
        p_hot = 10 ** np.clip(rng.normal(np.log10(3.5), 0.2, k), np.log10(0.5), np.log10(10))
        p_warm = 10 ** rng.uniform(0, np.log10(20), k)
        return np.where(hot, p_hot, p_warm)

    period = draw_period(n)
    a_rs = semi_major_axis_rsun(m, period) / rs
    for _ in range(50):  # avoid planets inside ~Roche limit / stellar envelope
        bad = a_rs < 2.5
        if not bad.any():
            break
        period[bad] = draw_period(bad.sum())
        a_rs = semi_major_axis_rsun(m, period) / rs
    period = np.where(a_rs < 2.5, period * (2.5 / a_rs) ** 1.5, period)
    a_rs = semi_major_axis_rsun(m, period) / rs

    rp_rj = np.clip(10 ** rng.normal(np.log10(1.15), 0.12, n), 0.7, 2.0)
    k = rp_rj * RJUP_PER_RSUN / rs
    ecc = np.where(period > 5, np.clip(rng.rayleigh(0.12, n), 0, 0.6), 0.0)
    omega = np.where(ecc > 0, rng.uniform(0, 2 * np.pi, n), np.pi / 2)
    b = rng.uniform(0, 1 + k)  # uniform in b <=> isotropic orbits that transit
    inc = _inc_from_b(b, a_rs, ecc, omega)
    t0 = t_start + rng.uniform(0, 1, n) * period
    return pd.DataFrame(
        dict(period=period, t0=t0, rp_rs=k, rp_rjup=rp_rj, a_rs=a_rs, b=b, inc=np.degrees(inc),
             ecc=ecc, omega=np.degrees(omega),
             duration=occult.transit_duration(period, a_rs, k, b, inc, ecc, omega)),
        index=hosts.index,
    )


def planet_flux(t, band_idx, teff, period, t0, rp_rs, a_rs, inc_deg, ecc, omega_deg):
    """Relative flux of the host (1 out of transit) and in-transit mask."""
    z, front = occult.projected_separation(t, t0, period, a_rs, np.radians(inc_deg), ecc, np.radians(omega_deg))
    u1, u2 = ld_coeffs(teff, band_idx)
    intr = (front > 0) & (z < 1 + rp_rs)
    blk = np.zeros(t.shape)
    blk[intr] = occult.blocked_fraction(z[intr], rp_rs[intr], u1[intr], u2[intr])
    return 1 - blk, intr


# --- Eclipsing binaries -----------------------------------------------------

ELLIPSOIDAL_ALPHA = 1.3  # ~0.15(15+u)(1+tau)/(3-u) for u~0.5, tau~0.4
ALBEDO = 0.5  # bolometric-ish reflection albedo, convective envelopes


def draw_ebs(primaries: pd.DataFrame, rng, t_start: float, grazing: bool = False) -> pd.DataFrame:
    """Detached eclipsing binaries with the given stars as primaries.

    The companion is a coeval star of mass q*M1, q ~ U(0.2, 1). Fluxes
    use the same distance and extinction as the primary.
    """
    n = len(primaries)
    m1 = primaries["mass"].to_numpy()
    r1 = primaries["radius"].to_numpy()
    q = rng.uniform(0.2, 1.0, n)
    _, l2, r2, t2, _ = evolve(m1 * q, primaries["age"].to_numpy(), rng)
    m2 = m1 * q
    # The model star can be (slightly) "older" than allowed at q~1; fall back to ZAMS-ish
    bad = ~np.isfinite(r2)
    if bad.any():
        from .stars import main_sequence

        l2[bad], r2[bad], t2[bad] = main_sequence(m2[bad], 0.5)

    def draw_p(k):
        return 10 ** rng.uniform(np.log10(0.5), np.log10(30), k)

    period = draw_p(n)
    a = semi_major_axis_rsun(m1 + m2, period)
    for _ in range(50):  # keep them detached: separation > 2.5 (R1 + R2)
        bad = a < 2.5 * (r1 + r2)
        if not bad.any():
            break
        period[bad] = draw_p(bad.sum())
        a = semi_major_axis_rsun(m1 + m2, period)
    period = np.where(a < 2.5 * (r1 + r2), period * (2.5 * (r1 + r2) / a) ** 1.5, period)
    a = semi_major_axis_rsun(m1 + m2, period)

    a_r1 = a / r1
    k = r2 / r1
    ecc = np.where(period > 4, np.clip(rng.rayleigh(0.15, n), 0, 0.6), 0.0)
    omega = np.where(ecc > 0, rng.uniform(0, 2 * np.pi, n), np.pi / 2)
    if grazing:
        # only the limbs overlap: b in [1 + k - 0.3 min(k, 1), 1 + k - 0.02 min(k,1)]
        kk = np.minimum(k, 1)
        b = 1 + k - kk * rng.uniform(0.02, 0.3, n)
    else:
        b = rng.uniform(0, 0.9 * (1 + k))
    inc = _inc_from_b(b, a_r1, ecc, omega)
    t0 = t_start + rng.uniform(0, 1, n) * period

    mags2 = apparent_mags(t2, l2, primaries["dist_mod"].to_numpy(), primaries["ebv"].to_numpy(),
                          metal_poor=(primaries["population"] == "lmc").to_numpy())
    out = pd.DataFrame(
        dict(period=period, t0=t0, rp_rs=k, a_rs=a_r1, b=b, inc=np.degrees(inc), ecc=ecc,
             omega=np.degrees(omega), mass2=m2, radius2=r2, teff2=t2, q=q,
             duration=occult.transit_duration(period, a_r1, k, b, inc, ecc, omega)),
        index=primaries.index,
    )
    for bnd in BANDS:
        out[f"mag2_{bnd}"] = mags2[bnd]
    return out


def eb_flux(t, band_idx, teff1, teff2, f1, f2, period, t0, k, a_r1, inc_deg, ecc, omega_deg, q):
    """Total relative flux of an EB, normalised to f1 + f2 out of eclipse.

    f1, f2: per-point band fluxes of the two stars (any common units).
    Returns (flux / (f1+f2), in_primary, in_secondary).
    """
    inc = np.radians(inc_deg)
    z, front = occult.projected_separation(t, t0, period, a_r1, inc, ecc, np.radians(omega_deg))
    u1a, u2a = ld_coeffs(teff1, band_idx)
    u1b, u2b = ld_coeffs(teff2, band_idx)
    prim = (front > 0) & (z < 1 + k)
    sec = (front <= 0) & (z < 1 + k)
    blk1 = np.zeros(t.shape)
    blk2 = np.zeros(t.shape)
    blk1[prim] = occult.blocked_fraction(z[prim], k[prim], u1a[prim], u2a[prim])
    # secondary eclipse: star 1 (radius 1/k in units of R2) in front of star 2
    blk2[sec] = occult.blocked_fraction(z[sec] / k[sec], 1 / k[sec], u1b[sec], u2b[sec])

    # Out-of-eclipse variability, phase measured from primary conjunction.
    ph = 2 * np.pi * (t - t0) / period
    s2i = np.sin(inc) ** 2
    ell1 = ELLIPSOIDAL_ALPHA * q * a_r1**-3 * s2i
    ell2 = ELLIPSOIDAL_ALPHA / q * (k / a_r1) ** 3 * s2i
    ftot = f1 + f2
    ell = -(f1 * ell1 + f2 * ell2) / ftot * np.cos(2 * ph)
    # reflection: each star's irradiated hemisphere, phase-dependent
    ref2 = ALBEDO * (k / a_r1) ** 2 * f1 * 0.5 * (1 - np.cos(ph))
    ref1 = ALBEDO * (1 / a_r1) ** 2 * f2 * 0.5 * (1 + np.cos(ph))
    ref = (ref1 + ref2) / ftot

    flux = (f1 * (1 - blk1) + f2 * (1 - blk2)) / ftot + ell + ref
    # normalise so the mean out-of-eclipse level is 1
    norm = 1 + (ALBEDO * ((k / a_r1) ** 2 * f1 + (1 / a_r1) ** 2 * f2) * 0.5) / ftot
    return flux / norm, prim, sec


# --- Variable stars ---------------------------------------------------------

# Relative amplitude per band (spots and pulsations are stronger in the blue)
VAR_BAND_SCALE = np.array([1.5, 1.25, 1.0, 0.85, 0.75, 0.7])


def draw_rotators(stars: pd.DataFrame, rng) -> pd.DataFrame:
    n = len(stars)
    return pd.DataFrame(
        dict(period=10 ** rng.uniform(np.log10(0.5), np.log10(30), n),
             amplitude=10 ** rng.uniform(-3, np.log10(0.03), n),
             t0=rng.uniform(0, 1, n),  # starting spot phase (cycles)
             spot_tau=rng.uniform(40, 300, n),  # spot evolution timescale [d]
             spot_phi=rng.uniform(0, 2 * np.pi, n),
             harmonic=rng.uniform(0, 0.4, n)),
        index=stars.index,
    )


def rotator_flux(t, band_idx, period, amplitude, t0, spot_tau, spot_phi, harmonic):
    """Quasi-periodic spot modulation with evolving amplitude and phase."""
    amp = amplitude * VAR_BAND_SCALE[band_idx] * (0.6 + 0.4 * np.sin(2 * np.pi * t / spot_tau + spot_phi))
    drift = 0.8 * np.sin(2 * np.pi * t / (1.7 * spot_tau) + 2 * spot_phi)  # phase wander [rad]
    ph = 2 * np.pi * (t / period + t0) + drift
    return 1 + amp * (np.sin(ph) + harmonic * np.sin(2 * ph + 1.0))


N_MODES = 3


def draw_pulsators(stars: pd.DataFrame, rng) -> pd.DataFrame:
    """delta Scuti-like (Teff > 6800 K) or gamma Dor-like/generic low-amplitude pulsators."""
    n = len(stars)
    hot = stars["teff"].to_numpy() > 6800
    out = {}
    for j in range(N_MODES):
        p_ds = 10 ** rng.uniform(np.log10(0.03), np.log10(0.25), n)
        p_gd = 10 ** rng.uniform(np.log10(0.3), np.log10(3.0), n)
        out[f"p{j}"] = np.where(hot, p_ds, p_gd)
        out[f"a{j}"] = 10 ** rng.uniform(-3, np.log10(0.015), n) * (1 if j == 0 else 0.5)
        out[f"phi{j}"] = rng.uniform(0, 2 * np.pi, n)
    df = pd.DataFrame(out, index=stars.index)
    df["period"] = df["p0"]
    df["amplitude"] = df["a0"]
    df["subtype"] = np.where(hot, "dsct", "gdor")
    return df


def pulsator_flux(t, band_idx, periods, amps, phases):
    """periods/amps/phases: lists of per-point arrays, one per mode."""
    s = np.zeros(t.shape)
    for p, a, phi in zip(periods, amps, phases):
        s += a * np.sin(2 * np.pi * t / p + phi)
    return 1 + VAR_BAND_SCALE[band_idx] * s
