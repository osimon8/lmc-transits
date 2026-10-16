"""Vectorised occultation light curves with quadratic limb darkening.

The fraction of a limb-darkened stellar disk blocked by an opaque disk of
radius ratio k at projected separation z (both in units of the occulted
star's radius) is computed by integrating the intensity over concentric
annuli of the occulted star, using the exact circle-circle overlap area for
each annulus. This works for any k (planets, stellar companions, and the
star-behind-star secondary eclipses of EBs) and is fully vectorised over
points with different parameters. With the default 160 annuli (denser near
the limb) it agrees with batman (Kreidberg 2015, exact Mandel & Agol 2002)
to a few ppm for hot-Jupiter geometries; see tests/test_simulate_occult.py.

Orbits: Keplerian (eccentric allowed). ``projected_separation`` returns z in
units of the semi-major axis and a sign telling which body is in front.
"""

from __future__ import annotations

import numpy as np

_N_ANNULI = 160
_theta = np.linspace(0, np.pi / 2, _N_ANNULI + 1)
_R_EDGES = np.sin(_theta)  # denser toward the limb, where intensity changes fast
_R_MID = 0.5 * (_R_EDGES[1:] + _R_EDGES[:-1])
_MU_MID = np.sqrt(1 - _R_MID**2)


def _overlap_area(r, k, z):
    """Area of intersection of circles radius r (at origin) and k (at distance z)."""
    r, k, z = np.broadcast_arrays(r, k, z)
    out = np.zeros(r.shape)
    full = z <= np.abs(r - k)
    out[full] = np.pi * np.minimum(r, k)[full] ** 2
    part = (~full) & (z < r + k)
    if part.any():
        rp, kp, zp = r[part], k[part], z[part]
        c1 = np.clip((zp**2 + rp**2 - kp**2) / (2 * zp * rp), -1, 1)
        c2 = np.clip((zp**2 + kp**2 - rp**2) / (2 * zp * kp), -1, 1)
        tri = (-zp + rp + kp) * (zp + rp - kp) * (zp - rp + kp) * (zp + rp + kp)
        out[part] = rp**2 * np.arccos(c1) + kp**2 * np.arccos(c2) - 0.5 * np.sqrt(np.clip(tri, 0, None))
    return out


def blocked_fraction(z, k, u1, u2, block=200_000):
    """Fraction of the (quadratically limb-darkened) stellar flux blocked.

    z, k, u1, u2 broadcast together. Points with z >= 1 + k return 0.
    """
    z, k, u1, u2 = (np.asarray(a, float) for a in np.broadcast_arrays(z, k, u1, u2))
    out = np.zeros(z.shape)
    idx = np.flatnonzero((z < 1 + k) & (k > 0))
    if idx.size == 0:
        return out
    zf, kf, u1f, u2f = z.ravel(), k.ravel(), u1.ravel(), u2.ravel()
    flat = out.ravel()
    for s in range(0, idx.size, max(1, block // _N_ANNULI)):
        j = idx[s : s + max(1, block // _N_ANNULI)]
        zz, kk = zf[j][:, None], kf[j][:, None]
        area = _overlap_area(_R_EDGES[None, :], kk, zz)  # (n, N+1)
        ring = np.diff(area, axis=1)  # area of planet within each annulus
        one_mu = 1 - _MU_MID[None, :]
        inten = 1 - u1f[j][:, None] * one_mu - u2f[j][:, None] * one_mu**2
        norm = np.pi * (1 - u1f[j] / 3 - u2f[j] / 6)
        flat[j] = (ring * inten).sum(axis=1) / norm
    return flat.reshape(z.shape)


def solve_kepler(mean_anom, ecc, tol=1e-10, maxiter=50):
    mean_anom = np.asarray(mean_anom, float)
    ecc = np.broadcast_to(np.asarray(ecc, float), mean_anom.shape)
    E = mean_anom + ecc * np.sin(mean_anom)
    for _ in range(maxiter):
        f = E - ecc * np.sin(E) - mean_anom
        dE = f / (1 - ecc * np.cos(E))
        E = E - dE
        if np.all(np.abs(dE) < tol):
            break
    return E


def time_of_periastron(t0, period, ecc, omega):
    """Periastron time given mid-transit (primary conjunction) time t0.

    Uses the batman convention: transit occurs at true anomaly f = pi/2 - omega.
    """
    f = np.pi / 2 - omega
    E = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(f / 2))
    M = E - ecc * np.sin(E)
    return t0 - period * M / (2 * np.pi)


def projected_separation(t, t0, period, a, inc, ecc=0.0, omega=np.pi / 2):
    """Sky-projected separation (same units as a) and front indicator.

    Returns (z, front) where front > 0 when the secondary body (planet or
    companion) is between the observer and the primary.
    """
    t, t0, period, a, inc, ecc, omega = np.broadcast_arrays(
        *(np.asarray(x, float) for x in (t, t0, period, a, inc, ecc, omega))
    )
    circ = ecc < 1e-6
    z = np.empty(t.shape)
    front = np.empty(t.shape)
    if circ.any():
        ph = 2 * np.pi * (t[circ] - t0[circ]) / period[circ]
        z[circ] = a[circ] * np.sqrt(np.sin(ph) ** 2 + (np.cos(inc[circ]) * np.cos(ph)) ** 2)
        front[circ] = np.cos(ph)
    ecc_m = ~circ
    if ecc_m.any():
        e, w, P, i_ = ecc[ecc_m], omega[ecc_m], period[ecc_m], inc[ecc_m]
        tp = time_of_periastron(t0[ecc_m], P, e, w)
        M = 2 * np.pi * (t[ecc_m] - tp) / P
        E = solve_kepler(np.mod(M, 2 * np.pi), e)
        f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
        r = a[ecc_m] * (1 - e * np.cos(E))
        swf = np.sin(w + f)
        z[ecc_m] = r * np.sqrt(1 - (swf * np.sin(i_)) ** 2)
        front[ecc_m] = swf
    return z, front


def transit_duration(period, a, k, b, inc, ecc=0.0, omega=np.pi / 2):
    """Total (first-to-fourth contact) duration, same units as period.

    a in units of the primary radius. NaN-free: returns 0 if not transiting.
    """
    period, a, k, b, inc, ecc, omega = np.broadcast_arrays(*(np.asarray(x, float) for x in (period, a, k, b, inc, ecc, omega)))
    arg = np.sqrt(np.clip((1 + k) ** 2 - b**2, 0, None)) / (a * np.sin(inc))
    T = period / np.pi * np.arcsin(np.clip(arg, 0, 1))
    return T * np.sqrt(1 - ecc**2) / (1 + ecc * np.sin(omega))


def impact_parameter(a, inc, ecc=0.0, omega=np.pi / 2):
    """Impact parameter of the primary transit (in units of primary radius)."""
    return a * np.cos(inc) * (1 - ecc**2) / (1 + ecc * np.sin(omega))
