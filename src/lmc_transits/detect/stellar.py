"""Rough main-sequence relations for turning a magnitude into R*, M*.

Only used for vetting (planet radius plausibility and duration consistency),
so ~20% accuracy is enough. Absolute magnitudes follow Pecaut & Mamajek
(2013) dwarf sequence (M_V), converted to r with a constant M_r ~ M_V - 0.15.
LMC metallicity, binarity and evolution off the ZAMS are ignored; a star
brighter than the table's top end is treated as "not a dwarf" (NaN).
"""

from __future__ import annotations

import numpy as np

from .. import config

# M_V, R/Rsun, M/Msun  (B5V ... M0V)
_MS_TABLE = np.array([
    [-1.1, 3.0, 4.2],
    [0.2, 2.4, 2.75],
    [1.1, 1.9, 2.2],
    [1.9, 1.65, 1.86],
    [2.5, 1.6, 1.61],
    [3.4, 1.4, 1.33],
    [4.4, 1.1, 1.06],
    [4.8, 1.0, 1.0],
    [5.6, 0.9, 0.9],
    [5.9, 0.85, 0.88],
    [6.7, 0.78, 0.78],
    [7.3, 0.70, 0.70],
    [8.9, 0.58, 0.57],
])
V_MINUS_R = 0.15
DEFAULT_A_R = 0.25   # typical LMC extinction in r (E(B-V) ~ 0.1)
RSUN_PER_RJUP = 9.731
RSUN_PER_AU = 215.03
RHO_SUN_CGS = 1.41
G_CGS = 6.674e-8


def ms_star_from_mag(mag_r, distance_modulus=config.LMC_DISTANCE_MODULUS, a_r=DEFAULT_A_R):
    """(R*/Rsun, M*/Msun) for a dwarf of apparent r magnitude, NaN if off the table."""
    mag_r = np.asarray(mag_r, dtype=float)
    mv = mag_r - distance_modulus - a_r + V_MINUS_R
    inside = (mv >= _MS_TABLE[0, 0]) & (mv <= _MS_TABLE[-1, 0])
    r = np.where(inside, np.interp(mv, _MS_TABLE[:, 0], _MS_TABLE[:, 1]), np.nan)
    m = np.where(inside, np.interp(mv, _MS_TABLE[:, 0], _MS_TABLE[:, 2]), np.nan)
    return r, m


def max_duration(period, rstar, mstar, k=0.0):
    """Central (b=0) transit duration in days for a circular orbit."""
    a_au = (mstar * (period / 365.25) ** 2) ** (1 / 3)
    x = np.clip(rstar * (1 + k) / (a_au * RSUN_PER_AU), 0, 1)
    return period / np.pi * np.arcsin(x)


def implied_density(period, duration):
    """Stellar density (solar units) implied by a b=0, small-planet transit duration."""
    a_over_r = period / (np.pi * duration)
    p_s = period * 86400.0
    rho = 3 * np.pi / (G_CGS * p_s**2) * a_over_r**3
    return rho / RHO_SUN_CGS
