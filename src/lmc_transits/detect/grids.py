"""Period and duration grids for a sparse, long-baseline transit search.

Durations
---------
A central transit of a star of density rho lasts

    T_ref(P) = 13.0 h * (P / 365.25 d)^(1/3) * (rho / rho_sun)^(-1/3)

so the duty cycle q = T/P scales as P^(-2/3). We search a fixed set of
multiples of T_ref(P) (``duration_factors``) covering dense dwarfs, grazing
chords (shorter) and subgiant / F-star hosts (longer).

Frequencies
-----------
Times are referenced to the middle of the data, so the data span +-B/2 from
the reference. Moving from frequency f to f + df shifts the predicted transit
time of an epoch at time t by about P * t * df, i.e. up to P * (B/2) * df at
the ends of the baseline. Requiring that shift to stay below half the
shortest searched duration, T_min / 2, gives

    df = T_min(f) / (P B) / oversample = q_min(f) / (B * oversample).

With q_min = A f^(2/3) this integrates to a grid that is *uniform in f^(1/3)*
(Ofir 2014):

    f_i^(1/3) = f_min^(1/3) + i * A / (3 B oversample)

and the number of trial frequencies is

    N_f = 3 B oversample (f_max^(1/3) - f_min^(1/3)) / A.

For B = 3650 d, P = 0.5-20 d and T_min = 0.5 T_ref(P) this is ~2.6e5 trial
frequencies (vs ~1.4e6 for a uniform-in-f grid at the finest, long-period, spacing).
"""

from __future__ import annotations

import numpy as np

T_SUN_1YR_DAYS = 13.0 / 24.0  # central-transit duration of the Earth, days
YEAR_DAYS = 365.25


def reference_duration(period):
    """Central transit duration (days) for a solar-density star."""
    return T_SUN_1YR_DAYS * (np.asarray(period) / YEAR_DAYS) ** (1.0 / 3.0)


def frequency_grid(baseline, pmin, pmax, qfactor_min, oversample=1.0):
    """Trial frequencies (1/day), ascending, uniform in f^(1/3)."""
    baseline = max(float(baseline), 10.0 * pmax)
    # q_min(f) = A f^(2/3) with A = qfactor_min * T_SUN_1YR * YEAR^(-1/3)
    A = qfactor_min * T_SUN_1YR_DAYS * YEAR_DAYS ** (-1.0 / 3.0)
    fmin, fmax = 1.0 / pmax, 1.0 / pmin
    step = A / (3.0 * baseline * oversample)
    u = np.arange(fmin ** (1 / 3), fmax ** (1 / 3) + step, step)
    return u**3


def duration_bins(duration_factors, phase_oversample):
    """Box widths, in phase bins, for each duration factor.

    The phase bin width is T_min / phase_oversample where T_min uses the
    smallest factor, so the shortest box is ``phase_oversample`` bins wide.
    """
    f = np.asarray(sorted(duration_factors), dtype=float)
    m = np.maximum(1, np.round(phase_oversample * f / f[0])).astype(np.int64)
    return np.unique(m), f
