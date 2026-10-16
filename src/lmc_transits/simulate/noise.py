"""LSST photometric error model and nuisance systematics.

Random error (Ivezić et al. 2019, ApJ 873, 111, Sec. 3.2, eqs. 4-5):

    sigma_rand^2 = (0.04 - gamma) x + gamma x^2   [mag^2],  x = 10^(0.4 (m - m5))

with gamma = 0.038 (u) and 0.039 (grizy), added in quadrature to a
systematic floor sigma_sys (default 0.005 mag). At m = m5 this gives
sigma = 0.2 mag, i.e. a 5-sigma detection. Magnitude errors are converted
to flux errors with sigma_F / F = sigma_m ln(10) / 2.5.

``m`` here is the magnitude of everything inside the PSF: the star plus any
unresolved blended light.
"""

from __future__ import annotations

import numpy as np

GAMMA = {"u": 0.038, "g": 0.039, "r": 0.039, "i": 0.039, "z": 0.039, "y": 0.039}
SIGMA_SYS = 0.005
MAG_TO_FRAC = np.log(10) / 2.5


def sigma_mag(m, m5, gamma=0.039, sigma_sys=SIGMA_SYS):
    """Total 1-sigma magnitude error for a source of magnitude m at depth m5."""
    x = 10 ** (0.4 * (np.asarray(m) - np.asarray(m5)))
    rand2 = (0.04 - gamma) * x + gamma * x**2
    return np.sqrt(rand2 + sigma_sys**2)


def flux_err(flux, m, m5, gamma=0.039, sigma_sys=SIGMA_SYS):
    """1-sigma flux error (same units as flux)."""
    return np.asarray(flux) * MAG_TO_FRAC * sigma_mag(m, m5, gamma, sigma_sys)
