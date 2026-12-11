"""Paths and shared constants."""

import os
from pathlib import Path

# Bulk data (downloads, simulated light curves) lives off-repo on the fast disk.
DATA_DIR = Path(os.environ.get("LMC_TRANSITS_DATA", Path.home() / "fast" / "astro-scratch" / "lmc-transits"))

BANDS = ("u", "g", "r", "i", "z", "y")

# LMC centre and distance modulus (Pietrzyński et al. 2019: 49.59 kpc).
LMC_RA_DEG = 80.894
LMC_DEC_DEG = -69.756
LMC_DISTANCE_MODULUS = 18.477
