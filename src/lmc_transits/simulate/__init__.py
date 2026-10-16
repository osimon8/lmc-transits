"""Simulated Rubin-cadence LMC light curves with injected planets and false positives.

Main entry point: :func:`simulate_dataset`. See docs/simulation.md.
"""

from .dataset import KINDS, MIX_PRESETS, SimConfig, simulate_dataset

__all__ = ["simulate_dataset", "SimConfig", "MIX_PRESETS", "KINDS"]
