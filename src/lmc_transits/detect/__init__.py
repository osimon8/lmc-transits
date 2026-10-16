"""Multi-band transit search for sparse Rubin light curves. See docs/detection.md.

Detection code never reads truth tables; only ``detect.evaluate`` does.
"""

from .bls import SearchConfig, multiband_bls
from .pipeline import PipelineConfig, process_star, run_search
from .preprocess import PrepConfig, prepare, prepare_frame
from .vetting import VetConfig, vet

__all__ = ["SearchConfig", "multiband_bls", "PipelineConfig", "process_star", "run_search",
           "PrepConfig", "prepare", "prepare_frame", "VetConfig", "vet"]
