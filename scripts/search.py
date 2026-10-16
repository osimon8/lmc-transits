#!/usr/bin/env python
"""Run the multi-band transit search over a dataset and write a candidate table.

    python scripts/search.py --dataset DATA_DIR/sim-dev-v1 --out candidates.parquet --workers 12
"""

import argparse
import json
import sys
from pathlib import Path

from lmc_transits.detect.pipeline import PipelineConfig, run_search


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, type=Path, help="directory with lightcurves.parquet")
    ap.add_argument("--out", required=True, type=Path, help="output candidate table (parquet)")
    ap.add_argument("--workers", type=int, default=None, help="processes (default: all cores)")
    ap.add_argument("--limit", type=int, default=None, help="only the first K objects")
    ap.add_argument("--pmin", type=float, default=0.5)
    ap.add_argument("--pmax", type=float, default=20.0)
    ap.add_argument("--snr-min", type=float, default=None, help="override detection threshold")
    ap.add_argument("--no-season-offsets", action="store_true")
    ap.add_argument("--achromatic", action="store_true", help="search with k_b = 1 in every band")
    args = ap.parse_args(argv)

    cfg = PipelineConfig()
    cfg.search.pmin, cfg.search.pmax = args.pmin, args.pmax
    if args.snr_min is not None:
        cfg.vet.snr_min = args.snr_min
    if args.no_season_offsets:
        cfg.prep.season_offsets = False
    if args.achromatic:
        cfg.search.band_factors = {}
    if not (args.dataset / "lightcurves.parquet").exists():
        sys.exit(f"no lightcurves.parquet in {args.dataset}")
    meta = run_search(args.dataset, args.out, workers=args.workers, limit=args.limit, cfg=cfg)
    meta_path = args.out.with_suffix(".meta.json")
    meta_path.write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
