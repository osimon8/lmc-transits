#!/usr/bin/env python
"""Injection-recovery evaluation of a candidate table against a simulated dataset's truth.

    python scripts/evaluate.py --dataset DATA_DIR/sim-dev-v1 --candidates cands.parquet --out eval/
"""

import argparse
import json
from pathlib import Path

import pandas as pd

from lmc_transits.detect.evaluate import evaluate


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, type=Path, help="directory with truth.parquet")
    ap.add_argument("--candidates", required=True, type=Path, help="output of scripts/search.py")
    ap.add_argument("--out", required=True, type=Path, help="output directory")
    ap.add_argument("--tol", type=float, default=3e-4, help="relative frequency tolerance")
    ap.add_argument("--snr-min", type=float, default=8.0, help="threshold used in the search")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--no-expected-snr", action="store_true",
                    help="skip re-reading light curves for the expected-SNR column")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args(argv)

    summary, fp, rates, _ = evaluate(args.dataset, args.candidates, args.out, tol=args.tol,
                                     snr_min=args.snr_min, workers=args.workers,
                                     compute_expected_snr=not args.no_expected_snr,
                                     plots=not args.no_plots)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, default=int))
    pd.set_option("display.width", 140)
    print(json.dumps(summary, indent=2, default=int))
    print("\nDispositions of non-planet stars by truth kind:")
    print(fp.to_string())
    print("\nPlanet recovery vs expected SNR:" if "snr_expected" in set(rates["variable"]) else "")
    r = rates[rates["variable"] == "snr_expected"]
    if len(r):
        print(r[["lo", "hi", "n", "recovered", "frac", "frac_triggered", "recovered_alias"]]
              .to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
