#!/usr/bin/env python
"""Generate a simulated Rubin-cadence LMC light-curve dataset.

Examples:
    # development set (planet-enriched), written to $LMC_TRANSITS_DATA/sim-dev-v1
    python scripts/simulate.py --name sim-dev-v1 --n-stars 20000 --seed 1

    # realistic occurrence rates, 100k stars, synthetic cadence
    python scripts/simulate.py --name sim-real-100k --n-stars 100000 --mix realistic --cadence synthetic

    # custom mix
    python scripts/simulate.py --name test --n-stars 5000 --mix planet=0.2,eb=0.05

    # print the visits per band for an LMC position and exit
    python scripts/simulate.py --cadence-summary --ra 80.9 --dec -69.8
"""

import argparse
import json
import sys
from pathlib import Path

from lmc_transits import config
from lmc_transits.simulate import MIX_PRESETS, simulate_dataset
from lmc_transits.simulate import cadence as cad


def parse_mix(s):
    if s in MIX_PRESETS:
        return s
    out = {}
    for part in s.split(","):
        k, v = part.split("=")
        out[k.strip()] = float(v)
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--name", help="dataset name; written to DATA_DIR/<name>")
    p.add_argument("--out-dir", type=Path, help="explicit output directory (overrides --name)")
    p.add_argument("--n-stars", type=int, default=20000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--ra", type=float, default=config.LMC_RA_DEG, help="field centre RA [deg]")
    p.add_argument("--dec", type=float, default=config.LMC_DEC_DEG, help="field centre Dec [deg]")
    p.add_argument("--field-radius", type=float, default=0.5, help="radius [deg] over which stars are spread")
    p.add_argument("--years", type=float, default=10.0)
    p.add_argument("--mix", type=parse_mix, default="enriched",
                   help=f"preset ({', '.join(MIX_PRESETS)}) or kind=frac,... "
                        "(kinds: planet, eb, grazing_eb, blend_eb, rotator, pulsator)")
    p.add_argument("--cadence", choices=["opsim", "synthetic"], default="opsim")
    p.add_argument("--opsim-name", default=cad.DEFAULT_OPSIM, help="path under the Rubin sim-data server")
    p.add_argument("--r-min", type=float, default=19.0)
    p.add_argument("--r-max", type=float, default=24.5)
    p.add_argument("--mw-fraction", type=float, default=0.02)
    p.add_argument("--system", default="lmc", choices=["lmc", "omega_cen", "sgr"], help="stellar population")
    p.add_argument("--blend-probability", type=float, default=0.6, help="0 disables crowding")
    p.add_argument("--seeing-coupling", type=float, default=0.05)
    p.add_argument("--outlier-rate", type=float, default=0.003)
    p.add_argument("--planet-host-r-max", type=float, default=None)
    p.add_argument("--chunk-size", type=int, default=2000)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--cadence-summary", action="store_true", help="print visits per band at --ra/--dec and exit")
    a = p.parse_args(argv)

    if a.cadence_summary:
        if a.cadence == "opsim":
            v = cad.visits_for_position(a.ra, a.dec, cad.load_opsim_visits(a.opsim_name, dec_range=cad.dec_range_for(a.dec, 0.0)), years=a.years)
        else:
            v = cad.synthetic_visits(a.ra, a.dec, years=a.years, seed=a.seed)
        counts = cad.per_band_counts(v)
        print(json.dumps({"source": v.attrs.get("source"), "ra": a.ra, "dec": a.dec, "years": a.years,
                          "total": int(len(v)), "per_band": counts,
                          "nights": int(v["mjd"].round().nunique()),
                          "median_m5": v.groupby("band")["m5"].median().round(2).to_dict()}, indent=2))
        return 0

    if a.out_dir is None and a.name is None:
        p.error("give --name or --out-dir")
    out = a.out_dir or (config.DATA_DIR / a.name)
    if (out / "lightcurves.parquet").exists() and not a.overwrite:
        p.error(f"{out} already has a dataset; use --overwrite")
    res = simulate_dataset(
        n_stars=a.n_stars, seed=a.seed, field_center=(a.ra, a.dec), years=a.years, mix=a.mix, out_dir=out,
        verbose=True, field_radius=a.field_radius, cadence=a.cadence, opsim_name=a.opsim_name,
        r_min=a.r_min, r_max=a.r_max, mw_fraction=a.mw_fraction, system=a.system, blend_probability=a.blend_probability,
        seeing_coupling=a.seeing_coupling, outlier_rate=a.outlier_rate,
        planet_host_r_max=a.planet_host_r_max, chunk_size=a.chunk_size,
    )
    m = res["meta"]
    print(f"wrote {out}  ({m['runtime_s']} s, cadence {m['cadence_source']}, "
          f"median {m['median_visits_per_star']:.0f} visits/star)")
    print("kinds:", m["kind_counts"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
