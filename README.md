# lmc-transits

An amateur search for transiting exoplanet candidates in the Large Magellanic
Cloud, built to run on Vera C. Rubin Observatory LSST light curves.

Real Rubin data needs a Rubin Science Platform account (see
`docs/rsp-application.md`). Until then the pipeline is developed against
simulated Rubin-cadence LMC light curves with injected planets and false
positives.

## Layout

- `src/lmc_transits/schema.py`: shared table layouts every data source converts to
- `src/lmc_transits/config.py`: paths and constants
- `docs/data-sources.md`: catalogue of candidate datasets (Rubin, MACHO, OGLE, NSC, Gaia, ...)
- `docs/rsp-application.md`: how to apply for Rubin data rights as a US amateur
- `docs/targets.md`: other targets (Sagittarius dwarf, ω Cen, accreted halo stars) and missions (Roman, PLATO, Gaia DR4)

Bulk data lives outside the repo in `$LMC_TRANSITS_DATA`
(default `/home/owen/fast/astro-scratch/lmc-transits`).

## Setup

System Python lacks `ensurepip`, so the venv is created without pip and
packages are installed with the system pip:

    python3 -m venv --without-pip .venv
    pip3 --python .venv/bin/python install -e '.[dev]'
    .venv/bin/pytest
