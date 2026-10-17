# lmc-transits

An amateur search for transiting exoplanets with an extragalactic connection.

- **Track A (running now, public data):** Galactic-halo stars, many of them born in dwarf
  galaxies the Milky Way absorbed, searched in TESS light curves. Targets come from
  Gaia DR3. See `docs/track-a.md`.
- **Track B (waiting for Rubin data access):** the LMC and other targets in Rubin LSST
  light curves, developed on simulations. See `docs/simulation.md` and `docs/detection.md`.

Work runs on a small cluster: a coordinator on orion with a web dashboard, plus workers
on any machine (laptop, Windows desktop, EC2), with GPU support. Everything can be
interrupted and resumed. See `docs/cluster.md`.

Real Rubin data needs a Rubin Science Platform account (see
`docs/rsp-application.md`). Until then the pipeline is developed against
simulated Rubin-cadence LMC light curves with injected planets and false
positives.

## Layout

- `src/lmc_transits/schema.py`: shared table layouts every data source converts to
- `src/lmc_transits/config.py`: paths and constants
- `src/lmc_transits/cluster/`: coordinator (FastAPI + SQLite), worker, dashboard, EC2
- `src/lmc_transits/halo/`: Track A (Gaia selection, TESS inventory and search)
- `src/lmc_transits/detect/`, `simulate/`: search engine (CPU + GPU) and Rubin simulator
- `deploy/`: worker bootstrap scripts (Linux, Windows) and systemd units
- `docs/data-sources.md`: catalogue of candidate datasets (Rubin, MACHO, OGLE, NSC, Gaia, ...)
- `docs/rsp-application.md`: how to apply for Rubin data rights as a US amateur
- `docs/cluster.md`: coordinator, workers, dashboard, EC2, GPU, crash recovery
- `docs/track-a.md`: halo stars x TESS: selection, search, validation
- `docs/targets.md`: other targets (Sagittarius dwarf, ω Cen, accreted halo stars) and missions (Roman, PLATO, Gaia DR4)

Bulk data lives outside the repo in `$LMC_TRANSITS_DATA`
(default `/home/owen/fast/astro-scratch/lmc-transits`).

## Setup

System Python lacks `ensurepip`, so the venv is created without pip and
packages are installed with the system pip:

    python3 -m venv --without-pip .venv
    pip3 --python .venv/bin/python install -e '.[dev,server,gpu]'
    .venv/bin/pytest
    .venv/bin/lmc -h
