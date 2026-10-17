# lmc-transits

An amateur search for transiting exoplanets with an extragalactic connection.

- **Track A (active, public data):** Galactic-halo stars, many of them born in dwarf
  galaxies the Milky Way absorbed, searched in TESS light curves. Targets come from
  Gaia DR3.
  - First full pass done: 20,961 stars searched, 323 candidates.
  - 117 of those aren't explained by any catalogue or known artefact. They await
    further vetting and are not planets yet.
  - See `docs/track-a.md` and `docs/run-log.md`.
- **Track B (waiting for Rubin data access):** the LMC and other targets in Rubin LSST
  light curves, developed on simulations. See `docs/simulation.md` and `docs/detection.md`.

Work runs on a small cluster: a coordinator on orion with a web dashboard (including 3D
sky and galaxy views of the search), plus workers on any machine (laptop, Windows
desktop, EC2), with GPU support. Everything can be interrupted and resumed.
- `docs/operations.md`: how to run it, and how to add or remove machines.
- `docs/cluster.md`: how it works.
- `docs/dashboard.md`: the dashboard.

Real Rubin data needs a Rubin Science Platform account (see
`docs/rsp-application.md`). Until then the pipeline is developed against
simulated Rubin-cadence LMC light curves with injected planets and false
positives.

**Documentation index: [docs/README.md](docs/README.md).**

## Quick start (orion)

```bash
.venv/bin/lmc jobs                  # what's running, which workers are online
.venv/bin/lmc halo run              # Track A end to end (re-runnable; skips finished work)
.venv/bin/lmc halo known            # re-check results against catalogues
```

Dashboard: <http://100.115.244.62:8770>

## Layout

- `src/lmc_transits/schema.py`: shared table layouts every data source converts to
- `src/lmc_transits/config.py`: paths and constants
- `src/lmc_transits/cluster/`: coordinator (FastAPI + SQLite), worker, dashboard (incl. 3D views), EC2
- `src/lmc_transits/halo/`: Track A (Gaia selection, TESS inventory and search, known-object check, sky/orbit data)
- `src/lmc_transits/detect/`, `simulate/`: search engine (CPU + GPU) and Rubin simulator
- `deploy/`: worker bootstrap scripts (Linux, Windows) and systemd units
- `docs/`: all documentation (index in `docs/README.md`)
- `tests/`: `pytest`; includes end-to-end cluster tests that kill workers and restart the coordinator

Bulk data lives outside the repo in `$LMC_TRANSITS_DATA`
(default `/home/owen/fast/astro-scratch/lmc-transits`); its layout is in
`docs/operations.md`.

## Setup

System Python lacks `ensurepip`, so the venv is created without pip and
packages are installed with the system pip:

    python3 -m venv --without-pip .venv
    pip3 --python .venv/bin/python install -e '.[dev,server,gpu]'
    .venv/bin/pytest
    .venv/bin/lmc -h
