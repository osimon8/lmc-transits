# lmc-transits

An independent, amateur search for planets around stars from outside, or from the oldest
parts of, the Milky Way: halo stars, many of them born in dwarf galaxies the Galaxy later
absorbed. Their low metallicity ([M/H] ≈ −1.3) tests how planet formation depends on
heavy elements.

Everything here uses public data (Gaia, TESS, ZTF, ATLAS) and runs on a small home
cluster. Methods, results and mistakes are documented in [`docs/`](docs/README.md),
including the negative results.

## What it does

- **Samples.** ~21,000 Gaia DR3 halo stars (accreted and in-situ, from kinematics and
  chemistry), 40,000 thin- and thick-disc stars as matched controls, and an expanded set of
  145,000 fainter halo stars selected by tangential velocity.
- **Search.** A box least-squares transit search of every star's TESS light curves, with
  red-noise-aware eclipsing-binary rejection and a transit-masked re-check
  ([`docs/detection.md`](docs/detection.md)).
- **Vetting.** Pixel-level tests and deblended photometry, ZTF and ATLAS ground photometry
  of the target and its neighbours, Gaia binarity, TRICERATOPS statistical validation and
  LEO-Vetter, plus a Kepler DR25-style reliability test: signals from inverted light
  curves are vetted exactly like real ones ([`docs/vetting.md`](docs/vetting.md)).
- **Calibration.** Every threshold is measured, not assumed: 643 TESS objects of interest
  with known answers, tens of thousands of injected planets on our own stars, and a vetting
  audit that cut the share of confirmed planets wrongly rejected from 33% to 20%
  ([`docs/audit-2026-10-19.md`](docs/audit-2026-10-19.md)).

## Results so far

- **Halo vs disc, transits.** With identical vetting of both samples and confident signals
  only, the halo has 0 confident giant planets (4.05 expected for disc-like rates) and the
  disc 4 (7.85 expected): a halo/disc rate ratio of 0.29 (68%: 0.07–0.86; 95% upper limit
  1.6). Suggestive of fewer giants in the halo, not yet significant. The one halo candidate,
  TOI-6342.01, turned out to be an eclipsing binary: archival TRES spectra show 45 km/s
  velocity changes in phase with the eclipses, from a ~0.2 M☉ companion
  ([`docs/toi-6342.md`](docs/toi-6342.md)). What TESS can and cannot measure is in
  [`docs/methodology-review.md`](docs/methodology-review.md) and
  [`docs/yields.md`](docs/yields.md).
- **Gaia DR4.** Predictions and an analysis plan for an astrometric giant-planet test were
  written before the 2 December 2026 release
  ([`docs/prereg/dr4-preregistration.md`](docs/prereg/dr4-preregistration.md); committed
  locally on 21 October 2026 under the tag `dr4-prereg-2026-10-21`, published after the
  release). **Result: inconclusive.** DR4 publishes planet-mass orbits far more selectively
  than modelled (1 detection among the disc controls against 15.9 expected; 0 in the halo),
  so its catalogue can't separate the hypotheses ([`docs/prereg/dr4-result.md`](docs/prereg/dr4-result.md)).
- **By-products.** Halo stars have more close binaries than disc stars at the same distance
  (Gaia orbits, [`docs/nss.md`](docs/nss.md)); TIC 388919995 is an eclipsing companion at
  the hydrogen-burning limit around a halo star.
- **Rubin.** The pipeline was developed for LSST light curves on simulations: transiting
  planets in the Large Magellanic Cloud turned out to be out of reach (0 of 1,000 injected
  planets recovered), and so is the Sagittarius dwarf (0 of 689). In ω Centauri the same
  search recovers 15% of transiting hot Jupiters, enough for a strong test of giant planets
  at [Fe/H] ≈ −1.7, though eclipsing binaries would outnumber planets among candidates
  ([`docs/track-b-targets.md`](docs/track-b-targets.md)).

## Running it

    python3 -m venv .venv
    .venv/bin/pip install -e '.[dev,server]'      # add ',gpu' for the CUDA search backend
    .venv/bin/pytest
    .venv/bin/lmc -h

Bulk data lives outside the repository in `$LMC_TRANSITS_DATA` (default
`~/fast/astro-scratch/lmc-transits`). Work is submitted as resumable jobs to a coordinator
(FastAPI + SQLite) with workers on any machine; see
[`docs/operations.md`](docs/operations.md) and [`docs/cluster.md`](docs/cluster.md).

    lmc coordinator serve                 # the coordinator and its dashboard (:8770)
    lmc worker --coordinator http://<coordinator-host>:8770
    lmc halo run                          # the halo search end to end (skips finished work)
    lmc halo occurrence --fair            # the symmetric halo-vs-disc comparison

## Layout

- `src/lmc_transits/halo/`: the halo search (Gaia samples, TESS search, vetting, occurrence,
  yields, Gaia orbits, DR4)
- `src/lmc_transits/detect/`, `simulate/`: search engine (CPU and GPU) and Rubin simulator
- `src/lmc_transits/cluster/`: coordinator, worker, dashboard
- `deploy/`: worker bootstrap scripts and systemd units
- `docs/`: documentation, starting at [`docs/README.md`](docs/README.md); the lab notebook is
  [`docs/run-log.md`](docs/run-log.md), sources are in [`docs/references.md`](docs/references.md)
- `tests/`: `pytest`, including end-to-end cluster tests and a vetting regression suite

## Licence

MIT, see [`LICENSE`](LICENSE). External tools used as separate programs (LEO-Vetter,
GPL-3.0; TRICERATOPS) keep their own licences.
