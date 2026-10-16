# Simulated Rubin LMC light curves

`lmc_transits.simulate` generates Rubin-cadence light curves of LMC stars,
with injected transiting planets and astrophysical false positives. It
writes them in the shared layout in `src/lmc_transits/schema.py`. It exists
so the detection pipeline can be developed and tested (injection-recovery)
before real Rubin data is available.

## Quick start

```bash
# development set: 20k stars, planet-enriched mix (this is sim-dev-v1)
.venv/bin/python scripts/simulate.py --name sim-dev-v1 --n-stars 20000 --seed 1
.venv/bin/python scripts/simulate_plots.py --name sim-dev-v1

# realistic occurrence rates
.venv/bin/python scripts/simulate.py --name sim-real-100k --n-stars 100000 --mix realistic --seed 2

# custom mix; planets only around hosts brighter than r=22 (to get detectable ones)
.venv/bin/python scripts/simulate.py --name sim-easy --n-stars 5000 --mix planet=0.3,eb=0.05 --planet-host-r-max 22

# visits per band at a position
.venv/bin/python scripts/simulate.py --cadence-summary --ra 80.9 --dec -69.8
```

From Python:

```python
from lmc_transits.simulate import simulate_dataset
res = simulate_dataset(n_stars=1000, seed=0, mix="enriched", out_dir=None)  # in-memory DataFrames
res["lightcurves"], res["objects"], res["truth"], res["meta"]
```

Any `SimConfig` field (in `simulate/dataset.py`) can be passed as a keyword.
Output is deterministic for a given seed and set of arguments; `chunk_size`
counts as an argument, because noise is drawn chunk by chunk. A run of 100k
stars (~63M rows) takes about 70 s and uses about 0.9 GB of RAM. A 20k-star
dataset is about 220 MB on disk.

The first run downloads the OpSim baseline database (~740 MB) into
`DATA_DIR/opsim/` and caches the LMC visits as
`baseline_v5.3.7_10yrs_lmc_visits.parquet`.

## Outputs (`DATA_DIR/<name>/`)

- `lightcurves.parquet`: the schema columns exactly (`object_id, mjd, band,
  flux, flux_err, flag`). Flux is in nJy and `mjd` is mid-exposure. Rows are
  sorted by object, then time.
- `objects.parquet`: `object_id, ra, dec, mag_u … mag_y`. Each reference
  magnitude is the total out-of-eclipse flux inside the PSF (the star plus
  any EB companion, contaminating EB and unresolved blend light), as a
  coadd would measure it.
- `truth.parquet`: one row per object. Required columns are `object_id, kind,
  period, t0, depth, duration`. Optional extra columns:
  - `depth` is the *observed* (diluted) fractional depth in r at
    mid-eclipse. `depth_<band>` gives it per band, and `depth_secondary` is
    the r-band depth at secondary conjunction. `duration` is T14 in days.
    `t0` is the time of the primary transit or eclipse (MJD).
  - Geometry: `rp_rs` (or R2/R1 for EBs), `rp_rjup`, `a_rs`, `b`, `inc` [deg],
    `ecc`, `omega` [deg]. EB companions: `q, mass2, radius2, teff2`.
    Blended EBs: `contaminant_mag_r`. Variables: `amplitude` (r-band
    semi-amplitude of the main mode), `subtype` (`dsct`/`gdor`).
  - Target star: `star_mass, star_radius, star_teff, star_logg, star_phase
    (ms/sg/rgb/rc), population (lmc/mw), star_mag_r` (intrinsic, no
    blending).
  - Crowding: `blend_frac_r` (unresolved neighbour flux ÷ star flux) and
    `dilution_r` (the target star's share of the measured r flux).
  - Detectability: `n_visits`, `n_in_transit`, `n_in_secondary`, and
    `snr_expected`. The last is sqrt(Σ (noise-free deficit / σ)²) over all
    in-eclipse points in all bands. It is the optimal matched-filter S/N at
    the true period; a real search will do worse.
- `meta.json`: the full config, cadence source, visit counts and kind counts.

`kind` is one of `none`, `planet`, `eb`, `grazing_eb`, `blend_eb`, `rotator`,
`pulsator`.

## Models

### Cadence (real OpSim baseline)

The cadence comes from the Rubin scheduler baseline
`sims_featureScheduler_runs5.3/baseline/baseline_v5.3.7_10yrs.db` (dated
2026-08-28, rubin_scheduler 3.22), downloaded from
https://s3df.slac.stanford.edu/data/rubin/sim-data/. We use
`observationStartMJD` plus half the exposure time, `band`, `fieldRA/Dec`,
`fiveSigmaDepth` (per-visit m5) and `seeingFwhmEff`. A star gets a visit when
the pointing is within 1.75° of it. A random 9% of star–visit pairs are then
dropped to mimic chip and raft gaps (fill factor 0.91).

Visits within 1.75° of the LMC centre (RA 80.894, Dec −69.756), 10 years:

| u | g | r | i | z | y | total | nights |
|---|---|---|---|---|---|---|---|
| 106 | 134 | 172 | 189 | 56 | 58 | **715** | 336 |

Elsewhere in the LMC the total is 580–715 (for example 684 at (78, −69) and
581 at (90, −75)). After the fill factor, the median star gets about 630
visits. Median m5 is u 23.24, g 24.63, r 23.96, i 23.46, z 22.82 and y 21.91,
shallower than typical WFD depths because the LMC is always at airmass ≳1.3
from Cerro Pachón. The visit count is lowest in years 1–2 (about 53 a year,
then 70–95). The LMC season runs October–April, peaking in November–January, with
almost no visits in May–September (only 18 at the LMC centre). The baseline
starts on 2026-08-02. Most visits come in same-night pairs (`pair_33`).
About 50 visits are simulated ToO follow-up visits, kept as-is.

**Synthetic fallback** (`--cadence synthetic`, clearly labelled
`cadence_source: "synthetic"`): 800 visits over 10 years. Visits fall only
on nights when the field is above airmass 2 with the Sun below −12°, about
30% of nights are lost to weather, and visits come in pairs 33 min apart.
Bands follow the WFD proportions (u 7%, g 10%, r 22%, i 22%, z 20%, y 19%),
and m5 comes from Ivezić et al. (2019) depths, degraded for seeing and
airmass. The tests use it so they don't need the 740 MB download. Note that
the real LMC cadence is much more u/g/r/i-heavy and z/y-light than this.

### Stars (`simulate/stars.py`)

This is a toy isochrone, not PARSEC/MIST:

- Masses come from a Kroupa IMF (0.7–4 M☉). Ages follow an LMC-like star
  formation history: 60% between 0.3 and 5 Gyr, 40% between 5 and 12 Gyr.
- Main sequence for Z≈0.008: L_ZAMS = 0.85 M^4.3 and R_ZAMS = 0.85 M^0.8,
  with t_MS = 9 Gyr · M^−2.5. Across the main sequence L rises by ×2 and R
  by ×1.6. Subgiants occupy the next 12% of t_MS and cool to 5000 K. The
  RGB occupies 8% of t_MS (weighted toward its base), and 30% of post-MS
  stars are placed in the red clump (L≈45 L☉).
- Colours come from a Teff → (u−g, g−r, r−i, i−z, z−y, BC_V) table based on
  dwarf stellar loci, with u−g made 0.1 mag bluer for LMC metallicity. Giants
  use the same table. LSST bands are treated as SDSS-like.
- Distance modulus is 18.477 ± 0.05. E(B−V) is lognormal around 0.1, with
  A_b/E(B−V) = 4.145, 3.237, 2.273, 1.684, 1.323, 1.088 for ugrizy.
- 2% of stars are Milky Way foreground dwarfs (0.3–1 M☉, 1–30 kpc). These
  include M dwarfs, on which a hot Jupiter gives a 10–20% transit. Such
  hosts produce several of the highest-S/N "planets" in the dev set.
- Stars are drawn until there are n with intrinsic r between 19 and 24.5.
  In that range the sample is 93% main sequence (median R ≈ 1 R☉), 5%
  subgiants and 2% RGB/red clump (at r < 21). For reference, a Sun-like
  LMC dwarf comes out at r ≈ 23.5.

### Photometric noise (`simulate/noise.py`)

- Ivezić et al. (2019) Sec. 3.2: σ_rand² = (0.04−γ)x + γx² with
  x = 10^{0.4(m−m5)} (γ = 0.038 in u, 0.039 otherwise). This is added in
  quadrature to a 0.005 mag floor. m is the total magnitude in the PSF and
  m5 is each visit's `fiveSigmaDepth`. σ is 0.2 mag at m = m5.
- Flux errors are σ_F = F · 0.921 σ_m, evaluated at the noise-free baseline
  flux. The noise is Gaussian in flux.
- **Crowding:** 60% of stars carry unresolved blend light, log-uniform
  between 1% and 100% of the star's flux, with a small random colour
  offset. This dilutes transit depths and raises the noise.
- **Seeing systematics:** blend light leaks in proportion to
  β·(seeing/median−1), where β ~ U(−0.05, 0.05) per star.
- **Calibration:** each visit has a zero-point error of 0.003 mag, shared
  by every star in that visit. Detrending against other stars can remove it.
- **Outliers and flags:** 0.3% of points are outliers, offset by 5–50σ
  (70% positive). 60% of the outliers are flagged, and another 0.5% of
  random good points are also flagged.

### Signals (`simulate/signals.py`, `simulate/occult.py`)

- **Transit model:** the occulted fraction of a quadratically limb-darkened
  disk, integrated over 160 annuli with exact circle-overlap areas. It works
  for any radius ratio, so the same code handles planets and both eclipses
  of an EB. Orbits are Keplerian, with eccentricity allowed. It matches
  batman (exact Mandel & Agol) to better than 1 ppm (see
  `test_occultation_against_batman`). Limb darkening: per-band quadratic
  coefficients at 5800 K, roughly following Claret's tables, with u1
  scaled linearly in Teff. The resulting depths are slightly chromatic.
- **Planets:** hosts are main-sequence stars or subgiants. Periods: 60% are
  hot Jupiters with log P ~ N(log 3.5 d, 0.2 dex) clipped to 0.5–10 d, and
  40% are drawn log-uniform from 1–20 d. a/R* ≥ 2.5. Radii: log Rp ~ N(log
  1.15, 0.12 dex), clipped to 0.7–2 R_J. b is uniform in [0, 1+k), which is
  equivalent to isotropic orbits conditioned on transiting, so about 10%
  are grazing. Orbits are circular below 5 d; above that e ~ Rayleigh(0.12).
  Planetary secondary eclipses and phase curves are not modelled.
- **EBs:** the companion is coeval, with q ~ U(0.2, 1) and properties from
  the same toy evolution. Periods are log-uniform from 0.5 to 30 d, and
  binaries are kept detached (a > 2.5(R1+R2)). Orbits are circular below
  4 d; above that e ~ Rayleigh(0.15), which shifts the secondary and changes
  its duration. Both eclipses use each star's own limb darkening. The
  surface-brightness ratio, and so the secondary depth, comes from the two
  stars' band fluxes. Ellipsoidal variation uses α = 1.3 and the q(R/a)³
  sin²i amplitude. A simple reflection term uses albedo 0.5. Odd/even
  differences arise naturally whenever the two eclipses differ.
- **Grazing EBs:** only the limbs overlap
  (b ∈ [1+k−0.3 min(k,1), 1+k−0.02 min(k,1)]), giving shallow V-shaped
  eclipses.
- **Blended EBs:** an unresolved EB (a separate LMC dwarf/subgiant plus its
  companion) shares the target's PSF. Its flux is scaled so that the
  diluted r-band primary depth is log-uniform between 0.2% and 3%. It keeps
  its own colours, so the diluted depth is chromatic, which is a realistic
  vetting handle.
- **Rotators:** P from 0.5 to 30 d, r semi-amplitude 0.1–3%, with a first
  harmonic. Amplitude and phase evolve on a 40–300 d spot timescale.
  Amplitudes are scaled ×1.5 in u down to ×0.7 in y.
- **Pulsators:** three sinusoidal modes. δ Scuti-like (0.03–0.25 d) for
  Teff > 6800 K, otherwise γ Dor-like (0.3–3 d). Amplitudes are 0.1–1.5%.

### Mixes

| kind | `enriched` (default) | `realistic` |
|---|---|---|
| planet | 5% | 0.1% |
| eb | 3% | 0.8% |
| grazing_eb | 1% | 0.2% |
| blend_eb | 2% | 0.4% |
| rotator | 4% | 2% |
| pulsator | 2% | 1% |

The `realistic` numbers are order-of-magnitude guesses. Planets: the
hot-Jupiter occurrence of ~0.5% × ~10% transit probability, doubled to
include warm Jupiters, then reduced for LMC metallicity. EBs: Kepler's
~1.3% EB fraction. `quiet` turns every signal off. Counts are
`round(fraction × n)`, which is deterministic.

## What the dev set shows: hot Jupiters are mostly undetectable

In `sim-dev-v1` (20k stars, 1000 planets), the optimal S/N over 10 years is
above 7 for only 5 planets (median 0.38). About half of the EBs exceed S/N 7.
Grazing and blended EBs are rarely detectable (2 of 200 and 6 of 400). See
`plots/snr_overview.png`. The reasons:

- Per-visit errors are ≈9% at r = 23.2 (a Sun-like LMC dwarf) and ≈1.6% at
  r = 21, given the LMC's shallow m5.
- A 3-day hot Jupiter is in transit only ~3% of the time, so ~630 visits
  give ~15–20 in-transit points.
- So a 1% transit on a Sun-like LMC star has S/N ≈ 0.5. Only big planets
  around F stars and subgiants at r ≲ 21 reach S/N ~ 5–10, plus the odd
  foreground M dwarf.

Use `--planet-host-r-max` or a custom mix to build injection sets with
detectable planets. Compare recovered S/N against `snr_expected`.

## Known shortcomings

- **Footprint:** the focal plane is treated as a circle, and chip gaps are
  random per visit rather than spatially coherent. Real dithering and
  rotation give correlated coverage gaps.
- **Stars:** this is a toy isochrone. There is no metallicity spread, no
  binaries among the `none` stars, no horizontal branch, AGB, blue loop or
  pre-MS. Colours use an approximate dwarf table for all luminosity classes
  (LSST ≈ SDSS). The LMC has no spatial structure (bar vs disk density,
  differential extinction maps) or depth.
- **Crowding** is parametric. Real LMC bar fields are far more crowded, and
  difference-imaging photometry (Rubin's `DiaForcedSource`) behaves
  differently from forced photometry on a static blend. Blend light has
  nearly the same colour as the star.
- **Noise** is white and Gaussian apart from the per-visit zero point, the
  seeing term and the outliers. There is no red noise, no
  airmass/colour-dependent extinction, no PSF-model errors, no
  saturation/non-linearity (irrelevant at r > 19), no DCR, and no
  correlated noise between nearby stars beyond the zero point.
- **Limb darkening** is an approximate per-band table with a linear Teff
  dependence, not interpolated Claret coefficients. There is no gravity
  darkening.
- **Planets** have no secondary eclipses or phase curves, no TTVs, no
  multi-planet systems, and no smaller planets. The occurrence-rate
  dependence on host mass and metallicity is not modelled.
- **EBs** have no contact or semi-detached systems (no W UMa or β Lyrae,
  which are common), no third light beyond the blend term, no spots on EB
  components, no apsidal motion, no Doppler beaming, and no
  triples/background hierarchies. The "realistic" EB rate is rough.
- **Variables** are a small menu: no RR Lyrae, Cepheids, LPVs, flares, or
  irregular variables (common in the LMC at r < 20).
- **Time** is OpSim's MJD (UTC-like). There are no light-travel-time or
  BJD corrections. These are irrelevant at this precision.
- Truth `depth` is evaluated at the time of conjunction. For grazing and
  eccentric cases that is close to, but not exactly, the deepest point.
- The OpSim baseline is a simulation of the survey. Weather, downtime and
  the actual scheduler behaviour will differ, and the first years of the
  real survey are already underway.
