# Gaia DR4 result (pre-registered test)

Run 2026-12-10/11 with `halo/dr4.analyse()`, following
[dr4-preregistration.md](dr4-preregistration.md); deviations are listed there (an
identifier mapping, two selection rules the plan didn't cover, and three implementation
errors found and fixed before this result).

## Primary result: inconclusive

| sample | stars | mapped to DR4 | stars with DR4 orbits | detections (0.3–13 M_J, 30 d – 5.5 yr) | expected, disc-like (model) |
|---|---|---|---|---|---|
| halo, RVS sample | 30,401 | | 4,116 | **0** | 16.1 |
| halo, expanded | 145,418 | | 6,625 | **0** | 4.9 |
| disc controls | 41,896 | | 5,580 | **1** | 15.9 |
| all | 217,715 | 211,375 | | | |

- **Decision rule:** R = (O_h/E_h)/(O_d/E_d) = 0.41, 95% interval 0.013–5.2: neither below
  0.3 nor above it. **Inconclusive.**
- **Calibration check failed:** disc O/E = 0.06 (< 0.3). DR4 publishes planet-mass orbits
  far more selectively than the 2σ_fov criterion assumed (Perryman et al. 2014 modelled a
  full time-series analysis, not DR4's published catalogue). As the plan specifies, absolute
  rates are not reported.
- The one detection: Gaia DR3/DR4 39021225291356416 (thin disc, parallax 8.0 mas), a
  10.1 M_J companion (16–84%: 9.5–10.7) at P = 1,958 d; also a Gaia exoplanet candidate
  (`gaiadr4.gaia_exoplanet_candidates`).

## Context (not part of the pre-registered test)

Scaling the model's expectations by the disc's O/E (0.063), disc-like rates predict ~1.0
detection in the halo RVS sample; 0 observed has probability ~0.36. DR4's published orbits
are too few to separate disc-like from metallicity-scaled occurrence in these samples.

What would decide it: Gaia's final data release (full epoch astrometry for every star,
expected around the end of the decade), fitted with our own orbit search, where the
sensitivity model can be calibrated on the same data; or a much larger halo sample.

## Lessons

- The plan's calibration check (disc O/E) caught the first faulty run (0 detections
  everywhere) and the true limitation (DR4's selectivity). Keep a control that must come out
  right in every test.
- The recurring 19-digit-id bug struck again (float64 after a left merge). The analysis now
  asserts that no id changes.
