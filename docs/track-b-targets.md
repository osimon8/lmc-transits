# Track B beyond the LMC: ω Cen and the Sagittarius dwarf in Rubin (2026-12-27)

These are full end-to-end simulations. Each target gets 20,000 stars, real Rubin cadence
(baseline v5.3.7, 10 years) and the same search and vetting that found 0 of 1,000 planets
in the LMC (`sim-dev-v1`). They replace the rough S/N estimates in [targets.md](targets.md).

| dataset | field | population | r range | visits/star (median) | foreground | crowding |
|---|---|---|---|---|---|---|
| `sim-omegacen-v1` | ω Cen, 0.5° radius | 11.5–13 Gyr, metal-poor, (m−M)₀ = 13.67, E(B−V) = 0.12 | 17–23.5 | 703 | 5% | 80% of stars blended |
| `sim-sgr-v1` | Sgr dSph around M54, 0.5° | 70% 8–12 Gyr + 30% 2–6 Gyr, (m−M)₀ = 17.13, E(B−V) ≈ 0.15 | 18.5–24.5 | 662 | 30% | 60% blended |

Both use the planet-enriched mix (5% transiting planets of 0.5–2.5 R_J, P = 0.5–30 d) to
measure recovery. Jobs: `sim-omegacen-v1-search-v2` and `sim-sgr-v1-search-v2`.

## Results

**ω Cen: hot Jupiters are detectable.** The search recovers 141 of 944 transiting planets
around cluster members (15%).

| host r | 17–19 | 19–20 | 20–21 | 21–22 | 22–23 |
|---|---|---|---|---|---|
| recovered | 4/54 | 35/109 | 37/174 | 47/268 | 18/336 |

- **Size:** recovery is 27% for R_p > 1.2 R_J, 7% for 0.8–1.2 R_J and 0 below 0.8 R_J.
- **Period:** 22% at P < 2 d, 17% at 2–5 d, 11% at 5–10 d and 0 beyond 10 d.
- **Bright hosts:** the faint recovery for r < 19 is because those are mostly subgiants, whose
  larger radii make the transits shallower.

**Sagittarius: out of reach.** 0 of 689 planets around Sgr members are recovered, and none
reaches an expected S/N of 10, even for 2 R_J planets. Its main-sequence stars are at
r ≈ 22–24, where Rubin's single-visit errors are several percent. The only recoveries in the
field (6) are on Milky Way foreground stars.

## What ω Cen could deliver

**Expected detections per 100,000 usable member stars on the main sequence.**
This is a rough guide. The transit probability is ≈ 0.08 at these periods, and recovery
(15%) is applied to all transiting giants.

| hypothesis | giant-planet rate | detections |
|---|---|---|
| disc-like (Howard+2012: 0.5% hot Jupiters) | 5 × 10⁻³ | **≈ 6** |
| giants × 10^(2[Fe/H]), [Fe/H] = −1.7 | 2 × 10⁻⁶ | **≈ 0.002** |
| same, for the metal-rich tail ([Fe/H] ≈ −0.8, ~10% of stars) | 1.3 × 10⁻⁴ | ≈ 0.02 |

- **What it would test.** With a few × 10⁵ usable stars, a null result would rule out
  disc-like hot-Jupiter rates at [Fe/H] ≈ −1.7 decisively. Metallicity scaling predicts that
  null, so ω Cen tests the low-metallicity extrapolation, not the scaling near solar. Weldrake
  et al. (2008) already reported a null from 109,726 stars over 25 nights. Rubin adds a
  10-year baseline (longer periods) and more stars, but no new physics regime.
- **False positives dominate.** With the "realistic" mix of EBs (0.8% of stars, plus grazing
  and blended EBs), 13.5% of EBs and 3.5% of blended EBs pass as candidates. That is
  **≈ 120 false candidates per 100,000 stars**, against ≈ 6 planets even for disc-like rates.
  Hosts at r = 19–22 are too faint for radial-velocity confirmation with anything short of an
  8-m-class telescope. A Rubin ω Cen result would therefore be **statistical**: an upper
  limit, or a candidate list for follow-up, not confirmed planets.
- **Crowding is the main unknown.** The core of ω Cen (r_c ≈ 2.4′) is far denser than our
  blend model. Usable stars are mostly outside about 5′, which puts the realistic count of
  usable stars in the few × 10⁵ range. This needs checking against Rubin's actual crowded-field
  photometry once data exist.

## Bottom line for the Rubin data request

- **ω Cen is the one Rubin target where this pipeline works.** It is a well-posed test:
  either zero candidates, which sets a strong upper limit on hot Jupiters at [Fe/H] ≈ −1.7,
  or a short list of candidates.
- **The Sagittarius dSph should be dropped** as a transit target. It remains interesting for
  stellar variability and EBs, not planets.
- **The LMC is out of reach,** as found earlier.

## Caveats

- The populations come from the toy isochrone model in `simulate/stars.py`. The ω Cen
  turnoff comes out about 0.4 mag fainter than observed (r ≈ 18.5 against ≈ 18.0), which is
  conservative.
- There is one metallicity, no multiple populations and no mass segregation.
- Vetting uses the system's own distance for stellar radii (`VetConfig.distance_modulus`).
  Before that fix every strong planet failed the size test. Foreground stars are vetted at the
  wrong distance; real data would use Gaia parallaxes for them.
