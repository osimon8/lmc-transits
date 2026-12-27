# Targets beyond the LMC

Compiled 2026-10-16. **Superseded for ω Cen and Sagittarius by full simulations: [track-b-targets.md](track-b-targets.md)** (ω Cen recovers 15% of hot Jupiters; Sagittarius 0%). The hot-Jupiter S/N figures are rough estimates from
the simulator's LSST error model, assuming:

- the visit count each target gets in the 10-year Rubin baseline
  (v5.3.7, within 1.75° of the target);
- 3% of visits in transit;
- a 1% transit depth on a Sun-like host;
- a 0.6% depth on an F-type host 1.5 mag brighter.

| Target | Distance | Sun-like host r | Rubin visits (r band) | Per-visit σ | S/N, Sun-like host | S/N, F host | Typical [Fe/H] | Verdict |
|---|---|---|---|---|---|---|---|---|
| ω Cen (probably the stripped nucleus of an accreted dwarf galaxy) | 5.4 kpc | 18.6 | 766 (181) | 0.6% | **7.7** | 5.1 | −1.7 (spread to −0.6) | Feasible with Rubin; crowded core; earlier null result |
| Sagittarius dSph | ~27 kpc | 22.1 | 708 (177) | 2.9% | 1.5 | 2.6 | **−0.5; nucleus up to ~0** | Best "real galaxy" target; marginal |
| Tucana III (ultra-faint) | 25 kpc | 21.7 | 693 (150) | 2.3% | 1.9 | 3.0 | −2.4 | Too few stars, too metal-poor |
| Reticulum II (ultra-faint) | 30 kpc | 22.1 | 687 (153) | 3.4% | 1.3 | 2.3 | −2.7 | Too few stars, too metal-poor |
| LMC | 50 kpc | 23.4 | 715 (172) | 11% | 0.4 | 0.9 | −0.4 | Only the brightest hosts |
| SMC | 62 kpc | 23.7 | 654 (166) | 17% | 0.3 | 0.6 | −0.8 | Worse than the LMC |
| Sculptor and other classical dSphs | ≥ 86 kpc | ≥ 24.3 | — | > 20% | ≤ 0.2 | — | ≤ −1.5 | Out of reach |

S/N combines all visits under one simplified noise model, so treat these as
relative rankings, not detection predictions.

## Notes per target

### Accreted halo stars in the solar neighbourhood (public data; most promising)

- Stars in the Galactic halo that were born in dwarf galaxies the Milky Way
  absorbed (Gaia-Sausage-Enceladus, Sequoia, the Helmi streams). They are
  identified from Gaia kinematics plus chemistry: low [Fe/H] and low
  [Mg/Fe].
- They're tens to hundreds of pc away, so they're bright enough for TESS,
  and confirmation with radial velocities is possible.
- Active research area:
  - Kunimoto et al. 2026 (MNRAS, arXiv:2605.19000) searched 11,190 halo
    dwarfs (2,801 accreted) in TESS. They found 2 hot-Jupiter candidates;
    the accreted one is strongly grazing. There are still no confirmed halo
    planets.
  - Sun et al. 2026 (MNRAS, arXiv:2608.13895) looked for Kepler/K2/TESS
    planet-candidate hosts with halo kinematics (Gaia DR3) and LAMOST
    abundances. They found 11; 4 are chemically inconsistent with the thick
    disc. EPIC 211407755 and TIC 239541449 are the most plausible and still
    unvalidated.
  - Earlier: BD+20 2457 (retrograde halo host; ApJL 2021, arXiv:2104.08306),
    and HIP 13044 b (claimed Helmi-stream planet, later refuted).
- Data, all public: TESS (SPOC/QLP light curves via MAST), Gaia DR3 and DR4
  (DR4 expected ~Dec 2026 *(verify)*, with epoch photometry plus epoch
  astrometry, which can reveal giant planets directly), and abundances from
  LAMOST, GALAH, and APOGEE.
- Coming: PLATO (ESA). Launch slipped to ~Jan 2027 on Ariane 6. It's
  expected to find hundreds of planets around thick-disc and halo stars.

### ω Centauri

- The most massive Milky Way globular cluster. Its wide metallicity spread
  points to it being the nucleus of an absorbed dwarf galaxy.
- Close enough that Sun-like stars are r ≈ 18.6, so Rubin's per-visit
  precision is ~0.6%.
- Prior search: Weldrake et al. 2008 (arXiv:0710.3461). 109,726 stars over
  25 nights, no transits, with upper limits for ~1.5 R_J planets. Rubin's
  10-year baseline reaches longer periods but is ground-based, so the core
  is badly crowded.
- Low metallicity and dense-cluster dynamics both suppress hot Jupiters
  (cf. the 47 Tuc nulls: Gilliland et al. 2000 with HST, Weldrake 2004/2006).
- Rubin data access required.

### Sagittarius dwarf spheroidal

- The nearest true dwarf galaxy still being disrupted (~27 kpc;
  (m−M)₀ = 17.13, E(B−V) = 0.16; Sollima et al. 2010).
- The most metal-rich dwarf: the main body peaks at [Fe/H] ≈ −0.5; the
  nucleus around M54 has a 2.2 Gyr population at [Fe/H] ≈ −0.04 and a
  4.3 Gyr one at −0.29 (MUSE studies). Giant-planet formation should be
  much less suppressed than in other dwarfs.
- It sits behind the Galactic bulge (l, b ≈ 5.6°, −14°), so Milky Way
  foreground contamination is heavy. Member selection would need proper
  motions: Gaia for r ≲ 20.7, Rubin's own proper motions fainter than that.
- In Rubin, it's about 4× better than the LMC per host star, but still
  marginal for typical hot Jupiters.
- OGLE-IV covers part of it (public variable catalogues only).

### Ultra-faint dwarfs (Tucana III, Reticulum II, Segue 1, ...)

- Close (20–35 kpc), but only hundreds to a few thousand stars and
  [Fe/H] ≈ −2 to −3. Expected planet yield is essentially zero.

## New data sources

### Nancy Grace Roman Space Telescope

- Launched 2026-08-30 on Falcon Heavy *(single source; verify)*.
- The Galactic Bulge Time Domain Survey covers ~2 deg² every ~15 min over
  six 60–72-day seasons, and is predicted to find ~100,000 transiting
  planets.
- Milky Way bulge stars, not another galaxy. But NASA's community-survey
  data is expected to be public with no proprietary period *(verify)*,
  which makes it the biggest public transit dataset an amateur could
  search.
- Sagittarius dSph is ~14° from the bulge fields and isn't covered.

### PLATO (ESA)

- Launch ~January 2027. Bright stars, long continuous stares. Relevant for
  halo and accreted stars.

### Gaia DR4

- Epoch astrometry for all sources. Astrometric detection of giant planets,
  including around kinematically identified accreted stars.
