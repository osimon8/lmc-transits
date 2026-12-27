# DRAFT: Research Note of the AAS

<!-- Draft 1, 2026-12-27. RNAAS limit: 1,000 words, one figure or table. Body ≈ 850 words.
     Before submission:
     - recheck every number against the repo (sources in the comments);
     - make the figure;
     - convert to the AASTeX RNAAS template;
     - add the expanded-sample result if its vetting finishes in time;
     - decide on acknowledgements (software, data, AI-assistance disclosure per AAS policy). -->

**Title:** Fewer transiting giant planets around Galactic halo stars than around disc stars
under identical vetting: a TESS comparison with a pre-registered Gaia DR4 test

**Author:** Owen Simon (independent researcher)

## Abstract-style opening

Giant-planet occurrence rises steeply with host metallicity in the disc, but whether the
same holds for the metal-poor stellar halo, much of it accreted from dwarf galaxies, is
poorly constrained. We searched TESS light curves of 20,961 kinematically selected halo dwarfs
and subgiants and 40,115 disc control stars with one pipeline, and applied identical vetting
to both samples. Among confident signals (SNR ≥ 15), the disc yields 4 giant planets against
7.85 expected for disc-like occurrence. The halo yields none, against 4.05 expected. The single halo
candidate, TOI-6342.01, is an eclipsing binary: archival TRES spectra show a 45 km/s velocity
change in phase with the eclipses. The halo/disc giant-planet rate ratio is 0.29 (68%
interval 0.07–0.86; 95% upper limit 1.6). A pre-registered astrometric test with Gaia DR4 was
inconclusive.

## Samples

Halo stars come from Gaia DR3 stars with radial velocities (G < 14, parallax > 0.5 mas,
parallax/error > 5). They have Toomre velocities |v − v_LSR| > 220 km/s and M_G > 2: 30,401
halo stars, of which 22,681 are dwarfs or subgiants with TESS data. Disc controls are drawn from
the same catalogue and magnitude range, split kinematically into thin (< 70 km/s) and thick
(70–180 km/s) disc. <!-- docs/track-a.md §1; docs/run-log.md 2026-10-16 -->

## Search and vetting

For each star and sector we take the best available light curve (SPOC 2-min PDCSAP, then
TESS-SPOC FFI, then QLP). We detrend and run a box least-squares search over 0.5–20 d
(SNR ≥ 9). The pipeline is calibrated on 643 TOIs and on injection–recovery into our own
light curves. Vetting combines pixel-level and difference-image centroid tests; deblended
photometry of neighbours; ZTF and ATLAS ground photometry; Gaia binarity indicators;
LEO-Vetter; and TRICERATOPS. The false-alarm rate comes from a Kepler DR25-style test: the
inverted light curves are vetted exactly like the real ones.

**Every test is run on both samples or on neither.** An earlier version of our analysis
scrutinised halo candidates more closely, which produced a spurious halo deficit (4.6 → ~1
giant). Under identical vetting it disappears or shrinks, depending on the cut.
<!-- docs/methodology-review.md §1b "Lesson" -->

## Expected yields

Expected detections combine each star's noise, our measured detection efficiency, a
vetting efficiency of 0.79 and two occurrence hypotheses. The first is disc-like rates
(Howard et al. 2012). The second scales the giant-planet rate by 10^(2[Fe/H]) (Fischer &
Valenti 2005), using each star's [Fe/H]. Validation: of the 7 TOIs on halo stars within our
period range, the model predicts 6.1 recoveries and the search makes 6. <!-- docs/yields.md -->

## Result

Confident signals only: SNR ≥ 15 (vetted-null reliability 0.6–1.0 in both samples) and
a/R★ ≥ 2.

| | stars | giants (8–32 R⊕) observed | expected, disc-like | expected, 10^(2[Fe/H]) |
|---|---|---|---|---|
| halo | 20,961 | **0** | 4.05 | 0.65 |
| disc | 40,115 | **4** | 7.85 | 5.94 |

- **Disc:** 6 giant candidates pass the shared vetting. TRICERATOPS and ATLAS (run on both
  samples) remove 2 likely eclipsing binaries, leaving 4: 1 known planet and 3 TOIs or new
  candidates. <!-- check the breakdown: methodology-review.md table -->
- **Halo:** the only candidate, TOI-6342.01 (TIC 184739529, a 9.36 d, 2.9%, V-shaped dip on
  a G = 13.1 halo dwarf), had TRICERATOPS FPP 0.52 ± 0.14 with the SAI speckle contrast curve.
  The TRES classification files on ExoFOP give RVs of −336.7 and −291.7 km/s at phases 0.25
  and 0.79. That is K ≈ 23 km/s, a ~0.2 M☉ companion in a grazing orbit. The systemic velocity,
  −314 km/s, agrees with Gaia DR3 (−310.8 ± 3.6 km/s).
- **Ratio:** halo/disc giant-planet rate ratio 0.29 (68%: 0.07–0.86; 95% upper limit 1.6).
  Gamma posteriors on each rate, with expectations as exposure. Calibrated by the disc's own
  observed/expected ratio, 0 halo giants has probability 0.13 under disc-like rates and about
  0.64 under metallicity scaling. The likelihood ratio is about 5 in favour of scaling.
  This is suggestive, not significant.

## Gaia DR4 test

Before the DR4 release we froze target lists and predictions (git tag
`dr4-prereg-2026-10-21`). The test was astrometric companions of 0.3–13 M_J with periods of
30 d to 5.5 yr, in the same populations. DR4 lists 0 such companions among 4,116 halo stars
with orbital solutions, 0 among 6,625 in an expanded halo sample, and 1 among 5,580 disc
controls. The predictions were 16.1, 4.9 and 15.9 respectively. The pre-registered calibration
check failed (disc O/E = 0.06): DR4's published orbits are far more selective than our
detectability model. The test is therefore inconclusive (R = 0.41, 95%: 0.013–5.2). We
report this as planned, with the deviations documented.

## Discussion

The halo has fewer transiting giant planets than the disc, consistent with metallicity
scaling (Kunimoto et al. 2026 found 2 hot-Jupiter candidates among 11,190 halo dwarfs),
but one sample of this size cannot reach significance. Two lessons generalise:

1. Asymmetric vetting manufactures population differences.
2. Archival reconnaissance spectra can settle individual false positives without new
   observations.

Larger halo samples (XP metallicities with TGLC light curves) and Gaia's final epoch
astrometry offer the next real gains.

Code and data products: https://github.com/osimon8/lmc-transits (MIT).

## References (to format)

- Fischer & Valenti 2005, ApJ 622, 1102
- Howard et al. 2012, ApJS 201, 15
- Kunimoto et al. 2026, MNRAS (arXiv:2605.19000)
- Mulders et al. 2018, AJ 156, 24
- Nissen & Schuster 2010, A&A 511, L10
- Perryman et al. 2014, ApJ 797, 14
- Giacalone et al. 2021 (TRICERATOPS), AJ 161, 24
- Kunimoto et al. 2025 (LEO-Vetter) <!-- check -->
- Thompson et al. 2018 (Kepler DR25), ApJS 235, 38
- Gaia Collaboration, DR3 (2023) and DR4 (2026)
