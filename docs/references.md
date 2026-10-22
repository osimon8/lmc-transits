# References

Every external source this project relies on or compares itself with: what it is, what we use it
for, and where. Add to this file whenever a new data set, catalogue, method or paper comes in.
Operational details (endpoints, rate limits, quirks) are in [data-sources.md](data-sources.md);
the comparison with published searches is in [literature-comparison.md](literature-comparison.md).

## Data and services

| Source | Used for | Where |
|---|---|---|
| **Gaia DR3** (Gaia Collaboration 2023, A&A 674, A1), ESA archive TAP + DataLink; VizieR I/355 | Target selection (astrometry, RVs), stellar parameters (GSP-Phot, GSP-Spec, FLAME), RUWE/RV binarity, neighbours, epoch photometry | `halo/gaia.py`, `halo/known.py`, `halo/gaia_epoch.py` |
| Gaia DR3 variability: eclipsing binaries (Mowlavi et al. 2023, A&A 674, A16); VizieR I/358/veb | EB neighbours and known-EB check | `halo/known.py` |
| Gaia DR3 non-single stars (Gaia Collaboration, Arenou et al. 2023) | Known binaries | `halo/known.py` |
| **TESS** (Ricker et al. 2015, JATIS 1, 014003), via MAST and the AWS Open Data mirror (`s3://stpubdata/tess`) | All light curves and FFI cutouts | `halo/tess.py` |
| SPOC light curves (Jenkins et al. 2016) and TESS-SPOC FFI light curves (Caldwell et al. 2020) | Light curves, PDC crowding correction, SPOC centroids | `halo/tess.py`, `halo/vet.py` |
| QLP (Huang et al. 2020; Kunimoto et al. 2021, 2022) | FFI light curves for fainter stars; apertures for the aperture test | `halo/tess.py`, `halo/vet.py` |
| TGLC (Han & Brandt 2023, AJ 165, 71) | Gaia-prior PSF photometry of faint and crowded stars; the products test | `halo/tess.py`, `halo/vet.py` |
| TESScut (Brasseur et al. 2019) | FFI cutouts for difference images | `halo/vet.py` |
| TIC v8.2 (Stassun et al. 2019, AJ 158, 138) | TIC ids, stellar radius/mass, contamination ratio | `halo/tess.py` |
| ExoFOP-TESS TOI and CTOI lists (Guerrero et al. 2021, ApJS 254, 39) | Known candidates; calibration labels (TFOP dispositions) | `halo/known.py`, `halo/calibrate.py` |
| ZTF light curves, IRSA (Bellm et al. 2019; Masci et al. 2019) | Ground-based check of the eclipse location | `halo/ground.py` |
| ATLAS forced photometry server (Tonry et al. 2018; Shingles et al. 2021) | Ground-based check in the south | `halo/atlas.py` |
| SIMBAD (Wenger et al. 2000) | Known object types | `halo/known.py` |
| hips2fits / DSS2 (CDS) | Finding charts | `halo/followup.py` |
| tess-point (Burke et al. 2020, ascl:2003.001) | Which TESS camera saw a star in a sector | `halo/badtimes.py` |

## Catalogues used in the known-object check (`halo/known.py`)

| Catalogue | Reference | VizieR / source |
|---|---|---|
| DIAmante TESS candidates | Montalto et al. 2020, MNRAS 498, 1726 | J/MNRAS/498/1726 |
| Neural-network TESS candidates | Olmschenk et al. 2021, AJ 161, 273 | J/AJ/161/273 |
| Planet Hunters TESS "Triple-9" | Cacciapuoti et al. 2022, MNRAS 513, 102 | J/MNRAS/513/102 |
| DTARPS-S | Melton et al. 2024, AJ 167, 203 | J/AJ/167/203 |
| TESS short-period variables | Olmschenk et al. 2024, AJ 168, 83 | J/AJ/168/83 |
| TESS eclipsing binaries (2-min) | Prša et al. 2022, ApJS 258, 16 | J/ApJS/258/16; MAST HLSP tess-ebs |
| TESS Ten Thousand EBs | Kostov et al. 2025 | (see data-sources.md) |
| ZTF periodic variables | Chen et al. 2020, ApJS 249, 18 | J/ApJS/249/18 |
| ASAS-SN variables | Jayasinghe et al. 2018 onwards | ASAS-SN variable star database |
| Kepler/K2 planets and candidates | NASA Exoplanet Archive | |
| **Halo hot-Jupiter search** | **Bashi, Kunimoto et al. 2026, arXiv:2605.19000** | entered by hand (`MANUAL_LITERATURE`): TIC 421991589, 263176654 (PCs); 7262939, 150902766 (FPs) |

## Methods we use

| Method | Reference | Where |
|---|---|---|
| Box Least Squares | Kovács, Zucker & Mazeh 2002, A&A 391, 369 | `detect/` |
| Optimal BLS frequency grid | Ofir 2014, A&A 561, A138 | `detect/` |
| Biweight detrending (wotan) | Hippke et al. 2019, AJ 158, 143 | `halo/search.py`, `halo/vet.py` |
| Halo selection: Toomre velocity > 220 km/s | Nissen & Schuster 2010, A&A 511, L10 | `halo/gaia.py` |
| Galactic orbits (galpy, MWPotential2014) | Bovy 2015, ApJS 216, 29 | `halo/sky.py` |
| Transit model, quadratic limb darkening | Mandel & Agol 2002, ApJ 580, L171; Claret 2017, A&A 600, A30 (coefficients approximated) | `halo/vet.py` |
| Exposure-time supersampling | Kipping 2010, MNRAS 408, 1758 | `halo/vet.py` (`fit_transit`) |
| Red noise in transit depths (β / time-averaging) | Pont, Zucker & Queloz 2006, MNRAS 373, 231; Winn et al. 2008 | `halo/vet.py` (`red_noise_beta`) |
| Signal-to-pink-noise (σ_r from binned residuals) | Pont et al. 2006; Hartman & Bakos 2016, Astronomy and Computing 17, 1 (VARTOOLS) | `detect/pipeline.py` (`pink_snr`) |
| Limb darkening for LEO-Vetter runs | Claret 2017, A&A 600, A30 (tables shipped with LEO-Vetter) | `scripts/leo_run.py` |
| Difference-image localisation | Bryson et al. 2013, PASP 125, 889 | `halo/vet.py` (`pixel_test`) |
| Statistical validation (TRICERATOPS) | Giacalone et al. 2021, AJ 161, 24 | `halo/validate.py`, `scripts/triceratops_run.py` |
| Robovetter-style tests (odd/even, secondary, Chases, model-shift, ...) | Thompson et al. 2018, ApJS 235, 38; Coughlin 2017 | `halo/vet.py` (some), [literature-comparison.md](literature-comparison.md) |
| LEO-Vetter test definitions and thresholds | Kunimoto et al. 2025, arXiv:2509.10619; github.com/mkunimoto/LEO-vetter (GPL-3.0, run as a separate tool) | `halo/vet.py` (single_event, asymmetry, model_fit, odd/even timing); `halo/leo.py` |
| Period-alias refits (P/3-3P) | Bashi et al. 2026 | `detect/pipeline.py` (`_alias_refit`) |
| Transit masking while detrending | Kunimoto et al. 2025; Bashi et al. 2026 | `halo/vet.py` (`prepare`) |
| Scrambled light curves for false alarms | Thompson et al. 2018 (Kepler DR25); Kunimoto et al. 2025 | `halo/search.py` (`scramble_orbits`) |
| Ephemeris matching | Coughlin et al. 2014, AJ 147, 119 | `halo/ephem.py` |
| Occurrence rates (Poisson in Rp-P cells) | Hsu et al. 2018, AJ 155, 205; Bashi et al. 2026 | `halo/occurrence.py` |
| Gradient-boosted trees (scikit-learn) | Pedregosa et al. 2011, JMLR 12, 2825 | `halo/mlvet.py` |
| Isolation forest (anomaly detection) | Liu, Ting & Zhou 2008, ICDM; scikit-learn | `halo/features.py` |
| Forced PSF photometry at catalogue positions (deblending) | in the spirit of TGLC (Han & Brandt 2023) | `halo/deblend.py` |
| Injected nearby EBs for pixel-test calibration | Kepler DR25 INJ2/INJ3 (Christiansen 2017; Thompson et al. 2018) | `halo/injectvet.py` (`kind="neb"`) |
| Reliability of vetted candidates from inverted light curves (R = 1 − (N_FP/N_PC)(1−E)/E) | Thompson et al. 2018, ApJS 235, 38 (Kepler DR25) | `halo/jobs.py` (`vetted_reliability`), [audit-2026-10-19.md](audit-2026-10-19.md) |
| Gaia DR3 RV variability (rv_chisq_pvalue, rv_renormalised_gof) | Katz et al. 2023, A&A 674, A5 | `halo/vet.py` (`gaia_rv_test`; we fail only at gof > 10, see the audit) |
| Gaia DR3 FLAME masses and radii (solar-metallicity models) | Creevey et al. 2023, A&A 674, A26 (Apsis overview, FLAME); Fouesneau et al. 2023, A&A 674, A28 (GSP-Phot) | `halo/vet.py`, `halo/leo.py` (stellar parameters) |
| Close-binary fraction rises at low metallicity | Moe, Kratter & Badenes 2019, ApJ 875, 61 | [audit-2026-10-19.md](audit-2026-10-19.md) (TRICERATOPS priors) |
| Planet occurrence vs period and radius (cutoff power law, Table 5) | Howard et al. 2012, ApJS 201, 15 | `halo/yields.py` |
| Planet occurrence broken power laws (EPOS, Table 1; η = 2.4 over 2–400 d, 0.5–6 R⊕) | Mulders et al. 2018, AJ 156, 24 | `halo/yields.py` |
| SAG13 occurrence fit (checked, not used: grid starts at 10 d) | Kopparapu et al. 2018, ApJ 856, 122 | [methodology-review.md](methodology-review.md) |
| Giant-planet occurrence ∝ 10^(2[Fe/H]) | Fischer & Valenti 2005, ApJ 622, 1102 | `halo/yields.py` |
| Detrending window ≥ 3× transit duration | Hippke et al. 2019, AJ 158, 143 | `halo/search.py` (`scaled_window`) |
| Gaia DR3 orbits and binary masses | Gaia Collaboration, Arenou et al. 2023, A&A 674, A34; Holl et al. 2023, A&A 674, A10 | `halo/nss.py` |
| Gaia per-crossing astrometric precision vs G (Table 2); detection at α > 2σ_fov | Perryman et al. 2014, ApJ 797, 14 | `halo/dr4.py` |
| Giant-planet mass–period distribution (dN ∝ M^−0.31 P^0.26; 10.5% for 0.3–10 M_J, 2–2000 d) | Cumming et al. 2008, PASP 120, 531 | `halo/dr4.py` |
| Gaia DR4 date (2 December 2026) | ESA Gaia news, www.cosmos.esa.int/web/gaia/news | [prereg/dr4-preregistration.md](prereg/dr4-preregistration.md) |

## ML training data

| Data set | Reference | Status |
|---|---|---|
| Astronet-Triage-v2 labels (24,926 QLP signals; J/E/B/S/N) | Tey et al. 2023, AJ 165, 95; Zenodo 7411579 (CC BY 4.0) | J and S signals are false alarms in `halo/mltrain.py` |
| TESS EBs as an astrophysical-FP class | Prša et al. 2022, ApJS 258, 16 | `halo/mltrain.py` |
| ExoMiner++ 2.0 FFI TCE labels | arXiv:2601.14877; Zenodo 10.5281/zenodo.17707413 | considered: same label sources as ours |
| Kepler DR25 simulated data (injected, inverted, scrambled) | Thompson et al. 2018; NASA Exoplanet Archive | considered: different mission |

## Related surveys and context

- Bashi, Kunimoto et al. 2026, arXiv:2605.19000: TESS halo hot-Jupiter search and occurrence.
- Yoshida, Grunblatt & Price-Whelan 2022, arXiv:2206.13556: halo red giants with TESS, HJ < 0.52%.
- Zink et al. 2023, AJ 165, 262: fewer small planets around high-Galactic-amplitude stars.
- Kunimoto et al. 2022, ApJS 259, 33: QLP Faint Star Search.
- Hippke & Heller 2019, A&A 623, A39: Transit Least Squares.
- Single transits: Hawthorn et al. 2024; Salinas et al. 2025; Rodel et al. 2024 (arXiv:2402.07800); review arXiv:2604.09254.
- Track B (globular clusters, LMC): Gilliland et al. 2000 (47 Tuc) and the Weldrake et al. cluster searches, cited in context in [targets.md](targets.md).
