# How our search compares with published work (2026-10-18)

What published searches and vetters do, what we do, and what's worth taking from them. Sources
are at the end. Status column: **have** (equivalent), **partial**, **missing**.

## 1. The closest published work: Bashi, Kunimoto et al. (2026)

*"Exoplanets in ancient stellar populations: occurrence constraints and hot-Jupiter candidates
in the Galactic halo"* (arXiv 2605.19000, submitted to MNRAS, May 2026). This is essentially
our Track A, done independently and published five months ago.

| | Bashi et al. 2026 | This project |
|---|---|---|
| Halo selection | Gaia DR3 with RV: parallax/error > 5, RV quality cuts, RUWE < 1.4, XP-spectra Kiel-diagram dwarfs, total space velocity > 220 km/s | Gaia DR3 with RV: parallax/error > 5, Toomre velocity > 220 km/s (Nissen & Schuster 2010), CMD dwarfs/subgiants; **RUWE not cut** (binaries kept, flagged later) (`halo/gaia.py`). The expanded sample (`expand.py`) needs no RV |
| In-situ vs accreted | Energy–Lz boundary (Belokurov & Kravtsov 2023) | GSE-like orbit, retrograde, chemistry flags (`population`) |
| Stars with light curves | 11,190 (8,389 in-situ, 2,801 accreted) | 20,961 searched |
| Light curves | QLP FFI, sectors 1–93 | SPOC / TESS-SPOC / QLP / TGLC, best per sector |
| Detrending | wotan biweight, 0.5 d; positive 5σ clipping | wotan biweight, 0.75 d; upward-only 4σ clipping |
| Search | BLS (cuvarbase, GPU), **1–10 d** | BLS (GPU), 0.5–20 d, gap-aware peaks; null twin; multi-planet; single transits |
| Detection | Trapezoid SNR with **pink noise** (Pont et al. 2006), SNR > 9, ≥ 3 transits; trapezoid refits at **P/3, P/2, P, 2P, 3P** | BLS SNR > 9; "insufficient_events" < 3 transits |
| Vetting | LEO-Vetter (flux + pixel), then transit fits; **re-detrended with transits masked** | 14 tests incl. pixels, ZTF/ATLAS, Gaia, null test, TRICERATOPS, human review |
| Completeness | 20 injections per light curve (224,000) through search + flux vetting | inject-v2 (search) + inject-vet (vetting, 300) |
| Result | 2 hot-Jupiter candidates; halo HJ occurrence 0.13 (+0.12/−0.07)%; accreted < 0.56% | 4-star shortlist (now doubtful), 18 new halo EBs, by-products |

**Cross-checks with our results:**
- **TIC 7262939** (accreted, 2.3064 d): they call it a false positive (radius too large, b > 1);
  it's one of our 18 strong halo EB findings. Independent agreement.
- **TIC 263176654** (their accreted, grazing candidate, P = 5.104095 d): **we found it at
  2.55204 d (exactly half) and labelled it `likely_eb`** because odd and even "transits"
  differed: at half the period, every other event is empty. A period-alias failure on our side,
  which their trapezoid refits at P/3–3P avoid. (Their candidate is itself highly grazing,
  b ≈ 1.14, and an EB is the more likely explanation, so our label may be right for the wrong
  reason.)
- **TIC 421991589** (their in-situ candidate, 5.0012 d, [Fe/H] −0.29, a high-α "Splash" star):
  **not in our target list**, although both selections use ~220 km/s. It probably sits just
  below our threshold (different solar motion/LSR conventions) or fails our parallax or dwarf
  cut; still to check. Worth adding to our search directly.
- **TOI-324.01**: they flag it as too large (Rp > 22 R⊕) with a SPOC secondary eclipse
  (~2,300 ppm), most likely an EB. We use it as a "real candidate" regression case, and our
  TRICERATOPS gives FPP 0.82 (eclipsing binary). **Our regression label for it should change**
  to "warn or fail".
- **TOI-152.01** (nearby EB), **TOI-5962.01** (planet candidate on a fainter companion 1.7″
  away), **TOI-6235.01** (too large, b > 1): known TOIs they recovered.

**Where we go further:** a larger sample (looser quality cuts; the RV-free expanded sample on top), longer periods (to
20 d), four light-curve products, ground-based photometry (ZTF/ATLAS), the per-star null test,
TRICERATOPS, the multi-planet and single-transit searches, and the non-planet findings.
**Where they're ahead:** the alias refits, pink-noise trapezoid SNR, re-detrending with transits
masked, a validated vetter, a much larger injection campaign through vetting, and a finished
occurrence-rate analysis.

The paper's candidates belong in our literature lists for the known-object check (§5).

## 2. Vetting: LEO-Vetter (Kunimoto et al. 2025) test by test

LEO-Vetter is the open-source, Robovetter-style automated vetter for TESS
(`pip install leo-vetter`, GPL-3.0). On simulated data it keeps 91% of injected planets and
rejects 99.9% of simulated false alarms. Its flux-level tests work on any light curve.

| LEO-Vetter test | What it catches | Ours | Status |
|---|---|---|---|
| SNR > 6.2, pink noise (σ_red from binned residuals) | weak signals | BLS SNR > 9 in the search; per-sector red-noise β in vetting | partial: our search SNR has no red-noise term |
| Model fit: transit beats a straight line (ΔAIC > 60 if ≤ 10 transits, > 30 otherwise) | noise | none | **missing** |
| SWEET: sine fits at P/2, P, 2P, fail > 15σ at P < 10 d | stellar variability | ellipsoidal/variability flags in the search | partial |
| Unphysical duration (q > 0.5, or q_circ/q < 0.6, or a/R* < 1.5) | variability, wrong period | `too_long` flag; density test | partial |
| Transit asymmetry (left vs right trapezoid, > 10σ) | scattered-light ramps | none | **missing** |
| Depth mean-to-median > 1.5 | one event dominating | events χ² | partial |
| SNR consistency (CHI < 7.8) | inconsistent events | events χ² + per-sector rule | have |
| Chases (each event unique in its neighbourhood) | low-SNR non-transits | none | **missing** |
| Model-shift uniqueness (MS1–3: vs red noise, tertiary event, strongest positive event) | systematics, EB secondaries | the star's own inverted search (null test) | partial |
| Transit shape (SHP > 0.6) | positive-flux events | null bump test (single-transit search only) | partial |
| Single event domination (≤ 10 transits and SNR_max > 0.88 SNR) | scattered light, outliers | clean-transit SNR (gaps only) | **missing** |
| Data gaps (≥ 50% of transits within 2 durations of a ≥ 0.3 d gap) | edge events | events: fail if clean SNR < 5; warn if > half near gaps | have |
| Individual transits: negative SNR, poor shape (χ²_r > 5), missing data (> 25%); then still ≥ 3 transits and SNR > 6.2 | non-transit-like events | coverage, negative depths (warn) | partial: we don't drop bad events and re-test |
| Candidate size (Rp > 22 R⊕ = 2 R_J) | EBs | Rp > 2.2 R_J | have |
| V-shape (Rp/R* + b < 1.5) | grazing EBs | warn when grazing; shape test | partial |
| Significant secondary, with an albedo/hot-Jupiter allowance | EBs | `secondary` flag in the search | partial: no albedo allowance |
| Odd-even depth (box, trapezoid, transit model) and **odd-even timing** | EBs at half the period | halves; `odd_even` flag in the search | partial: no timing version, no alias refit |
| Centroid offset > 15″ (PRF fit of the difference image, fit quality) | nearby EBs | pixel test (PSF fits to every Gaia star) + SPOC centroids | have, arguably more |
| False alarms simulated by **scrambling** orbits and sectors (inversion rejected: scattered light isn't symmetric) | calibrating thresholds | inversion only | **missing** |
| Re-detrend with transits masked before vetting | depth/shape bias | not done | **missing** |

We do things LEO-Vetter doesn't: ground photometry (ZTF, ATLAS), Gaia RV/RUWE binarity, the
transit-fit density test, multiple light-curve products and detrendings, aperture-size
comparison, per-transit timing (TTV-style), TRICERATOPS, and now Gaia epoch photometry.

## 3. Search methods

- **BLS vs TLS.** Transit Least Squares (Hippke & Heller 2019) fits a limb-darkened shape;
  its authors report ~10% higher detection efficiency at similar false-alarm rates, mostly for
  small planets. Our targets' noise makes us most sensitive to giants, where the gain is small.
  BLS on GPU, plus a trapezoid/transit refit of the peaks, gets most of the benefit at a
  fraction of the cost. *Not a priority.*
- **SNR definition.** QLP's Faint Star Search requires signal-to-*pink*-noise ≥ 9 and ≥ 5
  points in transit. Bashi et al. use a trapezoid SNR with pink noise, which also handles grazing
  transits better than a box. Our search SNR has no red-noise term, and that inflates
  detections on noisy stars (the null test then has to reject them).
- **Period aliases.** Refit candidates at P/3, P/2, 2P and 3P and keep the best (Bashi et al.).
  We lost TIC 263176654 to exactly this.
- **Single transits.** Published TESS searches: 85 duotransits (Hawthorn et al. 2024), 88
  monotransits (Salinas et al. 2025), the Single Transit Search pipeline, Rodel et al. 2024's
  yield predictions (~215 monotransits in Years 1 and 3 SPOC FFIs). Their vetting is mostly
  shape, SNR and variability checks plus human review; our cross-star coincidence check and
  per-star bump null are in line with that.
- **Ephemeris matching** (Coughlin et al. 2014): a contaminating star's signal has the same
  period and epoch as its source, wherever it is on the detector. In Kepler this found 685 false
  positives, many invisible to other tests. We check EBs in a cone around each target; matching
  ephemerides across *all* our signals and catalogued EBs, at any separation, is **missing**.
- **Occurrence rates.** Bashi et al. use a Poisson model in log Rp–log P cells with
  n_eff = Σ p_tr × p_det (Hsu et al. 2018). Yoshida et al. 2022 (1,080 halo giants, no
  detections) give HJ < 0.52%. We have the pieces (completeness, null-test reliability,
  control samples) but haven't computed rates; the thin/thick-disc controls would let us test
  halo vs disc directly, which neither paper does with matched samples.

## 4. Training data for the ML vetter

| Source | What's in it | Size | Fit for us |
|---|---|---|---|
| ExoFOP TOI catalogue (TFOP dispositions) | CP/KP planets, FP, FA | thousands of TOIs (we use 643) | Good: we can vet each at its ephemeris with our own tests. Take more of them. |
| Prša et al. 2022 TESS EB catalogue (VizieR J/ApJS/258/16; MAST HLSP, updated) | 4,584 EBs (2-min targets), with ephemerides | 4,584+ | Good: a large astrophysical-FP class. |
| Tey et al. 2023, Astronet-Triage-v2 labels (Zenodo 7411579, CC BY 4.0; downloaded to `external/tey2023/`) | 24,926 QLP signals with BLS ephemerides; consensus labels J (junk/systematics) 15,803, E (eclipse-like) 2,613, B (EB) 741, S (variability) 275, N (unsure) 154 | 25k | Good for **false alarms**, which our training set barely has (69). Same light-curve product (QLP) we mostly use. |
| ExoMiner++ 2.0 datasets (Zenodo 10.5281/zenodo.17707413) | 70k labelled SPOC FFI TCEs (KP 806, CP 1,000, EB 4,607, FP 1,208, NTP 62,787), preprocessed views | 70k | Labels come from the same sources as above; the inputs are SPOC DV products we don't have for most halo stars. Use the labels, not the inputs. |
| Kepler DR25 simulated sets (injected, inverted, scrambled) | Robovetter calibration data | 100k+ | Different mission and noise: not useful directly. |
| **Our own simulated sets** (the Robovetter/LEO approach) | injected planets on *halo* stars (positives), **scrambled** halo light curves (false alarms) | as large as we want | **The fix for the transfer problem**: training data from our own stars and pipeline. |

The ML vetter's weakness (`docs/ml-vetter.md`) is transfer. It learned the TOI sample, and it
rejects more injected halo planets than the rules do. The published vetters solve this by
calibrating on simulations of their *own* data. The recommended training set:
- **planets:** TOI CP/KP plus injected planets on halo stars;
- **astrophysical false positives:** TOI FPs plus Prša EBs;
- **false alarms:** Tey "J/S" signals plus detections in scrambled halo light curves.

Every example is vetted by our own `tess_vet`, so the features mean the same thing everywhere.

## 5. Recommendations, in order of value per effort

1. **Period-alias refits** (P/3–3P) before calling something an EB on odd/even grounds. Small,
   and it fixes a demonstrated miss (TIC 263176654).
2. **Re-detrend with the candidate's transits masked** in vetting (wotan's biweight supports
   `mask`). Small; removes a depth/shape bias that affects the density, shape and size tests.
3. **Literature list update:** add Bashi et al. 2026's candidates and false positives to the
   known-object check; fix TOI-324.01's regression label.
4. **Scrambled-light-curve false alarms** (orbit and sector reordering) as a second null test
   next to inversion, then use its detections as false-alarm training data. Medium effort; it
   tests the scattered-light systematics that inversion can't.
5. **Missing flux-level tests:** model-fit ΔAIC, transit asymmetry, single-event domination,
   Chases-style uniqueness, odd-even *timing*, the secondary-eclipse albedo allowance. Or run
   **LEO-Vetter itself** as an independent second vetter (a separate tool, like TRICERATOPS),
   which also gives a published, calibrated baseline to compare with.
6. **Bigger ML training set** (§4): ~2,000 TOIs, ~1,500 Prša EBs, ~2,000 Tey false alarms,
   ~1,000 injected halo planets and ~1,000 scrambled halo detections, all through `tess_vet`.
   Roughly 7,500 vetting tasks, a day or two of cluster time.
7. **Pink-noise trapezoid SNR** in the search (would mean a search-v3 rerun).
8. **Ephemeris matching** across all signals and EB catalogues.
9. **Occurrence rates**, halo vs matched thin/thick-disc controls, with Bashi et al.'s method.

## Status (2026-10-18 evening)

| # | Recommendation | Status |
|---|---|---|
| 1 | Period-alias refits | **done**: `detect/pipeline.py` `_alias_refit`; in search-v3 (queued) |
| 2 | Transit-masked detrending in vetting | **done**, plus a window of at least 3 transit durations (an 11-h transit lost 89% of its depth to the 0.75-d window) |
| 3 | Literature update; TOI-324.01 label | **done**: `MANUAL_LITERATURE` in `halo/known.py`; regression case relabelled |
| 4 | Scrambled-orbit null test | **done**: `null="scramble"`; `halo-search-v2-null-scramble` running over all halo stars |
| 5 | Missing flux tests / LEO-Vetter | **done**: `single_event`, `asymmetry`, `model_fit`, odd/even timing in `halo/vet.py`; LEO-Vetter itself runs as a second vetter (`lmc halo leo`, `scripts/leo_run.py`) on the calibration TOIs and halo candidates |
| 6 | Bigger ML training set | **running**: 3,444 labelled stars (747 TOI planets, 848 TOI FPs, 766 Prša EBs, 1,083 Tey false alarms) plus 1,000 injected halo planets (`halo/mltrain.py`); calibration TOIs held out as the test set |
| 7 | Pink-noise SNR | **done**: `snr_pink` recorded by search-v3; threshold to be chosen from the null tests and injections |
| 8 | Ephemeris matching | **done**: `lmc halo ephem`; 37 halo candidates share TESS-orbit epochs with other stars (scattered light), none of the shortlist matches anything |
| 9 | Occurrence rates | **method ready** (`halo/occurrence.py`, tested on synthetic data); waits for control-search-v2 vetting and inject-v2 |

## Sources

- Bashi et al. 2026, arXiv:2605.19000: https://arxiv.org/abs/2605.19000
- Kunimoto et al. 2025 (LEO-Vetter), arXiv:2509.10619: https://arxiv.org/abs/2509.10619 ; code https://github.com/mkunimoto/LEO-vetter
- Kunimoto et al. 2022 (QLP Faint Star Search), arXiv:2112.02176
- Tey et al. 2023 (Astronet-Triage-v2), arXiv:2301.01371 ; data https://zenodo.org/record/7411579
- ExoMiner++ 2.0 (FFI), arXiv:2601.14877 ; data DOI 10.5281/zenodo.17707413 ; code https://github.com/nasa/ExoMiner
- Prša et al. 2022 (TESS EBs), ApJS 258, 16 ; VizieR J/ApJS/258/16 ; https://archive.stsci.edu/hlsp/tess-ebs
- Thompson et al. 2018 (Kepler DR25 Robovetter), arXiv:1710.06758 ; simulated data https://exoplanetarchive.ipac.caltech.edu/docs/KeplerSimulated.html
- Coughlin et al. 2014 (ephemeris matching), AJ 147, 119
- Hippke & Heller 2019 (TLS), arXiv:1901.02015
- Yoshida, Grunblatt & Price-Whelan 2022, arXiv:2206.13556
- Zink et al. 2023 (galactic amplitude), arXiv:2305.13389
- Single-transit searches: review arXiv:2604.09254 ; Rodel et al. 2024 arXiv:2402.07800
