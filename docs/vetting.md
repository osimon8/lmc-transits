# Vetting: from a signal to a believable candidate

A "candidate" from the search is a periodic dip that passed the automatic checks. Most
such signals in TESS data are not planets:
- eclipsing binaries, on the star or on a neighbour whose light leaks into the aperture;
- instrumental systematics;
- noise that happens to line up.

Vetting is the sequence of tests that removes them. Each stage costs more than the one
before, so each runs on what survived the previous one.

| Stage | Question | Where | Doc |
|---|---|---|---|
| 1. Search vetting | Does the signal look like a transit at all (odd/even depths, secondary eclipse, ellipsoidal variation, duration, size)? | every star, in the search task | [detection.md](detection.md), [track-a.md](track-a.md) |
| 2. Known-object check | Is it already catalogued: planet, TOI, community candidate, eclipsing binary, variable, a neighbour with the same period, a period pile-up? | every non-noise result | [known-objects.md](known-objects.md) |
| 3. Null test | How often does noise alone produce a signal this strong at this period? | the whole job, run again on inverted light curves | below |
| 4. Deep vetting | Do the individual transits, apertures, centroids, pixels and Gaia data point to the target star? | every candidate | below |
| 5. Outside this project | Ground-based photometry, spectroscopy, statistical validation | survivors | below |

```bash
lmc halo null          # stage 3: submits the inverted-light-curve twin of halo-search-v1
lmc halo vet           # stage 4: one tess_vet task per candidate (needs `lmc halo known` first)
lmc halo ztf           # stage 4: ground-based check with ZTF light curves (coordinator host, cached)
lmc halo vet-report    # combines 3 + 4 into a verdict per candidate -> dashboard "Vetting"
```

All three are safe to re-run. `vet-report` can run while the null job is still
going; re-run it when the null job finishes.

## Stage 3: the null test

**Idea.** Search the same light curves upside down. Flipping a light curve (flux → 2 −
flux) turns every real dip into a bump, which the search ignores. Every "candidate" the
flipped search finds is therefore noise or systematics. Noise and most systematics are
roughly symmetric, so the flipped search finds about as many false signals as the real
search does. This is the standard way to measure a transit survey's false-alarm rate on
its own data; Kepler did it for its final catalogue (DR25; Thompson et al. 2018,
Coughlin 2017).

**What runs.** `halo-search-v1-null-invert` runs the same 20,961 stars and the same
config as `halo-search-v1`, plus `null: "invert"` (`halo/search.py:null_transform`).
Inversion happens before detrending, so the whole pipeline (gap trimming, detrending,
binning, search, vetting) is identical.

**What it measures.**
- **Reliability per SNR × period bin.** Count candidates in each bin, in both jobs, leaving
  out the period pile-ups the known-object check found (same ranges for both). Then:

      reliability = 1 − N_null / N_real

  This is Kepler DR25's definition. A bin where the flipped search finds as many
  candidates as the real one has reliability 0: its real candidates are no more
  trustworthy than noise.
  - SNR bins: 9, 10, 12, 15, 20, 30, 50+.
  - Period bins: 0.5, 1, 2, 5, 10, 15.2, 20 d.
  - The table is saved as `jobs/halo-search-v1/null_test.csv`.
- **The star's own null.** The same star's flipped light curve is searched too. If it
  produces a signal nearly as strong (≥ 80% of the SNR), the star's noise makes such
  signals easily.

**Verdict:**
- **fail:** reliability < 0.3 in the candidate's bin. (It was < 0.5 until 2026-10-18: on
  the calibration TOIs that rejected 8.4% of confirmed planets but only 4.8% more false
  positives. A bin's reliability describes the population, not the star.)
- **warn:** reliability < 0.9; the period is in a pile-up range (that raises the odds
  of a systematic without proving one: TOI-324.01 sits in the 5.25–7.25-day range); or
  the star's own flipped light curve gives a comparable signal;
- **pass:** neither.

**Limitation.** Inversion only reproduces artefacts that are symmetric in flux. Things
that only ever make dips are missed: momentum dumps, some scattered-light features,
real eclipses on neighbours. So the measured reliability is an *upper limit*.

## Stage 4: deep vetting

One `tess_vet` task per candidate (`halo/vet.py`). The task re-reads the star's light
curves from the worker cache, downloads TESScut pixel cutouts, and runs the tests below.
Every test returns **pass**, **warn**, **fail** or **n/a** (couldn't be run, e.g. no SPOC
data), with the numbers behind it.

The candidate's overall verdict combines all the tests:
- **fail** if any test fails;
- **warn** if any test warns;
- **pass** otherwise.

### The tests

| Test | What it does | Fails when | Warns when |
|---|---|---|---|
| **events** | Measures every transit separately: its depth, SNR and coverage, and whether it falls within one duration of a data gap. Momentum dumps show up as short gaps once their flagged cadences are dropped. Checks the transits agree (χ²) and recomputes the SNR from "clean" transits only. | clean-transit SNR < 5 (the signal lives in transits next to gaps); or χ² p < 0.001 *and* excess depth scatter > 50% of the depth, still true after dropping the worst sector. Per-transit errors include red noise measured **per sector** (β from box depths at random out-of-transit times), and single-point outliers are clipped. One noisy sector alone (often an early 30-min FFI sector) gives a warning that names it. | χ² p < 0.001 with scatter > 20% of the depth (at high SNR, smaller differences are "significant" without meaning anything); more than half the transits next to gaps; more than a third with negative depth |
| **halves** | Depth of the first vs the second half of the transits. A real transit doesn't change; a drifting systematic or a mis-identified alias does. | > 4σ and > 30% different | > 3σ, or one half alone has SNR < 3 |
| **shape** | Fits a trapezoid to the folded transit. A V shape (ingress ≈ half the duration) is typical of grazing eclipsing binaries; planets are usually flat-bottomed. | (never: grazing planets are V-shaped too) | V-shaped and V preferred by Δχ² > 9 |
| **aperture** | QLP light curves come in three apertures (small, default, large). Measures the depth in each at the fixed ephemeris. A neighbour's eclipse gets *deeper* in a larger aperture (more of its light is included); the target's doesn't. | large/small depth > 1.3 at > 3σ | > 1.15 at > 2σ |
| **centroid** | SPOC and TESS-SPOC light curves include the flux-weighted centroid. If the dip is on another star, the centroid moves during transit. The source offset is ≈ shift / depth. | shift > 4σ and implied offset > 10″ (> 3σ), unless the pixel test puts the dip on the target: then a warning. In a crowded aperture a dip on the target also moves the centroid (by ~depth × the target's distance from the light centre), which this simple estimate reads as an offset source | |
| **pixels** | TESScut 15 × 15-pixel cutouts of the full-frame images for the 4 sectors with the most transits. Builds a difference image (out-of-transit minus in-transit, averaged over transits), which shows the star that actually dims. Fits a PSF at the target and at every Gaia DR3 star around it (including stars just off the cutout edge), after calibrating the cutout's coordinates and PSF width on the direct image. Also fits a free centroid. Stars whose implied eclipse would be deeper than 100% are excluded. Sectors are combined by each star's total χ² improvement over the target. | centroid displaced ≥ 0.5 px (10″) at > 3σ (0.1-px systematic floor), *and* a Gaia star ≥ 10″ from the target fits better by Δχ² > 9; or centroid displaced > 1 px at > 5σ whether or not a Gaia star fits (the source can be off the cutout's edge) | centroid displaced ≥ 0.25 px at > 3σ; a star < 10″ away fits clearly better (Δχ² > 25) and the centroid has moved off the target at > 3σ; or the dip barely shows in the pixels (difference-image SNR < 30% of what the light curve implies, when that is ≥ 10); a fail on a saturated star (G < 9: bleed columns distort difference images) |
| **products** | Is the dip in *other, independent reductions* of the same TESS data? For the 4 sectors with the most transits, the dip is measured at the fixed ephemeris in every other product MAST lists for the star (TGLC, TESS-SPOC, QLP, SPOC) and compared with the product the search used. TGLC (Han & Brandt 2023) fits and subtracts neighbours' light using Gaia, so a dip that largely vanishes there is a blend. TGLC covers sectors 1–55 and not every star, so this test is often n/a. | absent in another product (< 3σ there while > 6σ in ours, and > 3σ different); or < 0.4× as deep in TGLC at > 3σ | < 0.6× as deep in another product at > 3σ |
| **detrending** | Is the signal an artefact of our processing? The dip is measured with several detrendings: robust biweight filters of 0.5, 0.75 and 1.5 days, a running median, and a robust spline. Windows shorter than 2.5 transit durations are skipped. | the SNR drops below 5 and below half of ours with some detrending (when ours is > 7) | the SNR varies by more than 30% between detrendings |
| **physics** | A limb-darkened transit model fitted near transit (circular orbit; quadratic limb darkening from the star's temperature; integrated directly in `halo/vet.py`, no compiled dependency). It gives Rp/R*, a/R*, the impact parameter b and, from a/R* and the period, the **stellar density the transit implies**, which is compared with the star's density from its mass and radius. These come from Gaia DR3 FLAME where available; the TIC assumes roughly solar composition, which halo stars don't have. The model is averaged over each exposure (10-minute bins, 30-minute FFIs): without that, smeared ingress and egress made transits look longer and the implied density too low. The light curves are already corrected for neighbours' light, so the fitted radius is used as is (an extra dilution correction once made injected 1 R_J planets look like 3 R_J stars). On TIC 94043169 (an EB 101″ away) it finds a 6.2 R_J companion and a density 0.12× the star's; on TOI-324.01 the ratio is 0.75. | implied density < 0.1× or > 10× the star's (significantly); or the companion is > 2.2 R_J | density off by more than 3× (eccentric orbits shift it by up to ~3×); grazing (b + Rp/R* > 1 with Rp/R* > 0.2) |
| **timing** | The mid-time of every individually detected transit (SNR ≥ 4), from a box slid across it, compared with the linear ephemeris. Real planets keep time (variations of minutes); noise and systematics strung into a "period" don't. A box's timing is uncertain within a flat-topped plateau, so errors are floored at three grid steps. | transit times scatter by > 25% of the duration (and χ² p < 0.001); or odd and even transits arrive > 10σ and > 10% of the duration apart (an eccentric EB at half its period; LEO-Vetter's OE_T) | scatter > 15% of the duration (χ² p < 0.001); odd/even timing > 4σ |
| **single_event** | From LEO-Vetter (Kunimoto et al. 2025): the share of the SNR carried by the strongest transit. With few transits, one dominant event is a scattered-light ramp or an outlier. | ≤ 10 transits and one carries > 80% of the SNR | > 60% |
| **asymmetry** | After LEO-Vetter's ASYM test: the folded dip's left and right halves, mirrored and compared in six bins, centred on the transit fit's mid-time (a few minutes' epoch error makes a deep transit look lopsided; TOI-6342.01). Ramps and systematics are lopsided; transits aren't. | > 8σ and the halves differ by > 30% of the depth | > 5σ and > 20% |
| **deblend** | `halo/deblend.py`: forced PSF photometry of the target and every Gaia neighbour down to G_target + 4 in each TESScut cube (positions with proper motion, PSF width calibrated on the direct image, background plane; stars within 0.3 px merged), giving each star its own light curve, folded at the ephemeris. The star losing the most light is the eclipser; a bright eclipse leaks into the fitted amplitudes of its neighbours, so the target "dipping" doesn't clear it. On TIC 94043169 it names the 101″ EB (32.5% eclipse, 983σ); on TIC 165795980 it names the ZTF-confirmed EB 4.7″ away as an unresolved possible source. | a neighbour ≥ 1 px away eclipses (≥ 5σ) and loses > 3× the light the target does | the target dips but so does a neighbour; or a merged (< 0.3 px) neighbour is bright enough to be the source |
| **badtimes** | `lmc halo badtimes` builds a map of camera-wide bad times: windows when several unrelated stars on the same TESS camera (tess-point) dip together, at ≥ 5× the camera's chance rate. Built from the single-transit search, its 408 windows cover ~5% of the data but contain 52% of all single dips (in sector 94, camera 2, 165 of 208 halo stars dip together). Applied in the vetting report; search-v4 also removes these times before searching. On the calibration TOIs it rejects no confirmed planet. | > 50% of the transits' SNR comes from bad times | > 25% of the SNR or of the transits |
| **model_fit** | LEO-Vetter's model-fit test: the transit model (physics test) against a straight line over the data within 3 durations of the transits, by AIC. | ΔAIC < 60 with ≤ 10 transits, < 30 with more | |
| **neighbours** | For each Gaia star within 126″ (6 pixels): how deep its eclipses would need to be to produce our dip, given its brightness and how much of its light reaches the aperture (eclipses up to 50% deep count as plausible). Settled together with the pixel test. | | a neighbour within 10″ (unresolvable by TESS) could do it; or a farther one could and the pixel test couldn't locate the source |
| **gaia_rv** | Gaia DR3 for the target: RUWE (> 1.4 suggests an unresolved companion) and RV variability. Gives an approximate upper limit on a companion's mass from the scatter of the RV epochs. | RVs vary (p < 0.01, renormalised GoF > 4, ≥ 10 epochs: a spectroscopic binary) | RUWE > 1.4 |
| **ztf** | Ground-based check with ZTF (1″ pixels, ~2″ seeing, 2018 onwards; `halo/ground.py`, run by `lmc halo ztf` before `vet-report`). Folds the ZTF light curves of the target and of its neighbours at the TESS ephemeris. Neighbours (`capable_neighbours`, since 2026-10-19): every Gaia star within 30″ bright enough to make the dip by eclipsing completely, nearest first (up to 10), plus any star the pixel or deblend test blamed, wherever it is (`lmc halo ztf --vet-job`). The first version took the 6 brightest stars within 30″ and at most 5 mag fainter than the target, and so missed the culprits behind two halo-search-v2 shortlist candidates: a G = 19.1 eclipsing binary 17″ from TIC 324339522 (7th by brightness), and a G = 17.2 eclipser 21″ from the G = 12.0 TIC 307245268 (5.2 mag fainter, yet a 6% eclipse on it makes the 517 ppm dip). Each light curve is first divided by the per-exposure median of comparison stars of similar brightness 60–160″ away, which removes frame-level zero-point errors that otherwise make every star in an exposure "dip" together. A refined fold (small period/phase grid) is recorded but not used for verdicts, since on correlated data it finds spurious dips. Only north of dec −31°; saturates above r ≈ 12.5. | a neighbour dips at SNR ≥ 5 (≥ 5 in-transit points) by 0.3–3× the depth it would need to mimic the signal, and the target doesn't (or has no usable ZTF data, e.g. saturated); or the target's ZTF depth + 3σ is below 40% of the TESS depth (ruled out on the target) | dips on both the target and a neighbour; or a dip on the target of the wrong depth (outside 0.4–2.5× TESS). A significant *brightening* of the target at the ephemeris (> 3σ) means its ZTF photometry is unreliable there: n/a |
| **atlas** | The same check as **ztf**, with ATLAS forced photometry (`halo/atlas.py`) for stars ZTF can't see: south of dec −31° (ATLAS's Chile and South Africa units, since ~2022), or where ZTF is saturated or inconclusive. ATLAS has 1.86″ pixels and observes every 1–2 nights. Photometry is on the *reduced* images at the proper-motion-corrected position: on difference images, a fast-moving halo star leaves epoch-dependent residuals (±2,400 µJy scatter for TOI-6342.01's host, against ~1% on reduced images). Each filter and camera unit is normalised separately, and spikes are clipped while dips are kept. Each position is one request to a public queue (~15–20 min), so it runs only for chosen targets (`atlas_check`), 4 requests at a time, all cached. Needs an API token in `~/.config/lmc-transits/atlas-token`. Validated on TOI-6342.01: 4.5% ± 0.35% (SNR 12.7) against TESS's 3.2%. | as **ztf** | as **ztf** |
| **triceratops** | Statistical validation with TRICERATOPS (Giacalone et al. 2021; `halo/validate.py`, own venv, minutes per star, so run for the shortlist and the calibration sample) from `jobs/triceratops.json`. Thresholds are the published ones. On our calibration runs: 13 of 15 confirmed planets pass, 1 fails; 9 of 13 false positives fail, 4 warn. | likely false positive: FPP > 0.5 or NFPP > 0.1 | inconclusive (between the planet and false-positive thresholds) |
| **leo** | LEO-Vetter (Kunimoto et al. 2025), the published Robovetter-style TESS vetter, run on our own light curves (`lmc halo leo`, `jobs/<search job>/leo.json`). Only its objections that rejected no confirmed planet on the calibration TOIs fail a candidate (0 of 253; `leo.FAIL_REASONS`); failing on any LEO objection would catch 5.2% more false positives but wrongly reject 4.0% more planets. | an unphysical transit duration for the star, or a radius too large for a planet | any other LEO false-alarm or false-positive flag |
| **null** | Stage 3, applied to this candidate (added by `vet-report`) | see above | see above |

### What each test can and cannot see

- **Resolution.** TESS pixels are 21″. The pixel and centroid tests can tell the target
  apart from a star ≳ 10″ away. They *cannot* separate stars within ~10″, or a companion
  that Gaia doesn't resolve (≲ 1″). Such stars are listed by the neighbours test. The
  ZTF test covers the 2–10″ range in the northern sky. Anything else needs dedicated
  ground-based photometry.
- **Faint candidates.** A shallow dip gives a faint difference image. Below SNR 4 the
  pixel test reports n/a, not pass. If the light curve's SNR says the dip *should* be
  visible and it isn't, that's a warning: the dip isn't where the light curve puts it.
- **The Gaia RV limit is rough.** It assumes the RV epochs sample the orbit and uses
  only the combined error. It rules out heavy stellar companions (typically ≳ 100 M_J
  for these halo stars). It cannot tell a planet from a brown dwarf.
- **Shape needs SNR.** At low SNR the V-vs-U distinction is not constrained, and the test
  says so.

### Output

- **Dashboard:** a *Vetting* column and filter on the Results page, and a *Vetting* tab in
  the candidate drawer. The tab shows the verdict of every test with its numbers, the
  per-transit plot and the difference images. In the images: cyan + is the target, white
  circles are Gaia stars (larger = brighter), red × is the fitted source position.
- **`jobs/halo-search-v1/vetting.parquet`:** one row per candidate, with the known
  status, every test's verdict, and the reasons for fails and warnings.
- **`jobs/halo-search-v1-vet-v1/`:** full per-candidate reports and the figures.
- **Coordinator annotations** (`kind = "vet"`), available through
  `/api/results?vet=pass|warn|fail|unchecked`.

### Validation on known objects

Candidates the known-object check had already explained are vetted too. They are
controls:
- a contaminated signal should fail the pixel or aperture test;
- a TOI should not fail.

Current numbers are in [candidates.md](candidates.md), and the history is in
[run-log.md](run-log.md). Examples:
- **TIC 94043169:** the known-object check found a Gaia/ASAS eclipsing binary 101″ away
  with the same 3.047-day period. The pixel test independently names that same star,
  Gaia DR3 3040263557636655616 (G = 11.1, 101″), as the source: centroid offset 106″ ± 1″.
  The aperture test also fails, with the dip 5.7× deeper in the large aperture.
- **TOI-324.01 and TOI-6342.01:** warnings only (aperture ratio 1.27×; V shape and RUWE
  1.98). Neither fails.
- **TOI-5962.01:** dispositioned false positive by TFOP. It passes our tests except
  *neighbours*: a G = 14.6 star 10″ away could produce the dip with 7% eclipses. TESS
  can't resolve that; ground-based photometry can, which is presumably how TFOP ruled it
  out. This is the resolution limit described above.

## Outputs for people

- **[candidates.md](candidates.md)**, generated by `lmc halo ledger` (and at the end of
  `vet-report`):
  - the funnel from search to shortlist, with what removed candidates at each stage;
  - the shortlist;
  - how the controls fared;
  - every rejected candidate with its stage and reason.

  Commit it after each regeneration, so git keeps the history of the list.

## By-products

Rejected candidates are not wasted. The vetting usually says *where* a signal really
comes from, and those stars are real variables, some of them uncatalogued. Two reports
collect them.

**[byproducts.md](byproducts.md)** (`lmc halo byproducts`, `halo/byproducts.py`) covers
the stars behind rejected signals:
1. **Collect** every star named as the true source of a candidate's signal. The ZTF test
   names a neighbour that dips by the expected depth (strong evidence). The pixel test
   names the Gaia star its difference-image fit prefers (good to ~10″; it can only choose
   among Gaia stars).
2. **Catalogue check at the source's own position** (5″): VSX, ASAS-SN, ZTF periodic
   variables, both TESS EB catalogues, TESS short-period variables, Gaia DR3 variability
   classes and EBs, and SIMBAD. The known-object check only looked around the *target*,
   and only for matching periods.
3. **ZTF validation** of the source where it's north of dec −31°:
   - is the eclipse in its own ZTF light curve at the TESS period;
   - do alternate eclipses differ (true period 2P);
   - is there a secondary eclipse.

**[notable.md](notable.md)** (`lmc halo vet --vet-job halo-search-v1-ebvet-v1 --disposition
likely_eb,insufficient_events --status new,known_host,known_eb`, `lmc halo ztf
--disposition likely_eb,insufficient_events …`, then `lmc halo notable`;
`halo/notable.py`) covers signals on the halo stars themselves. The search classified
thousands of signals there as likely EBs, and a few dozen as having too few transits to
search properly; most are in no catalogue. They go through the same deep vetting and ZTF
check, which decides:
- **location:** on the halo star, on a neighbour, or undetermined;
- **reality:** consistent eclipses, not tied to data gaps;
- **the true period.**

The catalogued halo EBs (`known_eb`) are vetted as controls.

An eclipsing binary on a halo star that no catalogue lists is a small discovery in its
own right. Halo binaries probe how old, metal-poor and partly accreted stars form in
pairs, and detached ones can give masses and radii without stellar models. New variables
are reported to the AAVSO's VSX, which takes submissions from amateurs with the
supporting data.

## Keeping the vetting honest

- **Calibration on known TOIs** (`lmc halo calibrate`, `--report` → [calibration.md](calibration.md)):
  - ~640 TOIs with TFOP answers (confirmed/known planets, false positives, false alarms),
    searched and vetted like our candidates;
  - vetted *at their catalogued ephemerides*, so the vetting is measured separately from
    the search;
  - gives the rate at which each test rejects real planets and catches false positives,
    broken down by kind of false positive.
- **Injection through the vetting** (`lmc halo inject-vet`, `--report`): synthetic planets
  put into real light curves, apertures and pixel cubes, then vetted. This covers sizes
  and periods where few known planets exist. Its first trial found three rules that
  rejected real shallow planets ([run-log.md](run-log.md)).
- **Regression suite** (`lmc halo regress`, `tests/golden/vet_cases.json`): known cases
  (real candidates, confirmed blends, injected planets) that every rule change must still
  get right. It exits with code 1 if an outcome changes. Run it before committing a rule
  change.
- **Human review** (dashboard drawer → *Review*):
  - a checklist (individual transits, shape, odd/even and secondary, pixels, neighbours,
    catalogues, the star), a verdict (planet candidate / likely false positive / unsure),
    notes and the reviewer's name;
  - stored as `review` annotations and shown on the Results and Shortlist pages and in
    the ledger.

  Nothing goes to ExoFOP without one.

## Stage 5: what this project cannot do

A candidate that passes everything here is a *vetted candidate*, not a planet. The
remaining steps, roughly in order:

1. **Check ExoFOP again.** Someone may have started observing it since our catalogue
   download. ExoFOP's target page is linked from the drawer.
2. **Statistical validation** with [TRICERATOPS](https://github.com/stevengiacalone/triceratops)
   (Giacalone et al. 2021), now part of the pipeline (`halo/validate.py`). It computes the
   probability that the signal is a planet on the target rather than any false-positive
   scenario it models: an EB on the target, a hierarchical EB, a background EB, or a
   planet or EB on each nearby star. It gives FPP and NFPP. Thresholds:
   - **validated:** FPP < 0.015 and NFPP < 0.001;
   - **likely planet:** FPP < 0.5 and NFPP < 0.001;
   - **likely false positive:** FPP > 0.5 or NFPP > 0.1.

   It runs in its own virtual environment (`~/.local/share/lmc-transits/tri-venv`, since
   it pins numpy < 2 / scipy < 1.14) through `scripts/triceratops_run.py`, takes minutes
   per candidate, and is meant for the shortlist.
3. **Report it.** Submit it as a CTOI (Community TESS Object of Interest) on ExoFOP.
   That's how amateurs and independent teams hand candidates to the TESS Follow-up
   Observing Program (TFOP). Submitting needs an ExoFOP account.
4. **Ground-based photometry** (TFOP SG1) to clear neighbours within ~10″ and confirm the
   transit is on target. Amateur observatories contribute here too.
5. **Spectroscopy** (TFOP SG2/SG4): rules out eclipsing binaries through RV variation,
   then measures the planet's mass.

For halo stars there is one more step that matters for this project's question:
**chemistry** (APOGEE / GALAH / LAMOST abundances) to show whether the host was born in
a dwarf galaxy the Milky Way absorbed ([track-a.md](track-a.md)).
