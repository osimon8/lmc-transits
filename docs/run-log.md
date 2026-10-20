# Run log

A lab notebook: what was run, with which code and settings, what came out, and what
went wrong. Newest first. Times are US Pacific. Code versions are git commits (the
coordinator records the version that ran each task in `tasks.code_version`).

Conventions: a job id never changes meaning. A new configuration gets a new id (`-v2`),
and superseded jobs stay in the database, marked cancelled where relevant, so old
numbers remain reproducible.

---

## 2026-10-19/20: methodology review (docs/methodology-review.md)

- `lmc halo yields`: the survey's power is in giant planets (halo: 4.6 expected under
  disc-like rates vs 0.7 metallicity-scaled), not sub-Neptunes; validated on TOIs (6.1
  expected recoveries, 6 made).
- Search v6 (density-scaled durations and window) recovers 23/36 missed long-transit
  injections (v5: 10) but raises nulls 24 -> 39 on 2,000 halo stars: not adopted.
- `lmc halo nss`: Gaia DR3 orbits; close binaries 1.5-3x commoner in the halo at matched
  parallax. TIC 388919995: Gaia M2 sin i >= 78 M_J at 0.75 d, eclipsing in TESS.
- Control sample: vetted inverted-light-curve null (control-search-v2-null-invert-vet-v1),
  ZTF + LEO on its survivors. occurrence.py: vetted-null weights, vetting completeness 0.79
  (was 0.52 over all injections, inflating rates ~1.5x).
- **Fair comparison** (`lmc halo occurrence --fair`): confident giants, halo 1 vs 4.05
  expected (disc-like), disc 6 vs 7.85; halo/disc ratio 0.49 (0.19-1.07).
- small-planet injections (inject-small-v5) queued to check the Neptune efficiency.

---

## 2026-10-19 afternoon: vetting audit (docs/audit-2026-10-19.md), search v5

- Calibration: vetting rejected 32.8% of confirmed planets. Revised (all measured on our
  data): null test vetted on both sides as in Kepler DR25 (warn only); physics by a
  constrained refit; Gaia RV fails at gof > 10; deblend and LEO fixes. Combined: 20.4%
  wrongly rejected, 73.4% of false positives caught (before ZTF/ATLAS/TRICERATOPS/LEO).
- Search stage: unmasked detrending made deep transits on evolved hosts look like EBs.
  **SEARCH_V5** sets a signal aside as an EB only if the unmasked test and a transit-masked,
  red-noise re-test agree: halo injections lost 9.4% -> 3.1% (hosts > 2.5 R_sun 32.6% ->
  9.4%), Prsa EBs still set aside 92.8% -> 91.8%. `halo-search-v5` submitted (replaces
  the never-started v3); the new-sector refresh uses v5.
- Halo shortlist (halo-search-v2-vet-v6, new rules): 4 weak candidates (SNR 9.4-10.6).
  TIC 370751776 out: TRICERATOPS FPP 1, and physically so (host 3.46 R_sun, a/R* ~ 1.1).
- **Bug (mine):** `repack` left jobs cancelled, so control-search-v2,
  halo-search-v2-null-scramble, halo-single-v1 and halo-search-v3 sat idle from 18 Oct
  19:34 ("waiting for workers"). Fixed and resumed.
- To do for like-for-like occurrence rates: the disc control sample and the completeness
  injections with v5 as well.

---

## 2026-10-19: overnight run, hung tasks, vetting fixes, external vetters as tests

- **orion idle for 6.5 h** (05:35-11:55): every slot was blocked in a MAST read with no
  timeout, and the ML training inventory had 3 tasks hung since 19:35. Heartbeats kept the
  leases alive. Fix: per-task wall-clock limit in the worker (SIGALRM; 20 min inventory,
  1 h otherwise; `TaskTimeout` is a BaseException so per-star `except Exception` can't
  swallow it). Released 5c4577e31f.
- **halo-features-v1**: 471 of 3,055 tasks crashed on an empty sector. Fixed (skip empty
  sectors, per-star isolation) and re-queued.
- **inject-vet-v6** (first run with pixel-level injection matching the deblend fit): 48%
  of injected planets fail overall, but 107 of 300 have SNR < 7 and couldn't be found by
  the search. On the detectable ones (SNR >= 7, n = 185): 21% wrongly rejected, against
  14% in v4; the rise is the pixel and deblend tests, whose cost v4 couldn't measure.
  The report now leads with the detectable rate.
- **inject-neb-v1**: 98% of injected nearby eclipsing binaries rejected; the pixel test
  names the right star in 63%.
- **calib-vet-v6**: 84% of false positives rejected (80% in v5), 33% of confirmed planets
  wrongly rejected (27%).
- **deblend**: culprit eclipses must be physical (0 < depth <= 1): faint neighbours with
  near-zero fitted flux produced "801%" eclipses.
- **ZTF neighbour selection** (`ground.capable_neighbours`): the old selection skipped
  the eclipsing neighbours of TIC 324339522 and TIC 307245268; see vetting.md.
- **New report tests**: `triceratops` (published thresholds) and `leo` (only the LEO
  reasons that rejected no calibration planet fail).

---

## 2026-10-18 late evening: new ideas (bad times, deblending, NEB injection, anomalies, occurrence)

[ideas.md](ideas.md) has the list and status.
- **Bad-time map** (`lmc halo badtimes`): 408 camera-wide windows hold 52% of all single
  dips in ~5% of the data (in sector 94, camera 2, 165 of 208 halo stars dip together).
  New `badtimes` vetting test: 52 of 281 halo candidates fail, 0 of 299 confirmed planets;
  search-v4 masks these times.
- **Deblended light curves** (`halo/deblend.py`, test `deblend`): forced PSF photometry of
  every Gaia star in the cutouts. It names the eclipsing star:
  - TIC 94043169: the 101″ EB (32.5%, 983σ; the target's dip is leakage);
  - TIC 165795980: the ZTF-confirmed EB 4.7″ away, unresolved;
  - TOI-6342.01: passes.
- **NEB injection** (`--kind neb`) found two bugs on its first try:
  1. Injection used a target-only PSF fit that crowded fields pulled to its bounds:
     negative flux in 2 of 5 cutouts, so injected planets *added* light in the cubes. The
     pixel-level results of inject-vet v1–v5 carry this. Injection now uses the
     deblending's flux (injected = measured, ratio 1.00).
  2. The pixel test's "is a dip there?" gate looked only at the target's amplitude, so an
     eclipse wholly on a neighbour read as "too faint". Now the strongest source.
  After the fixes, the pixel test catches 4 of 4 test NEBs.
  Stale validation jobs were cancelled and rerun as calib-vet-v6, inject-vet-v6,
  inject-neb-v1 and halo-search-v2-vet-v5.
- **Anomaly detection** (`halo/features.py`): ~20 light-curve features per star on the
  cluster, then an isolation-forest ranking.
- **Occurrence driver** ready; a chain runs control vetting, then occurrence, when
  control-search-v2 and inject-v2 finish.

## 2026-10-18 evening: literature comparison and what we took from it

Research write-up: [literature-comparison.md](literature-comparison.md); every source:
[references.md](references.md).
- **Bashi, Kunimoto et al. 2026** (arXiv:2605.19000) ran essentially our Track A (Gaia DR3
  halo dwarfs, TESS QLP, BLS, LEO-Vetter). Cross-checks:
  - TIC 7262939: their FP is one of our 18 halo EBs.
  - TIC 263176654: their accreted candidate; we found it at half its period and called it an
    EB. That led to the alias refits.
  - TIC 421991589: their in-situ candidate isn't in our target list.
  - TOI-324.01: likely an EB, so its regression label was changed.
- **Implemented:**
  - period-alias refits (search-v3);
  - transit-masked detrending in vetting, with a window ≥ 3 durations (an 11-h transit
    lost 89% of its depth to the 0.75-d window);
  - Bashi+2026 in the known-object check;
  - scrambled-orbit null test (`halo-search-v2-null-scramble`, running);
  - four LEO-style tests (single-event domination, asymmetry centred on the fitted
    mid-time, transit-vs-line ΔAIC, odd/even timing);
  - LEO-Vetter as an independent second vetter (`lmc halo leo`);
  - pink-noise SNR (search-v3);
  - ephemeris matching (`lmc halo ephem`);
  - occurrence-rate method (`halo/occurrence.py`).
- **Ephemeris matching:** 37 halo candidates share TESS-orbit-period epochs with signals on
  other stars (scattered light: the new `ephem` test fails them when ≥ 3 stars share it).
  The shortlist matches nothing. A first apparent match of TIC 1735640 with a 60%-deep
  Prša EB 1.6° away was ruled out: periods differ by 3.8e-4 (20× the error), and the
  durations are 7.4 h vs 1.3 h.
- **LEO-Vetter on our light curves** (first 310 calibration TOIs): keeps 84% of confirmed
  planets (our rules: 73%), but rejects only 70% of FPs (ours: 80%; it has no pixel tests).
  The two vetters are complementary.
- **Validation v4** (final rules before tonight's additions): confirmed planets wrongly
  rejected 27% (morning: 41%); injected halo planets 14.3% (26.2%); FPs rejected 80%
  (1% pass outright). v5 (with tonight's tests) is running.
- **ML training set** (`halo/mltrain.py`): 3,444 stars (747 TOI planets, 848 TOI FPs,
  766 Prša EBs, 1,083 Tey+2023 false alarms) plus 1,000 injected halo planets; the
  643 calibration TOIs are held out as the test set.
- **orion ran out of memory** (worker 10 slots + analyses): swap full, OOM kills, Tailscale
  stalls, dropped remote connections. Worker now 6 slots plus a memory guard;
  `~/network/increase-swap.sh` is pending (sudo).

## 2026-10-18 13:00: injection findings, safe releases

- **inject-vet-v1 breakdown** (300 synthetic 0.4–1.5 R_J planets, 168 with event SNR ≥ 9):
  26% of detectable injections failed at least one test. Two causes, both affecting real
  candidates too:
  - *physics* (12%): the planet radius was corrected for neighbours' light a second time
    (SPOC/TESS-SPOC/TGLC light curves are already crowding-corrected), so 1 R_J planets
    came out as 2–8 R_J "stars". Now judged on the measured radius; the neighbour-model
    value is kept as `rp_rjup_if_diluted`.
  - *events* (11%): per-transit errors ignored correlated noise, so constant transits
    showed χ²/dof 2–4. Errors are now scaled by β, measured from box depths at random
    out-of-transit times (`red_noise_beta`).
  - Rerun under the new rules as **inject-vet-v2** (same seed, same planets).
- **NaN proper motions** (truthy, so `pmra or 0` passed NaN on) broke the calibration ZTF
  position for one TOI and would misplace the target in the pixel test. Fixed.
- **TRICERATOPS** timed out on stars with 8+ sectors; capped at 4 sectors spread over the
  data. TIC 241263685 (shortlist #1): FPP ≈ 1, likely false positive (V-shaped, RUWE 6.7).
- **Dashboard:** findings page 500 (NaN in JSON) fixed for every endpoint; the sky view now
  places control and calibration stars. Job ETAs from recent throughput. The Shortlist
  lists the 18 strong halo-EB findings.
- **Coordinator now runs released snapshots** (`scripts/release_coordinator.py`):
  tests + smoke test on a DB copy before switching; first release e37a4e1a9a.

## 2026-10-18 afternoon: hardening the vetting (steps 1-3), first findings

New tests:
- **products:** the dip in other reductions, including Gaia-deblended TGLC.
- **detrending:** the signal under five detrendings.
- **physics:** a limb-darkened transit fit, with the transit-implied stellar density
  compared against Gaia FLAME / TIC mass and radius, and the companion's size after the
  dilution correction.
- **timing:** per-transit mid-times.
- **atlas:** the ZTF-style ground check with ATLAS forced photometry, for the south.

The method for each is in [vetting.md](vetting.md).

**Calibration set** (`lmc halo calibrate`, [calibration.md](calibration.md) when done): 643
TOIs with TFOP answers (299 CP/KP planets, 288 FP, 55 FA, after cross-matching), randomly
drawn from those with 0.5 < P < 20 d and T < 13.5.
- They are searched with v2 (`calib-search-v2`), which measures recall.
- They are vetted at their *catalogued* ephemerides (`calib-vet-v2`), which measures the
  vetting error rates.
- ExoFOP's TOI download returned the text "Array" today, so the 2026-10-17 copy is used
  (kept as `catalogs/toi_raw.csv`).
- Bug found and fixed: `submit_search` only knew the halo and disc population names and
  silently skipped the calibration stars. It now submits every population.

**Injection through the vetting** (`lmc halo inject-vet`, `inject-vet-v1`): 300 synthetic
planets (0.4–1.5 R_J, 1–15 d) on random halo stars, put into the light curves, all QLP
apertures and the TESScut cubes, then vetted at the injected ephemeris.

**A 4-star trial before the full run found three rules rejecting real shallow planets**
(0.4–0.7 ppt, light-curve SNR 5–27):
1. **Pixel test.** In a weak difference image, image systematics and other stars'
   variability can dim more at our ephemeris than a shallow on-target planet, and the
   fit blamed faint stars 26–152″ away.
   - It now asks whether **the target itself dims by ≥ 50% of the depth the light curve
     implies, at > 3σ** (its PSF amplitude in the difference image against depth × its
     flux). If so, the pixel test can only warn.
   - A candidate source must dim significantly (brightenings and noise were lowering χ²
     too).
   - The free centroid only counts when its fit has dimming SNR ≥ 6.
   - Controls: TIC 94043169 (EB 101″ away) still fails, on the right star; the target
     dims by ~0. TIC 165795980 (EB 4.7″ away) now warns at the pixel level, since 0.2 px
     can't be resolved; ZTF still fails it.
2. **Events test.** "Signal relies on transits next to gaps" fired on weak signals just
   because their clean-transit SNR was below 5. It now also needs dropping those transits
   to cost > 40% of the SNR.
3. **Centroid test.** A 4σ centroid shift on a 0.7 ppt transit implied a 14″ ± 5″ offset
   (< 3σ) but failed. It now needs the offset itself to be > 3σ, and the shift > 4σ.

Because of these changes, `calib-vet-v1` was cancelled at 74/643 and rerun as
`calib-vet-v2`. The halo candidates will be re-vetted with the final rules once the
calibration has checked them.

## 2026-10-18 05:50: halo-search-v2 complete, vetted

**Search v2** (built-in null, gap-aware peaks) on the same 20,961 halo stars, across orion
and the Windows desktop (RTX 3080 Ti) in about 4.5 hours; 0 failures.
- 281 candidates (v1: 323); 127 in the period pile-ups (v1: 166).
- Known check: 111 unexplained (v1: 114).
- Deep vetting removed 101 (first failed test: 64 pixels, 15 events, 9 ZTF, 9 aperture,
  2 Gaia RVs, 2 centroid). The null test (now built into the search) removed 6.
- **Shortlist: the same 4 as v1**: TIC 241263685, 291807310, 354203422 and 1735640, all
  with warnings. The shortlist doesn't depend on the search details.
- Ledger: [candidates-halo-search-v2.md](candidates-halo-search-v2.md).
- Gaia DR3 EB neighbours now come from VizieR (I/358/veb); the archive's upload
  cross-match failed all night.

## 2026-10-18 night: non-planet findings, broadened search started

**By-products** (`lmc halo byproducts` → [byproducts.md](byproducts.md)). 202 rejected
signals were traced to a specific neighbouring star (pixel test, ZTF, or both).
- **19** of those stars are already catalogued at exactly our period (VSX, Gaia DR3 EBs,
  ASAS-SN, ZTF). That independently confirms the pixel test points at the right star.
- **21** are catalogued variables without a matching period.
- **162** are in no catalogue. **10** of them are confirmed independently as eclipsing
  binaries in their own ZTF light curves (3–27% eclipses), e.g. Gaia DR3
  902190526573373184, the neighbour of TIC 165795980 (6.8%, P = 3.984 d). The rest rest
  on the pixel test alone.

**Halo eclipsing binaries** (`halo-search-v1-ebvet-v1`: deep vetting of 1,113 signals the
search called likely EBs or too-few-transit events, statuses new/known_host/known_eb; then
`lmc halo notable` → [notable.md](notable.md)).
- **Controls:** 35 of 47 catalogued halo EBs are placed on the target, 9 on a neighbour
  (some of those may be catalogue misattributions), 3 undetermined.
- **Uncatalogued likely-EB signals:** 1,019 vetted.
  - 848 come from a neighbour.
  - 29 sit on the halo star itself, of which **18 are consistent: new halo EBs**. That
    includes detached systems on accreted stars, e.g. TIC 104062113 (23% eclipses, 15.36
    d) and TIC 54194614 (6.5%, 4.7 d), and a very metal-poor one, TIC 129767319 ([M/H] =
    −1.76, 37.2 d).
- **Few-transit events:** 2 on the target and consistent: TIC 278664654 (26.6%, a
  long-period EB) and TIC 172227956 (accreted; two 5%-deep, 2-hour dips).
- **Rule changes**, made while checking the results:
  - eclipse-depth consistency is judged within odd and even eclipses separately (an EB
    found at half its period alternates primary and secondary);
  - contact/ellipsoidal binaries (duration / period > 0.08) are judged on the halves test
    only, since their brightness varies continuously and a box "eclipse depth" means
    nothing for them.

**Operational problems found and fixed tonight:**
- **TESScut dropped connections** with 11 tasks downloading at once, and the pixel test
  then quietly reported n/a.
  - Now at most 3 TESScut downloads per machine, with retries; a persistent failure
    fails the task, which is then retried later.
  - 74 tasks (22 candidate vettings, 52 EB vettings) had fewer pixel sectors than they
    should have. They were re-run with the new `rerun` job action.
- **The Windows desktop's GPU** could not compile the search kernel (CuPy needs CUDA
  headers, and the desktop has only the driver), so 12 GPU tasks failed.
  - The GPU extra is now `cupy-cuda12x[ctk]`, which brings the compiler pieces via pip.
  - Workers test-compile the kernel before offering a GPU slot.
  - The desktop's RTX 3080 Ti then joined.
- **orion's worker stalled.** Any uncommitted edit made its code version "dirty", so it
  drained and restarted over and over. It now runs an installed copy of the coordinator's
  wheel, like every other worker.
- **The Gaia archive's async service** returned HTTP 500 all night. Queries now go to its
  synchronous endpoint first, in small slices. Flag columns are kept as strings: parsed
  as numbers, the 41-digit GSP-Spec flags overflowed.
- A centroid-test crash on a sector without centroid data.

**Broadened search, started** ([scaling.md](scaling.md)):
- **Search v2** (built-in null, gap-aware peak choice):
  - `halo-search-v2` is running on the 20,961 halo stars.
  - `control-search-v2` follows on the disc control samples.
- **Disc control samples:** 20,948 thin-disc and 20,948 thick-disc stars, each matched to a
  searched halo star. Medians: G 13.41 / 13.41 / 13.39, BP−RP 0.867 / 0.867 / 0.906,
  |ecliptic latitude| 31.0° / 30.9° / 31.8° (halo / thin / thick). Inventory:
  `control-inventory-v1`.
- **Injection-recovery** (`inject-v2`, 2,000 stars per population × 4 planets): submitted
  after the control inventory.
- **Expanded halo sample:** tangential velocity > 200 km/s, G < 16, ~150k stars. The Gaia
  query (2,000 slices) is running; TGLC light curves are supported for the faint ones.
- **Downloads** now come from the AWS open-data bucket first (1.75× faster from home).

## 2026-10-18 early: null test complete, ZTF check, final vetting report

**Jobs:**
- `halo-search-v1-null-invert` finished: 20,961 stars, 0 failures (139 earlier failures
  from the `code_version` bug were retried).
- ZTF check (`lmc halo ztf`) of all 323 candidates.
- `lmc halo vet-report` rebuilt every verdict; ledger regenerated
  ([candidates.md](candidates.md)).

**Null test** (`jobs/halo-search-v1/null_test.csv`). The inverted light curves produced
**316 "candidates"** against the real search's **323**. Outside the period pile-ups, by
SNR and period:

| | Real | Null (noise) |
|---|---|---|
| SNR 9–10 | 48 | 48 |
| SNR 10–12 | 35 | 45 |
| SNR 12–15 | 19 | 14 |
| SNR 15–30 | 25 | 18 |
| SNR ≥ 30 | 18 | 10 |
| P 0.5–1 d | 50 | 49 |
| P 1–2 d | 19 | 7 |
| P 2–5 d | 27 | 8 |
| P 5–10 d | 12 | 12 |
| P 10–15.2 d | 4 | 4 |
| P 15.2–20 d | 33 | 55 |

Real signals clearly outnumber noise only at 1–5 days and at high SNR. Below SNR ~12,
and at periods under a day or over 15 days, the candidate list is consistent with being
entirely noise. A future search should use a higher threshold there (or this
reliability as a weight); see [vetting.md](vetting.md).

**ZTF check:** 21 fail, 3 pass, 3 warn, 296 n/a.
- **n/a:** 96 south of ZTF's sky, about 35 saturated, the rest too shallow for ZTF.
- **Validation:**
  - **TOI-6342.01:** ZTF sees the dip on the target (3.67% vs TESS 3.19%).
  - **TIC 165795980** (the strongest unexplained candidate before ZTF): the dip is on
    Gaia DR3 902190526573373184, a G = 15.1 star 4.7″ away, which dips 7.1% (SNR 37) while
    the target stays flat (−0.02% ± 0.14%). This confirms what rule 8 above had flagged.
    **It's an eclipsing binary on the neighbour.**
- **ZTF rule changes** (each prompted by implausible results on the first run):
  - a comparison-star correction for frame-level zero-point errors (in TIC 23542737's
    field, every star "dipped" at the same epochs);
  - verdicts from the fold at the TESS ephemeris only (the refinement grid found
    spurious dips);
  - depth-consistency requirements;
  - an n/a when the target *brightens* significantly at the ephemeris (unreliable
    photometry).

**Final funnel** (unexplained = `new` or `known_host`):

| Stage | Left |
|---|---|
| search candidates | 323 |
| not explained by any catalogue | 114 |
| survive deep vetting incl. ZTF | 10 |
| survive the null test | **4** |

Of the 104 removed by deep vetting, the first failed test was:
- pixels: 67 (the dip is on another star);
- events: 13;
- ZTF: 11;
- aperture: 9;
- Gaia RVs: 2;
- centroid: 2.

**Shortlist (4, all with warnings, none passing cleanly):**
- **TIC 241263685:** SNR 71, P = 2.697 d, 2.2%, 1.9 R_J.
  - ZTF shows +0.94% ± 0.21% on the target (4.5σ) and nothing on neighbours.
    That's suggestive but below the 5σ threshold, so formally n/a. The pixel test puts
    the dip on the target.
  - But it is V-shaped and RUWE 6.7 suggests a companion: probably a grazing eclipsing
    binary, possibly in a triple.
- **TIC 291807310:** SNR 15.5, P = 4.021 d, 0.46%, 0.58 R_J (Saturn-sized) on an accreted
  halo star.
  - The difference-image centroid sits 10″ ± 2″ off the target; a G = 13.1 star 11″
    away could produce it.
  - South of ZTF's sky, so ATLAS would be the ground-based check.
- **TIC 354203422:** SNR 10, P = 0.500 d. Its own inverted light curve gives a stronger
  signal (SNR 12.3): weak.
- **TIC 1735640:** SNR 9.1, P = 1.811 d, 0.31%. Bin reliability 0.75; too faint for the
  pixel test.

## 2026-10-17 night: null test (running) and deep vetting of halo-search-v1

**Jobs:**
- `halo-search-v1-null-invert`: the null test, same 20,961 stars and config with
  inverted light curves; still running at the time of writing.
- `halo-search-v1-vet-v2`: deep vetting of all 323 candidates; 0 task failures.
- `halo-search-v1-vet-v1`: cancelled at 85/323 (rules changed, so new id; see below).

Code 3aa8e94 and later. Methods: [vetting.md](vetting.md). The current state of every
candidate is in the generated ledger, [candidates.md](candidates.md).

**How the list was refined** (unexplained = known status `new` or `known_host`):

| Step | Unexplained candidates | What changed |
|---|---|---|
| search | 323 candidates | SNR ≥ 9 and the search's vetting |
| first known-object check (TOIs, planets, TESS/Gaia EBs, VSX, pile-ups) | 117 | |
| extended catalogues (CTOIs, published lists, TESS 10k, Gaia orbits, SIMBAD, ASAS-SN, ZTF…) | 114 | one CTOI, one Gaia binary, one ASAS-SN variable |
| deep vetting, v2 rules | 19 | 95 fail; the pixel test is the most common reason (the dip is on another star) |
| + far-centroid rule (centroid > 1 px off at > 5σ fails even without a matching Gaia star) | 12 | 7 more off-target signals, e.g. TIC 325741196 (centroid 163″ away), TIC 180568094 (104″) |
| + null test on the first 8,073 stars | **5** | 7 in SNR/period bins where noise gives as many signals; provisional until the null job finishes |

**Controls** (candidates the catalogues already explained, vetted anyway):
- **Contaminated:** 20 of 22 fail, 19 of them on the pixel test.
  - TIC 94043169's source is pinned to the catalogued Gaia/ASAS EB 101″ away, Gaia DR3
    3040263557636655616, without using the catalogue.
- **Systematic (pile-up):** 152 of 166 fail on their own evidence, mostly pixels and
  events.
- **TOI-324.01 and TOI-6342.01:** warn but don't fail.
  - TOI-324.01: 1.27× deeper in the large aperture.
  - TOI-6342.01: V-shaped, RUWE 1.98.
- **The known false positives:** warn.
  - TOI-5962.01: G = 14.6 star 10″ away.
  - TOI-320.01: G = 18.0 star 4″ away, centroid 5″ off.

  Both are too close for TESS to resolve, which is presumably why ground-based follow-up
  rejected them.

**Rule changes made while looking at the controls** (each applied to every candidate,
not tuned to one):
1. **Pixel test, edge of the cutout.** 11-px cutouts cut off TIC 94043169's eclipsing
   neighbour at 101″, so a fainter star inside the cutout was named instead. Now 15-px
   cutouts and a 160″ neighbour list, stars just off the edge are allowed, and sectors
   are combined by each star's χ² gain (a star at the edge drops out of some sectors).
2. **Pixel test, unresolved stars.** TOI-320.01 "failed" because a star 4″ away fit
   marginally better. A fifth of a pixel can't be resolved. Now a fail needs the centroid
   itself displaced ≥ 0.5 px at > 3σ, with a 0.1-px systematic floor.
3. **Neighbours test.** It warned on every star, because crowded fields always contain
   something bright enough to mimic a dip. Now it warns only for neighbours within 10″,
   or when the pixel test couldn't locate the source.
4. **Pixels vs light curve.** A signal with light-curve SNR ≥ 10 that barely shows in the
   difference image (< 30% of the expected SNR) now gets a warning.
5. **Event consistency size threshold.** χ² excess must also be > 20% of the depth to warn
   (TOI-324.01 at SNR 151 tripped on percent-level scatter).
6. **Null test and pile-ups.** A period in a pile-up range was a fail; it's now a warning.
   TOI-324.01's 5.285-day period lies in the 5.25–7.25-day range.
7. **Far centroid.** A difference-image centroid more than a pixel off at > 5σ fails even
   when no Gaia star fits better (the source may be off the cutout). Without this, two
   signals 104″ and 163″ off-target stayed on the shortlist.

8. **Pixels pointing at a close neighbour.** In TIC 165795980, the best shortlisted
   candidate, the difference image prefers a G = 15.1 star 4.6″ away (Δχ² 156), and the
   centroid sits 4.7″ ± 1.3″ off the target, right on that star. The "unresolved" rule
   (2) had passed it silently. It's now a warning: TESS can't separate the two, but the
   data lean toward the neighbour.

Rules 1–5 changed the task code, so `vet-v1` was cancelled and everything rerun as
`vet-v2`. Rules 6–8 are applied when the report is built (`vet-report`) as well as in the
task code, so no rerun was needed.

**Shortlist (provisional, 5):**
- **TIC 241263685:** SNR 71, P = 2.697 d, 2.2% deep, 1.9 R_J. V-shaped, and RUWE 6.7
  suggests a companion: a grazing EB is likely.
- **TIC 165795980:** SNR 41, P = 3.984 d, 1.5% deep, 1.65 R_J on a 1.4 R☉ F star.
  - The difference image is compact and within 5″ of the target in all 4 sectors, but
    it leans toward a G = 15.1 star 4.6″ away (rule 8).
  - That star could produce the dip with 8% eclipses, and the dip is slightly deeper in
    the large QLP aperture (1.24×).
  - Most likely a blended EB on the neighbour. Ground-based photometry would settle it.
- **TIC 291807310, TIC 354203422, TIC 1735640:** SNR 9–16, warnings only.

## 2026-10-17 evening: extended known-object check on halo-search-v1

**Code:** 84894bb and later. **Run:** `lmc halo known`, same config as below. Added
catalogues (sizes as downloaded 2026-10-17):
- CTOIs: 5,138;
- TESS Ten Thousand EBs: 10,001;
- published TESS candidate lists: 2,354 entries;
- Kepler KOIs + K2 candidates: 11,370;
- Gaia DR3 transit candidates: 214;
- TESS short-period variables: 14,156;
- per-star queries for the 4,171 non-noise stars: Gaia DR3 orbits and variability
  classes, SIMBAD object types and attached planets, ASAS-SN and ZTF cone searches.

**Candidates by status (323):**

| Status | Before | Now | What moved |
|---|---|---|---|
| new | 117 | **114** | |
| known_pc | – | 1 | TIC 219422823: already **CTOI 219422823.01** (PC) at the same 3.9694-day period |
| known_binary | – | 9 | Gaia DR3 orbits (SB1 / astrometric, P = 6–960 d, none at our period); 8 of the 9 have our period in the 13-day pile-up |
| known_variable | 6 | 7 | adds TIC 404544477 (ASAS-SN rotational variable, P = 37.6 d) |
| systematic | 174 | 166 | 8 now explained more specifically (binary/variable) |
| contaminated | 22 | 22 | |
| toi / known_fp | 2 / 2 | 2 / 2 | TOI-320.01 (FP) is also in the Planet Hunters Triple-9 list as PC |

So of the original 117, three turn out to be catalogued elsewhere: one CTOI, one Gaia
binary at an unrelated period, and one ASAS-SN variable.

**Problems found and fixed:**
- **`code_version()` failed every task on the worker.** It reads `git diff` as text, and
  the worker's locale decodes as ASCII. Once an uncommitted edit contained "Prša", 139
  null-test tasks failed in a row. The diff is now read as bytes, and version reporting
  can never fail a task. The tasks were retried after the fix.
- The Gaia archive refused large `IN (...)` queries (HTTP 500) and dropped
  connections on upload jobs. Per-star queries now run in chunks of 200 that split on
  failure. Neighbour lists use VizieR's copy of Gaia DR3 (I/355/gaiadr3), which gives
  identical source ids (checked against the archive for a test field).
- SIMBAD's ADQL has no `CAST`; the query was rewritten.

## 2026-10-17: known-object check on halo-search-v1

**Run:** `lmc halo known --job halo-search-v1` (catalogues retrieved 2026-10-17;
`jobs/halo-search-v1/known_meta.json` has the exact times and config). Defaults:
neighbour radius 150″, period tolerance 0.3%, pile-up seed 5σ / grow 2σ, 0.02-dex bins.

**Period pile-ups found** in the best-peak periods of all 20,961 searched stars:

| Range (d) | Stars | Peak excess | Interpretation |
|---|---|---|---|
| 10.98–15.17 | 7,561 (36%) | 89σ | TESS's 13.7-day orbit (downlinks, momentum dumps, scattered light) |
| 5.25–7.25 | 1,208 | 7σ | half the orbital period |

Beyond the flagged ranges, the counts also **ramp up steadily from ~11 d to the 20-day
search limit** (from ~140 to ~1,000 stars per bin). That's red noise and long-period
trends piling up against the edge of the period grid. The pile-up detector looks for
local excesses, so it can't flag a ramp. The null test (inverted light curves, not yet
built) is the right tool to calibrate it.

**Candidates (SNR ≥ 9, passed vetting), 323 → by known status:**

| Status | Candidates | Notes |
|---|---|---|
| systematic | 174 | inside the pile-up ranges above |
| contaminated | 22 | catalogued EB/variable within 150″ at a matching period; e.g. TIC 94043169 (SNR 128) is a Gaia/ASAS EB 101″ away at exactly P = 3.0474 d |
| known_variable | 6 | e.g. TIC 304436833 (SNR 243, 5% dip, P = 10.63 d) is a Gaia DR3 rotational variable; an eclipse is still possible |
| toi | 2 | **TOI-324.01** (PC) and **TOI-6342.01** (APC), both recovered at their catalogued periods: independent validation of the pipeline |
| known_fp | 2 | TOI-5962.01 and TOI-320.01, both already ruled out (FP) by TESS follow-up. Our signal is the same one, which also validates the check. |
| known_eb, known_planet, known_host | 0 | |
| **new** | **117** | nothing in the catalogues explains them |

Of the 3,570 likely EBs: 1,687 systematic, 657 contaminated, 108 known variables,
42 known EBs, 1 known host, 2 TOIs, 1,073 new.

**What the 117 "new" candidates look like** (computed before the hysteresis change,
when there were 144; the proportions are similar):
- Most rest on QLP full-frame light curves only (126 of 144). Median 3 sectors.
- Implied radii, where TIC has a stellar radius (93 of 144): 39 below 0.7 R_J, 39 at
  0.7–1.5 R_J, and 15 above 1.5 R_J, which is too big for a planet, so most likely EBs
  or blends.
- 31 of the 117 have P > 15.2 d, in the long-period ramp described above: treat with
  extra suspicion.
- Population: about two thirds tagged accreted, one third unclassified. This mirrors
  the target list, which is mostly accreted.

**Conclusion so far:** the pipeline recovers known TOIs and agrees with TESS false-positive
calls; the dominant contaminant is instrumental (TESS orbit), then blended EBs. The
117 "new" signals are *unvetted* and expected to be mostly EBs, blends and
systematics; they are the input to the next vetting steps (null test, per-sector
checks, centroids; see [known-objects.md](known-objects.md#what-comes-after)), not
discoveries.

**Problems found and fixed while building the check:**
- The Gaia archive returns HTTP 500 for a 2,000-row upload cross-match. Now 250 rows
  per job, 4 in parallel, splitting a failing batch in half.
- **The Gaia archive rounds 64-bit integers in uploaded tables** (to float64), so
  source ids couldn't be used as the join key. Uploads now carry a small row index.
- **`DataFrame.iterrows()` upcast rows to float64** and rounded Gaia ids. This is the
  same class of bug as the DR2 one below, in new code. All row loops over catalogue
  tables now use `to_dict("records")`; a test pins the behaviour. Audited
  `submit_search`, which used `iterrows()` and was correct only by luck (the rows also
  held strings, so pandas didn't upcast); fixed, and the payloads verified
  byte-identical to the submitted ones, so task ids are unchanged.
- The `results` table had no index on `task_id`, making the sky view's join take 22 s;
  it now takes 1 s with the index.
- A dying task process (e.g. an OOM kill) broke the worker's process pool and crashed
  the worker on the next task. The worker now replaces the pool. Tested end to end.

## 2026-10-16 21:01 → 2026-10-17 02:54: halo-search-v1 (Track A search)

**Code:** 0f8e9f0. **Config:** window 0.75 d biweight, 10-min bins, P = 0.5–20 d (capped
at baseline/3 per star), SNR ≥ 9, backend auto (GPU when available).
**Input:** halo-inventory-v2: 20,961 halo dwarfs/subgiants with TESS light curves,
113,969 sector light curves (QLP 89,492; TESS-SPOC 21,349; SPOC 2-min 3,128).
**Run:** orion alone (10 CPU slots + RTX 2060), 5.9 h wall, 58 CPU-hours; 20,961 tasks,
0 failures, 0 retries.

**Output:** 323 candidates, 3,570 likely EBs, 278 with too few transits, the rest noise.

## 2026-10-16 20:41 → 21:01: halo-inventory-v2

**Code:** 0f8e9f0. 22,678 halo dwarfs/subgiants with a DR2 id → 22,591 matched in the TIC
(99.6%) → 20,961 with at least one TESS light curve (92%).

**Why v2:** halo-inventory-v1 (code c042c18) matched only 36% of stars to the TIC. Cause:
`build_targets` left-merged the DR2 ids, which turned the int64 column into float64
and rounded the 19-digit ids to ids of stars that don't exist. Fixed by keeping the
column as nullable `Int64`, with a guard in `submit_inventory` that refuses float ids.
v1 was cancelled at 66/114 tasks and left in the database.

## 2026-10-16 20:03 → 20:27: halo target list rebuilt

`lmc halo targets --refresh` with paged Gaia queries. The first version of the query
was silently truncated by the archive (10,320 of 64,636 rows). Queries now run in
`random_index` slices, each checked against a server-side `COUNT(*)` and split until
complete.

**Result:** 64,636 fast-moving RVS stars (d < 2 kpc, G < 14, |v_helio| > 180 km/s)
→ **30,401 halo stars** (Toomre velocity > 220 km/s): 20,993 accreted, 8,199
unclassified, 1,209 in situ → 22,681 dwarfs/subgiants (M_G > 2).

**Caveat on the population split:**
- Most "accreted" tags (20,468) come from orbit shape alone: e > 0.8 and |Lz| < 700,
  a Gaia-Enceladus-like orbit. Median e = 0.88, median Lz ≈ 0, consistent with a
  GSE-dominated local halo.
- Where GSP-Spec chemistry is usable (1,734 stars), it leans the other way: 1,209
  high-α (in situ) vs 525 low-α (accreted).
- GSP-Spec [α/Fe] has known biases that we don't correct yet, so the split is
  provisional ([track-a.md](track-a.md)).

## 2026-10-16 ~18:00: cluster smoke tests

`smoke-test`: 30 sleep tasks, done. `sim-dev-v1-cluster-test`: 20 tasks × 100 simulated
Rubin LMC stars on the GPU slot at ~0.14 s/star, done.

## 2026-10-16: Track B simulation (sim-dev-v1)

The full simulated LMC field (19k stars; 1,000 injected planets) at baseline-v5.3.7
cadence (715 visits): **0 of 1,000 planets recovered**, 2 false candidates, 211 EBs
flagged. Sun-like stars in the LMC are at r ≈ 23, where Rubin's single-visit
precision (several percent) is far worse than a giant planet's ~1% transit depth. That's why Track A (bright halo stars, TESS) became the
active track, and why ω Cen and the Sagittarius dwarf are the better Rubin targets
([targets.md](targets.md)).
