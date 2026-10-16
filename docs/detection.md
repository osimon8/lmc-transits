# Transit detection

Code: `src/lmc_transits/detect/`. CLI: `scripts/search.py`, `scripts/evaluate.py`.

```
python scripts/search.py   --dataset $DATA/sim-dev-v1 --out cands.parquet --workers 12 [--limit K]
python scripts/evaluate.py --dataset $DATA/sim-dev-v1 --candidates cands.parquet --out eval/
```

## Why not ordinary BLS

Rubin gives ~800 visits per star over 10 years, split across six bands, with
1–3 visits on a given night. A 3-hour transit every 3 days has a duty cycle
of ~4%, so only ~30 points fall in transit in total, and only ~7 of those
are r-band. At r ≈ 21 (σ ≈ 1% per visit) a 1% transit reaches SNR ≈ 5 in r
alone, but about 8 when all bands are combined. The search therefore:

* fits **all bands at once**, with a free zero point per band and one
  transit depth scaled per band;
* uses a period grid sized for a **10-year baseline**. Periods have to be
  sampled much more finely than for a 4-year Kepler dataset, so the grid is
  derived explicitly below;
* treats single-event and few-event "detections" as the main noise
  population, because on sparse data a single bad night can look like a
  transit.

## Modules

| Module | Role |
|---|---|
| `preprocess.py` | Clean and normalise one star → `PreparedLC` |
| `grids.py` | Period and duration grids |
| `bls.py` | Numba multi-band BLS kernel, peak selection and exact refinement |
| `vetting.py` | Exact sub-fits: odd/even, secondary, chromaticity, ellipsoidal, aliases, stellar plausibility; disposition |
| `stellar.py` | Main-sequence R★, M★ from magnitude (for vetting only) |
| `pipeline.py` | `process_star`, candidate table schema, parallel `run_search` |
| `io.py` | Streams `lightcurves.parquet` one object at a time |
| `evaluate.py` | Injection-recovery against `truth.parquet` (the **only** module that reads truth) |
| `synthetic.py` | Small stand-alone generator for tests and benchmarks (not the simulator) |
| `plots.py` | Per-star diagnostic figure (periodogram + folded light curve) |

## 1. Preprocessing (`preprocess.prepare`)

1. Drop `flag == True`, non-finite values and points with `flux_err ≤ 0`.
2. For each band, divide by the band's median flux. This gives relative
   flux and removes zero-point and colour differences between bands.
3. Optionally, subtract a **per-band, per-season median** (enabled by
   default). A new season starts at any gap longer than 60 d. A band-season
   needs ≥ 10 points to get an offset; otherwise it keeps the band-wide
   normalisation. This removes slow drifts (calibration changes, spots,
   long-period variability) without fitting anything shorter than a season,
   which sparse data can't constrain. A median of ~10 points with one or two
   in transit is barely affected by the transit.
4. Clip **upward** outliers only, iteratively at 4σ, where σ is the
   per-point error times a robust (MAD) scale factor. Dips are never clipped.
   Points below 30% of the median are dropped as unphysical.
5. **Error inflation:** multiply a band's errors by the robust scatter of
   `y/σ` when that is > 1. Errors are never shrunk. This keeps Δχ² on a real
   χ² scale even if pipeline errors are underestimated.
6. Centre each band on its weighted mean, and reference times to the
   weighted mean time (mid-baseline), which halves the phase drift across
   the baseline.

## 2. Multi-band BLS (`bls.py`)

### Model and statistic

For a point in band b, the model is `y = a_b − d·k_b·box(t; P, t0, T)`:

* `a_b` is a free offset per band;
* `d` is one shared depth;
* `k_b` is a fixed per-band depth factor for limb darkening (u 1.13,
  g 1.07, r 1.00, i 0.96, z 0.94, y 0.93). These are central-transit depth
  ratios for a ~6000 K dwarf averaged over b < 0.7. Set `band_factors = {}`
  (or pass `--achromatic`) for a pure box.

Inverse-variance least squares with the offsets profiled out gives a closed
form. Per band, with y′ = y minus the band's weighted mean:

```
s_b = Σ_in w y′      r_b = Σ_in w      W_b = Σ_all w      Q_b = r_b (1 − r_b/W_b)
d     = −Σ k_b s_b / Σ k_b² Q_b
σ_d   = (Σ k_b² Q_b)^(-1/2)
Δχ²   = (Σ k_b s_b)² / Σ k_b² Q_b        SNR = d/σ_d = √Δχ²
```

Only dips (d > 0) are kept. Per-band free depths `−s_b/Q_b ± Q_b^(-1/2)`
come from the same sums and feed the chromaticity test.

The **coarse search** drops the `r_b/W_b` term, which is a few-percent
correction because in-transit weight is ~1–5% of the total. That leaves two
scalar sums per phase bin, `Σ k w y′` and `Σ k² w`, plus a point count. The
top peaks are then re-evaluated with the exact expression.

### Duration grid

Central-transit duration for solar density:
`T_ref(P) = 13 h · (P/365.25 d)^(1/3)`, so the duty cycle scales as
`q ∝ P^(−2/3)`. The search uses `T = T_ref(P) × {0.5, 0.75, 1.125, 1.69, 2.53}`,
a geometric ratio of 1.5:

* the short end (0.5) covers grazing chords and dense K dwarfs;
* the long end (2.5) covers F/turnoff stars and subgiants with ρ ≈ 0.07 ρ☉.

A box that is off by a factor 1.5^(1/2) in duration loses ≤ 10% of its SNR.

### Frequency grid

Times are referenced to mid-baseline, so the data span ±B/2. Moving the
trial frequency by δf shifts the predicted transit time at the ends of the
data by `P·(B/2)·δf`. Keeping that shift ≤ T_min/2 (the worst-case
mismatch, halfway between grid points, is then T_min/4) gives

```
δf = T_min(P) / (P·B) = q_min(f) / B,    q_min = A f^(2/3)
```

Integrating this shows the grid is **uniform in f^(1/3)** (Ofir 2014):

```
f_i^(1/3) = f_min^(1/3) + i·A/(3B)
N_f       = 3B (f_max^(1/3) − f_min^(1/3)) / A
```

For B = 3650 d, P = 0.5–20 d and T_min = 0.5·T_ref, this gives
**N_f ≈ 2.5 × 10⁵**. A grid uniform in frequency at the finest (long-period) spacing would need
~1.4 × 10⁶ frequencies. `freq_oversample` scales the grid.

### Phase binning and kernel

At each frequency, points are folded into `nb = P / (T_min/3)` phase bins.
That is ~80 bins at 0.5 d and ~700 at 20 d, with a mean of ~170. Each
duration is then a fixed number of bins (3, 4, 7, 10, 15), evaluated at
every start bin with cumulative sums, wrapping round at phase 1. A box needs
at least 3 points (`min_in_transit`).

The kernel is one numba function: a vectorisable bin-index pass, a scatter
pass, cumulative sums, then the box loop. It costs O(N + 5·nb) per frequency.

### Peaks, refinement and SDE

The top `n_peaks = 5` frequencies are kept. Around each accepted peak, a
window of ±2·q_max/B (the main-lobe width) is excluded, so yearly and daily
aliases show up as separate entries. Each peak is refined in two passes:

* frequency: 13 trial frequencies across ±1.5 grid steps;
* duration: 9 durations over ×/÷1.6;
* t0: steps of T/12 across ±1 phase bin;
* each trial uses the exact statistic.

The best refined peak becomes the detection. All top periods and Δχ² values
are kept in the list columns `top_periods` and `top_dchi2`.

`sde` is `(√Δχ²_best − local median) / local robust σ` of the coarse
√Δχ² periodogram, computed in windows of 4000 frequencies. The noise floor
rises toward long periods because they have more phase trials, so a global
SDE would be biased. SDE is reported but not used in the disposition.

## 3. Vetting (`vetting.vet`)

Every check is an exact refit of the same model on a subset of points.

| Column(s) | Meaning | Flag (default threshold) |
|---|---|---|
| `snr`, `dchi2`, `depth`, `depth_err` | Exact shared-depth fit at the best ephemeris | `low_snr` if SNR < 8 |
| `n_in`, `n_events`, `n_events_dip`, `n_bands_in` | In-transit points, distinct epochs with ≥1 point, epochs whose mean is a dip, bands present | `few_events` if n_events < 3 |
| `max_event_frac` | Largest single-epoch share of Σ k w y′ in transit | `single_event_dominated` if > 0.6 |
| `depth_odd`, `depth_even`, `odd_even_sigma` | Depth from odd and from even epochs, each fitted with the other parity's in-transit points removed | `odd_even` if > 3σ |
| `sec_depth`, `sec_snr` | Box of the same duration at phase 0.5, with primary points removed | `secondary` if > 3σ |
| `sec_scan_snr`, `sec_scan_phase` | Highest dip SNR over all other phases, stepped T/2 (eccentric secondaries) | `secondary_eccentric` if > 5σ (higher because of the look-elsewhere effect) |
| `depth_<band>`, `chrom_chi2/dof/p` | Free per-band depths vs k_b·d | `chromatic` if p < 10⁻³ |
| `ellip_amp/snr` | −cos 4πφ term (minima at conjunctions) in out-of-eclipse data, fitted with per-band offsets | `ellipsoidal` if > 4σ |
| `ellip2_amp/snr` | −cos 2πφ term: the ellipsoidal signal if the true period is 2P | `ellipsoidal_2p` if > 4σ |
| `sin_p_amp/snr` | Sinusoid at P (reflection/spots); informational | — |
| `alias_1d` | f within 0.004 c/d of n/(sidereal day) or n/(solar day) | flag only |
| `half_period_ratio`, `double_period_ratio` | Δχ²(P/2)/Δχ²(P) and max over t0, t0+P of Δχ²(2P)/Δχ²(P) | informational |
| `rho_star_implied` | Stellar density from P and T, assuming b = 0. Because b > 0 only shortens T, this is an upper bound on the true density | informational |
| `mag_ref`, `rstar_ms`, `mstar_ms`, `duration_ratio` | Main-sequence R★ and M★ from `objects.mag_r` (DM 18.477, A_r 0.25, Pecaut & Mamajek dwarf sequence); T_obs / T_max(b=0) | `too_long` if > 2 |
| `rp_rjup`, `rp_rjup_min` | √depth · R★, and the same using depth − 2σ | `too_large` if rp_rjup_min > 2.2 R_J |
| `depth_min` | depth − 2σ | `too_deep` if > 4% and there is no usable magnitude |

**Disposition**, in priority order:

1. `noise`: `low_snr` or `single_event_dominated` (also no peak, too few
   points, or an error).
2. `insufficient_events`: `few_events`.
3. `likely_eb`: any of odd_even, secondary, secondary_eccentric, chromatic,
   ellipsoidal, ellipsoidal_2p, too_long, too_large, too_deep.
4. `candidate`: everything else.

The `flags` column lists every flag that fired, comma-separated.

Why these thresholds:

* **3σ for odd/even and secondary.** These tests are run once per
  candidate, at a fixed phase, so 3σ costs ~0.1–0.3% of real planets each.
  A hot Jupiter's own secondary eclipse (~10⁻⁴) and ellipsoidal variation
  (~ppm) are far below detectability here, so any significant signal means
  a stellar companion.
* **2.2 R_J.** This is about the largest known inflated hot Jupiter.
* **Chromatic p < 10⁻³.** The k_b model is good to ~5%, which matters only
  at SNR ≳ 50.
* **2× MS duration.** This allows for the magnitude → radius scatter. Note
  that a subgiant host also fails it; such stars are flagged as unusable
  rather than as eclipsing binaries.

A deep secondary often makes the search lock onto P/2. Primary and secondary
then fold together, and `odd_even` fires; `tests/test_detect.py` covers this.
Equal-depth EBs found at P/2 rely on `ellipsoidal_2p`, `too_large` and
chromaticity instead.

### Detection threshold (SNR ≥ 8)

To calibrate the threshold, the search was run on 4800 pure-noise synthetic
stars (Gaussian noise, Rubin-like cadence, r = 19.5–22.5). The best-peak SNR
per star had median 5.67, σ 0.34 and maximum 7.01; only 1 star in 4800
exceeded 7.0. A Gumbel fit (μ = 5.53, β = 0.31), which is conservative
because it over-predicts the observed tail, gives a per-star false-alarm
probability of:

| SNR threshold | 7.0 | 7.5 | 8.0 | 8.5 | 9.0 |
|---|---|---|---|---|---|
| FAP per star (Gumbel) | 9e-3 | 2e-3 | 4e-4 | 8e-5 | 2e-5 |

8.0 is the default for development. For a 10⁶-star search it would give a
few hundred Gaussian false alarms before vetting. Real data will have
correlated (nightly) noise and non-Gaussian outliers, so **the threshold
must be re-derived on real light curves**. Two ways to do that:

* search inverted light curves (−y; only dips count, so this measures
  positive excursions);
* search season-scrambled light curves (shuffle each season's data to
  another year, which breaks periodicity while keeping the noise properties).

Expect the threshold to end up around 8.5–9.

## 4. Candidate table

One parquet row per star (`pipeline.rows_to_table` defines the schema):

* identification and counts: object_id, n_points, n_used, n_bands,
  disposition, flags, baseline;
* best ephemeris: period, t0 (absolute MJD), duration, depth (r-equivalent);
* detection statistics: snr, dchi2, dchi2_free, sde;
* all the vetting columns above;
* per band: `depth_<b>`, `depth_err_<b>` and `err_scale_<b>` (the error
  inflation applied);
* top_periods and top_dchi2 (lists);
* runtime_s.

A `.meta.json` file next to the table records run time and the full
configuration.

## 5. Performance

Measured on an i7-8700K (6 cores / 12 threads), with 800 points per star
and P = 0.5–20 d (≈ 2.5 × 10⁵ frequencies × 5 durations):

| | Time |
|---|---|
| Single process, one star | **1.1 s**, of which >95% is the coarse kernel: ~0.45 s folding, ~0.1 s per duration |
| 12 workers, 4800 stars | **0.172 s/star wall** (each worker ~2.0 s/star; hyperthreading gives ~1.6× on 6 physical cores) |
| 1 M stars on this machine | ≈ **48 h** |
| 100 k-star dataset | ≈ 4.8 h |

Cost scales as N_points × N_f + N_f × nb̄ × N_dur, with N_f ∝ baseline/T_min.
Ways to buy speed, at some loss of sensitivity:

* `freq_oversample = 0.7`: 30% fewer frequencies, and the worst-case phase
  mismatch grows from T_min/4 to T_min/2.8;
* drop the 0.5 duration factor (grid 25% smaller), losing grazing transits;
* pre-screen at P < 5 d first.

Reading is streamed: one pass over the `object_id` column checks whether the
file is sorted; if so, record batches are streamed and split at id changes.
Otherwise ids are read in chunks of 5000 with a pyarrow filter. Worker
processes use the `spawn` start method, which avoids fork-with-threads
deadlocks in pyarrow, and the numba `cache=True` artefacts keep start-up
cheap.

## 6. Evaluation (`evaluate.py`)

`scripts/evaluate.py` joins `truth.parquet` with the candidate table and
classifies each detected period against the true one:

* `correct` / `harmonic` / `daily_alias` / `yearly_alias` / `wrong` /
  `none`, with a relative frequency tolerance of 3×10⁻⁴ (about 10× the
  expected precision T/B, and below the yearly-alias spacing for all P > 0.5 d);
* `t0_ok` additionally checks that the epoch matches to within one duration.

It also re-reads the light curves and computes each injected signal's
**expected SNR**, `depth · (Σ_b k_b² Q_b)^½` at the true ephemeris, which is
the right x-axis for recovery.

Outputs:

* `joined.parquet`
* `recovery_rates.csv`: binned in depth, period, mag_r and expected SNR,
  with Wilson intervals, showing both "candidate + correct period" and
  "SNR ≥ threshold + correct period" (pre-vetting);
* `false_positives.csv`: dispositions per truth kind;
* `summary.json`
* `recovery.png`, `false_positives.png` and `snr_hist.png`.

Recovered aliases are counted separately in `recovered_alias`.

On 2400 stars from `detect.synthetic`, a toy population and not the real
simulator, recovery versus expected SNR was:

| Expected SNR | 6–8 | 8–12 | 12–17 |
|---|---|---|---|
| Recovered | 9% | 76% | 94% |

Recovery fell at higher SNR because those were 2% transits on mag-19.6 hosts
that the MS relation puts at 1.9 R☉. They imply Rp ≈ 2.5 R_J and are
correctly flagged `too_large`. Of 339 synthetic EBs, 1 survived as a
candidate (found at 2P, SNR 8.3); 0 of 846 noise stars did.

Smoke test on the first 1200 stars of the simulator's `sim-dev-v1`
(OpSim cadence, r = 19–24.5, ~630 visits):

* runs unchanged at 0.162 s/star wall;
* 0/1010 `none` stars and 1/39 rotators were non-noise;
* EBs with simulator `snr_expected` ≳ 10 were all detected, at P or a harmonic;
* none of the 58 planets in that slice had an expected SNR above 5, so none
  could be recovered. The faint, realistic population is the limiting factor.

## Limitations / to do

* **Box shape only.** There is no limb-darkened trapezoid fit, so V-shaped
  grazing EBs are not distinguished by shape. A trapezoid refit of the top
  peak would add an ingress/total-duration ratio.
* **Noise assumptions.** Noise is treated as white per visit. Nightly
  correlated noise (shared systematics between visits in one night, or a
  seeing-dependent blend) will inflate Δχ²; a per-night error floor or
  binning by night would help.
* **Detrending is per-season offsets only.** Stars varying on days-to-weeks
  timescales (spots, pulsators) will produce false detections. A
  variability pre-filter, for example a Lomb–Scargle or χ²_red cut, is still
  needed.
* **Fixed limb-darkening factors.** k_b does not depend on the star's
  colour; per-star k_b from the objects table's colours would be better.
* **Rough MS relation.** It ignores LMC metallicity, binarity and evolution,
  so `too_long` / `too_large` should be read as soft flags until host
  properties come from SMASH/VMC/Gaia colours.
* **No search below 0.5 d or above 20 d.** Above ~20 d, few events land in
  transit anyway.
* **Single planet only.** There is no iterative masking and re-search.
* **Thresholds tuned on toy simulations.** All of them need to be
  re-derived on the real simulator and then on real data.
