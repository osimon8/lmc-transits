# Track A: halo stars × TESS

Goal: search public TESS light curves of nearby Galactic-halo stars for transiting planets,
paying particular attention to stars born in dwarf galaxies the Milky Way absorbed
(Gaia-Sausage-Enceladus, Sequoia, …). No planet of confirmed extragalactic origin is known.
Recent work: Kunimoto et al. 2026 (arXiv:2605.19000) and Sun et al. 2026
(arXiv:2608.13895); see `docs/targets.md`.

## Pipeline

```
lmc halo targets      Gaia DR3 query -> orbits -> halo / accreted tags      (local, cached)
lmc halo inventory    TIC cross-match + list of TESS light curves per star  (cluster job)
lmc halo search       download light curves, detrend, BLS search, vetting   (cluster job)
lmc halo known        known-object check: TOIs, planets, EBs, variables,    (coordinator host)
                      contaminating neighbours, period pile-ups
lmc halo search-v2    the halo search again with search v2 (below)          (cluster job)
lmc halo control      disc control samples: inventory, then v2 search       (cluster jobs)
lmc halo inject       injection-recovery: completeness on real light curves (cluster job)
lmc halo null         the search again on inverted light curves (null test) (cluster job)
lmc halo vet          deep vetting of every candidate                       (cluster job)
lmc halo vet-report   null test + deep vetting -> one verdict per candidate (coordinator host)
lmc halo collect      merge per-task results into one parquet file
lmc halo run          all of the above in order; safe to re-run at any point
```

### 1. Target selection (`halo/gaia.py`)

- **Archive cuts:**
  - Gaia DR3 radial velocity measured;
  - parallax > 0.5 mas, parallax_over_error > 5;
  - G < 14;
  - heliocentric space velocity > 180 km/s, which keeps every possible halo star.
- **Paging:** the archive silently truncates large results, so queries run in
  `random_index` slices, each checked against a server-side `COUNT(*)` and split until
  complete.
- **Halo:** Toomre velocity |v − v_LSR| > 220 km/s (Nissen & Schuster 2010), with
  v_LSR = 232.8 km/s (McMillan 2017) and the astropy Galactocentric frame.
- **Orbits:** energy, Lz and eccentricity from galpy `MWPotential2014`, using the
  Staeckel approximation (δ = 0.4).
- **Tags:**
  - `gse_kin`: e > 0.8 and |Lz| < 700 kpc km/s, a Gaia-Enceladus-like radial orbit.
  - `retro_kin`: Lz < −1000 kpc km/s, strongly retrograde (Sequoia/Thamnos-like).
  - `chem`: from Gaia GSP-Spec [M/H] and [α/Fe], for stars whose first 8 quality flags
    are ≤ 1 and with −2 < [M/H] < −0.4. `low_alpha` if [α/Fe] < 0.25 − 0.5([M/H] + 1),
    else `high_alpha`. This is a straight-line version of the Nissen & Schuster split.
  - `population`:
    - `accreted` = low-α, or (no usable chemistry and gse/retro orbit);
    - `in_situ` = high-α;
    - otherwise `unclassified`.
- **Dwarfs/subgiants:** M_G > 2 (no extinction correction). Giants are dropped because
  planets around them make dips too shallow to see.

**Caveats, for when results get serious:**
- GSP-Spec abundances have known biases, and the recommended logg-dependent [α/Fe]
  calibration (Recio-Blanco et al. 2023) isn't applied yet.
- The kinematic boxes are crude.
- Cross-matching with APOGEE DR17 / GALAH DR4 / LAMOST abundances would sharpen the
  accreted / in-situ split a lot. That's the obvious next step for any candidate.

### 2. Inventory (`tess_inventory` tasks, 200 stars each)

- **TIC match:** by Gaia DR2 id, because the TIC is built on DR2. The DR3→DR2 match uses
  `gaiadr3.dr2_neighbourhood`.
- **Light curves:** per sector, keep the best one available: SPOC 2-min PDCSAP >
  TESS-SPOC FFI > QLP. 20-s cadence and data-validation files are skipped.
- **Speed:** MAST's TIC service is slow and erratic (40–300 s per batch), so retries are
  generous (6 attempts).
- **Ids:** Gaia source ids have 19 digits and don't fit in a float64. Every step keeps
  them as 64-bit integers, or as strings in JSON for the browser. A float conversion
  once silently broke 64% of the TIC matches (see [run-log.md](run-log.md)); there are
  guards and tests for it now.

### 3. Search (`tess_search` tasks, one star each)

- **Download:** cached per worker, so re-runs and retries reuse it.
- **Per sector:**
  - drop quality-flagged points;
  - trim 0.25 d after every data gap (scattered-light and thermal ramps);
  - detrend with a robust biweight filter, 0.75 d window (wotan);
  - bin to 10 min.
- **Search:** the same box-least-squares engine as Track B, with each sector as its own
  "band" (free offset). P = 0.5–20 d, capped at (days with data)/3. GPU when available.
- **Vetting:**
  - Same tests as Track B, plus *size* thresholds: an EB test fires only if the effect
    is also > 10% of the transit depth (> 25% for depth consistency between sectors).
    At SNR in the hundreds, tiny model mismatches are statistically "significant", and
    real planets can have small secondaries and ellipsoidal signals.
  - A secondary dip carried mostly by one orbit is treated as a glitch, not an eclipse.
  - The stellar radius comes from the TIC, so the implied planet radius is real.
- **Threshold:** SNR ≥ 9.

### 4. Known-object check (`lmc halo known`)

Every non-noise result is checked against about twenty catalogues: TOIs and community
TOIs, confirmed planets, published TESS candidate lists, Kepler/K2, Gaia transit
candidates, TESS and Gaia eclipsing binaries, Gaia orbits, SIMBAD, and VSX, ASAS-SN and
ZTF variables. Each check looks at the star itself and at
neighbours within 150″ with a matching period. The check also flags periods that pile
up across the whole job, which is what instrumental artefacts do. Each result gets a
status: `new`, `known_planet`, `toi`, `known_fp`, `known_eb`, `contaminated`, `known_host`,
`known_variable` or `systematic` (plus `known_pc` and `known_binary`). Full rules:
[known-objects.md](known-objects.md).

### 5. Null test and deep vetting

- **Null test:** the whole search again on inverted light curves. It measures how
  often noise alone produces a candidate at each SNR and period.
- **Deep vetting** of every candidate:
  - individual transits;
  - depth across apertures;
  - centroids;
  - TESScut difference images fitted at every Gaia star nearby;
  - neighbours bright enough to mimic the dip;
  - Gaia binarity.

Full description: [vetting.md](vetting.md).

### 6. Review

The dashboard's Results page filters by disposition and known status. Each candidate
opens with its diagnostic plot, sky position, Galactic orbit, survey imagery and
catalogue matches ([dashboard.md](dashboard.md)). Numbers and findings for each run are
in [run-log.md](run-log.md).

### Validation on known planets

| Star | Known planet | Recovered | Disposition |
|---|---|---|---|
| WASP-18 (TIC 100100827) | P = 0.94145 d, Rp ≈ 1.19 R_J | P = 0.94145 d, 9857 ppm, Rp = 1.19 R_J, SNR 1229 | candidate |
| π Men (TIC 261136679) | P = 6.2678 d, Rp ≈ 2.04 R⊕ | P = 6.26783 d, 258 ppm, Rp = 0.18 R_J ≈ 2.0 R⊕, SNR 94 | candidate |

Before the size thresholds, gap trimming and single-event check, both were wrongly
flagged `likely_eb`:
- WASP-18 b's real secondary eclipse and ellipsoidal variation;
- a one-off instrumental glitch in sector 4 of π Men.

## Search v2, control samples and completeness (2026-10-18)

**Search v2** (`halo-search-v2`, `control-search-v2`; config `SEARCH_V2` in
`halo/jobs.py`) differs from v1 in two ways. Everything else is identical.
- **Built-in null** (`with_null`): every star is also searched with its light curve
  inverted, in the same task. `null_snr`, `null_period` and `null_disposition` give a
  per-star noise reference. The separate null job did this for v1.
- **Gap-aware peaks** (`max_gap_frac = 0.5`): BLS peaks whose transits mostly sit within
  0.5 d of a data gap or edge are skipped in favour of the next peak. These are the
  spacecraft systematics behind the 13.7-day pile-up. If every peak is like that, the
  best one is kept and flagged `gap_dominated`. `gap_frac` and `peak_rank` are recorded.
  On real data: TOI-324.01 and TOI-6342.01 are found unchanged (gap fractions 0.14 and
  0.17), while TIC 209457632's 14.1-day signal has every transit at a gap (gap fraction
  1.0).

**Disc control samples** (`halo/control.py`, `lmc halo control`):
- A random 2% of Gaia DR3 stars with the same quality cuts as the halo sample, split
  kinematically into thin disc (Toomre velocity < 70 km/s) and thick disc (70–180 km/s).
- Matched 1:1 to every searched halo star in G magnitude, BP−RP colour and |ecliptic
  latitude|. Ecliptic latitude stands in for the number of TESS sectors.
- They go through the same inventory and v2 search, so planet occurrence can be compared
  between accreted halo, in-situ halo, thick disc and thin disc stars.

**Injection-recovery** (`halo/inject.py`, `lmc halo inject`, `--report`):
- Synthetic box-shaped transits (period log-uniform 0.5 d to the star's searchable
  maximum, radius log-uniform 0.3–2 R_J, impact parameter 0–0.9) are put into real light
  curves of random stars from every population.
- Each is searched with the v2 settings and counted as recovered if found as a
  candidate at P, P/2 or 2P (within 0.5%) at the right phase.
- Completeness by population, period and size goes to
  `jobs/inject-v2/completeness.csv`.
- Box transits ignore limb darkening, so completeness is slightly optimistic.

**Expanded halo sample** (`halo/expand.py`): halo stars without Gaia radial velocities.
- Selection: tangential velocity > 200 km/s, G < 16, parallax > 0.5 mas,
  parallax_over_error > 5, RUWE < 1.4, M_G > 2.
- About 150k stars, roughly 7× the RVS sample, most of them without RVs.
- Population `halo_vtan`, since orbits and chemistry need RVs.
- Stars fainter than T ≈ 13.5 have no QLP light curves, so **TGLC** light curves (Han &
  Brandt 2023, Gaia-deblended PSF photometry to T ≈ 16) are now a fourth product, used
  only when nothing better exists for a sector.

**Downloads** now come from the AWS open-data bucket (`stpubdata`, us-east-1) with MAST
as fallback: 1.75× faster from home, and fast and free from EC2 in us-east-1.

## Multi-planet and single-transit searches (2026-10-18)

**Multi-planet** (`lmc halo multi --job halo-search-v2`, job `<search>-multi`). BLS reports
one signal per star. This job re-searches only the stars whose first signal is a candidate,
with that signal's transits cut out (± 1 duration), and keeps looking for up to 2 more
signals (`TessSearchConfig.multi`, `search_masked`). Each new signal is classified against
the masked ones (`relation`):
- `independent`: a possible second planet. Near-resonant ratios (3:2, 2:1 within a few
  percent) stay independent: real systems have them.
- `secondary_eclipse`: same period, half a period later. The first signal is then an
  eclipsing binary.
- `harmonic_xN` / `subharmonic_xN` / `same_period`: an alias of the masked signal.

Only candidates are re-searched, so it costs a few percent of the full search. The calibration
TOIs get the same treatment (`calib-search-v2-multi`): known multi-planet systems should
come back as `independent`. `--report` lists the results.

**Single transits** (`lmc halo single`, job `halo-single-v1`). Planets with periods longer
than ~20 days transit once or twice in TESS data, which BLS can't use. This search
(`search_single`, CPU only, no BLS):
- runs box-shaped dip searches of 1.5, 3, 6 and 12 hours over each sector, after a 1.5-day
  detrending window (so 12-hour transits survive);
- measures each box's significance in units of the robust scatter of all boxes in that
  sector and duration, so red noise calibrates itself per sector;
- runs the same search for **brightenings** on the same star: a real dip must beat the
  largest bump by 1.5×. Noise and systematics make both;
- `--report` then drops dips that **several stars show at the same time** (≥ 3 stars within
  ± 6 h: spacecraft systematics such as momentum dumps and scattered light) and dips that
  belong to the star's periodic BLS signal.

What survives is a list of single events for vetting and, eventually, a period estimate
from the transit shape and the star's density.

## Not done yet

- **Occurrence rates**: combine the v2 candidate lists, vetting, the null-test reliability
  and the injection completeness into planet occurrence per population.
- **Statistical validation** (TRICERATOPS) of candidates that pass vetting
  ([vetting.md](vetting.md#stage-5-what-this-project-cannot-do)).
- **Chemistry:** better abundances (APOGEE / GALAH / LAMOST).
