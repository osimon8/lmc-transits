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

## Not done yet

- **Injection-recovery on real TESS light curves.** `halo.search.inject_box` exists; it
  needs a task kind and a job. This measures completeness, which any occurrence-rate
  statement needs.
- **Period-systematics masking in the search itself.** The known-object check flags
  the ~13-day pile-up after the fact. Masking those periods (or the momentum-dump
  times) during the search would let the search find the next-best real signal.
- **Statistical validation** (TRICERATOPS) of candidates that pass vetting
  ([vetting.md](vetting.md#stage-5-what-this-project-cannot-do)).
- **Chemistry:** better abundances (APOGEE / GALAH / LAMOST).
