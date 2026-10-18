# Known-object check

Before anyone gets excited about a candidate, the first question is: *is this already
known?* The star might host a confirmed planet, be a TESS Object of Interest already
under follow-up, or be a catalogued eclipsing binary. Or a known eclipsing binary next
door might be leaking its eclipses into our aperture. The second question is whether
the signal is a known *instrumental* artefact. `lmc halo known` answers both for every
non-noise result of a search job.

Code: `src/lmc_transits/halo/known.py` (matching), `halo/jobs.py:known_check` (driver).
Tests: `tests/test_known.py`.

```bash
lmc halo known [--job halo-search-v1] [--refresh] [--radius 150] [--period-tol 0.003]
```

It runs on the coordinator host (it needs the halo target list and the job's per-star
files). The first run takes about 20–30 minutes (remote cone searches, and per-star Gaia
and SIMBAD queries for ~4,000 stars); later runs take about a minute (cached). It is safe to re-run any time, e.g. after more results come in or after
`--refresh` pulls newer catalogues; each run replaces the previous annotations. `lmc
halo run` runs it automatically at the end.

## Catalogues

The code's own list is `known.catalog_list()`. Retrieval dates are in
`catalogs/*.meta.json` and in each run's `known_meta.json`.

**Planets and planet candidates**

| Catalogue | What it gives | Access | Matched by |
|---|---|---|---|
| **ExoFOP TOI list** | every TESS Object of Interest: TIC, period, epoch, depth, TFOPWG disposition (PC, APC, CP, KP, FP, FA) | full CSV | TIC id; position |
| **ExoFOP CTOI list** | Community TOIs: candidates submitted by teams outside the TESS project (Planet Hunters TESS, independent pipelines, amateurs), with dispositions and promotions to TOI | full CSV | TIC id; position |
| **NASA Exoplanet Archive** `pscomppars` | confirmed planets, with host TIC and Gaia DR3 ids | TAP, full table | TIC or Gaia DR3 id |
| **Kepler KOIs** (`cumulative`) and **K2 candidates** (`k2pandc`) | Kepler/K2 candidates and dispositions; halo stars on the ecliptic can have K2 data | Archive TAP | position |
| **Published TESS candidate lists**: Montalto+2020 DIAmante (J/MNRAS/498/1726), Olmschenk+2021 (J/AJ/161/273), Cacciapuoti+2022 PHT Triple-9 (J/MNRAS/513/102), Melton+2024 DTARPS-S (J/AJ/167/203, incl. the Galactic-plane list) | independent searches of TESS full-frame images, many never submitted to ExoFOP | VizieR, full tables | TIC id; position |
| **Gaia DR3 transit candidates** (`vari_planetary_transit`, 214 sources; the corrected 2023 table) | transits found in Gaia photometry | Gaia archive | Gaia id; position |
| **SIMBAD** | planets and planet candidates attached to the star in the literature (object types Pl, Pl?) | SIMBAD TAP, by Gaia DR3 identifier | Gaia DR3 id |

**Eclipsing binaries, binaries and variables**

| Catalogue | What it gives | Access | Matched by |
|---|---|---|---|
| **TESS EBs** (Prša+2022, J/ApJS/258/16) | 4,584 EBs from 2-min data, with periods and morphology | VizieR | TIC id; position |
| **TESS Ten Thousand** (Kostov+2025, J/ApJS/279/50) | 10,001 EBs from full-frame images (7,936 new + 2,065 known), so it also covers stars without 2-min data | VizieR | TIC id; position |
| **Gaia DR3 eclipsing binaries** (`vari_eclipsing_binary`, Mowlavi+2023) | 2.2M EB candidates to G ≈ 20, period = 1/frequency | Gaia archive upload cross-match | Gaia id; cone |
| **Gaia DR3 non-single-star orbits** (`nss_two_body_orbit`) | spectroscopic, astrometric and eclipsing orbits, with periods | Gaia archive, by source id | Gaia id |
| **Gaia DR3 variability classification** (`vari_classifier_result`) | best variability class (ECL, SOLAR_LIKE, RS, DSCT…) and score | Gaia archive, by source id | Gaia id |
| **SIMBAD** object type | EB*, SB*, ** (double star), and variable-star types | SIMBAD TAP | Gaia DR3 id |
| **AAVSO VSX** (B/vsx/vsx) | variable stars of all types (VSX type "EP" = exoplanet transit, treated as a candidate) | VizieR cone | position |
| **ASAS-SN variables** (II/366) | ~690k variables with periods and types | VizieR cone | position |
| **ZTF periodic variables** (Chen+2020, J/ApJS/249/18) | 780k periodic variables (north of δ ≈ −30°) | VizieR cone | position |
| **TESS short-period variables** (Olmschenk+2024, J/AJ/168/83) | 14,156 short-period variables in TESS full-frame images | VizieR | TIC id; position |

Whole tables are downloaded into `DATA_DIR/catalogs/`. Cone searches and per-star Gaia and
SIMBAD queries run only for our stars and are cached per star
(`catalogs/near_*.parquet`), so a re-run only queries stars it hasn't seen.

**Not checked (yet):**
- **SPOC TCEs** (threshold crossing events that never became TOIs). Most of our
  candidates have QLP data only, so few would have TCEs.
- **WASP / KELT / HATNet** candidate lists that aren't on VizieR.
- **Pixel-level data of neighbours.** Stage 4 of [vetting.md](vetting.md) covers that.

## Matching rules

**Positions.** Gaia DR3 positions are at epoch 2016.0. The halo stars move fast, up
to ~1″/yr in this sample, so before matching against J2000 catalogues (VSX, TOI, TESS
EB) each star is moved back to 2000.0 along its proper motion. Without that, a 5″
same-star match would miss the fastest stars. Gaia-to-Gaia matching uses 2016.0 on both
sides.

**Same star:**
- by id where the catalogue has one: TIC for the TESS catalogues and lists, Gaia DR3 for
  the Archive, Gaia tables and SIMBAD;
- otherwise within 5″ (`same_star_arcsec`): VSX, ASAS-SN, ZTF, Kepler/K2.

**Neighbours:** catalogue objects within 150″ (`radius_arcsec`, about 7 TESS pixels of
21″). TESS photometric apertures are a few pixels across and the point-spread function
has wide wings, so an eclipsing binary up to several pixels away can put its eclipses
into the target's light curve, diluted but often still detectable.
The 150″ radius follows common practice for TESS ephemeris matching; bright
contaminants can be farther away, so absence of a match is not proof of cleanliness.

**Period match.** Our period P and a catalogue period P_k match if P/P_k is within
0.3% (`period_tol`) of one of 1, 1/2, 2, 1/3, 3, 2/3 or 3/2. Half and double periods are
the usual aliases: an EB with near-equal eclipses is found at half its true period,
and BLS sometimes locks onto 2×. The 0.3% tolerance is generous compared with typical
TESS period precision (~0.01–0.1% for multi-sector data) while keeping chance matches
rare (~1% per neighbour). A neighbour only counts if its period matches; random
variables nearby are expected and harmless.

**Epochs are not compared** yet. A full ephemeris match would also require the transit
times to line up. Period agreement at 0.3% is already strong evidence for a
same-period neighbour, but see *Limitations*.

## Period pile-ups ("systematic")

Real planets don't share periods; instrumental signals do. The check histograms the
best-peak period of **every** star searched in the job (20,961 for halo-search-v1, not
just the candidates) in log-period bins of 0.02 dex. It compares each bin with the
running median of its 14 neighbours and flags bins more than 5 Poisson σ above it
(`systematic_sigma`). Candidates inside a flagged range get status `systematic`
unless something more specific applies.

For halo-search-v1 this finds the dominant artefact of the run: a pile-up at
**~13 days, TESS's orbital period around Earth** (13.7 d). Data downlinks, momentum
dumps and scattered light recur on that cadence. See [run-log.md](run-log.md) for the
numbers.

## Status values

Each catalogue entry is classed by **kind**:
- planet (confirmed);
- toi (TOI still under study);
- pc (candidate elsewhere);
- fp (false positive);
- eb;
- binary;
- variable.

Each result gets exactly one status. The first rule that applies wins:

| Status | Meaning | What to do with it |
|---|---|---|
| `known_planet` | same star hosts a confirmed planet (Archive, or TOI/CTOI dispositioned CP/KP) at our period | a recovery: validates the pipeline; not a discovery |
| `known_fp` | same star has a TOI, CTOI, KOI or published-list entry at our period dispositioned false positive (FP, FA, pFP) | already ruled out by others |
| `toi` | same star is a TOI at our period, still a planet candidate | already known; check ExoFOP for follow-up status |
| `known_pc` | same star is listed as a planet candidate at our period outside the TOI process: CTOI, published list, Gaia, KOI/K2, VSX "EP" | found before by someone else; check its status |
| `known_eb` | same star is in an EB catalogue or classed ECL/EB (any period), or has a Gaia orbit at our period | almost certainly not a planet |
| `contaminated` | a neighbour within 150″ has a matching period (any kind) | signal very likely comes from the neighbour |
| `known_host` | same star hosts a planet, TOI or candidate, but at a *different* period (or a SIMBAD planet with no period) | **interesting**: possibly an additional planet in a known system |
| `known_binary` | same star has a Gaia orbit or SIMBAD binary type (SB*, **) at another period | a planet is possible, but expect blends and dilution. SIMBAD also calls some planet hosts SB* because of the planet's RV orbit (e.g. WASP-18) |
| `known_variable` | same star is a catalogued non-eclipsing variable | inspect; variability can mimic or hide transits |
| `systematic` | period inside a pile-up of the job's period distribution | very likely instrumental |
| `new` | none of the above | genuinely uncatalogued; goes on to the null test and deep vetting |

`new` does **not** mean "planet". It means no catalogue explains the signal. A `new`
candidate still has to pass the null test and deep vetting ([vetting.md](vetting.md)).

## Output

- **Dashboard:** a *Known check* column and filter on the Results page; per-job counts of
  candidates by status on the Overview; a *Known objects* tab in each candidate's drawer
  listing every contributing catalogue entry (catalogue, name, same/neighbour, type,
  period, ratio, separation); and pink markers for those entries on the *Real sky* tab.
- **`jobs/<job>/known.parquet`:** one row per result: `object_id` (TIC), `source_id`,
  `status`, `matches` (JSON list), `disposition`, `period`.
- **Coordinator annotations** (`kind = "known"`), available through
  `/api/results?known=<status>`.

## Limitations

- **Catalogue completeness.** Variable and EB catalogues are incomplete, especially for
  faint neighbours, long periods and low-amplitude systems.
  `new` is only as good as the catalogues.
- **No epoch matching.** Two unrelated objects with the same period (to 0.3%) are rare
  but possible. Conversely, a contaminating EB with an uncatalogued period is invisible
  to this check. The pixel-level tests in [vetting.md](vetting.md) catch those.
- **Uncatalogued neighbours.** Most contamination in TESS comes from stars nobody has
  catalogued as variable. Only pixel-level analysis (difference images, centroid shifts;
  [vetting.md](vetting.md)) catches it.
- **Pile-up detection needs many stars.** It is skipped for jobs with fewer than 200
  periods, and a narrow artefact affecting few stars can slip under the 5σ threshold.
- **Positions of moving stars in TOI/TESS-EB tables.** These are J2000 catalogue
  positions; propagation errors of a few arcsec don't matter at a 150″ radius, and
  same-star matches for those catalogues use ids, not positions.

## What comes after

The null test and deep vetting: [vetting.md](vetting.md).
