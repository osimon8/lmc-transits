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
files), takes ~10 minutes the first time (remote cone searches), and seconds after
that (cached). It is safe to re-run any time, e.g. after more results come in or after
`--refresh` pulls newer catalogues; each run replaces the previous annotations. `lmc
halo run` runs it automatically at the end.

## Catalogues

| Catalogue | What it gives | Access | Matched by |
|---|---|---|---|
| **ExoFOP TOI list** | every TESS Object of Interest: TIC, period, epoch, depth, TFOPWG disposition (PC, APC, CP, KP, FP, FA) | full CSV download | TIC id (same star); position (neighbours) |
| **NASA Exoplanet Archive** `pscomppars` | confirmed planets: host TIC and Gaia DR3 ids, period | TAP, full table | TIC id or Gaia DR3 id |
| **TESS Eclipsing Binaries** (Prša et al. 2022, ApJS 258, 16; VizieR J/ApJS/258/16) | 4,584 EBs from 2-min TESS data, with periods and morphology | VizieR, full table | TIC id; position |
| **Gaia DR3 eclipsing binaries** (`gaiadr3.vari_eclipsing_binary`, Mowlavi et al. 2023) | 2.2M EB candidates to G ≈ 20, period = 1/frequency | Gaia archive cross-match job: upload our positions, join within the radius | Gaia source id; position |
| **AAVSO VSX** (VizieR B/vsx/vsx; 10.3M entries in the 2026-10-05 version) | variable stars of all types, with periods where known | VizieR multi-cone query | position |

The first three are downloaded whole into `DATA_DIR/catalogs/`. The last two are
queried around our stars only and cached per star (`catalogs/near_*.parquet`). Each
download records its retrieval time in `catalogs/*.meta.json`. Every run writes
`jobs/<job>/known_meta.json` with the config, the catalogue retrieval times and the
period pile-ups it found, so a result can always be traced to the catalogue versions
it was checked against.

## Matching rules

**Positions.** Gaia DR3 positions are at epoch 2016.0. The halo stars move fast, up
to ~1″/yr in this sample, so before matching against J2000 catalogues (VSX, TOI, TESS
EB) each star is moved back to 2000.0 along its proper motion. Without that, a 5″
same-star match would miss the fastest stars. Gaia-to-Gaia matching uses 2016.0 on both
sides.

**Same star:**
- by id where the catalogue has one (TIC for TOI/TESS-EB/Archive, Gaia DR3 for the
  Archive and Gaia EBs);
- otherwise within 5″ (`same_star_arcsec`), for VSX.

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

Each result gets exactly one status. The first rule that applies wins:

| Status | Meaning | What to do with it |
|---|---|---|
| `known_planet` | same star hosts a confirmed planet (Archive, or TOI dispositioned CP/KP) at our period | a recovery: validates the pipeline; not a discovery |
| `known_fp` | same star is a TOI at our period that TFOP dispositioned FP (false positive) or FA (false alarm) | already ruled out by others |
| `toi` | same star is a TOI at our period, still a planet candidate | already known; check ExoFOP for follow-up status |
| `known_eb` | same star is in an eclipsing-binary catalogue (any period) | almost certainly not a planet |
| `contaminated` | a neighbour within 150″ has a matching period | signal very likely comes from the neighbour |
| `known_host` | same star hosts a planet/TOI, but at a *different* period | **interesting**: possibly an additional planet in a known system |
| `known_variable` | same star is a catalogued non-eclipsing variable | inspect; variability can mimic or hide transits |
| `systematic` | period inside a pile-up of the job's period distribution | very likely instrumental |
| `new` | none of the above | genuinely uncatalogued; goes on to the next vetting steps |

`new` does **not** mean "planet". It means no catalogue explains the signal. A `new`
candidate still has to pass the steps listed under *What comes after* below.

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

- **Catalogue completeness.** VSX and Gaia EBs are incomplete, especially for faint
  neighbours, long periods and low-amplitude systems. TESS-EB covers only 2-min targets.
  `new` is only as good as the catalogues.
- **No epoch matching.** Two unrelated objects with the same period (to 0.3%) are rare
  but possible. Conversely, a contaminating EB with an uncatalogued period is invisible
  to this check. Pixel-level centroid analysis catches those and is the next step.
- **Uncatalogued neighbours.** Most contamination in TESS comes from stars nobody has
  catalogued as variable. Only pixel-level analysis (difference images, centroid shifts)
  catches it.
- **Pile-up detection needs many stars.** It is skipped for jobs with fewer than 200
  periods, and a narrow artefact affecting few stars can slip under the 5σ threshold.
- **Positions of moving stars in TOI/TESS-EB tables.** These are J2000 catalogue
  positions; propagation errors of a few arcsec don't matter at a 150″ radius, and
  same-star matches for those catalogues use ids, not positions.

## What comes after

For `new` and `known_host` candidates, roughly in order:

1. **Eyeball the light curve** (dashboard Light curve tab): do individual transits look
   real? Are they in good-quality data, away from gaps?
2. **Per-sector consistency:** does the depth hold across sectors and pipelines?
3. **Centroid / difference-image test** with target pixel files: does the dip come from
   the target star's pixel position?
4. **Planet-radius plausibility** with the TIC radius and dilution (`contratio`).
5. **Statistical validation** (e.g. TRICERATOPS) for the survivors.
6. **ExoFOP CTOI submission** for anything that survives: the route by which amateurs
   contribute candidates to TESS follow-up.
