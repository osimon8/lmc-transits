# Broadening the search: what scales, what it costs, what's worth it

Written 2026-10-18. The numbers come from measurements of halo-search-v1 and from the
TESS data on AWS, as noted. Prices are rough orders of magnitude; check current spot
prices before spending anything.

## What one star costs today

Measured from the 20,961 tasks of `halo-search-v1` (orion: 12 cores, RTX 2060, home
internet):

| Step | Time per star | Notes |
|---|---|---|
| Download (MAST HTTP) | 4.3 s mean | 5.4 sectors per star on average, ~0.47 MB per sector light curve |
| Detrend + BLS search, CPU | 6.5 s | 0.98 s per sector |
| Detrend + BLS search, GPU | 0.5 s | 0.08 s per sector, about 12× faster |
| Whole task | 10.0 s mean, 6.6 s median | |

- The whole run took 5.9 h of wall time for 58 CPU-hours.
- The light-curve cache is 53 GB for 114k light curves.
- The null test reused the cache: 6.9 s per star, 40 CPU-hours.
- Deep vetting costs ~1–2 min per candidate, mostly downloading TESScut cutouts.

**The constraint is not compute; it's data and false positives.** With the GPU busy,
one star is about 0.5 s of search behind 4.3 s of download. And the null test showed
that ~1.5% of stars produce a noise "candidate" at SNR ≥ 9, each of which costs a
minute or two of vetting.

## How big "every star" is

From the download scripts in the AWS open-data bucket (`s3://stpubdata/mast/hlsp/...`;
one line per light curve, ~255 bytes per line):

| Product | Light curves per sector | Total (≈ 90 sectors) | Volume | Depth |
|---|---|---|---|---|
| QLP (what we use now, mostly) | ~0.5M (sector 1) to ~1.1M (sector 40) | ~70M | ~30 TB | T ≲ 13.5 |
| TGLC (Gaia-deblended PSF photometry) | ~2.9M (sector 1) | ~250M | ~100 TB | T ≲ 16 |
| SPOC 2-min | ~20k | ~2M | ~1 TB | selected targets |

That's roughly 10–15 million distinct stars with QLP light curves, and several times
more with TGLC. All of it is in **AWS us-east-1** (QLP, TESS-SPOC and TGLC under
`mast/hlsp/`; raw full-frame images under `tess/public/ffi/`; the TIC as HATS parquet
under `tess/public/hats/tic/`), free to read from inside that region.

### Brute force, QLP, all sky (~15M stars, ~70M light curves)

| Resource | Estimate |
|---|---|
| BLS on GPU | 70M × 0.08 s ≈ 1.6M GPU-s ≈ **18 GPU-days** |
| Read + detrend on CPU (~0.3–0.5 s per sector) | ≈ **6–10k CPU-hours** |
| Download from home (measured ~2.5 MB/s) | 30 TB ≈ **4–5 months**, plus 30 TB of disk (we have 300 GB free) |
| Download inside AWS us-east-1 | 30 TB at ≥ 100 MB/s per instance: days, free in-region |
| Cloud cost (spot CPU + a few GPU instances) | **order of a few hundred dollars** for the search itself |
| Raw candidates at today's false-alarm rate (1.5%) | **~200,000** |
| Deep vetting them at ~1 min each | **~3,500 hours**, plus ~1M TESScut requests that MAST would not tolerate |

So brute force is affordable in the cloud *for the search*, but useless until the
false-alarm problem is fixed. It would also mostly repeat work the TESS team has
already done: SPOC and QLP search these stars routinely, which is where the ~8,000
TOIs come from.

## Where a search like ours adds something

The professional pipelines cover bright, ordinary stars at standard periods well. They
leave gaps:

| Niche | Why it's under-searched | Size | Data | Value |
|---|---|---|---|---|
| **A thin-disc control sample for the halo search** | nobody has done this comparison for accreted stars | ~20–50k stars, matched to our halo sample in temperature, magnitude and sectors | QLP, as now | **High.** It turns "we found N candidates" into a measured *difference* in planet occurrence between accreted, in-situ halo and disc stars, the actual scientific question. Needs injection-recovery too. |
| **More halo and accreted stars, without Gaia RVs** | the current selection needs a Gaia radial velocity (G ≲ 14) | likely 100k–300k metal-poor dwarfs from Gaia XP metallicities (Andrae+2023) plus proper motions, to G ≈ 16 | TGLC for the faint ones | **High**, the natural extension of Track A. ~10× more stars. |
| **Thick disc / metal-poor disc stars** | planet occurrence vs metallicity at low [Fe/H] is poorly measured | ~100k+ | QLP / TGLC | High, same machinery |
| **White dwarfs** | transits last minutes, too short for standard grids; only a handful of WD planets known | ~1,000s of WDs bright enough for TESS (Gaia WD catalogue) | 2-min / 20-s SPOC, 200-s FFIs | High novelty, small sample, needs a short-duration search mode |
| **Young stars** (moving groups, young clusters) | strong spot variability defeats standard detrending | ~10k–50k | QLP / TGLC | High (young planets are rare and prized); needs better detrending (GP or iterative) |
| **Long periods and single transits** | standard searches require ≥ 2–3 transits | anyone with many sectors (ecliptic poles) | multi-year stitched light curves | Medium–high; our "few-transit events" list is a start |
| **Faint stars, T 13.5–16** | QLP's TOI searches stop around T 13.5 | millions | TGLC | Medium: lower precision means mostly giant planets, many blends |
| **M dwarfs within ~100 pc** | heavily searched already | ~100k | SPOC / QLP | Low novelty for planets; good for testing |

## What has to change first

Before any big run:
1. **Fix the false-alarm rate.** The null test says candidates below SNR ~12 and at
   P < 1 d or > 15 d are no better than noise. Options:
   - per-period thresholds from the null test;
   - masking the spacecraft-systematic periods in the search itself;
   - running the inverted search inside the same task. It's cheap on a GPU and gives a
     per-star null for free.

   That should cut raw candidates by more than half.
2. **Tiered vetting.**
   - Cheap tests on every candidate: transit consistency, apertures, the known-object
     check, Gaia.
   - The expensive pixel and ZTF tests only for what survives.
3. **Read data from S3, not MAST.** Workers in AWS us-east-1 read the QLP/TGLC files
   straight from the bucket. No home bandwidth, no local cache needed, and MAST isn't
   hammered. For pixel tests, cut from the S3 FFIs with `astrocut` instead of calling
   TESScut.
4. **Batch tasks.** One star per task is fine at 20k tasks. At millions of stars, tasks
   should carry 100–1,000 stars and write one parquet each. The coordinator's SQLite
   handles ~100k tasks comfortably.
5. **Target lists from the TIC on S3** (HATS parquet) joined with Gaia, so selecting
   e.g. "all thin-disc G dwarfs with ≥ 3 sectors" is a query, not a crawl.

The cluster, resume-after-interruption, GPU kernel, known-object check, vetting and
ledger all carry over unchanged.

## Recommended path

| Phase | What | Scale | Where | Rough time |
|---|---|---|---|---|
| 0 | Fix the false-alarm rate; add injection-recovery | the existing 21k stars | orion | days of work, hours of compute |
| 1 | **Thin-disc control sample** + injection-recovery on both, for occurrence rates by population | +30–50k stars | orion + laptop/desktop workers | ~1 day of compute, ~150 GB of cache |
| 2 | **Expanded halo / thick disc via XP metallicities**, faint stars from TGLC | 100k–300k stars | orion for ≲ 100k; beyond that EC2 in us-east-1 reading S3 | days locally, or hours on a few spot instances |
| 3 | Niche searches: white dwarfs (short-duration mode), young stars (better detrending), long periods / single transits | 1k–50k each | orion | each a small project |
| 4 | Broad sweep (all QLP or a TGLC magnitude slice) | millions | AWS only, batched, S3-native | a few hundred dollars of compute, after phase 0 |

Phases 0 and 1 give the most science per unit of effort. Phase 2 extends the project's
own question to 10× more stars. Phase 4 is affordable but only worth it once the
pipeline's false-alarm rate is fixed.
