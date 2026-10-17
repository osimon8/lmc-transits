# Run log

A lab notebook: what was run, with which code and settings, what came out, and what
went wrong. Newest first. Times are US Pacific. Code versions are git commits (the
coordinator records the version that ran each task in `tasks.code_version`).

Conventions: a job id never changes meaning. A new configuration gets a new id (`-v2`),
and superseded jobs stay in the database, marked cancelled where relevant, so old
numbers remain reproducible.

---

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
