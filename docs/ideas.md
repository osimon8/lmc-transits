# New ideas and their status

Ideas beyond the published methods (see [literature-comparison.md](literature-comparison.md)),
started 2026-10-18. Status is kept current here; details are in the linked docs.

| # | Idea | Why | Status |
|---|---|---|---|
| 1 | **Halo vs matched disc occurrence**, and occurrence vs [Fe/H] across thin disc, thick disc, in-situ and accreted halo | Ratios against matched controls cancel most completeness and reliability errors. Tests whether accreted stars are short of planets *beyond* metallicity | Method and driver done (`halo/occurrence.py`, `lmc halo occurrence`). Runs automatically when control-search-v2, its vetting and inject-v2 finish |
| 2 | Occurrence per progenitor galaxy (Gaia-Enceladus, Sequoia, Helmi streams) by E–Lz | Planet statistics per lost dwarf galaxy | Not started (needs 1 first) |
| 3 | The 18 new halo EBs as benchmarks: masses/radii with Gaia DR4 epoch RVs; eclipse timing for third bodies | Old, metal-poor stellar benchmarks | Waits for Gaia DR4 (2 Dec 2026) |
| 4 | **Deblended light curve for every neighbour** (forced PSF photometry at Gaia positions in TESScut cubes) | Says *which* star dims and by how much | **Done**: `halo/deblend.py`, vetting test `deblend`. Names the 101″ EB of TIC 94043169 (32.5% eclipse) and the unresolved 4.7″ EB of TIC 165795980 |
| 5 | **Injected nearby eclipsing binaries** in the pixel cubes | Calibrates the pixel-level tests against the main halo false-positive scenario | **Done**: `lmc halo inject-vet --kind neb`. Running as `inject-neb-v1`. Found two bugs on its first try: injected planets *added* light in crowded fields (all injection-vetting runs before v6), and the pixel test called an eclipse wholly on a neighbour "too faint" |
| 6 | TRICERATOPS priors for the actual field (Gaia neighbour counts, high latitude) | Disc-like background-EB priors are too harsh for halo stars | Not started |
| 7 | **Camera-wide bad-time map** | Remove scattered-light false alarms before searching | **Done**: `halo/badtimes.py`, vetting test `badtimes`, search-v4. 408 windows (~5% of the data) hold 52% of all single dips; 52 of 281 halo candidates fail; no confirmed calibration planet does |
| 8 | **Anomaly detection** over all light curves | Find what the transit search isn't looking for | **Done (running)**: `halo/features.py`, task `tess_features`, isolation-forest ranking (`lmc halo features --rank`) |
| 9 | Long periods from TESS + ZTF + ATLAS + Gaia jointly | Periods TESS alone can't reach | Not started (single-transit candidates first) |
| 10 | Gaia DR4 astrometric planets around halo stars | Long-period giants: periods from ~1 d to years | Waits for DR4 |
| 11 | Human review where rules, ML and LEO-Vetter disagree; reviewed labels go back into training | Review time where it matters most | Not started (needs the retrained ML vetter) |
