# Documentation

Start with the project [README](../README.md). Then:

**What we're doing and how**
- [track-a.md](track-a.md): the active search. Galactic-halo stars (many born in
  dwarf galaxies the Milky Way absorbed) searched in TESS light curves: target
  selection, light-curve processing, transit search, vetting, validation.
- [known-objects.md](known-objects.md): how every signal is checked against known
  planets, TOIs and community candidates, published candidate lists, eclipsing binaries,
  variables, contaminating neighbours and instrumental period pile-ups, and what each
  status means.
- [vetting.md](vetting.md): from a signal to a believable candidate. The null test
  (inverted light curves) and deep vetting (individual transits, apertures, centroids,
  TESScut difference images, Gaia neighbours and binarity), and what's left after that.
- [detection.md](detection.md): the transit-search engine shared by both tracks
  (multi-band box least squares, vetting statistics).
- [simulation.md](simulation.md): Track B, the Rubin LSST LMC simulator, and why
  the LMC itself turned out to be out of reach.
- [targets.md](targets.md): other targets and future data (Sagittarius dwarf,
  ω Cen, accreted halo, Roman, PLATO, Gaia DR4).
- [data-sources.md](data-sources.md): survey of usable datasets, for the LMC (Track B) and
  for checking and extending the halo-star search (Track A).

**What happened**
- [candidates.md](candidates.md): the candidate ledger, generated from the data by
  `lmc halo ledger`. The funnel from search to shortlist, every rejected candidate with
  the reason, the controls, and the current shortlist. Git history keeps every earlier
  version.
- [run-log.md](run-log.md): a lab notebook. Every run with its code version,
  settings, numbers, problems and fixes, including how the candidate list was refined
  step by step and why each vetting rule changed.

**Running it**
- [operations.md](operations.md): runbook. Services, everyday commands, adding and
  removing worker nodes (laptop, Windows desktop, EC2), updates, backups,
  troubleshooting.
- [cluster.md](cluster.md): how the distributed system works. Jobs, tasks, leases,
  crash recovery, exit codes, GPU, security, HTTP API, CLI reference.
- [dashboard.md](dashboard.md): the web dashboard, including the 3D sky and galaxy
  views.

**Access**
- [rsp-application.md](rsp-application.md): applying for Rubin Science Platform data
  rights as a US amateur.

## Documentation rules

- Every behaviour change updates the doc that describes it, in the same commit.
- Every run that produces numbers anyone might quote gets a run-log entry with:
  - the job id;
  - the code version;
  - the config;
  - the counts;
  - anything that went wrong.
- A job id never changes meaning: new settings, new id.
- Numbers in docs come from the data, not from memory. Where a doc quotes a number,
  the run-log entry says where it came from.
- Results are described for what they are: "candidate" means a signal that passed
  the automatic checks, not a planet.
- Rejected candidates are never deleted. The ledger lists each one with the stage and
  reason, and is regenerated and committed whenever a stage changes.
- A vetting rule change is recorded in the run log, with the candidate that prompted it
  and the effect on the counts.
