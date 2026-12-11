# Dashboard

<http://<coordinator-host>:8770> (tailnet) or <http://orion:8770> (LAN), served by the
coordinator. Viewing needs nothing; the buttons (pause, retry, drain…) need the admin
token: click **Set admin token** and paste `~/.config/lmc-transits/token`. It is kept in
that browser's local storage only.

The 3D views and sky imagery load three.js and Aladin Lite from the jsDelivr CDN, so
the *browser* needs internet access for those; everything else is served by orion.

Code: `src/lmc_transits/cluster/static/`:
- `index.html`;
- `app.js` for pages and routing;
- `guide.js` for all the explanatory text: job descriptions, config glossary, chart help,
  candidate narratives and the Guide page;
- `sky.js` for the 3D views;
- `style.css`. Data comes from the read-only API described in
[cluster.md](cluster.md#http-api).

## Explanations throughout

The dashboard explains itself, for someone who isn't an astronomer:
- **Guide** (`#/guide`): what the project does, the pipeline step by step with live numbers
  (stars searched, candidates, how many survived each stage), a glossary, and every file
  in `docs/` rendered in the browser (`#/guide/<name>`, e.g. `#/guide/vetting`). Links
  between docs stay inside the dashboard.
- **Overview → Happening now**: each active job in one plain sentence, with progress.
- **Job page → What this job does**:
  - the steps every task of that kind goes through;
  - the job's settings, each explained.
- **Job page → Running / Just finished**: which star each task is working on (TIC,
  population, sectors, magnitude; for vetting, the candidate's period, SNR and known
  status) and what the last dozen tasks found.
- **Results → What am I looking at?** (collapsible): what each column means.
- **Candidate drawer**: every tab starts with
  - *About this view*: what the chart shows in general. It is collapsible, and the
    browser remembers whether you collapsed it.
  - *For this candidate* (highlighted): what the numbers say about this one, generated
    from its data:
    - period, duration, depth, SNR and number of transits;
    - what size of companion the depth implies;
    - odd/even and secondary-eclipse results;
    - warnings for suspicious periods, and every search flag in words;
    - the vetting outcome, and the first reason it failed;
    - on the orbit and sky tabs, the star's population, velocity, orbit and chemistry;
    - on Real sky, how many neighbours could fake the dip and what ZTF saw.

The text lives in `guide.js` (`HELP`, `candidateStory`, `jobInfo`, `CONFIG_HELP`,
`GLOSSARY`); when a method changes, update it there and in the docs in the same commit.

## Overview (`#/`)

- **Cards:** workers online and their CPU/GPU slots, tasks running and pending, tasks
  done and failed, stars searched in the last 24 h, total candidates.
- **Jobs:** one row per job with a progress bar (green done, blue running, red failed),
  disposition counts, and for search jobs a line with the **known-object status** of
  its candidates (e.g. "40 new · 12 TOI · 150 systematic"). Click a job for its page. Admin:
  pause/resume, retry failed, cancel.
- **Workers:** online state, slots, tasks running, done in 24 h, CPU/memory, GPU load
  and temperature, code version. **stale** means older code than the coordinator: it
  updates itself after its current tasks. Admin: **Drain** (finish current tasks, then
  park), **Stop** (release tasks, park now), **Clear** (cancel a pending drain/stop). See
  [operations.md](operations.md#removing-a-worker-node).
- **Throughput:** stars processed per 10 minutes over the last 24 hours, by task kind.
- **Activity:** coordinator events: workers connecting, failures, requeued leases,
  annotation updates.

Refreshes every 5 s.

## Job page (`#/job/<id>`)

Progress, mean task time, ETA at the current rate, the job's config (fixed for its
lifetime), running tasks with their worker and start time, failures with full
tracebacks, and tasks waiting to retry.

## Shortlist (`#/shortlist`)

The candidates that survived every check so far: in no catalogue, and no vetting test
failed (`known` = new or known_host, `vet` = pass or warn).
- **Funnel at the top:**
  - search candidates → not explained by any catalogue → survived vetting and the null
    test;
  - what removed candidates at each stage (by known status, and by first failed test);
  - a note while the null test is still running.
- **One card per candidate**, the cleanest first, then by SNR:
  - period, depth, duration, SNR, size if dark, sectors;
  - its **doubts** (every warning, in plain words, with the measured reason);
  - what's **in its favour** (every passed test) and what couldn't be tested;
  - thumbnails of the light-curve figure, the per-transit plot and the difference
    images;
  - **Full details** opens the candidate drawer.
- **Already-known signals we recovered:** TOIs, community candidates and known false
  positives found by the search, with their vetting outcome. This shows whether the
  tests behave on known objects.

The Overview has a *Shortlist* card with the current count.

## Results (`#/candidates`)

Every non-noise result: candidates, likely eclipsing binaries, signals with too few
transits. Filters:
- job;
- disposition;
- **known status** ([known-objects.md](known-objects.md));
- **vetting verdict**: pass / warn / fail / not vetted ([vetting.md](vetting.md));
- minimum SNR;
- free text: TIC id, vetting flag, or catalogue name in the known-object matches.

Sort by SNR, period, depth, id or vetting (pass first).

Click a row to open the **candidate drawer**:

| Tab | Shows |
|---|---|
| **Light curve** | the diagnostic plot: detrended light curve (sectors concatenated), BLS periodogram, full-phase fold (where a secondary eclipse would show), a zoom on the transit with the fitted depth, and odd vs even transits side by side |
| **Sky position** | 3D globe of the sky in Galactic coordinates, the star marked, with every other halo star coloured by search status. Drag to rotate. |
| **Galactic orbit** | 3D Milky Way (schematic disc, bar, bulge), the Sun, the 2 kpc target volume, the star, and its orbit over the next 1 Gyr (bright → faint with time; a moving dot traces it). Caption gives pericentre, apocentre, maximum height and eccentricity. |
| **Real sky** | DSS2 colour survey imagery around the star (Aladin Lite). Cyan circle: one TESS pixel (21″). Purple circle: the 150″ neighbour-search radius. Yellow line: the star's own motion from the DSS epoch (~1990) to Gaia (2016). Pink markers: catalogue objects from the known-object check (click for details). The layers button switches surveys (2MASS, PanSTARRS, …). |
| **Known objects** | every catalogue entry the known-object check found: catalogue, name, same star or neighbour, type/disposition, period, period ratio, separation |
| **Vetting** | the deep-vetting verdict and every test behind it (individual transits, halves, shape, apertures, centroids, difference image, neighbours, Gaia binarity, null test) with its numbers; the per-transit plot; and the TESScut difference images (cyan + target, white circles Gaia stars sized by brightness, red × fitted source). See [vetting.md](vetting.md). |
| **Details** | every stored field: vetting statistics, Gaia kinematics and chemistry, TIC parameters |

The header links go to ExoFOP (TESS follow-up), MAST, Gaia DR3 in VizieR, SIMBAD, and
the full-screen Sky view centred on the star.

## Sky (`#/sky`)

A full-screen 3D view of the whole search. One point per halo target (30,401 for
Track A). The left panel has the controls.

**Views:**
- **Globe:** the celestial sphere from outside. It turns slowly until you touch it.
  Like a desk globe, east and west are mirrored compared with the real sky.
- **Planetarium:** from the inside, as the sky looks from Earth. Drag to look around,
  scroll to zoom (field of view).
- **Galaxy:** the stars at their real 3D positions around the Sun, inside the Milky Way:
  schematic disc with spiral arms, bar and bulge, Galactic centre, and the nearby dwarf
  galaxies (LMC, SMC, Sagittarius, Tucana III, Reticulum II) and ω Centauri at their
  distances. **Whole galaxy** / **Solar neighbourhood** jump between scales.

**Frame** (sphere views): Galactic (Milky Way along the equator) or Equatorial
(RA/Dec). The other frame's equator is drawn as a coloured line. Landmarks: the
LMC/SMC and other Track B targets, the Galactic centre, and the TESS continuous viewing
zones around the ecliptic poles, where TESS observed longest. The south CVZ is why so many
southern stars have many sectors.

**Colour by:**
- **Search status:**
  - cyan, pulsing, with a radial beam: being searched right now;
  - green: candidate;
  - amber: likely EB;
  - violet: too few transits;
  - grey: searched, nothing found;
  - slate: queued;
  - dark: not searched (giants, or no TESS data).
- **Population:** accreted (orange), unclassified (grey-blue), in situ (blue).
- **Known check:** candidates coloured by known-object status; everything else dimmed.

**Results only** hides stars without a result. **Find** accepts a TIC or Gaia DR3 id.
Hover a star for a summary; click it for an info card (population, distance, colour,
metallicity, orbit, result) with **Open result** (the drawer above) and **Show
Galactic orbit**.

**Live:** while a job runs, the view polls every 3 s. Stars light up as workers pick
them up, and flash when they finish (a large green flash for a new candidate). The
*Running now* list shows each running star with its worker; click one to fly to it.

**Replay:** replays the job from its recorded task start/finish times at 10 min, 1 h or
4 h of run time per second, or scrub the slider. At the right end it returns to live.

URLs are shareable: `#/sky/<job>/<gaia id>` opens centred on a star,
`#/sky/<job>/<gaia id>/galaxy` opens its Galactic orbit.

## Accuracy notes

- Positions on the sphere are Gaia DR3 (epoch 2016.0). Positions in the galaxy view use
  inverse parallax, which is fine at these distances (parallax_over_error > 5, d < 2 kpc).
- The Milky Way disc is an illustration, not a map: an exponential disc with
  two-armed logarithmic spirals (pitch exaggerated to 19° so they read as spirals) and
  a bar at ~27° to the Sun–centre line. The Galactic-centre distance (8.122 kpc) and the
  Sun's height (20.8 pc) are the astropy defaults used in the target selection.
- Dwarf-galaxy markers use catalogue distances (LMC 49.6 kpc, SMC 62 kpc, Sgr 26.5 kpc,
  Tuc III 25 kpc, Ret II 32 kpc, ω Cen 5.4 kpc).
- Orbits use galpy's `MWPotential2014`, the same model as the target classification.
  They ignore the LMC's pull and the bar, so treat them as qualitative beyond a few
  hundred Myr.
