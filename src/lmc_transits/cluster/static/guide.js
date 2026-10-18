// Explanations for the dashboard: what each job does, what its config means, what each
// chart shows (in general and for one candidate), and the Guide page. Plain script, loaded
// before app.js; uses esc/num/int from app.js at call time.
"use strict";

// ---------------------------------------------------------------- jobs
const CONFIG_HELP = {
  window_days: "Width of the sliding robust (biweight) filter that removes stellar variability and slow instrumental drifts before searching. Transits shorter than about a third of this survive.",
  bin_minutes: "Light curves are averaged into bins of this length. 2-minute data carries no extra information for hour-long transits, and binning makes the search ~5× faster.",
  pmin: "Shortest orbital period searched (days).",
  pmax: "Longest orbital period searched (days). Also capped per star at a third of the days with data, so at least three transits fit.",
  snr_min: "Signal-to-noise threshold. Below it, a signal is classed as noise. TESS has more correlated (red) noise than white-noise statistics assume, hence 9 rather than the textbook 7.",
  backend: "Where the box-least-squares search runs: CPU, GPU (CUDA kernel), or auto (GPU when the worker has one).",
  null: "Null-test mode. \"invert\" searches 2 − flux: every real dip becomes a bump the search ignores, so anything it finds is noise or systematics.",
  cutout_size: "Size (pixels) of the TESScut full-frame-image cutouts used for difference imaging. TESS pixels are 21″.",
  max_pixel_sectors: "Difference images are made for at most this many sectors (those with the most transits).",
  batch: "Stars per task.",
};

function jobType(j) {
  if (j.kind === "tess_search") return (j.config || {}).null ? "null" : "search";
  return j.kind;
}

// One sentence, for the Overview.
function jobShort(j) {
  switch (jobType(j)) {
    case "search": return "Searching each halo star's TESS light curves for periodic transit-like dips (box least squares), then vetting what it finds.";
    case "null": return "The same search on upside-down light curves: it measures how often noise alone produces a 'candidate', so we know which real candidates stand above it.";
    case "tess_vet": return "Deep vetting of each candidate: individual transits, apertures, centroids, pixel-level difference images, Gaia neighbours and binarity.";
    case "tess_inventory": return "Matching Gaia halo stars to the TESS Input Catalog and listing every TESS light curve that exists for them.";
    case "sim_search": return "Track B: searching simulated Rubin LSST light curves of LMC stars, with injected planets, to measure what Rubin could find.";
    case "sleep": return "A smoke test of the cluster (tasks that just wait).";
    default: return j.description || j.kind;
  }
}

// The job page's "What this job does" panel.
function jobInfo(j) {
  const t = jobType(j);
  const steps = {
    search: [
      "Download the star's TESS light curves (one per 27-day sector; best available of SPOC 2-min, TESS-SPOC, QLP). Cached per worker.",
      "Per sector: drop flagged points, trim 6 h after each data gap (thermal and scattered-light ramps), detrend with a robust sliding filter, bin to 10 min.",
      "Box-least-squares search: try every period from 0.5 to 20 days, every phase and several durations, fitting a flat-bottomed dip; keep the strongest.",
      "Vet the best signal: odd vs even transits, secondary eclipse, ellipsoidal variation, duration vs the star's size, implied companion size. Classify as candidate, likely EB, too few transits, or noise.",
      "Save every star's full result; candidates and likely EBs get a diagnostic plot.",
    ],
    null: [
      "Exactly the search above, on the same stars with the same settings, except each light curve is flipped (2 − flux) before anything else.",
      "Real transits become bumps, which the search ignores. Whatever it still finds is noise or instrumental systematics that happen to look like a dip.",
      "Comparing how many 'candidates' each SNR and period range gets here with the real search gives the reliability of real candidates there (Kepler DR25 method).",
    ],
    tess_vet: [
      "Re-read the candidate's light curves and measure every transit separately: are they consistent, and does the signal survive without transits next to data gaps?",
      "Compare the first and second half of the transits, and fit a trapezoid (V-shaped dips suggest grazing eclipsing binaries).",
      "QLP light curves in three apertures: a dip that deepens in the larger aperture comes from a neighbour. SPOC centroids: does the light centre move during transit?",
      "Download TESScut pixel cutouts and build difference images (out of transit minus in transit): fit a PSF at the target and at every Gaia star to see which one dims.",
      "Check which Gaia neighbours are bright enough to fake the dip, and Gaia's binarity indicators (RUWE, radial-velocity scatter).",
    ],
    tess_inventory: [
      "Cross-match a batch of Gaia DR3 halo stars to the TESS Input Catalog (TIC) through their Gaia DR2 ids.",
      "Query MAST for every TESS light curve of those stars and keep the best product per sector.",
      "Record TIC stellar parameters (radius, mass, temperature, contamination) for later vetting.",
    ],
    sim_search: ["Search simulated Rubin-cadence light curves with the same BLS engine; injected planets measure completeness."],
    sleep: ["Each task sleeps for a few seconds."],
  }[t] || [];
  const cfg = Object.entries(j.config || {}).map(([k, v]) => `<tr><td class="mono">${esc(k)}</td><td class="mono">${esc(JSON.stringify(v))}</td><td>${esc(CONFIG_HELP[k] || "")}</td></tr>`).join("");
  const docs = { search: "track-a", null: "vetting", tess_vet: "vetting", tess_inventory: "track-a", sim_search: "simulation" }[t];
  return `<div class="info">
    <p>${esc(jobShort(j))}</p>
    ${steps.length ? `<b>Each task:</b><ol>${steps.map((s) => `<li>${esc(s)}</li>`).join("")}</ol>` : ""}
    ${cfg ? `<b>Settings</b> (fixed for the job's lifetime; new settings get a new job id):<table class="cfg"><tbody>${cfg}</tbody></table>` : ""}
    ${docs ? `<p class="muted">More: <a href="#/guide/${docs}">${docs}.md</a> · <a href="#/guide">Guide</a></p>` : ""}
  </div>`;
}

// ---------------------------------------------------------------- results page
const RESULTS_HELP = `<p>Every star where the search found something. Columns:</p>
<ul>
<li><b>Disposition</b>: what the search's own vetting decided. <i>candidate</i>: transit-like, SNR ≥ 9, passed odd/even, secondary-eclipse, shape and size checks. <i>likely_eb</i>: failed one of them (looks like an eclipsing binary). <i>insufficient_events</i>: fewer than 3 transits.</li>
<li><b>SNR</b>: signal-to-noise of the dip, summed over all transits. <b>Depth</b> in parts per thousand (10 ppt = 1%; a Jupiter crossing the Sun ≈ 10 ppt). <b>Duration</b>: transit length in hours.</li>
<li><b>Population</b>: accreted (likely born in a dwarf galaxy the Milky Way absorbed), in situ, or unclassified, from Gaia orbits and chemistry.</li>
<li><b>Known check</b>: whether ~20 catalogues already explain the signal (a known planet or TOI, an eclipsing binary nearby with the same period, a period pile-up from the spacecraft…).</li>
<li><b>Vetting</b>: deep-vetting verdict: pixels, apertures, centroids, ground-based ZTF photometry, Gaia, the null test. <i>fail</i>: at least one test shows it is not a planet on this star.</li>
</ul>
<p class="muted">Click a row for the full story of one candidate. Rows from <span class="mono">…-null-invert</span> jobs are the null test: by construction they are noise.</p>`;

// ---------------------------------------------------------------- candidate drawer
const FLAG_HELP = {
  low_snr: "signal below the SNR threshold", few_events: "fewer than 3 transits observed",
  single_event_dominated: "one transit carries most of the signal (a glitch, not a periodic dip)",
  odd_even: "odd and even transits differ in depth (an eclipsing binary at twice the period)",
  secondary: "a dip at phase 0.5 (a secondary eclipse: the companion is luminous, so a star)",
  secondary_eccentric: "a second dip elsewhere in the orbit (eccentric eclipsing binary)",
  chromatic: "depth differs between sectors more than noise allows (contamination that changes with the aperture)",
  ellipsoidal: "brightness varies twice per orbit (a massive companion stretching the star)",
  ellipsoidal_2p: "brightness varies once per orbit at the found period (the true period may be double)",
  too_long: "transit longer than a planet orbiting this star could produce",
  too_large: "implied companion bigger than any planet", too_deep: "too deep for a planet",
  alias_1d: "period close to a day or its harmonics (often Earth-rotation or data-gap artefacts)",
};

function helpBox(general, specific) {
  let open = true;
  try { open = localStorage.getItem("lmc_help_open") !== "0"; } catch {}
  return `<details class="info" ${open ? "open" : ""} ontoggle="try{localStorage.setItem('lmc_help_open',this.open?'1':'0')}catch{}">
    <summary>About this view</summary>${general}</details>
    ${specific ? `<div class="info specific">${specific}</div>` : ""}`;
}

const RJ_RE = 11.21;   // Jupiter radii -> Earth radii

function sizeWords(rpRj) {
  if (rpRj == null || Number.isNaN(rpRj)) return "";
  const re = rpRj * RJ_RE;
  if (rpRj > 2.2) return `${num(rpRj, 2)} R<sub>J</sub>: larger than any known planet, so a star or brown dwarf (or a diluted eclipse)`;
  if (rpRj > 0.8) return `${num(rpRj, 2)} R<sub>J</sub>: Jupiter-sized (a giant planet, a brown dwarf, or a very low-mass star look alike in size)`;
  if (re > 4) return `${num(re, 1)} R<sub>⊕</sub>: Neptune-to-Saturn sized`;
  return `${num(re, 1)} R<sub>⊕</sub>: Earth-to-Neptune sized`;
}

const HELP = {
  lc: `<p>The search's diagnostic figure, top to bottom:</p>
  <ol>
  <li><b>Light curve.</b> Brightness after detrending, all TESS sectors side by side (gaps between sectors removed; sector labels on top). Red points are in transit at the found period. Real transits are dips of the same depth repeating at fixed intervals.</li>
  <li><b>Periodogram.</b> How well a periodic box-shaped dip fits, for each trial period. The red line marks the best period. A clean, isolated peak is good; a forest of similar peaks, or peaks at 13.7 days (the spacecraft's orbit), suggest noise or systematics.</li>
  <li><b>Phase fold</b> (left). Every point plotted against orbital phase. The transit sits at phase 0. A dip at phase ±0.5 would be a secondary eclipse, the signature of a stellar companion.</li>
  <li><b>Transit zoom</b> (right). Hours around mid-transit, with binned averages (black) and the fitted depth (red dotted). A planet makes a flat-bottomed, U-shaped dip; a grazing eclipsing binary makes a V.</li>
  <li><b>Odd vs even transits.</b> The same zoom for alternate transits. If they differ in depth, the "planet" is an eclipsing binary at twice the period with unequal stars.</li>
  </ol>`,
  sky: `<p>The whole sky as a globe in Galactic coordinates: the Milky Way's plane runs around the equator, the Galactic centre is marked. Each point is one halo star of the search, coloured by status. This candidate is highlighted.</p>
  <p>Halo stars are spread over the whole sky, unlike disc stars, because their orbits take them far above and below the plane. Areas with many searched stars are where TESS observed longest (around the ecliptic poles).</p>`,
  orbit: `<p>A 3D model of the Milky Way (the disc and bar are schematic) with the Sun and this star's orbit over the next billion years, computed in a standard Galactic potential (galpy MWPotential2014). The line fades with time; a dot moves along it.</p>
  <p>Disc stars like the Sun move on near-circular orbits in the plane. Halo stars plunge through the disc on elongated, tilted orbits. Very radial orbits (eccentricity ≳ 0.8) are typical of stars from Gaia-Enceladus, a dwarf galaxy the Milky Way swallowed ~10 billion years ago.</p>`,
  real: `<p>Actual sky imagery (DSS2 colour survey, from the 1980s–90s) around the star, via Aladin Lite. Overlays:</p>
  <ul><li><b>Cyan circle</b>: one TESS pixel (21″). Everything inside, and partly the stars just outside, is blended in TESS's light curve.</li>
  <li><b>Purple circle</b>: the 150″ radius searched for catalogued neighbours.</li>
  <li><b>Yellow line</b>: how far the star moved between the DSS photo and Gaia (2016). Halo stars move fast.</li>
  <li><b>Pink markers</b>: catalogue matches (eclipsing binaries, variables, TOIs). Click them.</li></ul>
  <p>Use the layers button to switch to sharper surveys (PanSTARRS, DES, 2MASS).</p>`,
  known: `<p>Every catalogue entry that could explain the signal: the star itself in a planet, TOI, candidate, eclipsing-binary or variable-star catalogue, or a nearby star (within 150″) with the same period, whose light would leak into TESS's large pixels. "Ratio" is our period divided by theirs (1:1, or simple aliases like 1:2).</p>`,
  vet: `<p>Deep vetting: tests that look at things the search could not. Each test is <b>pass</b>, <b>warn</b> (raises doubt), <b>fail</b> (not a planet on this star), or <b>n/a</b> (couldn't be run). The overall verdict is the worst of them.</p>
  <ul>
  <li><b>Individual transits</b>: each transit measured on its own; real ones agree with each other and don't cluster next to data gaps.</li>
  <li><b>First vs second half</b>: a real transit has the same depth throughout; systematics drift.</li>
  <li><b>Transit shape</b>: V-shaped dips are typical of grazing eclipsing binaries.</li>
  <li><b>Aperture size</b>: a dip that gets deeper in a bigger photometric aperture is coming from a neighbour.</li>
  <li><b>Centroid / difference image</b>: TESS pixel images in and out of transit; the difference shows which star dimmed. Fitted at the target and every Gaia star.</li>
  <li><b>Neighbours</b>: Gaia stars bright enough to fake the dip if they were eclipsing binaries. Those within 10″ can't be separated by TESS at all.</li>
  <li><b>ZTF</b>: a ground-based survey with 1″ pixels. Its light curves of the target and each neighbour, folded at our period, show which star actually dips.</li>
  <li><b>Gaia binarity</b>: RUWE (astrometric wobble) and radial-velocity scatter reveal stellar companions.</li>
  <li><b>Other reductions</b>: the dip measured in independent light curves of the same data (TGLC, TESS-SPOC, QLP). TGLC subtracts neighbours' light using Gaia, so a dip that vanishes there is a blend.</li>
  <li><b>Detrending</b>: the signal measured with several detrending filters; a processing artefact changes, a transit doesn't.</li>
  <li><b>ATLAS</b>: like ZTF, for the southern sky and stars ZTF can't measure.</li>
  <li><b>Null test</b>: how many equally strong signals the search finds in flipped (noise-only) light curves at this SNR and period.</li>
  </ul>
  <p>Figures: individual transit depths over time (blue clean, orange next to a gap), the folded transit with the trapezoid fit, and difference images per sector (cyan + target, white circles Gaia stars sized by brightness, red × where the dimming source was located).</p>`,
  details: `<p>Every stored number for this result: search statistics, vetting metrics, Gaia kinematics and chemistry, and TESS Input Catalog parameters. Key fields: <span class="mono">sde</span> (periodogram peak significance), <span class="mono">odd_even_sigma</span>, <span class="mono">sec_snr</span> (secondary eclipse), <span class="mono">rho_star_implied</span> (stellar density from the transit shape), <span class="mono">v_toomre</span> (speed relative to the disc; > 220 km/s = halo), <span class="mono">ecc</span>, <span class="mono">lz</span> (orbit eccentricity and angular momentum), <span class="mono">mh_gspspec</span> / <span class="mono">alphafe_gspspec</span> (Gaia metallicity and α-enhancement), <span class="mono">contratio</span> (TIC's estimate of light from neighbours).</p>`,
};

// The specific part: what the numbers say about this candidate.
function candidateStory(r, tab) {
  const x = r.extra || {};
  const P = r.period, dep = r.depth, durh = (r.duration || 0) * 24;
  const flags = (r.flags || "").split(",").filter(Boolean);
  const vd = r.vet_detail || {};
  const tests = Object.fromEntries((vd.tests || []).map((t) => [t.test, t]));
  const s = [];
  if (tab === "lc") {
    s.push(`The strongest periodic dip repeats every <b>${num(P, 4)} days</b>, lasts <b>${num(durh, 1)} hours</b> and is <b>${num(dep * 1000, 2)} ppt</b> (${num(dep * 100, 2)}%) deep, at SNR <b>${num(r.snr, 1)}</b>${x.n_events ? ` from ${int(x.n_events)} transits` : ""}${x.n_sectors ? ` in ${int(x.n_sectors)} sectors (${esc(x.provenances || "")})` : ""}.`);
    if (x.rad) s.push(`With the TIC radius of ${num(x.rad, 2)} R<sub>☉</sub>, a dark companion would be ${sizeWords(x.rp_rjup)}.`);
    if (x.odd_even_sigma != null) s.push(`Odd and even transits differ by ${num(x.odd_even_sigma, 1)}σ${x.odd_even_sigma > 3 ? " (significant)" : " (consistent)"}; a secondary eclipse at phase 0.5 is measured at ${num(x.sec_snr, 1)}σ${x.sec_snr > 3 ? " (detected)" : " (not detected)"}.`);
    if (P > 10.9 && P < 15.2) s.push(`The period is near TESS's 13.7-day orbit, where instrumental signals pile up: be sceptical.`);
    if (P > 15.2) s.push(`Periods above ~15 days have few transits per sector and more false alarms from slow noise.`);
    if (flags.length) s.push(`Flags: ${flags.map((f) => `<b>${esc(f)}</b> (${esc(FLAG_HELP[f] || "")})`).join("; ")}.`);
    else s.push(`No vetting flags were raised by the search.`);
    const firstFail = (vd.tests || []).find((t) => t.verdict === "fail");
    if (firstFail) s.push(`<b>Deep vetting rejected it</b>: ${esc(VET_TEST[firstFail.test] || firstFail.test)}: ${esc(firstFail.reason)} (Vetting tab).`);
    else if (r.vet) s.push(`Deep vetting: <b>${esc(r.vet)}</b> (Vetting tab).`);
  } else if (tab === "sky" || tab === "orbit") {
    const pop = x.population;
    s.push(`This star is tagged <b>${esc(pop || "unclassified")}</b>${x.v_toomre ? `, moving at ${num(x.v_toomre, 0)} km/s relative to the disc's rotation` : ""}${x.ecc != null ? ` on an orbit of eccentricity ${num(x.ecc, 2)}` : ""}${x.lz != null ? ` (angular momentum L<sub>z</sub> = ${num(x.lz, 0)} kpc km/s${x.lz < 0 ? ", retrograde" : ""})` : ""}.`);
    if (x.gse_kin) s.push(`Its radial orbit matches Gaia-Enceladus debris.`);
    if (x.retro_kin) s.push(`Its strongly retrograde orbit resembles Sequoia/Thamnos debris.`);
    if (x.mh_gspspec != null) s.push(`Gaia spectroscopy gives [M/H] = ${num(x.mh_gspspec, 2)}${x.alphafe_gspspec != null ? `, [α/Fe] = ${num(x.alphafe_gspspec, 2)}` : ""}${x.chem ? ` (${esc(x.chem)})` : ""}.`);
    else s.push(`No usable Gaia chemistry, so the population tag rests on the orbit alone.`);
  } else if (tab === "real") {
    const nb = tests.neighbours, z = tests.ztf;
    if (nb && nb.n_neighbours != null) s.push(`Gaia lists ${int(nb.n_neighbours)} stars within 126″ (6 TESS pixels); ${int(nb.n_can_mimic || 0)} of them are bright enough to fake this dip if they were eclipsing binaries${nb.n_unresolved ? `, ${int(nb.n_unresolved)} within 10″ (unresolvable by TESS)` : ""}.`);
    if (z && z.verdict !== "n/a") s.push(`Ground-based ZTF photometry: ${esc(z.reason)}.`);
    const nm = ((r.known_detail || {}).matches || []).length;
    s.push(nm ? `${nm} catalogue match(es) are marked in pink.` : `No catalogue objects matched around this star.`);
  } else if (tab === "known") {
    s.push(r.known ? `Status <b>${esc(KNOWN_LABEL[r.known] || r.known)}</b>: ${esc(KNOWN_HELP[r.known] || "")}` : "The known-object check has not run on this result.");
  } else if (tab === "vet") {
    if (!r.vet) return "This candidate has not been through deep vetting.";
    const fails = (vd.tests || []).filter((t) => t.verdict === "fail"), warns = (vd.tests || []).filter((t) => t.verdict === "warn");
    if (fails.length) s.push(`<b>Rejected.</b> ${fails.map((t) => `${esc(VET_TEST[t.test] || t.test)}: ${esc(t.reason)}`).join(". ")}.`);
    else if (warns.length) s.push(`<b>Still standing, with doubts.</b> ${warns.map((t) => `${esc(VET_TEST[t.test] || t.test)}: ${esc(t.reason)}`).join(". ")}.`);
    else s.push(`<b>Every test passed or could not run.</b> This is as far as public data can take it; next would be statistical validation and ground-based follow-up.`);
  }
  return s.join(" ");
}

// ---------------------------------------------------------------- Guide page
const GLOSSARY = [
  ["Transit", "A planet passing in front of its star, dimming it by (planet radius / star radius)² for a few hours, once per orbit."],
  ["TESS", "NASA's Transiting Exoplanet Survey Satellite (2018–). Images most of the sky in 27-day sectors with 21″ pixels."],
  ["Sector", "One 27-day TESS pointing. Stars near the ecliptic poles get many sectors; most get a few."],
  ["SPOC / TESS-SPOC / QLP", "The pipelines that turn TESS images into light curves: SPOC for 2-minute targets, TESS-SPOC and QLP (MIT Quick-Look Pipeline) for full-frame images."],
  ["BLS", "Box least squares: fit a periodic box-shaped dip at every trial period, phase and duration; the best fit is the candidate signal."],
  ["SNR", "Signal-to-noise ratio of the dip summed over all transits. Our threshold is 9."],
  ["ppt", "Parts per thousand. 10 ppt = 1% dimming, roughly a Jupiter in front of a Sun."],
  ["EB", "Eclipsing binary: two stars eclipsing each other. The most common transit impostor, either on the target or blended from a neighbour."],
  ["Blend", "A neighbour's light inside the target's TESS pixels. A deep eclipse on a faint neighbour looks like a shallow transit on the target."],
  ["TOI / CTOI", "TESS Object of Interest (vetted by the TESS team) / Community TOI (submitted by anyone, including amateurs), tracked on ExoFOP."],
  ["TFOP", "TESS Follow-up Observing Program: ground-based photometry, imaging and spectroscopy that confirms or rejects TOIs."],
  ["RUWE", "Gaia's renormalised unit weight error. Above ~1.4 the star wobbles more than a single star should: an unresolved companion."],
  ["Null test", "Searching flipped light curves, where every detection is noise. Measures how many false candidates noise produces."],
  ["Reliability", "1 − (null candidates / real candidates) in an SNR and period range: the fraction of real candidates there that aren't noise."],
  ["Difference image", "Average image out of transit minus in transit. Only the star that dims shows up."],
  ["Halo / accreted", "The Milky Way's halo: old stars on non-disc orbits. Accreted ones were born in dwarf galaxies the Milky Way absorbed."],
];

function guideIndexHTML(stats) {
  const f = stats || {};
  const step = (n, title, body, live) => `<div class="step"><div class="n">${n}</div><div><b>${title}</b>${live ? ` <span class="pill">${live}</span>` : ""}<div>${body}</div></div></div>`;
  return `
  <div class="panel guide">
    <h2>What this project is doing</h2>
    <p>No planet is known to have formed in another galaxy. But the Milky Way's halo contains stars born in dwarf galaxies it swallowed billions of years ago, some of them close and bright enough for NASA's TESS satellite to measure precisely. <b>Track A</b> searches those stars' TESS light curves for transiting planets. <b>Track B</b> prepares the same search for Rubin Observatory data of the Large Magellanic Cloud (waiting on data access).</p>
    <h2>The pipeline</h2>
    ${step(1, "Pick the stars", "Gaia DR3 stars within ~2 kpc with measured 3D velocities. Halo stars are those moving faster than 220 km/s relative to the disc's rotation. Orbits and chemistry tag each as accreted, in situ or unclassified. Giants are dropped (planets around them make dips too shallow).", f.targets)}
    ${step(2, "Find their TESS data", "Match each star to the TESS Input Catalog and list every TESS light curve (one per sector).", f.inventory)}
    ${step(3, "Search", "Clean each light curve and run a box-least-squares search for periodic dips from 0.5 to 20 days. The search's own vetting rejects obvious eclipsing binaries (odd/even depths, secondary eclipses, sizes).", f.search)}
    ${step(4, "Known-object check", "Compare every signal with ~20 catalogues: known planets, TOIs, community and published candidates, eclipsing binaries, variable stars, and neighbours with the same period. Flag periods where thousands of stars pile up (spacecraft systematics).", f.known)}
    ${step(5, "Null test", "Run the whole search again on flipped light curves. Anything found there is noise; this calibrates how far above the noise a real candidate must be.", f.null)}
    ${step(6, "Deep vetting", "For each candidate: individual transits, apertures, centroids, TESS pixel-level difference images fitted at every Gaia star, ZTF ground-based photometry of the target and its neighbours, and Gaia binarity.", f.vet)}
    ${step(7, "Shortlist and beyond", "What survives is a vetted candidate, not a planet. Next: statistical validation, submission as a CTOI, ground-based follow-up and spectroscopy (outside this project).", f.shortlist)}
    <p class="muted">The ledger of every candidate, with why each was rejected, is <a href="#/guide/candidates">candidates.md</a>. What was run and when: <a href="#/guide/run-log">run-log.md</a>.</p>
  </div>
  <div class="grid two">
    <div class="panel guide"><h2>Glossary</h2><dl>${GLOSSARY.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join("")}</dl></div>
    <div class="panel guide"><h2>Documents</h2><div id="doclist" class="muted">loading…</div>
      <p class="muted" style="margin-top:10px">These are the project's docs/ files, the same ones in the git repository.</p></div>
  </div>`;
}

window.Guide = { jobShort, jobInfo, RESULTS_HELP, HELP, helpBox, candidateStory, guideIndexHTML };
