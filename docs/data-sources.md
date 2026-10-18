# Data sources

The first part is about the LMC (Track B); [the second part](#track-a-datasets-for-the-halo-star-search)
covers the halo-star search (Track A).

## Track B: an LMC transit search

Candidate datasets that could feed the pipeline, and what each is good for.

**Status:** compiled 2026-10-16, mostly from memory. Figures marked *(verify)*
have not been checked against the source. Confirm access details before
building a backend for any of them.

## Why this is hard

At the LMC (~50 kpc, distance modulus ≈ 18.5):

| Star type | Approx. apparent mag | Hot Jupiter transit depth |
|---|---|---|
| Sun-like (G2V) | V ≈ 23.3 | ~1% |
| F / late-A main sequence, turnoff | V ≈ 21–22.5 | 0.3–0.8% |
| Subgiant (~2–3 R☉) | V ≈ 21–22 | 0.1–0.25% |
| Red giant (~10 R☉) | V ≈ 18–20 | ~0.01% (hopeless) |
| M dwarf | V ≳ 27 | — (too faint) |

A transit search needs both **depth** (precision of ~1% or better per epoch
at mag 21–23) and **many epochs** (hundreds), so that enough of them land
in transit. Before Rubin, no survey had both over a large area of the LMC.

Planet occurrence is also likely lower than in the solar neighbourhood:
LMC [Fe/H] ≈ −0.3 to −0.5, and giant-planet occurrence scales with
metallicity.

## Summary

| Source | Epochs/star | Depth | Public | Role in this project |
|---|---|---|---|---|
| Rubin LSST (RSP) | ~800 over 10 yr (all bands) | r ≈ 24.5 per visit | Data rights holders | **Primary science data** |
| Rubin alerts / PPDB | Variable | r ≈ 24.5, but only ≥5σ changes | Yes | Not useful for transits; maybe EB vetting |
| Simulated Rubin cadence | Whatever we want | Modelled | — | **Development & injection-recovery** |
| MACHO | Hundreds to 1,000+ | V ≲ 21, poor precision when faint | Yes | First real-data target; pipeline hardening |
| OGLE-III/IV | Hundreds to thousands | I ≲ 21 | Variable catalogues only | Detector validation with known eclipsing binaries |
| EROS-2 | Hundreds | ~V 20–21 *(verify)* | Partial *(verify)* | Like MACHO |
| NSC DR2 (NOIRLab) | Few to dozens | Deep (DECam) | Yes | Backend prototype resembling Rubin's data |
| SMASH (DECam) | A few per band | Very deep | Yes | Deep reference photometry, crowding checks |
| Gaia DR3 / DR4 | ~50–150 | G ≲ 20.7 | Yes | Cross-calibration, astrometry, star properties |
| TESS FFIs | Tens of thousands | 21″ pixels, badly blended | Yes | Not useful (only supergiants are resolved) |
| VMC (VISTA) | ~12 in Ks | Deep near-IR | Yes | Colours / stellar typing |
| HST time series | Small fields | Very deep | Yes | Possible deep-field tests *(verify which exist)* |

## Details

### Rubin Observatory LSST (primary)

- **What:** 10-year survey that started in 2026. The LMC is in the
  southern footprint. Exact cadence on the Magellanic Clouds depends on the
  observing strategy (special Galactic Plane / Magellanic Cloud coverage may
  differ from the main wide-fast-deep survey) *(verify against the current
  baseline schedule)*.
- **Products of interest:** `ForcedSource` / `DiaForcedSource` light curves
  (fluxes in nJy, per band), `Object` catalogue, visit and difference images.
- **Access:** Rubin Science Platform (https://data.lsst.cloud), using its
  TAP service (ADQL) and Butler. Requires data rights; US amateurs can apply
  under DPOL-401. See `docs/rsp-application.md`.
- **Releases:**
  - DP1: ComCam commissioning data, June 2025. Fields don't include the LMC
    *(verify)*.
  - Early DP2: July 27, 2026. LSSTCam data from Apr 2025 to Jan 2026; deep
    coadds plus all catalogues.
  - Full DP2: expected Oct–Dec 2026; adds visit and difference images.
  - Annual data releases (DR1+) after that.
- **Proprietary period:** 2 years. After that the data is shareable, but
  Rubin's US/Chile data access centres still only serve rights holders. CADC
  (Canada) plans to host public copies; scope and timeline TBD.
- **Caveat:** early releases will have far fewer than the ~800 epochs that
  transit detection needs. Expect real sensitivity only after several years
  of survey data.
- Docs: https://rsp.lsst.io, https://dp2.lsst.io

### Rubin alerts and Prompt Products Database (public)

- **What:** world-public alerts, issued within ~60 s, for any difference-image
  detection at ≥5σ. Distributed by community brokers: ALeRCE, ANTARES, Fink,
  Lasair, Pitt-Google, AMPEL, Babamul, and others.
- **Why it's not enough:** a 1% transit on a mag 22 star is far below 5σ in
  a single visit, so transits almost never generate alerts.
- **Possible use:** deep eclipsing binaries in the LMC will produce alerts.
  That's useful for building a false-positive list, or as a second
  realistic-cadence test set.

### MACHO Project (1992–1999)

- **What:** microlensing survey on the 1.27 m Mount Stromlo telescope,
  observing in two simultaneous bands (MACHO "blue" ~V and "red" ~R).
  Millions of LMC stars *(verify the count)*, mostly in the bar.
- **Epochs:** hundreds to over 1,000 per star in well-covered fields.
- **Limits:** down to roughly V ≈ 21. Precision at the faint end is several
  percent, and the data has substantial blending and systematics.
- **Access:** public light-curve archive, historically hosted at
  https://macho.nci.org.au *(verify the URL and bulk-download options)*.
- **Use here:** the best public match for cadence. Realistic targets: deep
  eclipses (brown dwarfs or very small stars in front of F/A stars), and
  hardening the pipeline against real systematics. Hot Jupiters around
  Sun-like stars are out of reach.

### OGLE-III / OGLE-IV

- **What:** 1.3 m Warsaw telescope at Las Campanas, I band (plus sparse V),
  monitoring the whole LMC since 2001 (OGLE-III), and 2010 onward (OGLE-IV).
- **Epochs:** hundreds to thousands.
- **Access:** the OGLE Collection of Variable Stars (OCVS) is public, including
  roughly 40k LMC eclipsing binaries with light curves *(verify the count)*.
  Photometry for all stars is **not** public. https://ogle.astrouw.edu.pl
- **Use here:** a labelled set of real eclipsing binaries to check the detector
  and vetting stages against, and a false-positive list to cross-match
  candidates against.

### EROS-2

- **What:** microlensing survey (1996–2003) with two bands, covering the LMC
  and SMC.
- **Access:** a light-curve database was released in some form *(verify what
  is public and where it's hosted)*.
- **Use here:** similar to MACHO, and a second independent baseline.

### NOIRLab Source Catalog DR2 (NSC)

- **What:** uniform reprocessing of all public NOIRLab imaging (DECam, Mosaic3,
  90Prime), with an object table and an individual-**measurement** table, so
  light curves can be built for any object.
- **Coverage of the LMC:** good where public DECam programmes pointed. The
  number of epochs varies a lot between fields; some LMC fields may have
  dozens *(verify by querying)*.
- **Access:** Astro Data Lab (https://datalab.noirlab.edu): free account, SQL
  queries via TAP or the `astro-datalab` Python client.
- **Use here:** the closest public analogue to Rubin's TAP and forced-source
  workflow, so it's the right first real backend for the download code.

### SMASH (Survey of the MAgellanic Stellar History)

- **What:** deep DECam ugriz survey of the Magellanic Clouds and their
  periphery.
- **Epochs:** a few per band.
- **Access:** Astro Data Lab (DR2).
- **Use here:** deep, well-measured reference magnitudes and colours for
  selecting target stars, and estimating how crowded each field is.

### Gaia DR3 / DR4

- **DR3 (2022):** epoch photometry only for about 10M variable sources.
- **DR4 (expected around Dec 2026 *(verify)*):** epoch photometry and
  astrometry for all sources, down to G ≈ 20.7.
- **Use here:** star properties and astrometry (reject foreground Milky Way
  stars by proper motion and parallax), and cross-calibrating our photometry.
  There are too few epochs to search for transits.
- Access: ESA Gaia archive (TAP), https://gea.esac.esa.int/archive/

### TESS

- **What:** the LMC is near the southern ecliptic pole, inside TESS's
  continuous viewing zone, so it gets about a year of continuous full-frame
  images per cycle.
- **Problem:** 21″ pixels. Apart from the brightest supergiants, LMC stars
  blend completely, and a planet around a supergiant makes an undetectable
  dip.
- **Use here:** essentially none for planets. Might help vet bright blended
  variables.
- Access: MAST (https://mast.stsci.edu)

### VMC (VISTA survey of the Magellanic Clouds)

- **What:** near-IR YJKs survey with about 12 epochs in Ks.
- **Use here:** infrared colours for stellar typing, which helps estimate
  stellar radius and so the planet radius implied by a transit depth.
- Access: ESO Science Archive.

### HST time series

- Several programmes have repeatedly imaged small LMC fields (often for
  clusters or variable stars) *(verify which exist)*. These are very deep and
  well resolved but cover tiny areas with few epochs. Could serve as a deep
  check for one field.

### Not useful

ZTF (northern hemisphere, can't see the LMC), ATLAS and ASAS-SN (too
shallow), Kepler / K2 (never pointed there).

## Suggested integration order

1. Simulated Rubin cadence (in progress): development and injection-recovery.
2. OGLE OCVS eclipsing binaries: detector validation.
3. NSC DR2 via Data Lab: first TAP-style real backend.
4. MACHO: first real full-cadence search.
5. Rubin RSP: once the account is approved and enough epochs exist.
6. Gaia DR4 / SMASH / VMC: star properties and vetting.

---

# Track A: datasets for the halo-star search

Added 2026-10-17. Everything above is about the LMC (Track B). Track A's targets are bright
(G ≈ 10–14) nearby halo stars, which many more surveys can see. These datasets fall into
two groups: ones that **check** candidates we already have, and ones that could **find**
new candidates.

## Checking candidates

The weakest point of a TESS candidate is blending: TESS pixels are 21″, so a faint
eclipsing binary a few arcseconds away looks the same as a planet on the target. Our
pixel tests resolve neighbours down to ~10″ ([vetting.md](vetting.md)); closer than that
needs sharper data.

| Dataset | What it adds | Coverage | Access | Status |
|---|---|---|---|---|
| **ZTF** light curves (IRSA; DR24 of 2026-01-22) | 1″ pixels, ~2″ seeing, ~2-day cadence since 2018, ~1% precision at r ≈ 14–17. Folding the target's and each neighbour's light curve at our ephemeris shows *which star dips*: a ground-based neighbour check like the one TFOP does, for free. | dec > −31° | public API, no account | **in use**: the `ztf` vetting test, `lmc halo ztf` |
| **ATLAS** forced photometry | the same idea for the whole sky, including the south: 1.86″ pixels, every ~2 days since 2015–17, c and o bands | all sky | free account at fallingstar-data.com; forced-photometry server and API (~15–20 min per position) | **in use**: the `atlas` vetting test (`halo/atlas.py`) for southern and ZTF-inconclusive targets |
| **TGLC** (TESS-Gaia Light Curves, Han & Brandt 2023) | TESS full-frame light curves made by PSF fitting with Gaia DR3 stars as priors, so neighbours' light is modelled and subtracted. A dip that vanishes in TGLC but is present in QLP comes from a neighbour. | all TESS sectors, stars to T = 16 | MAST HLSP and AWS open data, no account | next to add |
| **Gaia DR4** (planned 2 December 2026) | epoch photometry, epoch radial velocities and epoch astrometry, from 5.5 years of data. Epoch RVs reveal spectroscopic binaries at our period directly; epoch photometry can catch deep eclipses; astrometric orbits reveal massive companions. Also the first large list of astrometric exoplanet candidates. | all sky | Gaia archive | wait for the release |
| **APOGEE DR17, LAMOST, GALAH DR4** | multi-epoch spectroscopic RVs (an RV scatter of km/s means a stellar companion → EB). Also detailed chemistry, which is the way to show a host was born in an accreted dwarf galaxy. | APOGEE both hemispheres; LAMOST north; GALAH south | public catalogues (VizieR / survey sites) | worth adding as a known-object/vetting input |
| **SuperWASP** (NASA Exoplanet Archive) and **KELT** | long baselines from the 2000s–2010s for bright stars. They refine periods and check that a signal persists over a decade. Coarse pixels (14″ and 23″), so no help with blends. | most of the sky, V ≈ 8–15 | archive bulk downloads (SuperWASP > 20 TB in total, so fetch only our stars) | optional |
| **Legacy Survey / Pan-STARRS / DECaPS imaging** | arcsecond imaging to see what's within a few arcseconds of the target; colours of close neighbours | all sky between them | cutout services (the dashboard's Real sky tab uses DSS2; switch surveys there) | manual use now |

## Finding new candidates

| Idea | Why | What it takes |
|---|---|---|
| **Expand the target list beyond Gaia RVS stars** | The current selection needs a Gaia radial velocity, which limits it to G ≲ 14 and ~30,000 halo stars. Halo dwarfs can also be selected from proper motions (reduced proper motion) plus Gaia XP metallicities (Andrae et al. 2023: [M/H] for 175M stars). That reaches several times more metal-poor halo dwarfs, down to G ≈ 16. | a new target query and classification, without full 3D velocities, so the halo/accreted tagging is statistical. Light curves from TGLC, since QLP stops at T ≈ 13.5. Probably the single biggest gain. |
| **New TESS sectors** | TESS keeps observing (a new sector roughly every 27 days). More sectors mean more transits per star, higher SNR, and longer periods become searchable. | re-run the inventory as a new job version; already idempotent |
| **Longer periods** | the search stops at 20 days (and at baseline/3 per star). Stars near the ecliptic poles have up to years of TESS data. | a search-config change for multi-sector stars; the null test then needs redoing for that range |
| **K2** | halo stars that fell in the K2 ecliptic fields have 80-day light curves with much better precision than TESS for faint stars | a K2 inventory (EVEREST / K2SFF HLSPs at MAST) for our targets |
| **Gaia DR4 epoch photometry** | a direct transit search, as Gaia DR3 did for 214 stars | sparse cadence, so only deep, short-period transits; after December 2026 |
| **Rubin LSST** | Track B and fainter halo stars | data rights (application pending) |
| **PLATO** (launch planned around the end of 2026) | high-precision, long-baseline photometry of bright stars | data years away |

## Recommended order

1. ZTF neighbour check (done) and **ATLAS** for southern candidates. ATLAS needs a free
   account, which you would create.
2. **TGLC** light curves of every candidate: a second, deblended photometric pipeline.
3. **Spectroscopic RVs and chemistry** cross-match (APOGEE / LAMOST / GALAH) in the
   known-object check.
4. **Expanded target list** (XP metallicities + proper motions) searched with TGLC light
   curves: the big new search, using the cluster.
5. **Gaia DR4** on release (2 December 2026): epoch RVs and photometry for every
   candidate, and the astrometric planet list in the known-object check.
