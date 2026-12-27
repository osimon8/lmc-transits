# Methodology review, 2026-10-19: what the experiment can measure

The [vetting audit](audit-2026-10-19.md) fixed thresholds. This review asks whether the
search is set up to answer the science question at all, and changes what it isn't.

## 1. Statistical power (`lmc halo yields`, [yields.md](yields.md))

Expected planets that the search *and* the vetting would find among the 20,933 halo stars,
from per-star noise, our measured detection efficiency (inject-v2) and published
occurrence rates (Howard et al. 2012; Mulders et al. 2018):

| Hypothesis | sub-Neptunes 2–4 R⊕ | Neptunes 4–8 R⊕ | giants 8–32 R⊕ |
|---|---|---|---|
| disc-like rates | 1.2 (EPOS: 2.7) | 1.9 | **4.6** |
| giants × 10^(2[Fe/H]) (Fischer & Valenti 2005) | 1.2 | 1.9 | **0.7** |

**The power is in the giant planets, not the sub-Neptunes** (an earlier argument here had
it the other way round): TESS noise on 12–14th-magnitude stars (median 3.6 ppt per 10-min
point) hides most small planets. For giants the two hypotheses predict 4.6 vs 0.7
detections; zero detections has a ~1% chance under disc-like rates and ~48% under
metallicity scaling.

**The model is validated on catalogued planets.** Of the 7 TOIs on halo stars within our
period range, it predicts 6.1 recoveries and the search made 6. Against the TOI catalogue
as an independent detector, the observed/expected ratio for giants is 0.65 (halo), 0.67
(thick disc), 1.17 (thin disc): consistent with disc-like rates on the disc.

**Fairness.** At TOI level the halo shows *no* giant deficit relative to the thick disc.
A deficit appears only after extra scrutiny that has been applied to halo candidates alone
(Bashi et al. 2026, our vetting). The disc control must go through identical vetting before
any comparison; that is in progress (control-search-v2 → vetting → occurrence).

**Checked: our small-planet efficiency is right.** Zero Neptune-size TOIs (4–8 R⊕) in any
population vs ~2 expected in each raised the question; the small-planet injections
(`inject-small-v5`, 5,370 planets of 1.2–6 R⊕) are recovered as assumed (SNR 10–15: 0.55 vs
0.58 assumed; 15–25: 0.80 vs 0.74; 25–50: 0.86 vs 0.84). The shortfall is the TOI
catalogue's own incompleteness for small planets on faint stars, plus the hot-Neptune
desert, not our model.

## 1b. The first fair halo-vs-disc comparison (`lmc halo occurrence --fair`)

Same vetting on both samples (the disc controls were vetted with the halo's rules, their
own vetted inverted-light-curve null, and ZTF + LEO-Vetter as for the halo; TRICERATOPS,
ATLAS and ephemeris matching, run on halo candidates only, are left out for both). Only
confident signals: SNR ≥ 15 (vetted-null reliability 0.6–1.0 in both samples) and orbits
outside the star (a/R★ ≥ 2). Expected yields use the same SNR cut.

| | observed giants (8–32 R⊕) | expected, disc-like | expected, giants × 10^(2[Fe/H]) |
|---|---|---|---|
| halo, 20,961 stars | **1** (TOI-6342.01) | 4.05 | 0.65 |
| disc, 40,115 stars | **6** (1 known planet, 4 TOIs, 1 new) | 7.85 | 5.94 |

- The disc matches its expectation: the chain (search, vetting, efficiency model) works.
- Halo/disc giant-planet rate ratio **0.49** (68%: 0.19–1.07; 95% upper limit 1.7).
  P(≤ 1 | disc-like) = 0.09; likelihood ratio metallicity-scaled vs disc-like ≈ 4.8.
  Suggestive, not decisive: one planet.
- Including the SNR 9–15 candidates the ratio is ~0.9, but below SNR 15 the halo
  survivors are mostly low-reliability signals on 3.5–5 R☉ giants (one, TIC 370751776, has
  an orbit inside a/R★ ≈ 1.1), so the confident cut is the meaningful one.
- **Lesson:** the "halo deficit" seen earlier (4.6 → ~1 giant) came from scrutiny applied to
  halo candidates only. Every check must run on both samples or on neither.

**Strongest checks on the 7 confident giants, both samples (2026-10-20).** TRICERATOPS and
ATLAS forced photometry on all 7. TFOP practice: ground photometry showing the dip on the
target clears TRICERATOPS's nearby-star scenarios (NFPP).

| giant | sample | TRICERATOPS | ATLAS | assessment |
|---|---|---|---|---|
| TOI-6342.01 (TIC 184739529) | halo | FPP 0.72 ± 0.14 (5 runs); **0.52 ± 0.14 with the SAI speckle contrast curve** | on target (3.9% vs TESS 3.2%) | ambiguous: planet vs grazing EB on the target |
| TIC 441763252 | disc | validated (FPP ≈ 0) | on target | planet |
| TIC 285354178 | disc | likely planet (0.05) | on target | planet |
| TIC 63190194 | disc | FPP 0.29, NFPP 0.24 | on target | planet-favoured |
| TIC 202282233 | disc | FPP 0.21, NFPP 0.20 | on target | planet-favoured |
| TIC 7681574 | disc | FPP 0.30, NFPP 0.18 | 10.6% vs TESS 0.55% | likely EB |
| TIC 250718844 | disc | FPP 0.88, NFPP 0.51 | inconclusive | false positive |

Disc keeps 4. Halo/disc giant ratio: **0.70 (68%: 0.27–1.61)** if TOI-6342.01 is a planet,
**0.29 (0.07–0.86)** if not. The survey's halo result rests on this one object. ExoFOP (TFOP
"APC"): transits on target from several ground stations, speckle clean to Δ5 mag at 1″, two
TRES spectra (2025 Dec) without a posted RV; predicted K ≈ 36 m/s for a planet vs km/s for an
EB: RVs would settle it.

**Update 2026-12-27: settled, an eclipsing binary.** The TRES classification files on
ExoFOP give RV −336.7 km/s at phase 0.25 and −291.7 km/s at phase 0.79: K ≈ 23 km/s, a
~0.2 M☉ companion, grazing ([`toi-6342.md`](toi-6342.md)). The ratio is therefore **0.29
(68%: 0.07–0.86; 95% upper limit 1.6)**.

## 2. The search was built for the Sun

About 40% of our hosts are turnoff stars and subgiants (median R ≈ 1.6–1.85 R☉). Two
solar-centred choices cost us their planets:

- **Trial durations** were 0.5–2.53 × a solar-density star's transit duration. Duration
  scales as ρ★^(−1/3), so a 3 R☉ star's transits (~3× solar) fell outside the grid.
- **The detrending window** (0.75 d) is under 3× the duration of an 8-hour transit, so it
  flattens the transit itself (Hippke et al. 2019).

inject-v2, SNR 50–100: recovered 93% for transits < 2 h, 51% at 6–8 h, 24% above 12 h.
**Search v6** (`density_scaled`) scales both to the star (R/M^(1/3); window ≥ 3 central
durations). On 36 long-transit injections the v2 search had missed: v5 recovers 10, v6 23.
**Not adopted: the false-alarm cost is too high where it helps.** On 2,000 random halo stars
(`halo-sample-v6` vs `halo-search-v5`, same stars), inverted-light-curve candidates rose
24 → 39 while candidates outside the pile-up periods rose only 15 → 17; on the most evolved
stars (duration scale > 2.5) nulls went 7 → 17 for 3 extra candidates. Long boxes fit the
hour-scale granulation noise of subgiants and giants. On the calibration TOIs (mostly
dwarfs) v6 was neutral to slightly better (planets found as candidates 86.6% → 88.3%, false
alarms unchanged). v5 remains the production search.

**Closed (2026-10-20).** On 4,344 identical injections on evolved hosts (R ≥ 1.6 R☉;
`inject-evolved-v5/v6`), v6 recovers 31.0% vs v5's 30.6%: it rescues 143 planets and loses
126 (long transits gain: 8–12 h 14.7% → 18.0%, > 12 h 3.9% → 7.3%; short ones lose: < 4 h
47.1% → 44.8%). The 23-vs-10 above came from a biased sample (planets v2 had already
missed). No pink-noise SNR rule (thresholds 7–12, applied above duration scale 1.6–2.5)
makes v6 better than v5 at equal nulls; each trades recovery for nulls the same way in both.
On evolved hosts the limit is the stars' granulation noise, not the search grid.

## 3. Gaia orbits (`lmc halo nss`, [nss.md](nss.md))

Close binaries are commoner in the halo at fixed distance (orbit rate at parallax
0.5–1 mas: accreted 2.1% vs thin disc 0.7%): the metallicity anticorrelation of the
close-binary fraction (Moe et al. 2019), and more eclipsing-binary false positives per
halo star. The same query is ready for Gaia DR4 epoch astrometry, which should reach giant
planets at 1–5 au: the right instrument for the giant-planet question beyond the transit
range. A by-product: TIC 388919995, an accreted star with a Gaia companion of ≥ 78 M_J at
P = 0.75 d that our search finds eclipsing.

## 4. Not pursued (yet), and why

- **Population-level inference from sub-threshold signals.** Useful where many signals sit
  near threshold; for giants (where the power is) signals are far above it. Revisit for
  Neptunes once their efficiency is measured.
- **Joint TESS + ZTF search: measured, not worth it.** ZTF scatters ~1.1–1.3% per point on
  our 12–16th-magnitude stars (8,410 cached light curves), so a Jupiter at P = 20–100 d
  reaches SNR 2–3 in ZTF; the full search would move 1–2 TB (IRSA's DR24 HATS light curves,
  `s3://ipac-irsa-ztf/ztf/enhanced/dr24/lc/hats`). The targeted version (fix the epoch from
  a TESS single transit, scan periods in ZTF, exclude periods TESS covered;
  `halo/singles.py`) gave **no evidence**: fake epochs are "supported" as often as real ones
  (12% vs 18% at SNR ≥ 6; 2.0% vs 1.5% at ≥ 15).
- **Cotrending basis vectors from our own ~60,000 light curves per sector-camera**, to
  remove camera-wide systematics instead of masking them: a bigger project.
