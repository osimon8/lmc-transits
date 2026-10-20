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

**Open calibration question:** zero Neptune-size TOIs (4–8 R⊕) in any population vs ~2
expected in each: the hot-Neptune desert explains part, our small-planet efficiency may be
optimistic. The small-planet injection run (`inject-small-v5`, 1.2–6 R⊕) will tell.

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
alarms unchanged). v5 remains the production search. Next experiment: density scaling with
a pink-noise SNR threshold on evolved stars, judged by injections *and* nulls together.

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
- **Joint TESS + ZTF + ATLAS search** to reach P ~ 100 d: worth it for giants; needs the
  cluster after the current runs.
- **Cotrending basis vectors from our own ~60,000 light curves per sector-camera**, to
  remove camera-wide systematics instead of masking them: a bigger project.
