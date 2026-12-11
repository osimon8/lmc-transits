# Pre-registration: giant planets around accreted halo stars in Gaia DR4

Written 2026-10-21, before Gaia DR4 (planned 2 December 2026). The commit that adds this file
(git tag `dr4-prereg-2026-10-21`) timestamps the predictions and the analysis plan. Changes
after DR4 must be listed under *Deviations*, with reasons; the analysis defined here is
reported whatever else is done.

## Question

Is the occurrence of giant planets (0.3–13 M_J, P = 30 d – 5.5 yr) around accreted and
in-situ halo stars ([M/H] ≈ −1.3) the same as around disc stars, or lower in the way the
giant-planet–metallicity relation predicts (rate ∝ 10^(2[Fe/H]); Fischer & Valenti 2005)?

The TESS transit survey (docs/methodology-review.md) gave a halo/disc ratio of 0.70 (68%:
0.27–1.61) or 0.29 (0.07–0.86) depending on one object, TOI-6342.01: too few planets to
decide. DR4 epoch astrometry reaches far more.

## Samples (frozen)

`docs/prereg/dr4_targets_2026-10-21.csv.gz`: 217,715 Gaia DR3 source ids with population
labels. SHA-256 of the comma-joined, sorted source-id list:
`0cb8ea5c303e19674f82b06ba1610992947d05ce19d0340fae84b8fd33bdfeba`.

| population | stars | selection |
|---|---|---|
| accreted, unclassified, in_situ ("halo, RVS sample") | 30,401 | halo/gaia.py: Gaia RVS halo kinematics and chemistry |
| halo_vtan ("halo, expanded") | 145,418 | halo/expand.py: v_tan > 200 km/s, G < 16, M_G > 2, RUWE < 1.4, ϖ/σ > 5, not in the RVS sample |
| thick_disc, thin_disc (controls) | 41,896 | halo/control.py |

## Predictions (`lmc halo dr4`, `src/lmc_transits/halo/dr4.py`)

Expected astrometric detections: signature α = (M_p/M★)(a/au)/(d/pc) > 2 σ_fov(G), with the
per-crossing precision of Perryman et al. 2014 (Table 2) and the Cumming et al. 2008 giant-planet
distribution (10.5% of Sun-like stars for 0.3–10 M_J, 2–2000 d), stellar mass 0.8 M☉ (halo) or
1.0 M☉ (disc); metallicity scaling with each population's median [M/H].

| sample | stars | disc-like | metallicity-scaled |
|---|---|---|---|
| halo, RVS sample | 30,401 | 16.1 | 0.11 |
| halo, expanded | 145,418 | 4.9 | 0.02 |
| thick disc | 20,948 | 8.1 | 1.3 |
| thin disc | 20,948 | 7.8 | 2.4 |

Under disc-like rates, zero halo detections would have probability ~10⁻⁷; under
metallicity scaling, ~0.9.

## Analysis plan

1. **Detections.** Sample stars with a DR4 orbital solution (astrometric, or combined with
   RVs) whose companion mass is 0.3–13 M_J (upper 1σ bound below 13 M_J) and period
   30 d – 5.5 yr, as published in DR4. Objects in DR4's planet-candidate or validated-planet
   tables count if they meet the same mass and period limits.
2. **Primary statistic.** For halo (RVS sample) and disc (thick + thin), observed ÷ expected
   (disc-like), and their ratio R = (O_h/E_h)/(O_d/E_d). Expected numbers come from the
   table above, so errors in the absolute completeness of DR4's published solutions cancel
   to first order. Posterior of R from Poisson likelihoods with flat priors on the two rates.
3. **Decision rule.** Report the posterior of R. Metallicity scaling predicts R ≈ 0.03
   (halo O/E 0.11/16.1 ≈ 0.007 against the disc's (1.3 + 2.4)/(8.1 + 7.8) ≈ 0.23); disc-like
   predicts R = 1.
   - R's 95% upper limit < 0.3: halo giants are suppressed as metallicity predicts.
   - R's 95% lower limit > 0.3: the halo is not suppressed like that.
   - Otherwise: inconclusive.
4. **Calibration check.** The disc's O/E is expected near 1 if DR4 publishes orbits down to
   our 2σ criterion. If disc O/E < 0.3, DR4's thresholds are much stricter than modelled:
   R is still the test, but absolute rates aren't reported.
5. **Secondary.** The same with the expanded halo sample; accreted vs in_situ; and a
   metallicity-binned version with GSP-Spec [M/H] where available.
6. **Exclusions, fixed now.** Companions with mass > 13 M_J (upper bound) are brown dwarfs
   or stars, not counted. No further cuts on RUWE or other quality flags beyond DR4's own
   publication criteria. Stars with no DR4 entry stay in the denominator.

## Known limitations

- The 2σ_fov criterion is a simplification (Perryman et al. show it approximates their full
  Δχ² analysis); DR4's actual publication thresholds may differ, hence the ratio statistic.
- GSP-Phot metallicities run low for many disc stars (thin-disc median −0.26), which affects
  only the metallicity-scaled prediction for the disc, not the halo–disc test.
- Halo stellar masses (0.8 M☉) are assumed, not measured; α ∝ M★^(−2/3) at fixed period.

## Deviations

1. **Timestamp.** The tag `dr4-prereg-2026-10-21` was created locally on 2026-10-21 and the
   repository was first made public after the DR4 release (December 2026), so the git
   history is not an independent proof that this plan preceded the data. Apart from this
   Deviations section, the plan, the committed sample list and its hash are unchanged since
   the tag (`git diff dr4-prereg-2026-10-21 -- docs/prereg/` shows only this section); the
   analysis code added after the release is in `halo/dr4.py` below the line "the
   pre-registered analysis".
2. **DR3 -> DR4 identifiers** (not specified above). The frozen samples are DR3 source ids;
   they are mapped to DR4 with `gaiadr4.dr3_neighbourhood`, keeping probable matches and
   the closest one when several match (`halo/dr4.map_to_dr4`).
3. **One orbit per star** (not specified above). Where DR4 has several orbital solutions for
   a star, the main `Orbital` solution is used over `AstroSpectroSB1`, `OrbitalAlternative`
   and `OrbitalPoorlyConstrained`, then the most significant.
4. **Mass ranges** (not specified above). Where DR4 gives a companion mass only as a 16–84%
   range (m2 empty), the star counts only if the whole range lies within 0.3–13 M_J.
5. **Implementation errors, fixed before any result was used** (2026-12-10). The first run
   queried a DR3 column name and failed; the second joined orbits to masses on
   `solution_id`, which in DR4 identifies the processing run, so no orbit received a mass
   and every count came out 0 (disc expected ~16: the calibration check flagged it).
   Deviations 3 and 4 were written when inspecting the 9 Gaia exoplanet candidates in the
   samples, before the corrected counts were computed. A third run still used wrong stars:
   a left merge turned the DR4 id column into float64, rounding 19-digit ids to neighbouring
   sources (a "6 M_J companion of a halo star" belonged to a star at 87 pc, parallax 11.5 mas,
   not our 1.9-kpc star, parallax 0.53 mas). Ids are now kept as exact integers, with an
   assertion that none changes in the merge.

