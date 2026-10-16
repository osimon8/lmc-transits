# Applying for Rubin Science Platform access (US amateur)

Sources, checked 2026-10-16:
- https://rsp.lsst.io/guides/getting-started/get-an-account.html
- https://rubinobservatory.org/for-scientists/resources/amateurs

## Eligibility

Under Rubin's data policy (DPOL-401), a US resident doing non-profit
astronomy research without an institutional affiliation can request data
rights as an **amateur astronomer**. The condition is that public resources
(alerts, Zooniverse, collaborations that don't require data rights, data past
its proprietary period) don't meet your needs. Rubin staff ask for a short
explanation of why.

## Before you start

1. **Get an identity to log in with.** CILogon accepts InCommon
   (institutional), GitHub, ORCID, or Google. Without an institution, use
   **ORCID** (free, https://orcid.org) or GitHub. An ORCID iD is also what
   journals and the arXiv use to identify authors, which helps if this ever
   becomes a paper.
2. Read the Acceptable Use Policy: https://data.lsst.cloud/terms

## Steps

1. Go to https://data.lsst.cloud/ and click **Log In** (top right).
2. On CILogon, choose your identity provider (e.g. ORCID) and sign in.
3. Onboarding starts automatically. Select the **same** identity provider
   again; the screen looks almost identical to the previous one.
4. Enter a name (doesn't need to be your legal name) and an email address
   you can check right away.
5. Verify the email from `registry@cilogon.org`, subject "Please verify
   your LSST Registration". Check spam.
6. Accept the invitation and choose a username (must be a valid Unix
   username, e.g. lowercase letters/digits).
7. **Data-rights verification.** You have no US institution for staff to
   check, so expect an email titled "Confirming your data rights for the
   Rubin Science Platform". Reply with:
   - that you're a US-resident amateur astronomer requesting data rights
     under DPOL-401;
   - a short justification (draft below).

   **If you don't reply within one month, the request is denied.** You can
   reapply at any time.
8. You get an email when approved. Log in at https://data.lsst.cloud.

## Draft justification

> I am a US-resident amateur astronomer (not affiliated with a research
> institution) requesting Rubin data rights under DPOL-401 for non-profit
> research. My project is a search for transiting exoplanet candidates
> among main-sequence and subgiant stars in the Large Magellanic Cloud,
> using multi-band LSST forced-photometry light curves.
>
> The public resources are insufficient for this because transit signals
> are ~0.3–1% deep on stars at r ≈ 20–23, far below the 5σ single-visit
> threshold that triggers public alerts. The search needs the complete
> forced-source light curves of every star in LMC fields, including all
> non-detections of variability, which are only available in the
> proprietary data releases. Post-proprietary data won't be served to
> non-rights-holders by the Rubin data access centres.
>
> I have developed an open-source search pipeline, validated with
> injection-recovery tests on simulated Rubin-cadence light curves:
> [link to repo, once public]. I will follow the data policy on proprietary
> data and only share derived products.

Edit it into your own words. Linking a public repo with working code and
injection-recovery results makes a much stronger case, so consider waiting
to apply until the pipeline has results, or mention it as in progress.

## After approval

- Bookmark the docs and tutorials: https://rsp.lsst.io and
  https://dp2.lsst.io
- To query from this repo (outside the RSP notebooks), create a **user
  token** with `read:tap` scope (RSP → Security tokens; see "Creating user
  tokens" in the RSP docs). Store it outside the repo, e.g.
  `~/.config/lmc-transits/rsp-token` with `chmod 600`. Never commit it.
- Data rights rules: don't share proprietary data or anything that could
  recreate it. Plots, candidate lists and summary statistics are derived
  products and are fine to share.
- Linking a second identity (e.g. GitHub as well as ORCID) protects you
  from getting locked out.

## Help

Rubin Community Forum, Support category: https://community.lsst.org, or the
contact listed on the get-an-account page.
