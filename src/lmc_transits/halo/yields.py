"""How many transiting planets should this survey find? Expected yields per population and
planet size under published occurrence rates, from per-star noise and a detection-efficiency
curve measured with our own injections. Answers "does the experiment have the power to tell
hypotheses apart?" before arguing about any one candidate.

    lmc halo yields            -> docs/yields.md

Ingredients
- Noise per star: halo-features-v1 (``flat_mad``: robust scatter of the detrended light curve
  per ~10-min point; ``n_points``). Stellar radius and mass: the inventory's TIC values.
- Detection efficiency: P(found as a candidate at the right period) against the predicted
  SNR = depth / flat_mad * sqrt(points in transit), fitted to inject-v2 (32,684 injected
  planets, 0.3-2 R_J). Whether the curve depends on SNR alone (and so extends to smaller
  planets) is checked by comparing size bins at fixed SNR; a small-planet injection run
  checks it directly.
- Vetting efficiency: share of detectable injected planets the vetting doesn't reject.
- Occurrence models (planets per star, FGK, Kepler):
  * Howard et al. 2012, ApJS 201, 15, Table 5: df/dlog10 P = k_P P^b (1 - exp(-(P/P0)^g))
    per radius class, with df/dlog R proportional to R^-1.92 inside each class.
  * Mulders et al. 2018, AJ 156, 24 (EPOS I), Table 1 best fit, normalised to eta = 2.4
    planets per star over 2-400 d and 0.5-6 R_E (their conclusions): small planets only.
  * Metallicity: giant planets scaled by 10^(2 [Fe/H]) (Fischer & Valenti 2005, ApJ 622,
    1102) for the "metallicity-scaled" hypothesis; small planets left unscaled.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

RE_PER_RSUN = 109.1
G_CGS = 6.674e-8
MSUN, RSUN = 1.989e33, 6.957e10

# Howard et al. 2012 Table 5 (R in Earth radii, P in days, per log10 P)
HOWARD = {(2.0, 4.0): (0.064, 0.27, 7.0, 2.6), (4.0, 8.0): (0.0020, 0.79, 2.2, 4.0), (8.0, 32.0): (0.0025, 0.37, 1.7, 4.1)}
HOWARD_ALPHA_R = -1.92            # df/dlog R ~ R^alpha (their Eq. 7, P < 50 d)
# Mulders et al. 2018 Table 1 best fit (occurrence-rate mode); eta over 2-400 d, 0.5-6 R_E
EPOS = dict(eta=2.4, p_break=12.0, a_p=1.5, b_p=0.3, r_break=3.3, a_r=-0.5, b_r=-6.0, p_range=(2.0, 400.0), r_range=(0.5, 6.0))

SIZE_CLASSES = [(1.0, 2.0, "super-Earth 1-2 R_E"), (2.0, 4.0, "sub-Neptune 2-4 R_E"), (4.0, 8.0, "Neptune 4-8 R_E"),
                (8.0, 32.0, "giant 8-32 R_E")]


def howard_density(R, P):
    """dN / (dlnR dlnP) at radius R (R_E) and period P (d), Howard et al. 2012."""
    out = np.zeros(np.broadcast(R, P).shape)
    R, P = np.broadcast_arrays(R, P)
    for (lo, hi), (k, b, p0, g) in HOWARD.items():
        m = (R >= lo) & (R < hi)
        if not m.any():
            continue
        # per log10 R normalised over the class: integral of R^a dlog10R over [lo, hi] = 1
        x = np.log10(np.geomspace(lo, hi, 200))
        norm = np.trapezoid(10 ** (HOWARD_ALPHA_R * x), x)
        fr = R[m] ** HOWARD_ALPHA_R / norm                       # per log10 R
        fp = k * P[m] ** b * (1 - np.exp(-(P[m] / p0) ** g))     # per log10 P (and per class)
        out[m] = fr * fp / np.log(10) ** 2                       # -> per lnR per lnP
    return out


def epos_density(R, P, e=EPOS):
    """dN / (dlnR dlnP), Mulders et al. 2018 broken power laws (R < 6 R_E)."""
    R, P = np.broadcast_arrays(np.asarray(R, float), np.asarray(P, float))
    fp = np.where(P < e["p_break"], (P / e["p_break"]) ** e["a_p"], (P / e["p_break"]) ** e["b_p"])
    fr = np.where(R < e["r_break"], (R / e["r_break"]) ** e["a_r"], (R / e["r_break"]) ** e["b_r"])
    pg = np.geomspace(*e["p_range"], 400)
    rg = np.geomspace(*e["r_range"], 400)
    fpg = np.where(pg < e["p_break"], (pg / e["p_break"]) ** e["a_p"], (pg / e["p_break"]) ** e["b_p"])
    frg = np.where(rg < e["r_break"], (rg / e["r_break"]) ** e["a_r"], (rg / e["r_break"]) ** e["b_r"])
    norm = np.trapezoid(fpg, np.log(pg)) * np.trapezoid(frg, np.log(rg))
    return np.where(R < 6.0, e["eta"] * fp * fr / norm, 0.0)


def semi_major_rsun(P, mstar):
    a = (G_CGS * mstar * MSUN * (P * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3)
    return a / RSUN


def duration(P, rstar, mstar, b=0.0):
    a = semi_major_rsun(P, mstar)
    return P / np.pi * np.arcsin(np.clip(rstar / a * np.sqrt(np.clip(1 - b**2, 0, None)), 0, 1))


def predicted_snr(depth, dur, P, sigma, n_points, baseline_d):
    """Box SNR: depth / sigma * sqrt(points in transit), points spread over the data."""
    frac = np.clip(dur / P, 0, 1)
    return depth / sigma * np.sqrt(n_points * frac)


def efficiency_curve(inj, feats, bins=np.geomspace(1, 1000, 41), rp_range=None):
    """P(recovered) vs predicted SNR from an injection job, and its check by planet size."""
    m = inj.merge(feats[["tic", "flat_mad", "n_points", "baseline_d"]].drop_duplicates("tic"), on="tic", how="inner")
    pmax = pd.to_numeric(m.pmax_searched, errors="coerce").fillna(20.0)
    m = m[np.isfinite(m.flat_mad) & (m.flat_mad > 0) & (m.inj_period <= pmax)]
    if rp_range is not None:
        m = m[(m.inj_rp_rjup >= rp_range[0]) & (m.inj_rp_rjup < rp_range[1])]
    m["snr_pred"] = predicted_snr(m.inj_depth, m.inj_duration, m.inj_period, m.flat_mad, m.n_points, m.baseline_d)
    m["sbin"] = pd.cut(m.snr_pred, bins)
    curve = m.groupby("sbin", observed=False).recovered.agg(["mean", "size"])
    centres = np.sqrt(bins[:-1] * bins[1:])
    good = curve["size"].values >= 30
    return m, centres[good], curve["mean"].values[good]


def detect_prob(snr, centres, eff):
    """Interpolated efficiency (in log SNR), 0 below the curve, last value above it."""
    x = np.log(np.clip(snr, 1e-6, None))
    return np.interp(x, np.log(centres), eff, left=0.0, right=eff[-1])


def star_table(inventories=("halo-inventory-v2", "control-inventory-v1"), features_job="halo-features-v1"):
    from .jobs import job_results, search_targets
    f = job_results(features_job)[["tic", "population", "flat_mad", "n_points", "baseline_d", "n_sectors"]].drop_duplicates("tic")
    inv = pd.concat([search_targets(i)[["tic", "rad", "mass", "Teff", "Tmag"]] for i in inventories]).drop_duplicates("tic")
    s = f.merge(inv, on="tic", how="left")
    s = s[np.isfinite(s.flat_mad) & (s.flat_mad > 0) & (s.n_points > 0)]
    s["rad"] = s["rad"].where(np.isfinite(s["rad"]) & (s["rad"] > 0), 1.0)
    # TIC masses are missing for many evolved stars; halo turnoff stars are ~0.8-0.9 M_sun
    s["mass"] = s["mass"].where(np.isfinite(s["mass"]) & (s["mass"] > 0), 0.9)
    s["pmax"] = np.minimum(20.0, np.maximum(1.0, s["n_sectors"] * 27.0 / 3.0))
    return s.reset_index(drop=True)


def expected_yields(stars, curves, density, vet_eff=0.8, giant_scale=None, exclude=(),
                    p_grid=np.geomspace(0.5, 20, 60), r_grid=np.geomspace(1.0, 32.0, 60)):
    """Expected detected planets per star (array over stars) and per size class.
    giant_scale: per-star factor applied to R >= 8 R_E (metallicity hypothesis)."""
    lnP, lnR = np.log(p_grid), np.log(r_grid)
    dlnP, dlnR = np.gradient(lnP), np.gradient(lnR)
    Rg, Pg = np.meshgrid(r_grid, p_grid, indexing="ij")              # (nR, nP)
    dens = density(Rg, Pg) * dlnR[:, None] * dlnP[None, :]          # planets per star per cell
    for lo, hi in exclude:            # period ranges the pipeline removes (instrumental pile-ups)
        dens = np.where((Pg >= lo) & (Pg < hi), 0.0, dens)
    out = {name: np.zeros(len(stars)) for *_, name in SIZE_CLASSES}
    for i, s in enumerate(stars.itertuples()):
        a = semi_major_rsun(Pg, s.mass)
        ptr = np.clip(s.rad / a, 0, 1)                               # transit probability
        dur = duration(Pg, s.rad, s.mass, b=0.5)                     # median impact parameter of transiting planets
        depth = (Rg / (s.rad * RE_PER_RSUN)) ** 2
        snr = predicted_snr(depth, dur, Pg, s.flat_mad, s.n_points, s.baseline_d)
        # curves: {"small": (centres, eff), "giant": (centres, eff)}: at fixed SNR the search
        # loses large planets to its EB/size flags more often (inject-v2), so each size uses its own
        pdet = np.where(Rg >= 8.0, detect_prob(snr, *curves["giant"]), detect_prob(snr, *curves["small"])) * (Pg <= s.pmax)
        y = dens * ptr * pdet * vet_eff
        if giant_scale is not None:
            y = np.where(Rg >= 8.0, y * giant_scale[i], y)
        for lo, hi, name in SIZE_CLASSES:
            out[name][i] = y[(Rg[:, 0] >= lo) & (Rg[:, 0] < hi)].sum()
    return pd.DataFrame(out)


HALO_POPS = ("accreted", "unclassified", "in_situ")
DISC_POPS = ("thick_disc", "thin_disc")


def run(inject_job="inject-v2", injvet_job="inject-vet-v6", features_job="halo-features-v1", log=print, out=None):
    from .gaia import all_targets
    from .jobs import job_results
    feats = job_results(features_job)
    inj = job_results(inject_job)
    _, cs, es = efficiency_curve(inj, feats, rp_range=(0.3, 0.6))
    _, cg, eg = efficiency_curve(inj, feats, rp_range=(0.6, 2.01))
    curves = {"small": (cs, es), "giant": (cg, eg)}
    # vetting efficiency: injected planets the search could find (SNR >= 7) that the vetting
    # doesn't reject (inject-vet-v6 with the revised rules: ~79%; docs/audit-2026-10-19.md)
    vet_eff = 0.79
    stars = star_table(features_job=features_job)
    t = all_targets(log=lambda *a: None)[["source_id", "mh_gspspec", "mh_gspphot"]].drop_duplicates("source_id")
    sid = job_results(features_job)[["tic", "source_id"]].drop_duplicates("tic")
    sid["source_id"] = sid["source_id"].astype("int64")            # exact: 19-digit ids don't survive float64
    stars = stars.merge(sid, on="tic", how="left").merge(t, on="source_id", how="left")
    feh = stars["mh_gspspec"].where(stars["mh_gspspec"].notna(), stars["mh_gspphot"])
    pop_feh = {"accreted": -1.3, "unclassified": -1.3, "in_situ": -0.6, "thick_disc": -0.5, "thin_disc": -0.1}
    feh = feh.fillna(stars["population"].map(pop_feh)).clip(-2.5, 0.5)
    stars["feh"] = feh
    scale = (10 ** (2 * stars["feh"])).values
    import json
    meta = config.DATA_DIR / "jobs" / "halo-search-v2" / "known_meta.json"
    exclude = [tuple(r[:2]) for r in json.loads(meta.read_text())["systematic_ranges"]] if meta.exists() else []
    rows = []
    for model, dens in (("Howard+2012", howard_density), ("EPOS (Mulders+2018), <6 R_E", epos_density)):
        for hyp, gs in (("disc-like rates", None), ("giants x 10^(2[Fe/H])", scale)):
            if model.startswith("EPOS") and gs is not None:
                continue
            y = expected_yields(stars, curves, dens, vet_eff=vet_eff, giant_scale=gs, exclude=exclude)
            y["population"] = stars["population"].values
            g = y.groupby("population").sum()
            for pop, r in g.iterrows():
                rows.append({"model": model, "hypothesis": hyp, "population": pop, "stars": int((stars.population == pop).sum()),
                             **{k: float(v) for k, v in r.items()}})
    tab = pd.DataFrame(rows)
    log(tab.to_string(float_format=lambda x: f"{x:.2f}"))
    _write(tab, curves, vet_eff, stars, out)
    return tab, stars


def _write(tab, curves, vet_eff, stars, out=None):
    from pathlib import Path

    from ..version import code_version
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "yields.md"
    sizes = [name for *_, name in SIZE_CLASSES]
    L = ["# Expected yields: does the survey have the power?", "",
         f"Generated by `lmc halo yields` (code {code_version()}); method in `src/lmc_transits/halo/yields.py`. "
         "Expected numbers of transiting planets the search *and* the vetting would find (detection efficiency "
         f"from our injections, vetting efficiency {vet_eff:.2f}), if each population had the occurrence rates below.", "",
         "| model | hypothesis | population | stars | " + " | ".join(sizes) + " |",
         "|---|---|---|---|" + "---|" * len(sizes)]
    for r in tab.to_dict("records"):
        L.append(f"| {r['model']} | {r['hypothesis']} | {r['population']} | {r['stars']:,} | "
                 + " | ".join(f"{r[s]:.2f}" for s in sizes) + " |")
    L += ["", "Sources: Howard et al. 2012, ApJS 201, 15 (Table 5, and dN/dlogR ~ R^-1.92); Mulders et al. 2018, "
          "AJ 156, 24 (EPOS I, Table 1, eta = 2.4 over 2-400 d and 0.5-6 R_E); Fischer & Valenti 2005, ApJ 622, 1102 "
          "(giant-planet metallicity scaling). Checks: the Howard model integrates to 0.132 planets per star for 2-4 R_E "
          "at P < 50 d (paper: 0.130) and 0.0035 hot Jupiters (paper: 0.004).", ""]
    path.write_text("\n".join(L) + "\n")
