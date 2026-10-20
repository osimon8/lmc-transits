"""Planet occurrence, halo vs matched disc controls.

Method (Hsu et al. 2018, AJ 155, 205; as used by Bashi et al. 2026 for the halo): in each
cell of log Rp x log P, the number of detected planets is Poisson with mean f * n_eff, where
n_eff = sum over searched stars of (transit probability x detection probability). With a
Gamma(1, 1) prior (p(f) = exp(-f)), the posterior is Gamma(1 + n, 1 + n_eff).

What's different here: every quantity is measured **per population with identical code**.
- Detection probability: injection-recovery in each population's own light curves (inject-v2
  covers accreted / unclassified / in-situ halo and thin / thick disc), times the vetting
  completeness (injected planets that survive vetting; inject-vet-*).
- Detected planets: vetted candidates (verdict pass or warn, not explained by a catalogue),
  each weighted by the null-test reliability of its SNR x period bin.
- Transit probability: R*/a from each star's TIC radius and mass at the cell's period.

So completeness and reliability errors largely cancel in the halo/disc ratio, which is the
number this project can say something new about (docs/literature-comparison.md, idea 1).

    lmc halo occurrence      -> docs/occurrence.md (once the inputs exist)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

R_EDGES = np.array([4.0, 8.0, 14.0, 22.0])            # Earth radii: sub-Saturn, Saturn, Jupiter
P_EDGES = np.array([0.5, 1.0, 3.0, 10.0, 20.0])       # days
G = 6.674e-8
RSUN, MSUN, REARTH = 6.957e10, 1.989e33, 6.371e8


def transit_probability(period_d, rstar, mstar):
    a = (G * mstar * MSUN * (period_d * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3)
    return np.clip(rstar * RSUN / a, 0, 1)


def cell_index(rp, period):
    i = np.digitize(rp, R_EDGES) - 1
    j = np.digitize(period, P_EDGES) - 1
    ok = (i >= 0) & (i < len(R_EDGES) - 1) & (j >= 0) & (j < len(P_EDGES) - 1)
    return np.where(ok, i, -1), np.where(ok, j, -1)


def completeness_grid(inj, min_trials=5):
    """inj: rows with rp_rearth, period, recovered (0/1). Recovered fraction per cell; cells
    with fewer than min_trials injections are NaN."""
    i, j = cell_index(inj["rp_rearth"].values, inj["period"].values)
    grid = np.full((len(R_EDGES) - 1, len(P_EDGES) - 1), np.nan)
    for a in range(grid.shape[0]):
        for b in range(grid.shape[1]):
            m = (i == a) & (j == b)
            if m.sum() >= min_trials:
                grid[a, b] = inj["recovered"].values[m].mean()
    return grid


def n_eff(stars, grid, vet_completeness=1.0):
    """sum over stars of p_tr x p_det per cell; stars: rows with rad, mass (solar units)."""
    out = np.zeros_like(grid)
    r = stars["rad"].astype(float).values
    m = stars["mass"].astype(float).values
    ok = np.isfinite(r) & np.isfinite(m) & (r > 0) & (m > 0)
    r, m = r[ok], m[ok]
    for b in range(grid.shape[1]):
        Pc = np.sqrt(P_EDGES[b] * P_EDGES[b + 1])
        ptr = transit_probability(Pc, r, m).sum()
        out[:, b] = ptr * grid[:, b] * vet_completeness
    return out


def posterior(n_planets, neff, q=(0.16, 0.5, 0.84), prior=(1.0, 1.0)):
    """Gamma(prior_a + n, prior_b + n_eff) quantiles of the occurrence f (planets per star)."""
    from scipy import stats
    a, b = prior[0] + n_planets, prior[1] + neff
    return tuple(float(stats.gamma.ppf(x, a, scale=1 / b)) for x in q)


def rates(populations, log=print):
    """populations: {name: {"stars": DataFrame(rad, mass), "inj": DataFrame(rp_rearth, period,
    recovered), "planets": DataFrame(rp_rearth, period, weight), "vet_completeness": float}}.
    Returns a table: population, cell, n (reliability-weighted), n_eff, rate quantiles."""
    rows = []
    for name, d in populations.items():
        grid = completeness_grid(d["inj"])
        ne = n_eff(d["stars"], grid, d.get("vet_completeness", 1.0))
        pl = d["planets"]
        i, j = cell_index(pl["rp_rearth"].values, pl["period"].values) if len(pl) else (np.array([]), np.array([]))
        w = pl["weight"].values if len(pl) else np.array([])
        for a in range(len(R_EDGES) - 1):
            for b in range(len(P_EDGES) - 1):
                n = float(w[(i == a) & (j == b)].sum()) if len(w) else 0.0
                if not np.isfinite(ne[a, b]):
                    continue
                lo, med, hi = posterior(n, ne[a, b])
                up = posterior(0, ne[a, b], q=(0.683,))[0] if n == 0 else np.nan
                rows.append({"population": name, "R_earth": f"{R_EDGES[a]:.0f}-{R_EDGES[a + 1]:.0f}",
                             "P_days": f"{P_EDGES[b]:g}-{P_EDGES[b + 1]:g}", "n_planets": n, "n_eff": float(ne[a, b]),
                             "rate_lo": lo, "rate_median": med, "rate_hi": hi, "upper_68": up,
                             "n_stars": len(d["stars"])})
    return pd.DataFrame(rows)


def ratio(tab, a, b, n_samples=20000, seed=0):
    """Posterior of rate(a) / rate(b) per cell, by sampling both Gamma posteriors."""
    rng = np.random.default_rng(seed)
    out = []
    for (R, P), g in tab.groupby(["R_earth", "P_days"]):
        ga, gb = g[g["population"] == a], g[g["population"] == b]
        if ga.empty or gb.empty:
            continue
        fa = rng.gamma(1 + ga["n_planets"].iloc[0], 1 / (1 + ga["n_eff"].iloc[0]), n_samples)
        fb = rng.gamma(1 + gb["n_planets"].iloc[0], 1 / (1 + gb["n_eff"].iloc[0]), n_samples)
        rr = fa / fb
        out.append({"R_earth": R, "P_days": P, "ratio_median": float(np.median(rr)),
                    "ratio_lo": float(np.quantile(rr, 0.16)), "ratio_hi": float(np.quantile(rr, 0.84)),
                    "p_a_lower": float(np.mean(fa < fb))})
    return pd.DataFrame(out)


# Catalogue statuses that are still planets (or candidates) for counting; the rest are explained away.
PLANET_STATUSES = ("new", "known_host", "known_planet", "toi", "known_pc")
POPULATIONS = {"accreted": "halo", "in_situ": "halo", "unclassified": "halo", "thick_disc": "disc", "thin_disc": "disc"}


def _reliability(vet, search_job, vet_job, log):
    """Weight of each detection: the Kepler DR25 reliability of vetted candidates at its SNR
    (jobs.vetted_reliability: inverted-light-curve signals vetted exactly like real ones,
    <search_job>-null-invert-vet-v1). The raw-bin null statistic used before 2026-10-19
    compared unvetted signals and put reliability near 0 almost everywhere."""
    from .. import config
    from .jobs import vetted_reliability
    null_vet = f"{search_job}-null-invert-vet-v1"
    if not (config.DATA_DIR / "jobs" / null_vet / "results").exists():
        log(f"  {search_job}: no vetted null ({null_vet}); reliability 1")
        return np.ones(len(vet)), {}
    rel = vetted_reliability(vet_job, null_vet)
    w = []
    for snr in vet["snr"]:
        b = next(((lo, hi) for (lo, hi) in rel if lo <= snr < hi), None)
        w.append(rel[b][0] if b else 1.0)
    return np.array(w), rel


def run(halo_job="halo-search-v2", control_job="control-search-v2", inject_job="inject-v2", injvet_job="inject-vet-v6",
        log=print, halo_vet_job="halo-search-v2-vet-v6", control_vet_job="control-search-v2-vet-v1"):
    """Halo vs disc occurrence from the jobs' outputs -> docs/occurrence.md. Says what's missing."""
    from pathlib import Path

    from .. import config
    from .jobs import job_results, search_targets
    missing = [f"{j}/vetting.parquet (lmc halo vet + vet-report)" for j in (halo_job, control_job)
               if not (config.DATA_DIR / "jobs" / j / "vetting.parquet").exists()]
    inj = job_results(inject_job)
    if inj.empty:
        missing.append(f"{inject_job} results (search injection-recovery)")
    if missing:
        log("occurrence: not yet; missing " + "; ".join(missing))
        return None
    stars = pd.concat([search_targets("halo-inventory-v2"), search_targets("control-inventory-v1")], ignore_index=True)
    stars = stars.drop_duplicates("tic")
    searched = set(job_results(halo_job, columns=["object_id"])["object_id"]) | set(job_results(control_job, columns=["object_id"])["object_id"])
    stars = stars[stars["tic"].isin(searched)]
    inj = inj.assign(rp_rearth=inj["inj_rp_rjup"] * 11.21, period=inj["inj_period"], recovered=inj["recovered"].astype(int))
    vc = 1.0
    try:
        from .injectvet import report
        from ..cli import _coord
        iv = report(_coord(type("A", (), {"coordinator": None})()), job_id=injvet_job, log=lambda *a: None)
        # Only planets the search could find (SNR >= 7): below that the vetting is right to
        # reject them, and their detection probability is already in the injection grid.
        # Over all injections this was 0.52 and inflated every rate by ~1.5x.
        det = iv[pd.to_numeric(iv["snr"], errors="coerce") >= 7]
        vc = float((det["verdict"] != "fail").mean()) if len(det) else 1.0
    except Exception as e:
        log(f"  vetting completeness unavailable ({e}); using 1")
    planets, rels = [], {}
    for job, vjob in ((halo_job, halo_vet_job), (control_job, control_vet_job)):
        v = pd.read_parquet(config.DATA_DIR / "jobs" / job / "vetting.parquet")
        v = v[v["verdict"].isin(["pass", "warn"]) & v["known"].isin(PLANET_STATUSES)].copy()
        v["weight"], rels[job] = _reliability(v, job, vjob, log)
        planets.append(v)
    for job, rel in rels.items():
        log(f"  {job}: vetted-null reliability " + "; ".join(f"SNR {lo:g}-{hi:g}: {r[0]:.2f}" for (lo, hi), r in rel.items()))
    planets = pd.concat(planets, ignore_index=True).merge(stars[["tic", "population", "rad"]], left_on="object_id", right_on="tic")
    planets["rp_rearth"] = np.sqrt(planets["depth"].clip(lower=0)) * planets["rad"] * 109.1
    pops = {}
    groups = {**{p: [p] for p in POPULATIONS}, "halo (all)": ["accreted", "in_situ", "unclassified"],
              "disc (all)": ["thick_disc", "thin_disc"]}
    for name, members in groups.items():
        pops[name] = {"stars": stars[stars["population"].isin(members)][["rad", "mass"]],
                      "inj": inj[inj["population"].isin(members)][["rp_rearth", "period", "recovered"]],
                      "planets": planets[planets["population"].isin(members)][["rp_rearth", "period", "weight"]],
                      "vet_completeness": vc}
    tab = rates(pops, log=log)
    comps = [("halo (all)", "disc (all)"), ("accreted", "thick_disc"), ("accreted", "in_situ"), ("thick_disc", "thin_disc")]
    ratios = pd.concat([ratio(tab, a, b).assign(comparison=f"{a} / {b}") for a, b in comps], ignore_index=True)
    out = config.DATA_DIR / "jobs" / halo_job / "occurrence.parquet"
    tab.to_parquet(out)
    _write_doc(tab, ratios, vc, Path(__file__).resolve().parents[3] / "docs" / "occurrence.md")
    log(f"occurrence -> {out} and docs/occurrence.md")
    return tab, ratios


def _write_doc(tab, ratios, vc, path):
    lines = ["# Planet occurrence: halo vs matched disc controls", "",
             "Generated by `lmc halo occurrence` (method: `src/lmc_transits/halo/occurrence.py`; Hsu et al. 2018, "
             "as in Bashi et al. 2026). Planets per star in each cell, with 16-84% intervals; for cells without a "
             "planet, the 68% upper limit. Detection probability is measured separately in each population by "
             f"injection-recovery; vetting completeness {vc:.2f}; detections are weighted by null-test reliability.", "",
             "## Rates", "", "| population | R (R⊕) | P (d) | stars | n_eff | planets | rate (16-50-84%) | 68% upper |",
             "|---|---|---|---|---|---|---|---|"]
    for r in tab.sort_values(["R_earth", "P_days", "population"]).to_dict("records"):
        lines.append(f"| {r['population']} | {r['R_earth']} | {r['P_days']} | {r['n_stars']} | {r['n_eff']:.1f} | "
                     f"{r['n_planets']:.1f} | {100 * r['rate_lo']:.2f}-{100 * r['rate_median']:.2f}-{100 * r['rate_hi']:.2f}% | "
                     + (f"{100 * r['upper_68']:.2f}% |" if np.isfinite(r["upper_68"]) else "– |"))
    lines += ["", "## Ratios", "", "| comparison | R (R⊕) | P (d) | ratio (16-50-84%) | P(first lower) |", "|---|---|---|---|---|"]
    for r in ratios.to_dict("records"):
        lines.append(f"| {r['comparison']} | {r['R_earth']} | {r['P_days']} | {r['ratio_lo']:.2f}-{r['ratio_median']:.2f}-"
                     f"{r['ratio_hi']:.2f} | {r['p_a_lower']:.2f} |")
    path.write_text("\n".join(lines) + "\n")


# The fair comparison (docs/occurrence.md "Fair comparison"): identical tests on both samples
# (tests run on one sample only are left out), confident signals only (SNR >= FAIR_SNR, where
# the vetted-null reliability is 0.6-1.0 in both), physically possible orbits (a/R* >= 2), and
# expected yields (halo/yields.py, Howard et al. 2012) with the same SNR cut.
FAIR_SNR = 15.0
ONE_SIDED_TESTS = ("atlas", "triceratops", "ephem")


def fair_comparison(halo_job="halo-search-v2", control_job="control-search-v2", log=print):
    import json

    from scipy import stats as sst

    from .. import config
    from . import yields as Y
    from .gaia import all_targets
    from .jobs import job_results, search_targets
    st = pd.concat([search_targets("halo-inventory-v2"), search_targets("control-inventory-v1")]).drop_duplicates("tic").set_index("tic")
    obs = {}
    for job, key in ((halo_job, "halo"), (control_job, "disc")):
        v = pd.read_parquet(config.DATA_DIR / "jobs" / job / "vetting.parquet")
        tests = [c for c in v.columns if c not in ("object_id", "known", "verdict", "snr", "period", "depth", "reasons")
                 and c not in ONE_SIDED_TESTS]
        v = v[~(v[tests] == "fail").any(axis=1) & v["known"].isin(PLANET_STATUSES)].copy()
        r = st.loc[v["object_id"], "rad"].values
        m = st.loc[v["object_id"], "mass"].fillna(0.9).values
        v["rp"] = np.sqrt(v["depth"].clip(lower=0)) * r * Y.RE_PER_RSUN
        v["aRs"] = Y.semi_major_rsun(v["period"].values, m) / r
        obs[key] = v[(v["rp"] >= 8) & (v["snr"] >= FAIR_SNR) & (v["aRs"] >= 2)]
    feats = job_results("halo-features-v1")
    inj = job_results("inject-v2")
    curves = {}
    for name, rr in (("small", (0.3, 0.6)), ("giant", (0.6, 2.01))):
        _, c, e = Y.efficiency_curve(inj, feats, rp_range=rr)
        curves[name] = (c, np.where(c >= FAIR_SNR, e, 0.0))
    stars = Y.star_table()
    t = all_targets(log=lambda *a: None)[["source_id", "mh_gspspec", "mh_gspphot"]].drop_duplicates("source_id")
    sid = feats[["tic", "source_id"]].drop_duplicates("tic")
    sid["source_id"] = sid["source_id"].astype("int64")
    stars = stars.merge(sid, on="tic", how="left").merge(t, on="source_id", how="left")
    feh = stars["mh_gspspec"].where(stars["mh_gspspec"].notna(), stars["mh_gspphot"])
    feh = feh.fillna(stars["population"].map({"accreted": -1.3, "unclassified": -1.3, "in_situ": -0.6,
                                              "thick_disc": -0.5, "thin_disc": -0.1})).clip(-2.5, 0.5)
    meta = config.DATA_DIR / "jobs" / halo_job / "known_meta.json"
    ex = [tuple(x[:2]) for x in json.loads(meta.read_text())["systematic_ranges"]] if meta.exists() else []
    col = "giant 8-32 R_E"
    y1 = Y.expected_yields(stars, curves, Y.howard_density, vet_eff=0.79, exclude=ex)[col]
    y2 = Y.expected_yields(stars, curves, Y.howard_density, vet_eff=0.79, exclude=ex, giant_scale=(10 ** (2 * feh)).values)[col]
    halo = stars["population"].isin(["accreted", "unclassified", "in_situ"]).values
    E = {"halo": (float(y1[halo].sum()), float(y2[halo].sum())), "disc": (float(y1[~halo].sum()), float(y2[~halo].sum()))}
    rng = np.random.default_rng(0)
    rh = rng.gamma(len(obs["halo"]) + 1, 1 / E["halo"][0], 400000)
    rd = rng.gamma(len(obs["disc"]) + 1, 1 / E["disc"][0], 400000)
    ratio_q = np.percentile(rh / rd, [16, 50, 84, 95])
    n = len(obs["halo"])
    lr = sst.poisson.pmf(n, E["halo"][1]) / sst.poisson.pmf(n, E["halo"][0])
    res = {"obs": {k: v["object_id"].tolist() for k, v in obs.items()}, "expected": E, "ratio": ratio_q.tolist(),
           "p_halo_le_obs_disclike": float(sst.poisson.cdf(n, E["halo"][0])), "likelihood_ratio_Z_vs_disclike": float(lr)}
    log(json.dumps(res, indent=1))
    return res
