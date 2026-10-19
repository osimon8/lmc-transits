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
