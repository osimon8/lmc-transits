"""Gaia DR4 (planned 2 December 2026: 5.5 years of epoch astrometry): how many giant planets
can astrometry find around our halo and disc stars, and can it tell disc-like from
metallicity-scaled occurrence?

Transits only see close-in, edge-on planets (and the TESS-based answer rests on one object,
TOI-6342.01). Astrometry sees giants at 0.5-3 au at any inclination, around every star in the
samples, with no light-curve requirement: the natural next experiment.

Model (Perryman et al. 2014, ApJ 797, 14):
- along-scan precision per field crossing sigma_fov(G): their Table 2 (34.2 uas for G <= 12,
  41.6, 56.1, 82.0, 125.7 uas at G = 13-16; in-flight performance matches at G <= 15);
- detected when the astrometric signature alpha = (M_p / M*) (a / au) / (d / pc) [arcsec]
  exceeds 2 sigma_fov (their adopted threshold), for periods up to the 5.5-yr baseline;
- giant planets: Cumming et al. 2008 (PASP 120, 531), dN = C M^-0.31 P^0.26 dlnM dlnP,
  10.5% of Sun-like stars with 0.3-10 M_J at 2-2000 d; extended to 13 M_J;
- hypotheses: disc-like rates, or scaled by 10^(2[Fe/H]) (Fischer & Valenti 2005).

    lmc halo dr4          -> docs/dr4.md
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

G_TABLE = np.array([12.0, 13.0, 14.0, 15.0, 16.0, 17.0])
SIGMA_FOV_UAS = np.array([34.2, 41.6, 56.1, 82.0, 125.7, 198.3])     # Perryman et al. 2014 Table 2
MJUP_MSUN = 1 / 1047.6
CUMMING = dict(alpha=-0.31, beta=0.26, frac=0.105, m_range=(0.3, 10.0), p_range=(2.0, 2000.0))
BASELINE_D = 5.5 * 365.25


def sigma_fov(g):
    g = np.asarray(g, float)
    return np.interp(np.clip(g, 12.0, 17.0), G_TABLE, SIGMA_FOV_UAS)


def cumming_density(m, p, c=CUMMING):
    """dN / (dlnM dlnP) per star (M in M_J, P in days)."""
    mg, pg = np.geomspace(*c["m_range"], 200), np.geomspace(*c["p_range"], 400)
    norm = np.trapezoid(mg ** c["alpha"], np.log(mg)) * np.trapezoid(pg ** c["beta"], np.log(pg))
    return c["frac"] / norm * np.asarray(m, float) ** c["alpha"] * np.asarray(p, float) ** c["beta"]


def expected(stars, threshold=2.0, m_grid=np.geomspace(0.3, 13, 40), p_grid=np.geomspace(30, BASELINE_D, 50),
             feh=None):
    """Expected detections per star. stars: DataFrame with g (mag), parallax (mas), mass (M_sun)."""
    lnM, lnP = np.log(m_grid), np.log(p_grid)
    dlnM, dlnP = np.gradient(lnM), np.gradient(lnP)
    Mg, Pg = np.meshgrid(m_grid, p_grid, indexing="ij")
    dens = cumming_density(Mg, Pg) * dlnM[:, None] * dlnP[None, :]
    g, plx, mass = stars["g"].values, stars["parallax"].values, stars["mass"].values
    sig = sigma_fov(g) * 1e-6                                   # arcsec
    out = np.zeros(len(stars))
    for i in range(len(stars)):
        a_au = ((Pg / 365.25) ** 2 * mass[i]) ** (1 / 3)
        alpha = Mg * MJUP_MSUN / mass[i] * a_au * plx[i] * 1e-3  # arcsec (d = 1000/plx pc)
        y = (dens * (alpha > threshold * sig[i])).sum()
        out[i] = y * (10 ** (2 * feh[i]) if feh is not None else 1.0)
    return out


def samples(log=print):
    from .gaia import all_targets
    t = all_targets(log=lambda *a: None)
    keep = t["population"].isin(["accreted", "unclassified", "in_situ", "thick_disc", "thin_disc"])
    t = t[keep][["source_id", "population", "parallax", "phot_g_mean_mag", "mh_gspspec", "mh_gspphot"]].copy()
    p = config.DATA_DIR / "halo" / "expanded_targets.parquet"
    if p.exists():
        e = pd.read_parquet(p)[["source_id", "population", "parallax", "phot_g_mean_mag", "mh_gspphot"]]
        e["mh_gspspec"] = np.nan
        t = pd.concat([t, e], ignore_index=True)
    t = t.rename(columns={"phot_g_mean_mag": "g"})
    feh = t["mh_gspspec"].where(t["mh_gspspec"].notna(), t["mh_gspphot"])
    fallback = {"accreted": -1.3, "unclassified": -1.3, "in_situ": -0.6, "halo_vtan": -1.2, "thick_disc": -0.5, "thin_disc": -0.1}
    t["feh"] = feh.fillna(t["population"].map(fallback)).clip(-2.5, 0.5)
    # mass: halo dwarfs/turnoff ~0.8 M_sun, disc ~1.0 (astrometric signature scales as M*^(-2/3) at fixed P)
    t["mass"] = np.where(t["population"].isin(["thick_disc", "thin_disc"]), 1.0, 0.8)
    return t[np.isfinite(t["parallax"]) & (t["parallax"] > 0) & np.isfinite(t["g"])].reset_index(drop=True)


def run(log=print, out=None):
    from pathlib import Path

    from ..version import code_version
    t = samples(log=log)
    t["disc_like"] = expected(t)
    # Per-population median [Fe/H]: per-star GSP-Phot values scatter high (up to +0.5 for halo
    # stars), and the mean of 10^(2[Fe/H]) is dominated by those outliers.
    med = t.groupby("population")["feh"].transform("median")
    t["z_scaled"] = t["disc_like"] * 10 ** (2 * med)
    groups = {"halo (RVS sample)": ["accreted", "unclassified", "in_situ"], "halo (v_tan, G < 16)": ["halo_vtan"],
              "thick disc": ["thick_disc"], "thin disc": ["thin_disc"]}
    rows = []
    for name, pops in groups.items():
        g = t[t["population"].isin(pops)]
        rows.append({"sample": name, "stars": len(g), "disc-like": g["disc_like"].sum(), "metallicity-scaled": g["z_scaled"].sum(),
                     "median G": g["g"].median(), "median parallax (mas)": g["parallax"].median(),
                     "median [M/H]": g["feh"].median()})
    tab = pd.DataFrame(rows)
    log(tab.to_string(float_format=lambda x: f"{x:.2f}"))
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "dr4.md"
    L = ["# Gaia DR4: expected astrometric giant planets", "",
         f"Generated by `lmc halo dr4` (code {code_version()}); method in `src/lmc_transits/halo/dr4.py`. Giant planets "
         "(0.3-13 M_J, P = 30 d to the 5.5-yr DR4 baseline) detected when the astrometric signature exceeds 2x the "
         "per-crossing precision (Perryman et al. 2014); occurrence from Cumming et al. 2008 (10.5% of Sun-like stars for "
         "0.3-10 M_J, 2-2000 d), optionally scaled by 10^(2[Fe/H]) (Fischer & Valenti 2005). DR4 is planned for "
         "2 December 2026.", "",
         "| sample | stars | expected, disc-like | expected, metallicity-scaled | median G | median parallax (mas) | median [M/H] |",
         "|---|---|---|---|---|---|---|"]
    for r in tab.to_dict("records"):
        L.append(f"| {r['sample']} | {r['stars']:,} | {r['disc-like']:.1f} | {r['metallicity-scaled']:.1f} | {r['median G']:.1f} | "
                 f"{r['median parallax (mas)']:.2f} | {r['median [M/H]']:.2f} |")
    path.write_text("\n".join(L) + "\n")
    return tab, t
