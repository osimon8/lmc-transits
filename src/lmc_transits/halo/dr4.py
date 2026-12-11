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


# ---------------------------------------------------------------- the pre-registered analysis
# docs/prereg/dr4-preregistration.md (tag dr4-prereg-2026-10-21). Run after DR4 (2026-12-02).
PREREG_IDS = "docs/prereg/dr4_targets_2026-10-21.csv.gz"
PREREG_SHA256 = "0cb8ea5c303e19674f82b06ba1610992947d05ce19d0340fae84b8fd33bdfeba"
MJ_MIN, MJ_MAX = 0.3, 13.0
P_MIN, P_MAX = 30.0, BASELINE_D
EXPECTED = {"halo": 16.1, "halo_expanded": 4.9, "disc": 8.1 + 7.8}           # disc-like, from the table in the plan
EXPECTED_Z = {"halo": 0.11, "halo_expanded": 0.02, "disc": 1.3 + 2.4}


def frozen_targets():
    """The pre-registered samples, checked against the committed hash."""
    import hashlib
    from pathlib import Path
    p = Path(__file__).resolve().parents[3] / PREREG_IDS
    t = pd.read_csv(p, dtype={"source_id": "int64"})
    h = hashlib.sha256(",".join(map(str, sorted(t["source_id"]))).encode()).hexdigest()
    if h != PREREG_SHA256:
        raise ValueError(f"frozen target list does not match the pre-registered hash ({h})")
    return t


def map_to_dr4(dr3_ids, log=print):
    """DR3 -> DR4 source ids (gaiadr4.dr3_neighbourhood, probable matches; the closest when
    several). Not specified in the plan: recorded under Deviations."""
    from .known import _gaia_by_ids
    q = ("SELECT dr3_source_id, source_id, angular_distance, magnitude_difference, probable_match "
         "FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})")
    m = _gaia_by_ids(q, dr3_ids, log, chunk=500)
    m = m[m["probable_match"].astype(str).str.lower().isin(["true", "1"])]
    m = m.sort_values("angular_distance").drop_duplicates("dr3_source_id")
    return m[["dr3_source_id", "source_id"]].astype("int64").rename(columns={"source_id": "dr4_source_id"})


def dr4_companions(dr4_ids, log=print):
    """Orbits (main + supplementary) joined with masses, and Gaia's exoplanet candidates."""
    from .known import _gaia_by_ids
    parts = []
    for orb, mass in (("nss_two_body_orbit", "nss_masses"), ("nss_two_body_orbit_supp", "nss_masses_supp")):
        q_orb = (f"SELECT source_id, solution_id, solution_type, period, period_error, eccentricity, significance "
                 f"FROM gaiadr4.{orb} WHERE source_id IN ({{ids}})")
        q_mass = (f"SELECT source_id, solution_id, combination_method, m1, m2, m2_lower, m2_upper, "
                  f"exoplanet_candidate_hrd_proba FROM gaiadr4.{mass} WHERE source_id IN ({{ids}})")
        o = _gaia_by_ids(q_orb, dr4_ids, log, chunk=500)
        ms = _gaia_by_ids(q_mass, dr4_ids, log, chunk=500)
        if len(o):
            o["table"] = orb
            # DR4's solution_id identifies the processing run, not the solution (one value for
            # every mass row, another for every orbit row): join on source_id. One mass per
            # source; a source with several orbits keeps them all here, see detections().
            if len(ms):
                ms = ms.drop(columns=["solution_id"]).drop_duplicates("source_id")
                o = o.merge(ms, on="source_id", how="left")
            parts.append(o)
    orbits = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    cands = _gaia_by_ids("SELECT source_id, gaia_candidate_id, gaia_confirmed_id, solution_type, origin, known_system "
                         "FROM gaiadr4.gaia_exoplanet_candidates WHERE source_id IN ({ids})", dr4_ids, log, chunk=500)
    return orbits, cands


def detections(orbits, cands):
    """Plan step 1: companion mass 0.3-13 M_J (upper bound < 13 M_J), period 30 d - 5.5 yr.
    Gaia exoplanet candidates count when their orbit meets the same limits."""
    if orbits.empty:
        return orbits
    o = orbits.copy()
    for c in ("m2", "m2_lower", "m2_upper", "period"):
        o[c] = pd.to_numeric(o[c], errors="coerce")
    # One orbit per source: the main "Orbital"-type solution over alternative / poorly
    # constrained ones, then the most significant (Deviation 3 in the plan).
    rank = {"Orbital": 0, "AstroSpectroSB1": 1, "OrbitalAlternative": 2, "OrbitalPoorlyConstrained": 3}
    o["_rank"] = o["solution_type"].map(rank).fillna(9)
    o = o.sort_values(["_rank", "significance"], ascending=[True, False]).drop_duplicates("source_id").drop(columns="_rank")
    o["m2_mj"], o["m2_lower_mj"], o["m2_upper_mj"] = o["m2"] * 1047.6, o["m2_lower"] * 1047.6, o["m2_upper"] * 1047.6
    # Mass in range: m2 >= 0.3 M_J with upper bound < 13 M_J; where DR4 gives only a range
    # (m2 empty), the whole 16-84% range must lie inside (Deviation 4).
    mass_ok = np.where(o["m2_mj"].notna(), (o["m2_mj"] >= MJ_MIN) & (o["m2_upper_mj"] < MJ_MAX),
                       (o["m2_lower_mj"] >= MJ_MIN) & (o["m2_upper_mj"] < MJ_MAX))
    ok = mass_ok & (o["period"] >= P_MIN) & (o["period"] <= P_MAX)
    o["detection"] = ok
    o["gaia_candidate"] = o["source_id"].isin(set(cands["source_id"])) if len(cands) else False
    return o


def analyse(log=print):
    """Run the pre-registered analysis; returns the result dict (also written to docs)."""
    import json

    from scipy import stats
    t = frozen_targets()
    log(f"frozen samples: {len(t):,} stars (hash verified)")
    cache = config.DATA_DIR / "halo" / "dr4" / "dr3_to_dr4.parquet"
    if cache.exists():
        m = pd.read_parquet(cache)
    else:
        m = map_to_dr4(t["source_id"].values, log=log)
        cache.parent.mkdir(parents=True, exist_ok=True)
        m.to_parquet(cache)
    # Nullable integers: a left merge leaves unmapped stars empty, and with plain int64 pandas
    # turns the column into float64, rounding 19-digit ids to a neighbouring star's (a first
    # run fetched orbits of wrong stars this way; see the plan's Deviations).
    m = m.astype({"dr3_source_id": "Int64", "dr4_source_id": "Int64"})
    t = t.astype({"source_id": "Int64"}).merge(m, left_on="source_id", right_on="dr3_source_id", how="left")
    assert str(t["dr4_source_id"].dtype) == "Int64"
    chk = t.dropna(subset=["dr4_source_id"]).merge(m, on=["dr3_source_id", "dr4_source_id"], how="left", indicator=True)
    assert (chk["_merge"] == "both").all(), "DR4 ids changed in the merge"
    log(f"mapped to DR4: {t['dr4_source_id'].notna().sum():,} of {len(t):,}")
    ids = [int(x) for x in t["dr4_source_id"].dropna()]
    orbits, cands = dr4_companions(ids, log=log)
    out_dir = config.DATA_DIR / "halo" / "dr4"
    out_dir.mkdir(parents=True, exist_ok=True)
    orbits.to_parquet(out_dir / "orbits.parquet")
    cands.to_parquet(out_dir / "exoplanet_candidates.parquet")
    d = detections(orbits, cands)
    det = d[d["detection"]].drop_duplicates("source_id") if len(d) else d
    det = det.astype({"source_id": "Int64"}).merge(
        t[["dr4_source_id", "population", "source_id"]].rename(columns={"source_id": "dr3_source_id"}),
        left_on="source_id", right_on="dr4_source_id", how="left")
    groups = {"halo": ["accreted", "unclassified", "in_situ"], "halo_expanded": ["halo_vtan"], "disc": ["thick_disc", "thin_disc"]}
    O = {k: int(det["population"].isin(v).sum()) for k, v in groups.items()}
    n_orbits = {k: int(orbits.merge(t, left_on="source_id", right_on="dr4_source_id")["population"].isin(v).sum())
                if len(orbits) else 0 for k, v in groups.items()}
    rng = np.random.default_rng(0)

    def ratio(a):
        rh = rng.gamma(O[a] + 1, 1 / EXPECTED[a], 400000)
        rd = rng.gamma(O["disc"] + 1, 1 / EXPECTED["disc"], 400000)
        return np.percentile(rh / rd, [2.5, 16, 50, 84, 97.5])
    res = {"observed": O, "expected_disc_like": EXPECTED, "expected_metallicity_scaled": EXPECTED_Z,
           "orbits_in_sample": n_orbits, "mapped": int(t["dr4_source_id"].notna().sum()), "stars": len(t),
           "R_halo": ratio("halo").tolist(), "R_halo_expanded": ratio("halo_expanded").tolist(),
           "disc_O_over_E": O["disc"] / EXPECTED["disc"],
           "p_halo_le_obs_if_disclike_scaled_by_disc": float(stats.poisson.cdf(O["halo"], EXPECTED["halo"] * O["disc"] / EXPECTED["disc"]))
           if O["disc"] else None}
    lo, hi = res["R_halo"][4], res["R_halo"][0]
    res["decision"] = ("halo giants suppressed as metallicity predicts (R 95% upper < 0.3)" if res["R_halo"][4] < 0.3 else
                       "halo not suppressed like that (R 95% lower > 0.3)" if res["R_halo"][0] > 0.3 else "inconclusive")
    res["calibration"] = ("ok" if res["disc_O_over_E"] >= 0.3 else
                          "disc O/E < 0.3: DR4 thresholds stricter than modelled; R is the test, absolute rates not reported")
    det.to_parquet(out_dir / "detections.parquet")
    (out_dir / "result.json").write_text(json.dumps(res, indent=1, default=str))
    log(json.dumps(res, indent=1, default=str))
    return res, det
