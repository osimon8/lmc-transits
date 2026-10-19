"""Ephemeris matching (Coughlin et al. 2014, AJ 147, 119): a signal that is light from
another variable star (a PSF wing, a CCD reflection, crosstalk) has that star's period and
epoch, wherever the two are on the detector. In Kepler this found 685 false positives,
many of them invisible to every other test.

Each candidate of a search job is matched against every signal we have (all our searches:
halo, the disc controls, calibration) and against catalogued ephemerides (TOIs, Prša et al.
2022 TESS EBs), at period ratios 1, 2, 3, 1/2, 1/3, with epochs that agree to within a
transit duration. The chance of a match by coincidence is estimated from how many signals sit
in that sky region and period range, so a match with p_chance << 1 means something.

    lmc halo ephem --job halo-search-v2       -> <data>/jobs/<job>/ephem_matches.parquet
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

RATIOS = (1.0, 2.0, 3.0, 0.5, 1 / 3)
BTJD_MJD = 2457000.0 - 2400000.5
SEARCH_JOBS = ("halo-search-v2", "control-search-v2", "calib-search-v2", "halo-search-v1")


def our_signals(jobs=SEARCH_JOBS, log=print):
    from .gaia import all_targets
    from .jobs import job_results
    pos = all_targets(log=lambda *a: None).set_index("source_id")[["ra", "dec", "phot_g_mean_mag"]]
    parts = []
    for job in jobs:
        r = job_results(job, columns=["object_id", "disposition", "period", "t0", "duration", "depth", "snr", "star_source_id"])
        if r.empty:
            continue
        r = r[r["disposition"].isin(["candidate", "likely_eb", "insufficient_events"]) & r["period"].notna()]
        r = r.dropna(subset=["star_source_id"]).drop_duplicates("object_id")
        sid = r["star_source_id"].astype("int64")
        r = r.assign(source=job, name="TIC " + r["object_id"].astype("int64").astype(str), tic=r["object_id"].astype("int64"),
                     t0_btjd=r["t0"] - BTJD_MJD, ra=sid.map(pos["ra"]).values, dec=sid.map(pos["dec"]).values,
                     g=sid.map(pos["phot_g_mean_mag"]).values)
        parts.append(r[["source", "name", "tic", "period", "t0_btjd", "duration", "depth", "snr", "disposition", "ra", "dec", "g"]])
        log(f"  {job}: {len(r)} signals")
    return pd.concat(parts, ignore_index=True)


def catalogue_signals(log=print):
    from astroquery.vizier import Vizier

    from .calibrate import toi_table
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    t = toi_table(log=log)
    t = t[(t["Period (days)"] > 0) & t["RA"].notna() & t["Dec"].notna()]
    sc = SkyCoord(t["RA"].astype(str).values, t["Dec"].astype(str).values, unit=(u.hourangle, u.deg))
    toi = pd.DataFrame({"source": "TOI", "name": "TOI-" + t["TOI"].astype(str), "tic": t["TIC ID"].astype("int64"),
                        "period": t["Period (days)"].astype(float), "t0_btjd": t["Epoch (BJD)"].astype(float) - 2457000.0,
                        "duration": t["Duration (hours)"].astype(float) / 24, "depth": t["Depth (ppm)"].astype(float) * 1e-6,
                        "disposition": t["TFOPWG Disposition"].astype(str), "ra": sc.ra.deg, "dec": sc.dec.deg,
                        "g": np.nan, "snr": np.nan})
    v = Vizier(columns=["TIC", "RAJ2000", "DEJ2000", "BJD0", "Per", "Wp-pf", "Dp-pf", "Tmag"], row_limit=-1)
    eb = v.get_catalogs("J/ApJS/258/16")[0].to_pandas().dropna(subset=["Per", "BJD0"])
    ebs = pd.DataFrame({"source": "Prsa+2022 EB", "name": "TIC " + eb["TIC"].astype("int64").astype(str) + " (EB)",
                        "tic": eb["TIC"].astype("int64"), "period": eb["Per"], "t0_btjd": eb["BJD0"],
                        "duration": (eb["Wp-pf"] * eb["Per"]).fillna(0.1), "depth": eb["Dp-pf"], "disposition": "EB",
                        "ra": eb["RAJ2000"], "dec": eb["DEJ2000"], "g": np.nan, "snr": np.nan})
    log(f"  catalogues: {len(toi)} TOIs, {len(ebs)} TESS EBs")
    return pd.concat([toi, ebs], ignore_index=True).dropna(subset=["period", "t0_btjd"])


def _sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def match(cands, pool, ptol=2e-4, max_sep_deg=12.0):
    """For each candidate, pool signals on other stars at a period ratio in RATIOS (relative
    tolerance ptol) whose transits coincide within the longer duration. max_sep_deg ~ one
    TESS camera (24 deg field): contamination beyond that is implausible."""
    pool = pool.sort_values("period").reset_index(drop=True)
    P = pool["period"].values
    out = []
    for c in cands.to_dict("records"):
        for r in RATIOS:
            Pt = c["period"] * r
            lo, hi = np.searchsorted(P, Pt * (1 - ptol)), np.searchsorted(P, Pt * (1 + ptol))
            if hi <= lo:
                continue
            sub = pool.iloc[lo:hi]
            sub = sub[sub["tic"] != c["tic"]]
            if sub.empty:
                continue
            Pmin = np.minimum(c["period"], sub["period"].values)
            dt = (sub["t0_btjd"].values - c["t0_btjd"] + 0.5 * Pmin) % Pmin - 0.5 * Pmin
            dur = np.maximum(c["duration"], sub["duration"].values)
            # Light from another star copies its eclipse shape: durations must agree within
            # 2x (a 7.4-h EB eclipse can't make a 1.3-h dip; TIC 1735640 vs TIC 347809861).
            dr = c["duration"] / np.maximum(sub["duration"].values, 1e-3)
            ok = (np.abs(dt) < dur) & (dr > 0.5) & (dr < 2.0)
            if not ok.any():
                continue
            sep = _sep_deg(c["ra"], c["dec"], sub["ra"].values, sub["dec"].values)
            for k in np.flatnonzero(ok & ~(sep > max_sep_deg)):
                s = sub.iloc[k]
                out.append({"cand_tic": c["tic"], "cand_period": c["period"], "cand_depth": c["depth"],
                            "match": s["name"], "match_source": s["source"], "match_disposition": s["disposition"],
                            "ratio": r, "match_period": s["period"], "dt_hours": float(dt[k] * 24),
                            "sep_deg": float(sep[k]) if np.isfinite(sep[k]) else np.nan, "match_depth": s["depth"],
                            "match_g": s["g"]})
    return pd.DataFrame(out)


def chance(m, pool, ptol=2e-4):
    """Expected number of coincidental matches for each match: signals within its separation
    radius x probability that one lands in the period window x probability its epoch agrees."""
    if m.empty:
        return m
    logP = np.log(pool["period"].values)
    m = m.copy()
    exp = []
    for r in m.to_dict("records"):
        sep = r["sep_deg"] if np.isfinite(r["sep_deg"]) else 12.0
        frac_sky = (1 - np.cos(np.radians(max(sep, 0.05)))) / 2            # spherical cap / whole sky
        n_near = len(pool) * frac_sky
        # density of signals per unit ln P near this period
        lp = np.log(r["match_period"])
        dens = np.mean(np.abs(logP - lp) < 0.25) / 0.5
        p_period = dens * 2 * ptol * len(RATIOS)
        p_epoch = 2 * 0.1 / max(r["cand_period"], 0.1)                     # ~2 x duration / period, duration ~0.1 d
        exp.append(n_near * p_period * p_epoch)
    m["expected_chance"] = exp
    return m.sort_values("expected_chance")


def run(job="halo-search-v2", log=print):
    from .jobs import job_results
    pool = pd.concat([our_signals(log=log), catalogue_signals(log=log)], ignore_index=True)
    mine = pool[(pool["source"] == job) & (pool["disposition"] == "candidate")]
    log(f"{job}: matching {len(mine)} candidates against {len(pool)} signals")
    m = chance(match(mine, pool), pool)
    if len(m):
        # Three kinds of match: one source star (contamination); a period at TESS's 13.7-d
        # orbit or its harmonics (scattered light hits every star at once); or many unrelated
        # stars sharing it (another spacecraft-wide systematic).
        orbit = m["cand_period"].map(lambda P: any(abs(P / x - 1) < 0.1 for x in (13.7, 6.85, 27.4)))
        n_stars = m["cand_tic"].map(m.groupby("cand_tic")["match"].nunique())
        m["kind"] = np.where(orbit, "orbit systematic", np.where(n_stars >= 3, "common-mode", "contamination"))
    out = config.DATA_DIR / "jobs" / job / "ephem_matches.parquet"
    m.to_parquet(out)
    strong = m[m["expected_chance"] < 0.01] if len(m) else m
    log(f"{len(m)} matches, {len(strong)} unlikely to be chance (expected < 0.01) -> {out}")
    if len(strong):
        for kind, g in strong.groupby("kind"):
            log(f"  {kind}: {g['cand_tic'].nunique()} candidates")
    for r in strong[strong["kind"] == "contamination"].head(30).to_dict("records") if len(strong) else []:
        log(f"  TIC {r['cand_tic']} (P {r['cand_period']:.5f}) ~ {r['match']} [{r['match_source']}, {r['match_disposition']}] "
            f"ratio {r['ratio']:.2g}, dt {r['dt_hours']:.1f} h, {r['sep_deg'] * 3600:.0f}\" away, chance {r['expected_chance']:.1e}")
    return m


def verdicts(job, max_chance=0.01):
    """{tic: vetting-test dict} from a job's ephem_matches.parquet (see run): shared
    systematics with >= 3 other stars fail; possible contamination warns (it needs a
    pixel-level look at the reflection/crosstalk geometry)."""
    from .vet import _verdict
    p = config.DATA_DIR / "jobs" / job / "ephem_matches.parquet"
    if not p.exists():
        return {}
    m = pd.read_parquet(p)
    if m.empty or "kind" not in m:
        return {}
    m = m[m["expected_chance"] < max_chance]
    out = {}
    for tic, g in m.groupby("cand_tic"):
        n = g["match"].nunique()
        kinds = set(g["kind"])
        best = g.sort_values("expected_chance").iloc[0]
        nums = dict(n_matches=int(n), best_match=str(best["match"]), best_sep_deg=float(best["sep_deg"]),
                    best_chance=float(best["expected_chance"]))
        if kinds & {"orbit systematic", "common-mode"} and n >= 3:
            out[str(int(tic))] = _verdict("ephem", "fail", f"same period and epoch as signals on {n} other stars "
                                          f"({'TESS-orbit ' if 'orbit systematic' in kinds else ''}systematic shared across the detector)", **nums)
        elif "orbit systematic" in kinds:
            out[str(int(tic))] = _verdict("ephem", "warn", f"period at TESS's orbit and epoch shared with {n} other star(s): "
                                          "likely scattered light", **nums)
        else:
            out[str(int(tic))] = _verdict("ephem", "warn", f"same ephemeris as {best['match']} ({best['match_source']}, "
                                          f"{best['sep_deg'] * 60:.0f}' away; chance {best['expected_chance']:.0e}): "
                                          "possible contamination", **nums)
    return out
