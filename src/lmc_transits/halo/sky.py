"""Data behind the dashboard's 3D sky / galaxy views (served by the coordinator).

- ``sky_payload``: every halo target with its position (sky and Galactocentric), its
  population, and its state in a search job (pending / running / done / disposition /
  known-object status), as compact column arrays.
- ``live``: what is running right now and what finished since a timestamp.
- ``star``: everything we know about one Gaia source.
- ``orbit``: the star's Galactic orbit (galpy, MWPotential2014), for the galaxy view.

Gaia source ids exceed 2**53, so they travel as strings (JavaScript numbers would round
them, the same bug that once broke the TIC cross-match; see docs/run-log.md).
"""

from __future__ import annotations

import functools
import json
from pathlib import Path

import numpy as np
import pandas as pd

POPULATIONS = ["accreted", "unclassified", "in_situ", "disc", "thin_disc", "thick_disc",
               "calib_planet", "calib_fp", "calib_fa", "ml_planet", "ml_fp", "ml_eb", "ml_fa"]
STATUSES = ["none", "pending", "leased", "done", "failed", "cancelled"]
DISPOSITIONS = ["", "candidate", "likely_eb", "insufficient_events"]
KNOWN = ["", "new", "known_planet", "toi", "known_fp", "known_eb", "contaminated", "known_host",
         "known_variable", "systematic", "known_pc", "known_binary"]
STAR_COLUMNS = ["source_id", "ra", "dec", "l", "b", "parallax", "pmra", "pmdec", "radial_velocity",
                "phot_g_mean_mag", "bp_rp", "teff_gspphot", "logg_gspphot", "mh_gspphot", "mh_gspspec",
                "alphafe_gspspec", "x_kpc", "y_kpc", "z_kpc", "vR", "vphi", "vz", "v_toomre", "lz", "energy",
                "ecc", "gse_kin", "retro_kin", "chem", "population", "abs_g", "dwarf_or_subgiant", "dr2_source_id"]


@functools.lru_cache(maxsize=2)
def _targets_cached(paths: tuple, mtimes: tuple):
    t = pd.concat([pd.read_parquet(p, columns=None) for p in paths], ignore_index=True)
    t = t[[c for c in STAR_COLUMNS if c in t.columns]].copy()
    t["source_id"] = t["source_id"].astype("int64")
    t = t.drop_duplicates("source_id")
    t["sid"] = t["source_id"].astype("int64").astype(str)
    return t.set_index("sid", drop=False)


TARGET_FILES = ("targets.parquet", "control_targets.parquet", "expanded_targets.parquet", "calib_targets.parquet",
                "mltrain_targets.parquet")


def targets(data_dir):
    """Every Track A target list on the coordinator (halo, disc controls, expanded halo,
    TOI calibration), so any search job's stars can be placed."""
    files = [Path(data_dir) / "halo" / f for f in TARGET_FILES]
    files = [f for f in files if f.exists()]
    if not files:
        return None
    return _targets_cached(tuple(str(f) for f in files), tuple(f.stat().st_mtime for f in files))


def _code(values, vocab):
    idx = {v: i for i, v in enumerate(vocab)}
    return [idx.get(v if isinstance(v, str) else "", 0) for v in values]


def sky_payload(store, data_dir, job_id):
    t = targets(data_dir)
    if t is None:
        return {"supported": False, "reason": "no halo target list on the coordinator (run `lmc halo targets`)"}
    rows = store.query(
        "SELECT t.status, t.worker_id, t.started, t.finished,"
        " CAST(json_extract(t.payload, '$.stars[0].source_id') AS TEXT) AS sid,"
        " r.disposition, r.snr, r.period, r.object_id AS tic, a.status AS known"
        " FROM tasks t LEFT JOIN results r ON r.task_id = t.id"
        " LEFT JOIN annotations a ON a.job_id = r.job_id AND a.object_id = r.object_id AND a.kind = 'known'"
        " WHERE t.job_id = ? AND t.kind = 'tess_search'", (job_id,))
    tasks = pd.DataFrame(rows, columns=["status", "worker_id", "started", "finished", "sid", "disposition", "snr",
                                        "period", "tic", "known"])
    tasks = tasks.dropna(subset=["sid"]).drop_duplicates("sid", keep="last").set_index("sid")
    # Only the job's own stars (a control or calibration search isn't the halo list).
    j = t.join(tasks, how="inner") if len(tasks) else t.join(tasks, how="left")
    for c in ("x_kpc", "y_kpc", "z_kpc", "l", "b", "ra", "dec", "phot_g_mean_mag"):
        if c not in j:
            j[c] = np.nan
    workers = sorted(w for w in j["worker_id"].dropna().unique())
    widx = {w: i for i, w in enumerate(workers)}
    t0 = float(np.nanmin(j["started"])) if j["started"].notna().any() else 0.0

    def r(col, d=4):
        return [None if not np.isfinite(v) else round(float(v), d) for v in j[col].astype(float)]

    def rel(col):
        return [None if not np.isfinite(v) else int(v - t0) for v in j[col].astype(float)]
    return {
        "supported": True, "job_id": job_id, "n": len(j), "t0": t0,
        "vocab": {"population": POPULATIONS, "status": STATUSES, "disposition": DISPOSITIONS, "known": KNOWN},
        "workers": workers,
        "sid": list(j.index), "ra": r("ra"), "dec": r("dec"), "l": r("l"), "b": r("b"),
        "x": r("x_kpc"), "y": r("y_kpc"), "z": r("z_kpc"), "g": r("phot_g_mean_mag", 2),
        "pop": _code(j["population"], POPULATIONS),
        "status": _code(j["status"].fillna("none"), STATUSES),
        "disp": _code(j["disposition"], DISPOSITIONS),
        "known": _code(j["known"], KNOWN),
        "snr": r("snr", 1), "period": r("period", 5),
        "tic": [None if pd.isna(v) else int(v) for v in j["tic"]],
        "worker": [widx.get(w, -1) if isinstance(w, str) else -1 for w in j["worker_id"]],
        "started": rel("started"), "finished": rel("finished"),
    }


def live(store, job_id, since):
    running = store.query(
        "SELECT CAST(json_extract(payload, '$.stars[0].source_id') AS TEXT) AS sid, worker_id, started"
        " FROM tasks WHERE job_id = ? AND status = 'leased'", (job_id,))
    done = store.query(
        "SELECT CAST(json_extract(t.payload, '$.stars[0].source_id') AS TEXT) AS sid, t.status, t.finished,"
        " r.disposition, r.snr FROM tasks t LEFT JOIN results r ON r.task_id = t.id"
        " WHERE t.job_id = ? AND t.finished > ? ORDER BY t.finished", (job_id, since))
    return {"running": running, "finished": done}


def star(store, data_dir, sid):
    t = targets(data_dir)
    out = {"source_id": sid}
    if t is not None and sid in t.index:
        row = t.loc[sid]
        for c in STAR_COLUMNS:
            if c in row.index:
                v = row[c]
                if isinstance(v, (np.floating, float)):
                    v = None if not np.isfinite(v) else float(v)
                elif isinstance(v, (np.integer,)):
                    v = int(v)
                elif isinstance(v, (np.bool_,)):
                    v = bool(v)
                elif pd.isna(v) if not isinstance(v, str) else False:
                    v = None
                out[c] = str(v) if c in ("source_id", "dr2_source_id") and v is not None else v
        out["distance_pc"] = 1000.0 / out["parallax"] if out.get("parallax") else None
    res = store.query(
        "SELECT r.*, a.status AS known, a.detail AS known_detail FROM results r"
        " LEFT JOIN annotations a ON a.job_id = r.job_id AND a.object_id = r.object_id AND a.kind = 'known'"
        " WHERE json_extract(r.extra, '$.gaia_dr3') = CAST(? AS INTEGER)", (sid,))
    for r in res:
        r["extra"] = json.loads(r["extra"] or "{}")
        r["known_detail"] = json.loads(r["known_detail"]) if r["known_detail"] else None
    out["results"] = res
    return out


@functools.lru_cache(maxsize=512)
def _orbit(ra, dec, parallax, pmra, pmdec, rv, gyr, n):
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from galpy.orbit import Orbit
    from galpy.potential import MWPotential2014

    from .gaia import R0_KPC, V_LSR
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=(1000.0 / parallax) * u.pc,
                 pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr, radial_velocity=rv * u.km / u.s)
    o = Orbit(c, ro=R0_KPC, vo=V_LSR, zo=0.0208, solarmotion=[-12.9, 245.6 - V_LSR, 7.78])
    ts = np.linspace(0, gyr, n) * u.Gyr
    o.integrate(ts, MWPotential2014)
    # galpy's frame is left-handed with the Sun at +x; astropy's Galactocentric frame (used
    # for x_kpc/y_kpc/z_kpc in targets.parquet and by the dashboard) has the Sun at -x.
    x, y, z = -o.x(ts), o.y(ts), o.z(ts)
    return {"x": np.round(x, 4).tolist(), "y": np.round(y, 4).tolist(), "z": np.round(z, 4).tolist(),
            "gyr": gyr, "rperi": float(o.rperi()), "rap": float(o.rap()), "zmax": float(o.zmax()),
            "e": float(o.e())}


def orbit(data_dir, sid, gyr=1.0, n=2000):
    t = targets(data_dir)
    if t is None or sid not in t.index:
        return None
    r = t.loc[sid]
    return _orbit(float(r["ra"]), float(r["dec"]), float(r["parallax"]), float(r["pmra"]), float(r["pmdec"]),
                  float(r["radial_velocity"]), float(gyr), int(n))
