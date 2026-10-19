"""Select Galactic-halo stars from Gaia DR3 and tag likely accreted ones.

Pipeline (each step cached under DATA_DIR/halo/):
1. ``query_gaia``: stars with Gaia radial velocities, parallax > 0.5 mas (d < 2 kpc),
   parallax_over_error > 5, G < 14, and heliocentric space velocity > 180 km/s. That cut
   runs on the archive and keeps everything that can be a halo star (|v - v_LSR| > 220
   km/s needs |v_helio| > ~200), cutting the RVS sample from ~34M to ~65k rows.
   Gaia DR3 GSP-Spec [M/H] and [alpha/Fe] come along where available.
2. ``query_dr2_ids``: DR2 source ids (the TIC is built on DR2) via gaiadr3.dr2_neighbourhood.
3. ``kinematics``: Galactocentric velocities, Toomre velocity, Lz, energy and eccentricity
   (galpy MWPotential2014, Staeckel approximation).
4. ``classify``: halo = Toomre |v - v_LSR| > 220 km/s (Nissen & Schuster 2010). Within the
   halo, tags:
   - ``gse_kin``: Gaia-Sausage-Enceladus-like orbit: e > 0.8 and |Lz| < 700 kpc km/s
   - ``retro_kin``: strongly retrograde, Lz < -1000 kpc km/s (Sequoia/Thamnos-like)
   - ``chem``: "low-alpha" (accreted-like) vs "high-alpha" (in-situ-like) from GSP-Spec, for
     stars with usable flags and -2 < [M/H] < -0.4; split at [alpha/Fe] = 0.25 - 0.5 *
     ([M/H] + 1), a straight-line version of the Nissen & Schuster (2010) separation.
   ``population`` summarises these as accreted / in_situ / unclassified.
   These are deliberately simple, documented cuts, not a definitive census; see
   docs/track-a.md for the caveats.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

HALO_DIR = config.DATA_DIR / "halo"
V_LSR = 232.8           # km/s, McMillan (2017)
R0_KPC = 8.122          # GRAVITY Collaboration (2018), astropy default
TOOMRE_HALO = 220.0

MAIN_QUERY = """
SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmra_error,
       g.pmdec, g.pmdec_error, g.radial_velocity, g.radial_velocity_error,
       g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp, g.ruwe,
       g.teff_gspphot, g.logg_gspphot, g.mh_gspphot,
       ap.mh_gspspec, ap.alphafe_gspspec, ap.flags_gspspec, ap.teff_gspspec, ap.logg_gspspec
FROM gaiadr3.gaia_source AS g
LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS ap ON ap.source_id = g.source_id
WHERE {where}
"""

DR2_QUERY = """
SELECT n.dr3_source_id, n.dr2_source_id, n.angular_distance, n.magnitude_difference
FROM gaiadr3.dr2_neighbourhood AS n
JOIN gaiadr3.gaia_source AS g ON g.source_id = n.dr3_source_id
WHERE {where}
"""

MAIN_COUNT = "SELECT COUNT(*) AS n FROM gaiadr3.gaia_source AS g WHERE {where}"
DR2_COUNT = ("SELECT COUNT(*) AS n FROM gaiadr3.dr2_neighbourhood AS n"
             " JOIN gaiadr3.gaia_source AS g ON g.source_id = n.dr3_source_id WHERE {where}")

WHERE = """g.radial_velocity IS NOT NULL AND g.parallax > {plx_min} AND g.parallax_over_error > 5
  AND g.phot_g_mean_mag < {g_max}
  AND SQRT(POWER(4.74047 * SQRT(g.pmra * g.pmra + g.pmdec * g.pmdec) / g.parallax, 2)
           + g.radial_velocity * g.radial_velocity) > {v_min}"""


def _where(plx_min=0.5, g_max=14.0, v_min=180.0):
    return WHERE.format(plx_min=plx_min, g_max=g_max, v_min=v_min)


RANDOM_INDEX_MAX = 1_811_709_771   # Gaia DR3 has this many sources; random_index is 0..N-1


GAIA_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"


def _run_sync(query, timeout=600):
    """The archive's synchronous TAP endpoint, CSV out. Source ids are parsed as int64 (they
    fit), never via float."""
    import io

    import httpx
    r = httpx.post(GAIA_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
                   timeout=timeout)
    r.raise_for_status()
    head = r.text.split("\n", 1)[0].lower().split(",")
    types = {c: "Int64" for c in head if c.endswith("source_id") or c == "n"}
    # Flag columns are strings of digits (e.g. GSP-Spec's 41 quality characters): parsed as
    # numbers they'd lose their leading zeros, or overflow.
    types.update({c: str for c in head if "flags" in c})
    df = pd.read_csv(io.StringIO(r.text), dtype=types)
    df.columns = [c.lower() for c in df.columns]
    return df


def _run(query, log=print, attempts=3):
    """Run an ADQL query: synchronous endpoint first (the async job service has been the
    flaky part of the archive), then an async job; retried with backoff."""
    import time as _time
    err = None
    for attempt in range(attempts):
        try:
            return _run_sync(query)
        except Exception as e:
            err = e
        try:
            from astroquery.gaia import Gaia
            Gaia.ROW_LIMIT = -1
            df = Gaia.launch_job_async(query, verbose=False).get_results().to_pandas()
            df.columns = [c.lower() for c in df.columns]
            return df
        except Exception as e:
            err = e
        log(f"  Gaia query failed ({str(err).strip()[:60]}); retrying")
        _time.sleep(15 * (attempt + 1))
    raise err


def _run_paged(template, count_template, where, log=print, pages=8):
    """Run ``template.format(where=...)`` in random_index slices.

    The archive silently truncates large results (by size, not row count), so each slice's
    row count is checked against ``count_template`` (the same FROM/WHERE with COUNT(*)) and
    split further until nothing is lost.
    """
    edges = [round(i * RANDOM_INDEX_MAX / pages) for i in range(pages + 1)]
    todo = list(zip(edges[:-1], edges[1:]))
    parts = []
    while todo:
        lo, hi = todo.pop(0)
        w = f"{where} AND g.random_index >= {lo} AND g.random_index < {hi}"
        n = int(_run(count_template.format(where=w))["n"].iloc[0])
        if n == 0:
            continue
        df = _run(template.format(where=w), log)
        got = len(df)
        if got < n and hi - lo > 1:
            mid = (lo + hi) // 2
            log(f"  slice {lo}-{hi}: got {got} of {n} rows (archive truncated) -> splitting")
            todo[:0] = [(lo, mid), (mid, hi)]
            continue
        log(f"  slice {lo}-{hi}: {got} rows")
        parts.append(df)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def query_gaia(refresh=False, log=print, **cuts):
    out = HALO_DIR / "gaia_fast_rvs.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    log("querying Gaia DR3 for fast-moving stars with radial velocities…")
    df = _run_paged(MAIN_QUERY, MAIN_COUNT, _where(**cuts), log)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out)
    log(f"Gaia: {len(df)} stars -> {out}")
    return df


def query_dr2_ids(refresh=False, log=print, **cuts):
    out = HALO_DIR / "gaia_dr2_ids.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    log("querying Gaia DR3 -> DR2 source id matches…")
    df = _run_paged(DR2_QUERY, DR2_COUNT, _where(**cuts), log)
    # Keep the best DR2 match per DR3 source: smallest separation, small magnitude change.
    df = df[df["magnitude_difference"].abs().fillna(0) < 0.5]
    df = df.sort_values("angular_distance").drop_duplicates("dr3_source_id")
    df.to_parquet(out)
    log(f"DR2 ids: {len(df)} matches -> {out}")
    return df


def kinematics(df):
    """Add Galactocentric velocities and integrals of motion."""
    import astropy.units as u
    from astropy.coordinates import Galactocentric, SkyCoord

    c = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg,
                 distance=(1000.0 / df["parallax"].values) * u.pc,
                 pm_ra_cosdec=df["pmra"].values * u.mas / u.yr, pm_dec=df["pmdec"].values * u.mas / u.yr,
                 radial_velocity=df["radial_velocity"].values * u.km / u.s)
    gc_frame = Galactocentric()
    g = c.transform_to(gc_frame)
    x, y, z = (g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc))
    vx, vy, vz = (g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s))
    R = np.hypot(x, y)
    # astropy's frame has the Sun at x < 0 and the disc rotating towards +y there, so the
    # usual "prograde is positive" convention needs a sign flip.
    lz = -(x * vy - y * vx)
    vphi = lz / R
    vR = (x * vx + y * vy) / R
    out = df.copy()
    out["x_kpc"], out["y_kpc"], out["z_kpc"], out["R_kpc"] = x, y, z, R
    out["vR"], out["vphi"], out["vz"] = vR, vphi, vz
    out["v_toomre"] = np.sqrt(vR**2 + (vphi - V_LSR) ** 2 + vz**2)
    out["lz"] = lz
    out["energy"], out["ecc"] = _energy_ecc(c)
    return out


def _energy_ecc(c):
    from galpy.orbit import Orbit
    from galpy.potential import MWPotential2014
    o = Orbit(c, ro=R0_KPC, vo=V_LSR, zo=0.0208, solarmotion=[-12.9, 245.6 - V_LSR, 7.78])
    energy = o.E(pot=MWPotential2014)
    try:
        ecc = o.e(analytic=True, type="staeckel", pot=MWPotential2014, delta=0.4)
    except Exception:   # Staeckel can fail for unbound/odd orbits; leave NaN
        ecc = np.full(len(c), np.nan)
    return np.asarray(energy, dtype=float), np.asarray(ecc, dtype=float)


def _gspspec_ok(flags):
    """GSP-Spec flags: first 13 characters cover the parameter-quality checks; '0' is best.
    We accept stars whose vbroad, vrad and extrapolation flags (chars 1-8) are all <= 1."""
    def ok(f):
        if not isinstance(f, str) or len(f) < 8:
            return False
        return all(ch in "01" for ch in f[:8])
    return np.array([ok(f) for f in flags], dtype=bool)


def classify(df):
    out = df.copy()
    out["halo"] = out["v_toomre"] > TOOMRE_HALO
    out["gse_kin"] = out["halo"] & (out["ecc"] > 0.8) & (out["lz"].abs() < 700)
    out["retro_kin"] = out["halo"] & (out["lz"] < -1000)
    mh, af = out["mh_gspspec"], out["alphafe_gspspec"]
    usable = _gspspec_ok(out["flags_gspspec"].values) & mh.between(-2.0, -0.4) & af.notna()
    split = 0.25 - 0.5 * (mh + 1.0)
    out["chem"] = np.where(usable, np.where(af < split, "low_alpha", "high_alpha"), "")
    acc = out["halo"] & ((out["chem"] == "low_alpha") | ((out["chem"] == "") & (out["gse_kin"] | out["retro_kin"])))
    insitu = out["halo"] & (out["chem"] == "high_alpha")
    out["population"] = np.select([~out["halo"], acc, insitu], ["disc", "accreted", "in_situ"], "unclassified")
    # Absolute G (no extinction correction; these are nearby, mostly high-latitude stars).
    out["abs_g"] = out["phot_g_mean_mag"] + 5 * np.log10(out["parallax"] / 100.0)
    out["dwarf_or_subgiant"] = out["abs_g"] > 2.0
    return out


def build_targets(refresh=False, log=print):
    """Run the whole selection and write DATA_DIR/halo/targets.parquet (halo stars only)."""
    out = HALO_DIR / "targets.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    g = query_gaia(refresh, log)
    ids = query_dr2_ids(refresh, log)[["dr3_source_id", "dr2_source_id"]]
    # Nullable Int64: a plain left merge would turn the 64-bit ids into float64 (53-bit
    # mantissa) and silently round them to ids of stars that don't exist.
    ids["dr2_source_id"] = ids["dr2_source_id"].astype("Int64")
    log(f"computing orbits for {len(g)} stars…")
    k = classify(kinematics(g))
    k = k.merge(ids, left_on="source_id", right_on="dr3_source_id", how="left").drop(columns="dr3_source_id")
    assert str(k["dr2_source_id"].dtype) == "Int64"
    halo = k[k["halo"]].reset_index(drop=True)
    halo.to_parquet(out)
    counts = halo["population"].value_counts().to_dict()
    log(f"{len(halo)} halo stars ({counts}); {int(halo['dwarf_or_subgiant'].sum())} dwarfs/subgiants -> {out}")
    return halo


def all_targets(log=print):
    """Halo targets plus the disc control samples (halo/control.py) and the expanded halo
    sample (halo/expand.py), when built: every star
    any Track A job may refer to, with the same columns. Use this for joins on source_id."""
    t = build_targets(log=log)
    for extra in ("control_targets.parquet", "expanded_targets.parquet", "calib_targets.parquet", "mltrain_targets.parquet"):
        f = HALO_DIR / extra
        if f.exists():
            c = pd.read_parquet(f)
            t = pd.concat([t, c[[col for col in c.columns if col in t.columns or col in ("matched_to", "v_tan")
                                 or col.startswith("toi")]]],
                          ignore_index=True)
    t["source_id"] = t["source_id"].astype("int64")
    t["dr2_source_id"] = t["dr2_source_id"].astype("Int64")
    return t.drop_duplicates("source_id")
