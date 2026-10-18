"""Disc control samples for the halo search.

"We found N candidates among accreted halo stars" means little on its own: TESS's
sensitivity depends on brightness, stellar size and how many sectors a star got. To
compare planet occurrence between populations, the same pipeline must run on comparison
stars observed the same way. This module selects them:

1. ``query_disc``: a random subsample (random_index slice) of Gaia DR3 stars with the halo
   sample's quality cuts (radial velocity measured, parallax > 0.5 mas,
   parallax_over_error > 5, G < 14) but no velocity cut.
2. Kinematics and populations with the same code as the halo selection (halo/gaia.py):
   **thin disc** = Toomre velocity < 70 km/s, **thick disc** = 70-180 km/s (Bensby et al.
   2003-style kinematic split; the halo starts at 220).
3. ``match``: for every searched halo star, the nearest unused disc star in (G magnitude,
   BP-RP colour, |ecliptic latitude|), standardised. Brightness sets the noise, colour
   the stellar size and type, ecliptic latitude the number of TESS sectors. One thin-disc
   and one thick-disc star per halo star.

Writes DATA_DIR/halo/control_targets.parquet, with the same columns as the halo
targets.parquet, so inventory, search, known-object check and vetting run unchanged
(``all_targets`` serves both).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .gaia import DR2_QUERY, HALO_DIR, MAIN_COUNT, MAIN_QUERY, RANDOM_INDEX_MAX, _run, classify, kinematics

THIN_MAX, THICK_MAX = 70.0, 180.0
BASE_WHERE = ("g.radial_velocity IS NOT NULL AND g.parallax > 0.5 AND g.parallax_over_error > 5 "
              "AND g.phot_g_mean_mag < 14 AND g.random_index < {ri}")


def query_disc(frac=0.02, refresh=False, log=print):
    """Random ``frac`` of the Gaia DR3 sources passing the base cuts (cached)."""
    out = HALO_DIR / f"disc_sample_{frac:g}.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    ri = int(frac * RANDOM_INDEX_MAX)
    log(f"querying Gaia DR3: a random {100 * frac:g}% of the RVS stars within 2 kpc, G < 14…")
    # Slices of random_index small enough (~10k rows) for the archive's synchronous endpoint;
    # each is checked against a COUNT so a truncated answer can't go unnoticed.
    parts, step = [], max(1, ri // 24)
    cache = HALO_DIR / "disc_slices"
    cache.mkdir(parents=True, exist_ok=True)
    for lo in range(0, ri, step):
        hi = min(ri, lo + step)
        f = cache / f"{lo}_{hi}.parquet"
        if f.exists() and not refresh:
            parts.append(pd.read_parquet(f))
            continue
        w = BASE_WHERE.format(ri=hi) + f" AND g.random_index >= {lo}"
        n = int(_run(MAIN_COUNT.format(where=w), log)["n"].iloc[0])
        df = _run(MAIN_QUERY.format(where=w), log)
        if len(df) != n:
            raise RuntimeError(f"slice {lo}-{hi}: got {len(df)} rows of {n}")
        df.to_parquet(f)
        log(f"  slice {lo}-{hi}: {len(df)} rows")
        parts.append(df)
    df = _clean_types(pd.concat(parts, ignore_index=True))
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out)
    log(f"disc sample: {len(df)} stars -> {out}")
    return df


def _clean_types(df):
    """Slices fetched by different routes (sync CSV, async VOTable) can disagree on dtypes and
    concatenate to 'object'. Ids stay exact 64-bit integers; flags stay strings; the rest is
    numeric."""
    for c in df.columns:
        if c.endswith("source_id"):
            df[c] = df[c].astype("Int64")
        elif "flags" in c:
            df[c] = df[c].astype("string")
        elif df[c].dtype == object:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def _ecl_lat(ra, dec):
    import astropy.units as u
    from astropy.coordinates import BarycentricTrueEcliptic, SkyCoord
    return SkyCoord(ra * u.deg, dec * u.deg).transform_to(BarycentricTrueEcliptic()).lat.deg


def match(halo, pool, cols=("phot_g_mean_mag", "bp_rp", "abs_ecl_lat"), seed=0):
    """Greedy nearest-neighbour matching without replacement, in standardised ``cols``.
    Returns the matched rows of ``pool`` with ``matched_to`` = the halo star's source_id."""
    from scipy.spatial import cKDTree
    h = halo[list(cols)].to_numpy(float)
    p = pool[list(cols)].to_numpy(float)
    ok_h, ok_p = np.isfinite(h).all(1), np.isfinite(p).all(1)
    halo, h = halo[ok_h], h[ok_h]
    pool, p = pool[ok_p].reset_index(drop=True), p[ok_p]
    mu, sd = h.mean(0), h.std(0)
    tree = cKDTree((p - mu) / sd)
    used = np.zeros(len(pool), bool)
    order = np.random.default_rng(seed).permutation(len(halo))
    pick, to = [], []
    k = min(64, len(pool))
    for i in order:
        q = (h[i] - mu) / sd
        while True:
            _, idx = tree.query(q, k=k)
            free = [j for j in np.atleast_1d(idx) if not used[j]]
            if free or k >= len(pool):
                break
            k = min(len(pool), k * 4)
        if not free:
            break
        used[free[0]] = True
        pick.append(free[0])
        to.append(int(halo["source_id"].iloc[i]))
    out = pool.iloc[pick].copy()
    out["matched_to"] = np.array(to, dtype=np.int64)
    return out


def dr2_ids_for(source_ids, log=print):
    """DR3 -> DR2 ids for a list of sources (the TIC is built on DR2)."""
    from .known import _gaia_by_ids
    q = DR2_QUERY.format(where="g.source_id IN ({ids})")
    df = _gaia_by_ids(q, source_ids, log)
    df = df[df["magnitude_difference"].abs().fillna(0) < 0.5]
    return df.sort_values("angular_distance").drop_duplicates("dr3_source_id")


def build_control(searched_halo_ids, frac=0.02, refresh=False, log=print):
    """Thin- and thick-disc stars matched 1:1 to the searched halo stars (cached)."""
    out = HALO_DIR / "control_targets.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    from .gaia import build_targets
    halo = build_targets(log=log)
    halo = halo[halo["source_id"].isin(set(searched_halo_ids))].copy()
    raw = query_disc(frac, refresh, log)
    log(f"computing orbits for {len(raw)} disc-sample stars…")
    k = classify(kinematics(raw))
    k = k[k["dwarf_or_subgiant"]].copy()
    k["population"] = np.where(k["v_toomre"] < THIN_MAX, "thin_disc", np.where(k["v_toomre"] < THICK_MAX, "thick_disc", "halo"))
    for df in (halo, k):
        df["abs_ecl_lat"] = np.abs(_ecl_lat(df["ra"].values, df["dec"].values))
    parts = []
    for pop in ("thin_disc", "thick_disc"):
        pool = k[k["population"] == pop]
        m = match(halo, pool)
        log(f"{pop}: {len(pool)} candidates in the pool, {len(m)} matched")
        parts.append(m)
    ctrl = pd.concat(parts, ignore_index=True)
    ids = dr2_ids_for(ctrl["source_id"].tolist(), log)[["dr3_source_id", "dr2_source_id"]]
    ids["dr2_source_id"] = ids["dr2_source_id"].astype("Int64")
    ctrl = ctrl.merge(ids, left_on="source_id", right_on="dr3_source_id", how="left").drop(columns="dr3_source_id")
    assert str(ctrl["dr2_source_id"].dtype) == "Int64"
    for c in ("gse_kin", "retro_kin"):
        ctrl[c] = False
    ctrl.to_parquet(out)
    log(f"control sample: {ctrl['population'].value_counts().to_dict()} -> {out}")
    return ctrl
