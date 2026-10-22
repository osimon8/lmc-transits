"""Expanded halo sample: halo stars without Gaia radial velocities.

The first halo sample (halo/gaia.py) needs a Gaia RV for full 3D velocities, which limits it
to G <~ 14 (~30k halo stars, ~21k searched). Proper motion and parallax alone give the
tangential velocity v_tan = 4.74 mu / parallax; disc stars rarely exceed 200 km/s in it, so
v_tan > 200 km/s selects a fairly pure (if incomplete) halo sample at any brightness. To
G < 16 that is ~150k stars within 2 kpc, ~110k of them without RVs.

Selection (Gaia DR3): parallax > 0.5 mas, parallax_over_error > 5, RUWE < 1.4 (clean
astrometry), G < 16, v_tan > 200 km/s, M_G > 2 (dwarfs and subgiants). Population
"halo_vtan": kinematic halo stars without the orbit/chemistry tags of the RVS sample;
mh_gspphot (Gaia XP metallicity) is carried as a rough metallicity.

The query runs in ~2000 small random_index slices, one at a time (the archive's synchronous endpoint
times out on bigger ones), each cached under DATA_DIR/halo/expand_slices/, so it can be
interrupted and resumed. Writes DATA_DIR/halo/expanded_targets.parquet.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from .gaia import HALO_DIR, RANDOM_INDEX_MAX, _run

QUERY = """
SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.pmra, g.pmra_error, g.pmdec,
       g.pmdec_error, g.radial_velocity, g.radial_velocity_error, g.phot_g_mean_mag, g.phot_bp_mean_mag,
       g.phot_rp_mean_mag, g.bp_rp, g.ruwe, g.teff_gspphot, g.logg_gspphot, g.mh_gspphot
FROM gaiadr3.gaia_source AS g
WHERE g.random_index >= {lo} AND g.random_index < {hi}
  AND g.parallax > 0.5 AND g.parallax_over_error > 5 AND g.ruwe < 1.4 AND g.phot_g_mean_mag < {gmax}
  AND 4.74047 * SQRT(g.pmra * g.pmra + g.pmdec * g.pmdec) / g.parallax > {vt}
"""
SLICE_DIR = HALO_DIR / "expand_slices"


def query_slices(n_slices=2000, gmax=16.0, vt=200.0, workers=1, log=print):
    SLICE_DIR.mkdir(parents=True, exist_ok=True)
    edges = np.linspace(0, RANDOM_INDEX_MAX, n_slices + 1).astype(np.int64)
    todo = [(int(a), int(b)) for a, b in zip(edges[:-1], edges[1:]) if not (SLICE_DIR / f"{a}_{b}.parquet").exists()]
    log(f"expanded halo: {n_slices - len(todo)} slices cached, {len(todo)} to query")

    def one(ab):
        lo, hi = ab
        df = _run(QUERY.format(lo=lo, hi=hi, gmax=gmax, vt=vt), log)
        df.to_parquet(SLICE_DIR / f"{lo}_{hi}.parquet")
        return len(df)
    done = 0
    with ThreadPoolExecutor(workers) as ex:
        for n in ex.map(one, todo):
            done += 1
            if done % 50 == 0:
                log(f"  {done}/{len(todo)} slices")
    return pd.concat([pd.read_parquet(p) for p in sorted(SLICE_DIR.glob("*.parquet"))], ignore_index=True)


def build_expanded(refresh=False, log=print):
    out = HALO_DIR / "expanded_targets.parquet"
    if out.exists() and not refresh:
        return pd.read_parquet(out)
    from .control import dr2_ids_for
    from .gaia import build_targets
    df = query_slices(log=log)
    df["source_id"] = df["source_id"].astype("int64")
    for c in df.columns:          # empty slices have no dtypes, so the concatenation comes back as object
        if c != "source_id":
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df["abs_g"] = df["phot_g_mean_mag"] + 5 * np.log10(df["parallax"] / 100.0)
    df["v_tan"] = 4.74047 * np.hypot(df["pmra"], df["pmdec"]) / df["parallax"]
    df = df[df["abs_g"] > 2.0]
    already = set(build_targets(log=log)["source_id"].astype("int64"))
    df = df[~df["source_id"].isin(already)].copy()
    df["population"] = "halo_vtan"
    df["dwarf_or_subgiant"] = True
    for c in ("gse_kin", "retro_kin"):
        df[c] = False
    log(f"expanded halo: {len(df)} new stars (G < 16, v_tan > 200 km/s, dwarfs/subgiants); DR2 ids…")
    ids = dr2_ids_for(df["source_id"].tolist(), log)[["dr3_source_id", "dr2_source_id"]]
    ids["dr2_source_id"] = ids["dr2_source_id"].astype("Int64")
    df = df.merge(ids, left_on="source_id", right_on="dr3_source_id", how="left").drop(columns="dr3_source_id")
    assert str(df["dr2_source_id"].dtype) == "Int64"
    df.to_parquet(out)
    log(f"expanded halo targets: {len(df)} -> {out}")
    return df
