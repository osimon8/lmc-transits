"""A larger, broader training set for the ML vetter (halo/mlvet.py).

Labelled signals from four sources, each vetted by our own ``tess_vet`` at its catalogued
ephemeris, so every example is described by the same measurements as our candidates:

| label   | source                                                                    |
|---------|---------------------------------------------------------------------------|
| planet  | ExoFOP TOIs with TFOP disposition CP/KP                                   |
| fp      | ExoFOP TOIs with TFOP disposition FP                                      |
| eb      | Prša et al. 2022 TESS EBs (J/ApJS/258/16)                                 |
| fa      | ExoFOP TOIs with disposition FA; Tey et al. 2023 signals labelled J or S  |
| planet  | injected planets on halo stars (halo/injectvet.py, a fresh seed)          |

The 643 calibration TOIs (halo/calibrate.py) are left out: they stay an untouched test set.
References: docs/references.md. Steps (each re-run continues where the last stopped):

    lmc halo mltrain --build      # labelled list + Gaia DR3 hosts -> <data>/halo/mltrain_targets.parquet
    lmc halo mltrain --submit     # light-curve inventory, then (re-run when done) the vetting job
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from .. import config

TARGETS = config.DATA_DIR / "halo" / "mltrain_targets.parquet"
TEY = config.DATA_DIR / "external" / "tey2023" / "tces_with_labels_v3.csv"
INVENTORY_JOB = "mltrain-inventory-v1"
VET_JOB = "mltrain-vet-v1"
INJECT_JOB = "mltrain-inject-v1"
SIZES = {"planet": 900, "fp": 900, "eb": 800, "fa_toi": 300, "fa_tey": 1100}
PMIN, PMAX, TMAG_MAX = 0.5, 20.0, 13.5


def labelled(seed=13, log=print):
    """One labelled signal per star: tic, period, t0_btjd, duration (d), depth, label, source."""
    from .calibrate import CALIB, toi_table
    rng = np.random.default_rng(seed)
    held_out = set(pd.read_parquet(CALIB)["tic"].astype("int64")) if CALIB.exists() else set()
    parts = []

    def take(df, n, label, source):
        df = df[~df["tic"].isin(held_out)].drop_duplicates("tic")
        df = df.iloc[rng.permutation(len(df))[:n]].copy()
        df["label"], df["source"] = label, source
        log(f"  {source} ({label}): {len(df)}")
        parts.append(df)

    t = toi_table(log=log)
    t = t[(t["Period (days)"] > PMIN) & (t["Period (days)"] < PMAX) & (t["TESS Mag"] < TMAG_MAX)
          & t["Epoch (BJD)"].notna() & t["Duration (hours)"].notna() & t["Depth (ppm)"].notna()]
    toi = pd.DataFrame({"tic": t["TIC ID"].astype("int64"), "period": t["Period (days)"].astype(float),
                        "t0_btjd": t["Epoch (BJD)"].astype(float) - 2457000.0,
                        "duration": t["Duration (hours)"].astype(float) / 24, "depth": t["Depth (ppm)"].astype(float) * 1e-6,
                        "disp": t["TFOPWG Disposition"], "name": "TOI-" + t["TOI"].astype(str)})
    take(toi[toi["disp"].isin(["CP", "KP"])], SIZES["planet"], "planet", "TOI CP/KP")
    take(toi[toi["disp"] == "FP"], SIZES["fp"], "fp", "TOI FP")
    take(toi[toi["disp"] == "FA"], SIZES["fa_toi"], "fa", "TOI FA")

    from astroquery.vizier import Vizier
    v = Vizier(columns=["TIC", "BJD0", "Per", "Wp-pf", "Dp-pf", "Tmag", "Morph"], row_limit=-1)
    eb = v.get_catalogs("J/ApJS/258/16")[0].to_pandas()
    eb = eb[(eb["Per"] > PMIN) & (eb["Per"] < PMAX) & (eb["Tmag"] < TMAG_MAX) & eb["BJD0"].notna()
            & eb["Wp-pf"].notna() & eb["Dp-pf"].notna()]
    take(pd.DataFrame({"tic": eb["TIC"].astype("int64"), "period": eb["Per"], "t0_btjd": eb["BJD0"],
                       "duration": eb["Wp-pf"] * eb["Per"], "depth": eb["Dp-pf"].clip(upper=0.9),
                       "name": "TIC " + eb["TIC"].astype(str) + " (Prsa+2022)"}),
         SIZES["eb"], "eb", "Prsa+2022 EB")

    if TEY.exists():
        ty = pd.read_csv(TEY, comment="#").iloc[1:]          # row 0 holds the units
        for c in ("TIC ID", "Epoch", "Period", "Duration", "Depth", "Tmag"):
            ty[c] = pd.to_numeric(ty[c], errors="coerce")
        ty = ty[ty["Consensus Label"].isin(["J", "S"]) & (ty["Period"] > PMIN) & (ty["Period"] < PMAX)
                & (ty["Tmag"] < TMAG_MAX) & ty["TIC ID"].notna()]
        take(pd.DataFrame({"tic": ty["TIC ID"].astype("int64"), "period": ty["Period"], "t0_btjd": ty["Epoch"],
                           "duration": ty["Duration"], "depth": ty["Depth"] * 1e-6,
                           "name": "TIC " + ty["TIC ID"].astype("int64").astype(str) + " (Tey+2023 " + ty["Consensus Label"] + ")"}),
             SIZES["fa_tey"], "fa", "Tey+2023 J/S")
    else:
        log(f"  (no Tey+2023 labels at {TEY})")
    order = {"planet": 0, "fp": 1, "eb": 2, "fa": 3}
    df = pd.concat(parts, ignore_index=True)
    df = df.sort_values("label", key=lambda s: s.map(order)).drop_duplicates("tic").reset_index(drop=True)
    log(f"labelled signals: {df['label'].value_counts().to_dict()}")
    return df


def build(refresh=False, log=print):
    """Gaia DR3 host parameters for the labelled signals, in the targets layout
    (population = "ml_<label>"), like calibrate.build."""
    if TARGETS.exists() and not refresh:
        return pd.read_parquet(TARGETS)
    from astroquery.mast import Catalogs

    from .gaia import MAIN_QUERY
    from .known import _gaia_by_ids
    sel = labelled(log=log)
    rows = []
    tics = sel["tic"].astype(str).tolist()
    log(f"TIC entries for {len(tics)} stars…")
    for i in range(0, len(tics), 100):
        for attempt in range(4):
            try:
                tab = Catalogs.query_criteria(catalog="Tic", ID=tics[i:i + 100])
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(10)
        rows.append(tab[["ID", "GAIA"]].to_pandas())
    tic = pd.concat(rows, ignore_index=True)
    tic = tic[tic["GAIA"].notna()]
    tic["tic"] = tic["ID"].astype("int64")
    tic["dr2"] = tic["GAIA"].astype(str).str.extract(r"(\d+)")[0].map(int).astype("int64")
    n = _gaia_by_ids("SELECT dr2_source_id, dr3_source_id, angular_distance, magnitude_difference "
                     "FROM gaiadr3.dr2_neighbourhood WHERE dr2_source_id IN ({ids})", tic["dr2"].tolist(), log)
    n = n[n["magnitude_difference"].abs().fillna(0) < 0.5].sort_values("angular_distance").drop_duplicates("dr2_source_id")
    tic = tic.merge(n[["dr2_source_id", "dr3_source_id"]].rename(columns={"dr2_source_id": "dr2"}), on="dr2")
    g = _gaia_by_ids(MAIN_QUERY.format(where="g.source_id IN ({ids})"), tic["dr3_source_id"].astype("int64").tolist(), log)
    g["source_id"] = g["source_id"].astype("int64")
    g = g.merge(tic[["tic", "dr2", "dr3_source_id"]].rename(columns={"dr3_source_id": "source_id"}).astype({"source_id": "int64"}),
                on="source_id")
    g = g.merge(sel, on="tic")
    g["population"] = "ml_" + g["label"]
    g["dr2_source_id"] = g["dr2"].astype("Int64")
    g["abs_g"] = g["phot_g_mean_mag"] + 5 * np.log10(g["parallax"].clip(lower=1e-3) / 100.0)
    g["dwarf_or_subgiant"] = True
    for c in ("gse_kin", "retro_kin"):
        g[c] = False
    g = g.drop(columns=["dr2"]).drop_duplicates("source_id")
    TARGETS.parent.mkdir(parents=True, exist_ok=True)
    g.to_parquet(TARGETS)
    log(f"ML training targets: {g['population'].value_counts().to_dict()} -> {TARGETS}")
    return g


def vet_payloads(log=print):
    """tess_vet payloads at the catalogued ephemerides (same layout as calibrate.vet_payloads)."""
    from . import known
    from .jobs import search_targets
    cal = pd.read_parquet(TARGETS).set_index("source_id")
    m = search_targets(INVENTORY_JOB)
    m = m[m["source_id"].isin(cal.index)].drop_duplicates("tic")
    sids = m["source_id"].astype("int64").values
    nb = known.gaia_neighbours(sids, cal.loc[sids, "ra"].values, cal.loc[sids, "dec"].values, 160.0, log=log)
    info = known.gaia_star_info(sids, log=log)
    src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
    flame = known.gaia_flame(sids, log=log).drop_duplicates("sid").set_index("sid")
    src = src.join(flame, how="outer", rsuffix="_ap")
    payloads = []
    for r in m.to_dict("records"):
        sid = int(r["source_id"])
        c = cal.loc[sid]
        star = {"tic": int(r["tic"]), "source_id": str(sid), "sectors": json.loads(r["sectors"]), "population": c["population"]}
        for k in ("rad", "mass", "contratio", "Tmag", "Teff"):
            v = r.get(k)
            if v is not None and pd.notna(v):
                star[k] = float(v)
        gaia = {"ra": float(c["ra"]), "dec": float(c["dec"]), "pmra": float(c["pmra"]), "pmdec": float(c["pmdec"]),
                "g": float(c["phot_g_mean_mag"])}
        if sid in src.index:
            for k, v in src.loc[sid].items():
                v = v.item() if isinstance(v, np.generic) else v
                if k != "item" and v is not None and not (isinstance(v, float) and not np.isfinite(v)):
                    gaia[k] = v
        near = nb[nb["sid"].astype("int64") == sid].sort_values("sep")
        neighbours = [{"source_id": str(int(n["source_id"])), "ra": float(n["ra"]), "dec": float(n["dec"]),
                       "pmra": None if pd.isna(n["pmra"]) else float(n["pmra"]),
                       "pmdec": None if pd.isna(n["pmdec"]) else float(n["pmdec"]),
                       "g": None if pd.isna(n["g"]) else float(n["g"]), "sep": float(n["sep"])} for n in near.to_dict("records")]
        cand = {"period": float(c["period"]), "t0_btjd": float(c["t0_btjd"]), "duration": float(c["duration"]),
                "depth": float(c["depth"]), "snr": 20.0, "known_status": c["population"], "label": c["label"],
                "source": c["source"], "toi": c["name"]}
        payloads.append({"star": star, "cand": cand, "gaia": gaia, "neighbours": neighbours})
    return payloads


def submit(coord, log=print):
    """Inventory first; once it's done (re-run), the vetting job and the halo injections."""
    from .calibrate import _finite_json
    from .jobs import submit_inventory
    targets = build(log=log)
    submit_inventory(coord, INVENTORY_JOB, log=log, targets=targets)
    j = coord.get(f"/api/jobs/{INVENTORY_JOB}").json()
    if j["counts"].get("done", 0) < j["total"]:
        log(f"{INVENTORY_JOB}: {j['counts'].get('done', 0)}/{j['total']} done; re-run when it finishes")
        return
    payloads = [_finite_json(p) for p in vet_payloads(log=log)]
    r = coord.submit(VET_JOB, "tess_vet", payloads, description="ML training set: TOIs, Prsa EBs, Tey false alarms",
                     config={"cutout_size": 15, "max_pixel_sectors": 4}, priority=2, max_attempts=4)
    log(f"{VET_JOB}: {r['submitted']} signals ({r['added']} new)")
    from . import injectvet
    injectvet.submit(coord, job_id=INJECT_JOB, n=1000, seed=23, log=log)
