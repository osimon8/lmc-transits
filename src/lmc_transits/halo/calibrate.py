"""Calibrating the search and the vetting on TESS Objects of Interest with known answers.

The TOI catalogue holds ~1,400 TOIs confirmed or known as planets (TFOP dispositions CP/KP),
~1,300 shown to be false positives (FP: eclipsing binaries, blends, neighbours...) and ~100
false alarms (FA: noise or systematics). Running our pipeline on them measures it:

- **search recall**: how often the v2 search finds the known signal (at P, P/2 or 2P);
- **vetting error rates**: run the full deep vetting *at the catalogued ephemeris* (so it is
  judged separately from the search) and count
    - planets wrongly rejected (fail), per test and overall,
    - false positives / false alarms correctly rejected, per test and overall;
  and which kinds of false positive each test catches (from the TFOP comments).

Sample (``select``): TOIs with 0.5 < P < 20 d (our search range), host T < 13.5 (QLP/TESS-SPOC
coverage), random within each class, fixed seed. Population labels: calib_planet, calib_fp,
calib_fa. Targets go to DATA_DIR/halo/calib_targets.parquet (picked up by all_targets), with
the TOI's catalogued parameters in toi_* columns.
"""

from __future__ import annotations

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config
from .known import TOI_URL, _fetch

CALIB = config.DATA_DIR / "halo" / "calib_targets.parquet"
CLASSES = {"calib_planet": ("CP", "KP"), "calib_fp": ("FP",), "calib_fa": ("FA",)}
BTJD = 2457000.0


def toi_table(refresh=False, log=print):
    """The full ExoFOP TOI table (all columns). The raw download is kept as catalogs/toi_raw.csv;
    if ExoFOP returns something that isn't the table (it once answered "Array"), the last good
    copy is used and the fact logged."""
    p = config.DATA_DIR / "catalogs" / "toi_full.parquet"
    raw = config.DATA_DIR / "catalogs" / "toi_raw.csv"
    if p.exists() and not refresh:
        return pd.read_parquet(p)
    txt = _fetch(TOI_URL, log)
    if txt.startswith("TIC ID"):
        raw.write_text(txt)
    elif raw.exists():
        log(f"  ExoFOP returned {txt[:40]!r}, not the TOI table; using the copy from "
            f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(raw.stat().st_mtime))}")
        txt = raw.read_text()
    else:
        raise RuntimeError(f"ExoFOP returned {txt[:40]!r} instead of the TOI table")
    df = pd.read_csv(io.StringIO(txt))
    df["TIC ID"] = df["TIC ID"].astype("int64")
    df.to_parquet(p)
    return df


def select(n_per_class=None, seed=7, log=print):
    """Calibration TOIs: one per star (the first-listed TOI on it), single class per star."""
    n_per_class = n_per_class or {"calib_planet": 300, "calib_fp": 300, "calib_fa": 100}
    t = toi_table(log=log)
    t = t[(t["Period (days)"] > 0.5) & (t["Period (days)"] < 20) & (t["TESS Mag"] < 13.5)
          & t["Epoch (BJD)"].notna() & t["Duration (hours)"].notna() & t["Depth (ppm)"].notna()]
    t = t.sort_values("TOI").drop_duplicates("TIC ID")
    rng = np.random.default_rng(seed)
    parts = []
    for cls, disps in CLASSES.items():
        g = t[t["TFOPWG Disposition"].isin(disps)]
        g = g.iloc[rng.permutation(len(g))[: n_per_class.get(cls, 0)]].copy()
        g["population"] = cls
        parts.append(g)
        log(f"  {cls}: {len(g)} of {int(t['TFOPWG Disposition'].isin(disps).sum())} eligible")
    return pd.concat(parts, ignore_index=True)


def build(refresh=False, log=print):
    """Gaia DR3 parameters for the calibration TOIs' host stars, in the targets layout."""
    if CALIB.exists() and not refresh:
        return pd.read_parquet(CALIB)
    from .gaia import MAIN_QUERY, _run
    from .known import _gaia_by_ids
    sel = select(log=log)
    from astroquery.mast import Catalogs
    log(f"TIC entries for {len(sel)} calibration stars…")
    rows = []
    tics = sel["TIC ID"].astype(str).tolist()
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
    log(f"  {len(tic)} with a Gaia DR2 id; DR2 -> DR3…")
    n = _gaia_by_ids("SELECT dr2_source_id, dr3_source_id, angular_distance, magnitude_difference "
                     "FROM gaiadr3.dr2_neighbourhood WHERE dr2_source_id IN ({ids})", tic["dr2"].tolist(), log)
    n = n[n["magnitude_difference"].abs().fillna(0) < 0.5].sort_values("angular_distance").drop_duplicates("dr2_source_id")
    tic = tic.merge(n[["dr2_source_id", "dr3_source_id"]].rename(columns={"dr2_source_id": "dr2"}), on="dr2")
    g = _gaia_by_ids(MAIN_QUERY.format(where="g.source_id IN ({ids})"), tic["dr3_source_id"].astype("int64").tolist(), log)
    g["source_id"] = g["source_id"].astype("int64")
    g = g.merge(tic[["tic", "dr2", "dr3_source_id"]].rename(columns={"dr3_source_id": "source_id"}).astype({"source_id": "int64"}),
                on="source_id")
    toi = sel.rename(columns={"TIC ID": "tic"})
    keep = {"TOI": "toi", "TFOPWG Disposition": "toi_disp", "Period (days)": "toi_period", "Epoch (BJD)": "toi_epoch_bjd",
            "Duration (hours)": "toi_duration_h", "Depth (ppm)": "toi_depth_ppm", "Planet SNR": "toi_snr",
            "Comments": "toi_comment", "population": "population"}
    g = g.merge(toi[["tic", *keep]].rename(columns=keep), on="tic")
    g["dr2_source_id"] = g["dr2"].astype("Int64")
    g["abs_g"] = g["phot_g_mean_mag"] + 5 * np.log10(g["parallax"].clip(lower=1e-3) / 100.0)
    g["dwarf_or_subgiant"] = True
    for c in ("gse_kin", "retro_kin"):
        g[c] = False
    g["toi_comment"] = g["toi_comment"].fillna("").astype(str)
    g = g.drop(columns=["dr2"]).drop_duplicates("source_id")
    CALIB.parent.mkdir(parents=True, exist_ok=True)
    g.to_parquet(CALIB)
    log(f"calibration targets: {g['population'].value_counts().to_dict()} -> {CALIB}")
    return g


def vet_payloads(inventory_job="calib-inventory-v1", log=print):
    """tess_vet payloads at the *catalogued* TOI ephemeris (not our search's)."""
    from . import known
    from .jobs import search_targets
    cal = pd.read_parquet(CALIB).set_index("source_id")
    m = search_targets(inventory_job)
    m = m[m["source_id"].isin(cal.index)].drop_duplicates("tic")
    sids = m["source_id"].astype("int64").values
    nb = known.gaia_neighbours(sids, cal.loc[sids, "ra"].values, cal.loc[sids, "dec"].values, 160.0, log=log)
    info = known.gaia_star_info(sids, log=log)
    src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
    payloads = []
    for r in m.to_dict("records"):
        sid = int(r["source_id"])
        c = cal.loc[sid]
        star = {"tic": int(r["tic"]), "source_id": str(sid), "sectors": json.loads(r["sectors"]), "population": c["population"]}
        for k in ("rad", "mass", "contratio", "Tmag"):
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
        snr = float(c["toi_snr"]) if pd.notna(c["toi_snr"]) else 20.0
        cand = {"period": float(c["toi_period"]), "t0_btjd": float(c["toi_epoch_bjd"]) - BTJD,
                "duration": float(c["toi_duration_h"]) / 24.0, "depth": float(c["toi_depth_ppm"]) * 1e-6, "snr": snr,
                "known_status": c["population"], "toi": str(c["toi"]), "toi_disp": c["toi_disp"]}
        payloads.append({"star": star, "cand": cand, "gaia": gaia, "neighbours": neighbours})
    return payloads


def submit(coord, log=print):
    """Inventory, then (re-run once it is done) the v2 search and the vetting at the TOI ephemerides."""
    from .jobs import SEARCH_V2, submit_inventory, submit_search
    cal = build(log=log)
    submit_inventory(coord, "calib-inventory-v1", log=log, targets=cal)
    coord.post("/api/jobs/calib-inventory-v1/action", json={"action": "priority", "priority": 6})
    j = coord.get("/api/jobs/calib-inventory-v1").json()
    if j["counts"].get("done", 0) < j["total"]:
        log(f"calib-inventory-v1: {j['counts'].get('done', 0)}/{j['total']} done; re-run when it finishes")
        return
    submit_search(coord, "calib-inventory-v1", "calib-search-v2", SEARCH_V2,
                  description="v2 search of TOIs with known answers (calibration)", log=log)
    coord.post("/api/jobs/calib-search-v2/action", json={"action": "priority", "priority": 4})
    payloads = vet_payloads(log=log)
    r = coord.submit("calib-vet-v1", "tess_vet", payloads, description="deep vetting of known TOIs at their catalogued ephemerides",
                     config={"cutout_size": 15, "max_pixel_sectors": 4}, priority=5, max_attempts=4)
    log(f"calib-vet-v1: {r['submitted']} TOIs ({r['added']} new)")
