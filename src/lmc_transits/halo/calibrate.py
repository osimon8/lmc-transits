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
# v1 was cancelled at 74/643 when injection tests showed three rules rejecting real shallow planets (run log).
VET_JOB = "calib-vet-v2"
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
    flame = known.gaia_flame(sids, log=log).drop_duplicates("sid").set_index("sid")
    src = src.join(flame, how="outer", rsuffix="_ap")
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


def submit(coord, log=print, vet_job=VET_JOB):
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
    payloads = [_finite_json(p) for p in vet_payloads(log=log)]
    r = coord.submit(vet_job, "tess_vet", payloads, description="deep vetting of known TOIs at their catalogued ephemerides",
                     config={"cutout_size": 15, "max_pixel_sectors": 4}, priority=5, max_attempts=4)
    log(f"{vet_job}: {r['submitted']} TOIs ({r['added']} new)")


# Tests added in steps 2-3 of the hardening plan; the report also shows verdicts without them.
NEW_TESTS = ("products", "detrending", "physics", "timing", "single_event", "asymmetry", "model_fit", "deblend")

FP_KINDS = [  # (label, regex over the TFOP comment), first match wins
    ("nearby EB / off-target", r"NEB|nearby|neighbo|off.?target|centroid|offset|contaminat|blend"),
    ("spectroscopic binary / RV", r"\bSB\d?\b|RV|radial velocit|spectroscopic binary|large amplitude|stellar companion"),
    ("eclipsing binary (on target)", r"\bEB\b|eclips|secondary|odd.?even|V.?shape|grazing"),
    ("systematic / noise", r"systematic|momentum|scattered|noise|artifact|artefact|FA\b|false alarm"),
]


def fp_kind(comment):
    import re
    c = comment or ""
    for label, rx in FP_KINDS:
        if re.search(rx, c, re.I):
            return label
    return "other / unstated"


def ztf(log=print, workers=6):
    """The ZTF check of every calibration TOI at its catalogued ephemeris (cached per TIC)."""
    from concurrent.futures import ThreadPoolExecutor

    from .ground import ztf_test
    path = config.DATA_DIR / "jobs" / VET_JOB
    path.mkdir(parents=True, exist_ok=True)
    out = path / "ztf.json"
    done = json.loads(out.read_text()) if out.exists() else {}
    nb = pd.read_parquet(config.DATA_DIR / "catalogs" / "near_gaia_all_r160.parquet")
    pl = vet_payloads(log=lambda *a: None)

    def one(p):
        tic = str(p["star"]["tic"])
        if tic in done:
            return tic, done[tic]
        g, c = p["gaia"], p["cand"]
        sid = int(p["star"]["source_id"])
        dt = 5.5
        pm = lambda v: float(v) if v is not None and np.isfinite(v) else 0.0   # NaN is truthy: `or 0` let it through
        mv = lambda r: (float(r["ra"]) + pm(r.get("pmra")) * dt / 3.6e6 / np.cos(np.radians(r["dec"])),
                        float(r["dec"]) + pm(r.get("pmdec")) * dt / 3.6e6)
        ra, dec = mv(g)
        near = [n for n in p["neighbours"] if n["sep"] < 30 and n.get("g") is not None and n["g"] < g["g"] + 5][:6]
        neigh = [{**n, "ra": mv(n)[0], "dec": mv(n)[1]} for n in near]
        comp = nb[(nb["sid"] == sid) & (nb["sep"] > 60) & ((nb["g"] - g["g"]).abs() < 2)].sort_values("sep").head(6)
        comps = [mv(r) for r in comp.to_dict("records")]
        try:
            v = ztf_test((ra, dec), neigh, c["period"], c["t0_btjd"] + BTJD - 2400000.5, c["duration"], c["depth"], g["g"], comps)
        except Exception as e:
            log(f"  TIC {tic}: {e}")
            return tic, None
        return tic, v
    with ThreadPoolExecutor(workers) as ex:
        for i, (tic, v) in enumerate(ex.map(one, pl)):
            if v is not None:
                done[tic] = v
            if (i + 1) % 50 == 0:
                out.write_text(json.dumps(done))
                log(f"  ZTF {i + 1}/{len(pl)}")
    out.write_text(json.dumps(done))
    return done


def report(coord, log=print, out=None, vet_job=VET_JOB):
    """Search recall and vetting error rates on the calibration TOIs -> docs/calibration.md."""
    from .jobs import REJECT_ORDER, fetch_results, job_results, null_stats, null_verdict
    from .vet import combine, reapply
    cal = pd.read_parquet(CALIB)
    cal["fp_kind"] = np.where(cal["population"] == "calib_fp", cal["toi_comment"].map(fp_kind), "")
    # search recall
    s = job_results("calib-search-v2", columns=["object_id", "disposition", "period", "snr", "star_source_id"])
    rec = []
    if len(s):
        s = s.dropna(subset=["star_source_id"])
        s["source_id"] = s["star_source_id"].astype("int64")
        m = cal.merge(s, on="source_id", how="left")
        for r in m.to_dict("records"):
            k = None
            if pd.notna(r.get("period")):
                for f in (1.0, 0.5, 2.0):
                    if abs(r["period"] / (r["toi_period"] * f) - 1) < 0.005:
                        k = f
            rec.append({"source_id": r["source_id"], "population": r["population"], "found": k is not None,
                        "found_as": r["disposition"] if k is not None else None,
                        "search_snr": r["snr"] if k is not None else np.nan})
    rec = pd.DataFrame(rec)
    # vetting
    rows = fetch_results(coord, vet_job)
    # The ZTF check depends only on the TOI ephemeris and position, not on the vetting rules:
    # reuse an earlier calibration job's when this one has none.
    zp = config.DATA_DIR / "jobs" / vet_job / "ztf.json"
    if not zp.exists():
        zp = next(iter(sorted((config.DATA_DIR / "jobs").glob("calib-vet-*/ztf.json"), reverse=True)), zp)
    ztf_v = json.loads(zp.read_text()) if zp.exists() else {}
    try:
        tab, null_by_tic, ranges, _ = null_stats("halo-search-v2", log=lambda *a: None)
    except Exception:
        tab = None
    snr_ours = dict(zip(rec["source_id"], rec["search_snr"])) if len(rec) else {}
    out_rows = []
    for r in rows:
        rep = r["extra"]["report"]
        tests = reapply([t for t in rep["tests"] if t["test"] != "null"])
        z = ztf_v.get(str(int(r["object_id"])))
        if z:
            tests.append(z)
        if tab is not None:
            # The null test's bins are in *our* search's SNR (as for the halo candidates), not
            # the catalogue's SPOC/QLP SNR: use the SNR the v2 search found the TOI at, else
            # our own per-transit SNR at the catalogued ephemeris.
            snr = snr_ours.get(int(rep["source_id"]))
            if snr is None or not np.isfinite(snr):
                ev = next((t for t in rep["tests"] if t["test"] == "events"), {})
                snr = ev.get("snr_events")
            if snr is None or not np.isfinite(snr):
                snr = rep["cand"].get("snr") or 20
            tests.append(null_verdict(snr, r["period"], -1, tab, pd.DataFrame(), ranges))
        base = [t for t in tests if t["test"] not in NEW_TESTS]
        row = {"tic": int(r["object_id"]), "source_id": int(rep["source_id"]), "verdict": combine(tests),
               "verdict_before": combine(base),
               **{t["test"]: t["verdict"] for t in tests}}
        row["first_fail"] = next((t for t in REJECT_ORDER if row.get(t) == "fail"), None)
        out_rows.append(row)
    v = pd.DataFrame(out_rows).merge(cal[["source_id", "population", "toi", "fp_kind", "toi_comment"]], on="source_id", how="left")
    d = config.DATA_DIR / "jobs" / vet_job
    d.mkdir(parents=True, exist_ok=True)
    v.to_parquet(d / "calibration.parquet")
    write_doc(cal, rec, v, out)
    return v


def _pct(x):
    return f"{100 * x:.0f}%" if np.isfinite(x) else "–"


def write_doc(cal, rec, v, out=None):
    from ..version import code_version
    from .jobs import REJECT_ORDER
    L = ["# Calibration on TOIs with known answers\n",
         f"Generated by `lmc halo calibrate --report` (code {code_version()}, {time.strftime('%Y-%m-%d %H:%M %Z')}); do not "
         "edit by hand. Method: `src/lmc_transits/halo/calibrate.py`. Sample: random TOIs with 0.5 < P < 20 d and "
         "T < 13.5 from the ExoFOP TOI list: TFOP CP/KP (planets), FP (false positives), FA (false alarms).\n",
         "| Class | TOIs |", "|---|---|"]
    for k, n in cal["population"].value_counts().items():
        L.append(f"| {k} | {n} |")
    L.append("")
    if len(rec):
        L.append("## Search recall\n")
        L.append("Did the v2 search find the catalogued signal (at P, P/2 or 2P within 0.5%), and what did it call it?\n")
        L.append("| Class | Found | Found as candidate | as likely EB | as too-few-transits |")
        L.append("|---|---|---|---|---|")
        for k, g in rec.groupby("population"):
            f = g[g["found"]]
            L.append(f"| {k} | {_pct(g['found'].mean())} ({int(g['found'].sum())}/{len(g)}) | {_pct((f['found_as'] == 'candidate').sum() / len(g))} | "
                     f"{_pct((f['found_as'] == 'likely_eb').sum() / len(g))} | {_pct((f['found_as'] == 'insufficient_events').sum() / len(g))} |")
        L.append("")
    if len(v):
        L.append("## Vetting at the catalogued ephemeris\n")
        L.append("Overall verdict per class. For planets, **fail = a real planet wrongly rejected**; for false "
                 "positives and false alarms, fail = correctly rejected.\n")
        L.append("| Class | n | fail | warn | pass | fail without the new tests (" + ", ".join(NEW_TESTS) + ") |")
        L.append("|---|---|---|---|---|---|")
        for k, g in v.groupby("population"):
            L.append(f"| {k} | {len(g)} | {_pct((g['verdict'] == 'fail').mean())} | {_pct((g['verdict'] == 'warn').mean())} | "
                     f"{_pct((g['verdict'] == 'pass').mean())} | {_pct((g['verdict_before'] == 'fail').mean())} |")
        L.append("\n### Per test\n")
        L.append("Fail rate of each test per class (n/a excluded from the denominator). A good test fails few planets "
                 "and many false positives.\n")
        pops = [p for p in ("calib_planet", "calib_fp", "calib_fa") if p in set(v["population"])]
        L.append("| Test | " + " | ".join(f"fail on {p.split('_')[1]} (n)" for p in pops) + " |")
        L.append("|---|" + "---|" * len(pops))
        for t in REJECT_ORDER:
            if t not in v:
                continue
            cells = []
            for p in pops:
                g = v[(v["population"] == p) & v[t].isin(["pass", "warn", "fail"])]
                cells.append(f"{_pct((g[t] == 'fail').mean()) if len(g) else '–'} ({len(g)})")
            L.append(f"| {t} | " + " | ".join(cells) + " |")
        fp = v[v["population"] == "calib_fp"]
        if len(fp):
            L.append("\n### False positives caught, by kind (from the TFOP comments)\n")
            L.append("| Kind | n | rejected | warn | missed (pass) | most common first failed test |")
            L.append("|---|---|---|---|---|---|")
            for k, g in fp.groupby("fp_kind"):
                ff = g["first_fail"].dropna().value_counts()
                L.append(f"| {k} | {len(g)} | {_pct((g['verdict'] == 'fail').mean())} | {_pct((g['verdict'] == 'warn').mean())} | "
                         f"{_pct((g['verdict'] == 'pass').mean())} | {ff.index[0] + f' ({ff.iloc[0]})' if len(ff) else '–'} |")
        pl = v[(v["population"] == "calib_planet") & (v["verdict"] == "fail")]
        if len(pl):
            L.append("\n### Planets wrongly rejected\n")
            L.append("Each of these is a real planet our vetting would have thrown away: the cases to study first.\n")
            L.append("| TOI | TIC | first failed test |")
            L.append("|---|---|---|")
            for r in pl.sort_values("toi").to_dict("records"):
                L.append(f"| {r['toi']} | {r['tic']} | {r['first_fail']} |")
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "calibration.md"
    path.write_text("\n".join(L) + "\n")
    return path


def _finite_json(x):
    """NaN/inf/pd.NA -> None, recursively (JSON has no NaN; e.g. stars without proper motions,
    or nullable Gaia columns such as rv_nb_transits for stars without an RV)."""
    if x is pd.NA or x is pd.NaT:
        return None
    if isinstance(x, dict):
        return {k: _finite_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite_json(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    return x
