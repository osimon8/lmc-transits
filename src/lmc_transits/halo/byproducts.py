"""By-products of vetting: the stars that really produced rejected signals.

Most rejected candidates are not noise: the pixel test or ZTF traced the dip to a
neighbouring star, usually an eclipsing binary (EB) whose light leaks into the target's
TESS pixels. Those stars are real variables at a known period, and some are in no
catalogue. This module:

1. collects every star identified as the true source of a candidate's signal
   - by ZTF (the neighbour dips by the expected amount while the target doesn't): strong;
   - by the TESS difference image (centroid and PSF fit point at a Gaia star): weaker,
     since the PSF fit can only choose among Gaia stars in the cutout;
2. checks each source star against variable-star and EB catalogues *at its own position*
   (the known-object check looked around the target, and only at matching periods);
3. validates it with ZTF where possible: is the eclipse there at the TESS period, and is
   the true period P or 2P (an EB with near-equal eclipses is found at half its period:
   compare the depths of alternate eclipses at 2P, and look for a secondary at phase 0.5)?

Output: jobs/<job>/byproducts.json and the generated docs/byproducts.md.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config
from . import ground

# Catalogues checked at the source position: (label, VizieR id, {ours: theirs}).
SOURCE_CATALOGS = [
    ("VSX", "B/vsx/vsx", {"name": "Name", "type": "Type", "period": "Period"}),
    ("ASAS-SN", "II/366/catv2021", {"name": "ID", "type": "Type", "period": "Per"}),
    ("ZTF periodic (Chen+2020)", "J/ApJS/249/18/table2", {"name": "ID", "type": "Type", "period": "Per"}),
    ("TESS EB (Prša+2022)", "J/ApJS/258/16/tess-ebs", {"name": "TIC", "period": "Per"}),
    ("TESS 10k EB new (Kostov+2025)", "J/ApJS/279/50/table3", {"name": "TIC", "period": "Per"}),
    ("TESS 10k EB known (Kostov+2025)", "J/ApJS/279/50/table4", {"name": "TIC", "period": "Per-TESS"}),
    ("TESS short-period variables (Olmschenk+2024)", "J/AJ/168/83/table1", {"name": "TIC", "period": "Per"}),
    ("Gaia DR3 variability class", "I/358/vclassre", {"name": "Source", "type": "Class"}),
    ("Gaia DR3 EB", "I/358/veb", {"name": "Source", "period": "Freq"}),
]
MATCH_ARCSEC = 5.0


def ztf_sources(search_job="halo-search-v1"):
    """Neighbours that ZTF sees dip by about the depth needed to make the signal, while the
    target doesn't (the ZTF test's fail verdict)."""
    d = config.DATA_DIR / "jobs" / search_job
    ztf = json.loads((d / "ztf.json").read_text()) if (d / "ztf.json").exists() else {}
    rows = []
    for tic, v in ztf.items():
        if v.get("verdict") != "fail":
            continue
        for h in (v.get("stars") or [])[1:]:
            if ground.detected(h) and h.get("needed_depth") and 0.3 <= (h.get("depth") or 0) / h["needed_depth"] <= 3:
                rows.append({"tic": int(tic), "source_id": str(h["source_id"]), "sep_arcsec": h["sep"], "g": h["g"],
                             "evidence": "ztf", "ztf_depth": h["depth"], "ztf_snr": h["snr"]})
    return pd.DataFrame(rows)


def pixel_sources(search_job="halo-search-v1"):
    """Sources named by failed pixel tests, read from the coordinator's vet annotations."""
    import sqlite3
    db = sqlite3.connect(f"file:{config.DATA_DIR}/cluster/coordinator.sqlite?mode=ro", uri=True)
    out = []
    for oid, detail in db.execute("SELECT object_id, detail FROM annotations WHERE job_id=? AND kind='vet'", (search_job,)):
        for t in json.loads(detail).get("tests", []):
            if t.get("test") == "pixels" and t.get("verdict") == "fail" and not t.get("best_is_target", True):
                out.append({"tic": int(oid), "source_id": str(t["best_source"]), "sep_arcsec": t.get("best_sep_arcsec"),
                            "g": t.get("best_g"), "evidence": "pixels", "pix_dchi2": t.get("dchi2_target_minus_best"),
                            "pix_offset": t.get("centroid_offset_arcsec")})
    return pd.DataFrame(out)


def catalogue_check(src, log=print):
    """Catalogue entries within 5" of each source star (positions at J2000 from Gaia 2016)."""
    from .known import vizier_neighbours
    ra = src["ra"].values - np.nan_to_num(src["pmra"].values) * 16 / 3.6e6 / np.cos(np.radians(src["dec"].values))
    dec = src["dec"].values - np.nan_to_num(src["pmdec"].values) * 16 / 3.6e6
    found = {i: [] for i in range(len(src))}
    for label, cat, cols in SOURCE_CATALOGS:
        try:
            v = vizier_neighbours(ra, dec, MATCH_ARCSEC, cat, cols, log)
        except Exception as e:
            log(f"  {label}: {e}")
            continue
        for r in v.to_dict("records"):
            per = r.get("period")
            if label == "Gaia DR3 EB" and per:
                per = 1 / float(per) if float(per) > 0 else None
            found[int(r["_q"])].append({"catalog": label, "name": str(r.get("name")), "type": str(r.get("type") or ""),
                                        "period": None if per is None or (isinstance(per, float) and not np.isfinite(per)) else float(per)})
    # SIMBAD by position.
    try:
        import pyvo
        svc = pyvo.dal.TAPService("https://simbad.cds.unistra.fr/simbad/sim-tap")
        for i in range(len(src)):
            q = (f"SELECT main_id, otype FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), "
                 f"CIRCLE('ICRS', {src['ra'].values[i]}, {src['dec'].values[i]}, {MATCH_ARCSEC / 3600})) = 1")
            for row in svc.search(q).to_table():
                found[i].append({"catalog": "SIMBAD", "name": str(row["main_id"]), "type": str(row["otype"]), "period": None})
    except Exception as e:
        log(f"  SIMBAD: {e}")
    return found


def validate_ztf(ra, dec, P, t0_mjd, dur):
    """ZTF light curve of the source folded at P and 2P. Returns depths of the primary,
    the alternate eclipses at 2P and a secondary at phase 0.5, and the verdict on the period."""
    if dec < ground.ZTF_DEC_MIN:
        return {"ztf": "south"}
    df = ground.ztf_lightcurve(ra, dec)
    d = ground._prepare(df) if len(df) else None
    if d is None:
        return {"ztf": "no data"}
    t, y, s = d["mjd"].values, d["f"].values, d["s"].values
    out = {"ztf": "ok", "n_points": int(len(t))}
    dep, err, n = ground._depth(t, y, s, P, t0_mjd, dur)
    out.update(depth=dep, err=err, n_in=n)
    # At twice the period: the "odd" and "even" eclipses separately.
    a = ground._depth(t, y, s, 2 * P, t0_mjd, dur)
    b = ground._depth(t, y, s, 2 * P, t0_mjd + P, dur)
    out.update(depth_odd=a[0], err_odd=a[1], depth_even=b[0], err_even=b[1])
    # A secondary eclipse half-way between primaries (at period P).
    sec = ground._depth(t, y, s, P, t0_mjd + P / 2, dur)
    out.update(depth_sec=sec[0], err_sec=sec[1])
    verdict = []
    if np.isfinite(dep) and dep / err >= 5:
        verdict.append(f"eclipse confirmed in ZTF ({100 * dep:.1f}%, SNR {dep / err:.0f})")
        if np.isfinite(a[0]) and np.isfinite(b[0]):
            z = abs(a[0] - b[0]) / np.hypot(a[1], b[1])
            out["odd_even_sigma"] = float(z)
            if z > 3:
                verdict.append(f"alternate eclipses differ ({100 * a[0]:.1f}% vs {100 * b[0]:.1f}%, {z:.0f} sigma): "
                               f"true period {2 * P:.5f} d with unequal eclipses")
            else:
                verdict.append(f"alternate eclipses equal ({100 * a[0]:.1f}% / {100 * b[0]:.1f}%): period {P:.5f} d, "
                               f"or {2 * P:.5f} d with twin eclipses")
        if np.isfinite(sec[0]) and sec[0] / sec[1] >= 3:
            verdict.append(f"secondary eclipse at phase 0.5 ({100 * sec[0]:.1f}%)")
        out["confirmed"] = True
    else:
        verdict.append(f"not detected in ZTF (depth {100 * (dep if np.isfinite(dep) else 0):.2f}% +- {100 * (err if np.isfinite(err) else 0):.2f}%)")
        out["confirmed"] = False
    out["summary"] = "; ".join(verdict)
    return out


def byproducts(search_job="halo-search-v1", log=print):
    """Collect, cross-check and validate the true sources of rejected signals. Writes
    jobs/<job>/byproducts.json and docs/byproducts.md."""
    from .jobs import job_results
    d = config.DATA_DIR / "jobs" / search_job
    z = ztf_sources(search_job)
    p = pixel_sources(search_job)
    src = pd.concat([z, p], ignore_index=True)
    if not len(src):
        log("no relocated signals")
        return None
    # One row per (candidate, source); merge the evidence.
    agg = []
    for (tic, sid), g in src.groupby(["tic", "source_id"]):
        r = {"tic": int(tic), "source_id": sid, "evidence": "+".join(sorted(set(g["evidence"])))}
        for k in ("sep_arcsec", "g", "ztf_depth", "ztf_snr", "pix_dchi2", "pix_offset"):
            vals = g[k].dropna() if k in g else []
            r[k] = float(vals.iloc[0]) if len(vals) else None
        agg.append(r)
    src = pd.DataFrame(agg)
    # Gaia positions of the sources (from the cached neighbour lists).
    nb = pd.read_parquet(config.DATA_DIR / "catalogs" / "near_gaia_all_r160.parquet")
    nb = nb.assign(source_id=nb["source_id"].astype("int64").astype(str)).drop_duplicates("source_id")
    src = src.merge(nb[["source_id", "ra", "dec", "pmra", "pmdec"]], on="source_id", how="left")
    src = src[src["ra"].notna()].reset_index(drop=True)
    eph = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth"]).drop_duplicates("object_id")
    kn = pd.read_parquet(d / "known.parquet")[["object_id", "status"]]
    src = src.merge(eph.rename(columns={"object_id": "tic"}), on="tic", how="left").merge(
        kn.rename(columns={"object_id": "tic", "status": "known"}), on="tic", how="left")
    log(f"{len(src)} relocated signals ({src['source_id'].nunique()} source stars); checking catalogues at the sources…")
    cats = catalogue_check(src, log)
    out = []
    for i, r in enumerate(src.to_dict("records")):
        dt = 5.5
        ra = r["ra"] + np.nan_to_num(r["pmra"]) * dt / 3.6e6 / np.cos(np.radians(r["dec"]))
        dec = r["dec"] + np.nan_to_num(r["pmdec"]) * dt / 3.6e6
        try:
            val = validate_ztf(ra, dec, r["period"], r["t0"], r["duration"])
        except Exception as e:
            val = {"ztf": f"error: {type(e).__name__}"}
        matches = cats[i]
        periodic = [m for m in matches if m["period"]]
        same_p = [m for m in periodic if min(abs(m["period"] / r["period"] - k) for k in (0.5, 1, 2)) < 0.01]
        variable = [m for m in matches if m["catalog"] != "SIMBAD" or any(c in m["type"] for c in ("V*", "EB", "Ro", "BY", "RS", "**", "SB"))]
        status = ("known at this period" if same_p else "known variable, other/no period" if variable else "not in any catalogue")
        out.append({**r, "catalogues": matches, "status": status, "ztf_validation": val})
        if (i + 1) % 10 == 0:
            log(f"  {i + 1}/{len(src)}")
    (d / "byproducts.json").write_text(json.dumps(out, default=lambda o: None if isinstance(o, float) and not np.isfinite(o) else str(o), indent=1))
    write_doc(out, search_job)
    s = pd.Series([o["status"] for o in out]).value_counts().to_dict()
    log(f"by-products: {s}")
    return out


def _cat_text(m):
    per = f" P={m['period']:.4f}" if m.get("period") else ""
    return f"{m['catalog']}: {m['name']} {m['type']}{per}"


def write_doc(rows, search_job, out=None):
    from ..version import code_version
    rows = sorted(rows, key=lambda r: (r["status"] != "not in any catalogue", not (r["ztf_validation"] or {}).get("confirmed"),
                                       -(r.get("depth") or 0)))
    new = [r for r in rows if r["status"] == "not in any catalogue"]
    newc = [r for r in new if (r["ztf_validation"] or {}).get("confirmed")]
    L = [f"# By-products: the stars behind rejected signals ({search_job})\n",
         "Generated by `lmc halo byproducts` (code " + code_version() + ", " + time.strftime("%Y-%m-%d %H:%M %Z") +
         "); do not edit by hand. Method: `src/lmc_transits/halo/byproducts.py`, "
         "[vetting.md](vetting.md#by-products).\n",
         "Most rejected candidates were traced by the pixel test or by ZTF to a neighbouring star whose eclipses leak into "
         "the target's TESS pixels. Those stars are real variables. Each was checked against variable-star and EB "
         "catalogues at its own position (5″: VSX, ASAS-SN, ZTF periodic variables, both TESS EB catalogues, TESS "
         "short-period variables, Gaia DR3 variability classes and EBs, SIMBAD) and, north of dec −31°, against its own "
         "ZTF light curve.\n",
         f"**{len(rows)} relocated signals:** {len(new)} on stars in no catalogue, of which **{len(newc)} are confirmed "
         "independently in ZTF**; " + f"{sum(r['status'] == 'known at this period' for r in rows)} on stars already "
         f"catalogued at this period (a check that the relocation works); "
         f"{sum(r['status'] == 'known variable, other/no period' for r in rows)} on catalogued variables without a "
         "matching period.\n",
         "Evidence: *ztf* = ZTF sees the neighbour dip by the expected depth while the target doesn't (strong); *pixels* = "
         "the TESS difference image points at this Gaia star (good to ~10″; the fit can only choose among Gaia stars, so "
         "a pixels-only identification can name the wrong star in a crowded field).\n",
         "| Source (Gaia DR3) | G | Found via TIC | Sep (″) | P (d) | TESS depth on target | Evidence | Status | ZTF validation | Catalogue entries |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        v = r["ztf_validation"] or {}
        cats = "; ".join(_cat_text(m) for m in r["catalogues"]) or "–"
        L.append(f"| {r['source_id']} | {r['g'] or float('nan'):.1f} | {r['tic']} ({r.get('known') or ''}) | {r['sep_arcsec'] or float('nan'):.1f} | "
                 f"{r['period']:.5f} | {100 * (r['depth'] or 0):.2f}% | {r['evidence']} | {r['status']} | "
                 f"{(v.get('summary') or v.get('ztf') or '').replace('|', '/')} | {cats.replace('|', '/')} |")
    L.append("\n## What these are worth\n")
    L.append("- **New eclipsing binaries.** An EB that no catalogue lists, with a TESS period and a ZTF confirmation, is a "
             "genuine (small) discovery. VSX accepts submissions of new variables with their data; that is the usual route "
             "for amateurs. Each would need its period checked (P vs 2P, see the ZTF column) and an eclipse light curve.")
    L.append("- **A test of the vetting.** Signals relocated to stars that *are* catalogued at the same period show the "
             "pixel test and ZTF check point at the right star.")
    L.append("- **Mostly not halo stars.** The sources are neighbours of our halo targets, so they are ordinary field "
             "stars at whatever distance. The halo EBs are the *likely EBs on the targets themselves* (see below).")
    L.append("\n## Not covered here yet\n")
    L.append("The search also classified thousands of signals on the halo targets themselves as likely eclipsing binaries "
             "(see the run log), most of them in no catalogue. Those could make a catalogue of halo eclipsing binaries, but they "
             "have not been through pixel vetting, so many will be blends too.")
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "byproducts.md"
    path.write_text("\n".join(L) + "\n")
    return path
