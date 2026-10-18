"""Notable non-planet findings: eclipsing binaries on halo stars, and few-transit events.

The search classified thousands of signals on the halo targets as likely eclipsing binaries
(EBs), and a few dozen as having too few transits to search properly; most are in no
catalogue. The deep vetting (halo/vet.py, job ``<search_job>-ebvet-v1``) and the ZTF check
were run on them to decide, for each signal:

- **where it is**: on the halo star itself, on a neighbour, or undetermined;
- **whether it is real**: consistent eclipses, not tied to data gaps or a period pile-up;
- **its true period**: an EB with unequal eclipses found at P (odd/even depths differ)
  really has period 2P; one with a secondary eclipse at phase 0.5 has period P.

An EB on a halo star that no catalogue lists is a new halo EB: interesting because halo
binaries probe how old, metal-poor (and here partly accreted) stars form in pairs, and
detached ones yield model-independent masses and radii of such stars.

Writes jobs/<search_job>/notable.parquet and the generated docs/notable.md.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config


def _tests(report):
    return {t["test"]: t for t in (report or {}).get("tests", [])}


def location(t, z, a=None):
    """'target', 'neighbour' or 'undetermined', and why (pixel/aperture/centroid tests, ZTF
    and ATLAS)."""
    pix, ap, cen = t.get("pixels", {}), t.get("aperture", {}), t.get("centroid", {})
    zv = (z or {}).get("verdict")
    av = (a or {}).get("verdict")
    off = [n for n, x in (("pixels", pix), ("aperture", ap), ("centroid", cen)) if x.get("verdict") == "fail"]
    if zv == "fail":
        off.append("ztf")
    if av == "fail":
        off.append("atlas")
    if off:
        return "neighbour", "+".join(off)
    on = []
    if pix.get("verdict") == "pass":
        on.append("pixels")
    if zv == "pass":
        on.append("ztf")
    if av == "pass":
        on.append("atlas")
    if on:
        return "target", "+".join(on)
    return "undetermined", ""


CONTACT_DUTY = 0.08    # eclipse duration / period above this: contact or ellipsoidal (EW-like)


def eb_consistent(report, duty=0.0):
    """(consistent, note) for an eclipsing-binary signal.

    The planet-oriented events test calls alternating eclipse depths "inconsistent"; for an
    EB found at half its period (primary and secondary alternating) that is expected. Here
    the eclipses are judged separately within odd and even epochs, and the signal must
    survive without the eclipses next to data gaps (clean-eclipse SNR >= 5)."""
    t = _tests(report)
    ev = t.get("events", {})
    if (ev.get("snr_clean") is not None and ev["snr_clean"] < 5) or "data gaps" in (ev.get("reason") or ""):
        return False, ev.get("reason", "")
    events = (report or {}).get("events", [])
    if duty > CONTACT_DUTY:
        # Contact/ellipsoidal binaries vary continuously: a box "eclipse depth" against a
        # local baseline on the slopes is not meaningful, so only the halves test applies.
        events = []
    worst = 0.0
    for parity in (0, 1):
        g = [e for e in events if e["epoch"] % 2 == parity and e["err"] > 0]
        if len(g) < 2:
            continue
        d = np.array([e["depth"] for e in g])
        w = 1 / np.array([e["err"] for e in g]) ** 2
        mean = np.sum(w * d) / w.sum()
        excess = np.sum(w * (d - mean) ** 2) / w.sum() - len(d) / w.sum()
        frac = np.sqrt(max(excess, 0)) / abs(mean) if mean else np.inf
        worst = max(worst, frac)
    if worst > 0.5:
        return False, f"eclipse depths scatter by {100 * worst:.0f}% even within odd/even eclipses"
    if t.get("halves", {}).get("verdict") == "fail":
        return False, t["halves"].get("reason", "")
    return True, ""


def true_period(row):
    """(period, note) from the search's odd/even and secondary measurements."""
    P = row["period"]
    oe = row.get("odd_even_sigma")
    do, de = row.get("depth_odd"), row.get("depth_even")
    if oe is not None and np.isfinite(oe) and oe > 3 and do and de and abs(do - de) > 0.1 * max(abs(do), abs(de)):
        return 2 * P, f"unequal alternate eclipses ({1e3 * do:.1f} vs {1e3 * de:.1f} ppt): true period 2P"
    sec = row.get("sec_snr")
    if sec is not None and np.isfinite(sec) and sec > 3:
        return P, f"secondary eclipse at phase 0.5 ({1e3 * (row.get('sec_depth') or 0):.1f} ppt)"
    return P, "single eclipse type seen: period P, or 2P with twin eclipses"


def build(coord, search_job="halo-search-v1", vet_job=None, log=print):
    from .gaia import all_targets
    from .jobs import fetch_results, job_results
    vet_job = vet_job or f"{search_job}-ebvet-v1"
    d = config.DATA_DIR / "jobs" / search_job
    rows = fetch_results(coord, vet_job)
    log(f"{vet_job}: {len(rows)} vetted signals")
    ztf = {}
    for name in ("ztf_ebs.json", "ztf_notable.json"):     # the full run, and priority checks of the notable ones
        zp = d / name
        if zp.exists():
            ztf.update(json.loads(zp.read_text()))
    ap = d / "atlas_notable.json"
    atl = json.loads(ap.read_text()) if ap.exists() else {}
    cols = ["object_id", "disposition", "flags", "period", "t0", "duration", "depth", "snr", "depth_odd", "depth_even",
            "odd_even_sigma", "sec_snr", "sec_depth", "ellip_snr", "ellip_amp", "n_events", "max_event_frac",
            "star_rad", "star_Teff", "star_Tmag", "star_population", "star_mh_gspspec", "star_alphafe_gspspec",
            "star_v_toomre", "star_ecc", "star_lz", "star_gse_kin", "star_retro_kin", "star_source_id"]
    full = job_results(search_job, columns=cols).drop_duplicates("object_id").set_index("object_id")
    kn = pd.read_parquet(d / "known.parquet").set_index("object_id")["status"]
    targets = all_targets(log=lambda *a: None).set_index("source_id")
    out = []
    for r in rows:
        tic = int(r["object_id"])
        rep = r["extra"]["report"]
        t = _tests(rep)
        z = ztf.get(str(tic))
        a = atl.get(str(tic))
        loc, how = location(t, z, a)
        s = full.loc[tic].to_dict() if tic in full.index else {}
        s["period"] = r["period"]
        P_true, pnote = true_period(s)
        real, real_note = eb_consistent(rep, r["duration"] / P_true if P_true else 0.0)
        sid = int(rep["source_id"]) if str(rep.get("source_id", "")).isdigit() else None
        tg = targets.loc[sid] if sid is not None and sid in targets.index else None
        dist = 1 / tg["parallax"] if tg is not None and tg["parallax"] > 0 else np.nan
        out.append({
            "tic": tic, "source_id": str(sid), "disposition": s.get("disposition"), "known": kn.get(tic),
            "location": loc, "location_evidence": how, "real": real,
            "real_note": real_note,
            "period": r["period"], "period_true": P_true, "period_note": pnote, "depth": r["depth"],
            "duration_h": r["duration"] * 24, "duty": r["duration"] / P_true, "snr": r["snr"],
            "eb_type": "contact/ellipsoidal" if r["duration"] / P_true > CONTACT_DUTY else "detached/semi-detached",
            "n_events": s.get("n_events"), "flags": s.get("flags"),
            "population": s.get("star_population"), "mh": s.get("star_mh_gspspec"), "alphafe": s.get("star_alphafe_gspspec"),
            "v_toomre": s.get("star_v_toomre"), "ecc": s.get("star_ecc"), "lz": s.get("star_lz"),
            "teff": s.get("star_Teff"), "rad": s.get("star_rad"), "tmag": s.get("star_Tmag"),
            "g": float(tg["phot_g_mean_mag"]) if tg is not None else np.nan, "dist_kpc": dist,
            "ra": float(tg["ra"]) if tg is not None else np.nan, "dec": float(tg["dec"]) if tg is not None else np.nan,
            "ruwe": t.get("gaia_rv", {}).get("ruwe"), "rv_variable": t.get("gaia_rv", {}).get("verdict") == "fail",
            "ztf": (z or {}).get("verdict"), "ztf_reason": (z or {}).get("reason"),
            "atlas": (a or {}).get("verdict"), "atlas_reason": (a or {}).get("reason"),
            "pixels": t.get("pixels", {}).get("verdict"), "pixels_reason": t.get("pixels", {}).get("reason"),
            "files": rep.get("files", []), "vet_job": vet_job,
        })
    df = pd.DataFrame(out)
    df.to_parquet(d / "notable.parquet")
    write_doc(df, search_job, vet_job)
    log(df.groupby(["disposition", "location", "real"]).size().to_string())
    return df


def _fmt(x, f):
    try:
        return format(float(x), f) if x is not None and np.isfinite(float(x)) else "–"
    except (TypeError, ValueError):
        return "–"


def write_doc(df, search_job, vet_job, out=None):
    from ..version import code_version
    L = [f"# Notable non-planet findings ({search_job})\n",
         f"Generated by `lmc halo notable` from `{vet_job}` and the ZTF check (code {code_version()}, "
         f"{time.strftime('%Y-%m-%d %H:%M %Z')}); do not edit by hand. Method: `src/lmc_transits/halo/notable.py`. "
         "Signals on neighbouring stars are in [byproducts.md](byproducts.md).\n"]
    ctrl = df[df["known"] == "known_eb"]
    ebs = df[(df["disposition"] == "likely_eb") & df["known"].isin(["new", "known_host"])]
    few = df[(df["disposition"] == "insufficient_events") & df["known"].isin(["new", "known_host"])]
    good = ebs[(ebs["location"] == "target") & ebs["real"]]
    L.append("## Summary\n")
    L.append(f"- **Controls:** {len(ctrl)} catalogued EBs on halo stars were vetted the same way: "
             f"{int((ctrl['location'] == 'target').sum())} placed on the target, {int((ctrl['location'] == 'neighbour').sum())} "
             f"on a neighbour, {int((ctrl['location'] == 'undetermined').sum())} undetermined.")
    L.append(f"- **Uncatalogued likely EBs on halo stars:** {len(ebs)} vetted. "
             f"{int((ebs['location'] == 'target').sum())} on the target, {int((ebs['location'] == 'neighbour').sum())} on a "
             f"neighbour, {int((ebs['location'] == 'undetermined').sum())} undetermined; {int((~ebs['real']).sum())} fail the "
             f"consistency tests (probably systematics). **{len(good)} new halo EBs** are on the target and consistent.")
    L.append(f"- **Few-transit events:** {len(few)} uncatalogued signals with fewer than 3 transits "
             f"({int(((few['location'] == 'target') & few['real']).sum())} on the target and consistent).\n")
    L.append("Location: *target* = the TESS difference image is centred on the halo star (pixels) and/or ZTF sees the "
             "eclipse on it (ztf); *neighbour* = the pixel, aperture, centroid or ZTF test puts it on another star. "
             "Period: the search's period P; *P (true)* is 2P when alternate eclipses differ.\n")
    L.append("## New eclipsing binaries on halo stars\n")
    L.append("Sorted by population (accreted first) and depth. [M/H] and [α/Fe] are Gaia GSP-Spec where usable. "
             "*Duty* = eclipse duration / period: large values mean close or contact binaries, small ones detached.\n")
    L.append("| TIC | Gaia DR3 | Pop. | [M/H] | G | d (kpc) | P (d) | P (true) | Depth | Duty | Type | Evidence | Period note | RUWE |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    order = {"accreted": 0, "unclassified": 1, "in_situ": 2}
    for r in good.assign(o=good["population"].map(order).fillna(3)).sort_values(["o", "depth"], ascending=[True, False]).to_dict("records"):
        L.append(f"| {r['tic']} | {r['source_id']} | {r['population']} | {_fmt(r['mh'], '.2f')} | {_fmt(r['g'], '.1f')} | "
                 f"{_fmt(r['dist_kpc'], '.2f')} | {r['period']:.5f} | {r['period_true']:.5f} | {100 * r['depth']:.1f}% | "
                 f"{_fmt(r['duty'], '.3f')} | {r['eb_type']} | {r['location_evidence']} | {r['period_note']} | {_fmt(r['ruwe'], '.2f')} |")
    L.append("\n## Few-transit events on halo stars\n")
    L.append("Fewer than 3 transits/eclipses in the data, so the period is uncertain (often a multiple of the true one). "
             "Long-period EBs, and potentially long-period transiting planets; each needs a look at its light curve.\n")
    L.append("| TIC | Gaia DR3 | Pop. | P (d) | Depth | Dur. (h) | Events | Location | Consistent | Notes |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for r in few.sort_values("depth").to_dict("records"):
        L.append(f"| {r['tic']} | {r['source_id']} | {r['population']} | {r['period']:.3f} | {100 * r['depth']:.2f}% | "
                 f"{_fmt(r['duration_h'], '.1f')} | {_fmt(r['n_events'], '.0f')} | {r['location']} ({r['location_evidence'] or '–'}) | "
                 f"{'yes' if r['real'] else 'no'} | {str(r['real_note'] or r['pixels_reason'] or '')[:120].replace('|', '/')} |")
    L.append("\n## Rejected: on a neighbour or inconsistent\n")
    rej = ebs[~((ebs["location"] == "target") & ebs["real"])]
    L.append(f"{len(rej)} signals; the neighbour sources among them are followed up in [byproducts.md](byproducts.md) "
             "when ZTF or the pixel test named a star. Counts by reason:\n")
    for k, n in rej.assign(why=np.where(rej["location"] == "neighbour", "on a neighbour (" + rej["location_evidence"] + ")",
                                        np.where(~rej["real"], "inconsistent eclipses", "location undetermined"))
                           )["why"].value_counts().items():
        L.append(f"- {n}: {k}")
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "notable.md"
    path.write_text("\n".join(L) + "\n")
    return path
