"""Ground-based check of TESS candidates with ZTF: is the dip on the target or a neighbour?

TESS pixels are 21"; ZTF's are 1" with ~2" seeing, and ZTF has observed the sky north of
dec ~ -30 every few nights since 2018. That makes its public light curves (IRSA, one per
star and band) a free version of the ground-based photometry TFOP uses to clear
neighbours: fold the target's and each nearby star's ZTF light curve at our ephemeris
and see which one dips.

Precision: ~1% per point at r ~ 14-17, so a 1% transit needs tens of in-transit points
to show (a few hundred nights of data at P ~ 3 d), while an eclipsing neighbour that has
to dip by several percent to mimic it shows clearly. The test is therefore much better at
convicting a neighbour than at confirming the target. Stars brighter than r ~ 12.5
saturate (flagged points are dropped).

Systematics: ZTF has frame-level errors (a bad zero point dims every star in an exposure
together). Each light curve is divided by the per-exposure median of comparison stars of
similar brightness 60-160" away, so a dip has to belong to one star, not the frame.

Ephemeris: verdicts use the fold at the TESS ephemeris only (one trial per star, so no
look-elsewhere penalty). A refined fold (small grid in period and phase, for when the
TESS period is extrapolated over years) is recorded for information but not trusted: on
noisy, correlated data the grid finds spurious dips.

Verdicts compare depths: a neighbour only counts if it dips by roughly what it would need
to (0.3-3x) to make the TESS signal, and the target only "shows" the dip if the depth is
0.4-2.5x the TESS depth (it can be deeper than in TESS, where neighbours dilute it).
"""

from __future__ import annotations

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config
from .vet import _verdict

ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
ZTF_DEC_MIN = -31.0
CACHE = config.DATA_DIR / "catalogs" / "ztf_lc"
MATCH_ARCSEC = 1.5
# Neighbour selection version: results cached under an older one are recomputed.
# 1: the 6 brightest stars within 30" and G < G_target + 5. That skipped the culprits of two
#    halo-search-v2 shortlist candidates (a G=19.1 EB 17" from TIC 324339522, 7th by
#    brightness; a G=17.2 eclipser 21" from G=12.0 TIC 307245268, 5.2 mag fainter).
# 2: capable_neighbours(): every star able to make the dip, nearest first, plus the stars the
#    pixel and deblend tests named.
SELECTION = 2


def capable_neighbours(nb, sid, g, depth, named=(), max_n=10, radius=30.0):
    """Rows of the neighbour table (near_gaia_all_r160) for target ``sid`` worth a ground
    light curve: within ``radius`` and bright enough to make a ``depth`` dip by eclipsing
    completely (needed depth <= 1), nearest first; plus any star in ``named`` (the pixel test's
    best-fitting source, deblend culprits) wherever it is in the table."""
    m = nb[(nb["sid"] == sid) & nb["g"].notna()]
    fr = 10 ** (-0.4 * (m["g"] - g))
    needed = depth * (1 + fr) / fr
    near = m[(m["sep"] < radius) & (needed <= 1.0)].sort_values("sep").head(max_n)
    named = {str(x) for x in named}
    picked = m[m["source_id"].map(lambda x: str(int(x))).isin(named)]
    return pd.concat([picked, near]).drop_duplicates("source_id")


def named_sources(vet_job):
    """{tic: {source_id, ...}}: stars the deep vetting blamed (pixel test's best-fitting
    source when it isn't the target, deblend culprits)."""
    from .jobs import job_results
    out = {}
    if not vet_job:
        return out
    for x in job_results(vet_job, columns=["object_id", "report"]).to_dict("records"):
        rep = json.loads(x["report"]) if isinstance(x["report"], str) else x["report"]
        s = set()
        for t in rep.get("tests", []):
            if t["test"] == "pixels" and t.get("best_source") and not t.get("best_is_target"):
                s.add(str(t["best_source"]))
            if t["test"] == "deblend":
                s |= {str(c["source_id"]) for c in t.get("culprits") or []}
        if s:
            out[int(x["object_id"])] = s
    return out


def ztf_lightcurve(ra, dec, refresh=False):
    """All ZTF light-curve points within 1.5" of a position (cached per position)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"{ra:.5f}_{dec:+.5f}.parquet"
    if p.exists() and not refresh:
        return pd.read_parquet(p)
    import httpx
    for attempt in range(4):
        try:
            r = httpx.get(ZTF_URL, params={"POS": f"CIRCLE {ra} {dec} {MATCH_ARCSEC / 3600}", "FORMAT": "csv",
                                           "BAD_CATFLAGS_MASK": 32768}, timeout=300)
            r.raise_for_status()
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(5 * 2 ** attempt)
    df = pd.read_csv(io.StringIO(r.text)) if r.text.strip() else pd.DataFrame()
    keep = [c for c in ("oid", "mjd", "mag", "magerr", "catflags", "filtercode") if c in df]
    df = df[keep] if len(df) else pd.DataFrame(columns=["oid", "mjd", "mag", "magerr", "catflags", "filtercode"])
    df.to_parquet(p)
    return df


def _prepare(df, common=None):
    """Relative flux per ZTF object (each oid is one field/CCD/band; normalise separately),
    divided by the comparison stars' per-exposure common mode when given."""
    df = df[(df["catflags"] == 0) & np.isfinite(df["mag"])]
    n = df.groupby("oid")["mag"].transform("size")
    df = df[n >= 50]
    if not len(df):
        return None
    f = 10 ** (-0.4 * (df["mag"] - df.groupby("oid")["mag"].transform("median")))
    df = df.assign(f=f.values, key=list(zip(df["filtercode"], np.round(df["mjd"].values, 5))))
    if common is not None and len(common):
        cm = df["key"].map(common)
        df = df.assign(f=df["f"] / cm.fillna(1.0).values, corrected=cm.notna().values)
    # Robust per-oid scatter, used as each point's error (ZTF's magerr underestimates red noise).
    s = (df["f"] - 1).abs().groupby(df["oid"]).transform("median") * 1.4826
    return df.assign(s=np.maximum(s.values, 1e-4))


def common_mode(dfs):
    """Per-exposure median relative flux of comparison-star light curves:
    {(filtercode, mjd): factor}, from exposures where at least 2 of them were measured."""
    parts = []
    for df in dfs:
        d = _prepare(df) if df is not None and len(df) else None
        if d is not None:
            parts.append(d[["key", "f"]])
    if not parts:
        return {}
    a = pd.concat(parts)
    g = a.groupby("key")["f"]
    m = g.median()[g.size() >= 2]
    return m.to_dict()


def _depth(t, y, s, P, t0, dur):
    x = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    inn = np.abs(x) < 0.35 * dur
    out = np.abs(x) > 1.0 * dur
    if inn.sum() < 3 or out.sum() < 20:
        return np.nan, np.nan, int(inn.sum())
    w = 1 / s**2
    d = np.sum(w[out] * y[out]) / w[out].sum() - np.sum(w[inn] * y[inn]) / w[inn].sum()
    e = np.sqrt(1 / w[inn].sum() + 1 / w[out].sum())
    return float(d), float(e), int(inn.sum())


def measure(df, P, t0_mjd, dur, refine=True, common=None):
    """Depth (+-err) of a dip at the ephemeris in one star's ZTF light curve, at the TESS
    ephemeris and refined. Returns a dict."""
    d = _prepare(df, common) if df is not None and len(df) else None
    if d is None:
        return {"n_points": 0}
    t, y, s = d["mjd"].values, d["f"].values, d["s"].values
    out = {"n_points": int(len(t)), "frac_corrected": float(d["corrected"].mean()) if "corrected" in d else 0.0, "mag_r": float(df.loc[df["filtercode"] == "zr", "mag"].median()) if (df["filtercode"] == "zr").any() else None}
    dep, err, n = _depth(t, y, s, P, t0_mjd, dur)
    out.update(depth=dep, err=err, n_in=n, snr=dep / err if err and np.isfinite(err) else np.nan)
    if refine:
        best = (-np.inf, P, 0.0, np.nan, np.nan, 0)
        for Pk in P * (1 + np.linspace(-4e-4, 4e-4, 401)):
            for dt in np.linspace(-0.15, 0.15, 31):
                dd, ee, nn = _depth(t, y, s, Pk, t0_mjd + dt, dur)
                if np.isfinite(dd) and dd / ee > best[0]:
                    best = (dd / ee, Pk, dt, dd, ee, nn)
        out.update(snr_refined=float(best[0]), period_refined=float(best[1]), t0_shift_d=float(best[2]),
                   depth_refined=float(best[3]), err_refined=float(best[4]), n_in_refined=int(best[5]))
    for b in ("zg", "zr"):
        m = d["filtercode"].values == b
        if m.sum() > 50:
            Pk = out.get("period_refined", P)
            dd, ee, nn = _depth(t[m], y[m], s[m], Pk, t0_mjd + out.get("t0_shift_d", 0.0), dur)
            out[f"depth_{b}"], out[f"err_{b}"] = dd, ee
    return out


def detected(m):
    """A dip at the TESS ephemeris: SNR >= 5 from at least 5 in-transit points."""
    snr = m.get("snr")      # None once stored as JSON
    return snr is not None and np.isfinite(snr) and snr >= 5 and (m.get("n_in") or 0) >= 5


def ztf_test(target, neighbours, P, t0_mjd, dur, depth_tess, g_target, comparisons=()):
    """target: (ra, dec) at the ZTF epoch; neighbours: [{source_id, ra, dec, g, sep}] within
    30" that are bright enough to matter; comparisons: [(ra, dec)] of comparison stars for
    the common-mode correction. Returns a verdict dict with per-star measurements."""
    if target[1] < ZTF_DEC_MIN:
        return _verdict("ztf", "n/a", "south of ZTF's sky (dec < -31)")
    return ground_test("ztf", "ZTF", lambda ra, dec, star=None: ztf_lightcurve(ra, dec), target, neighbours, P, t0_mjd,
                       dur, depth_tess, g_target, comparisons)


def ground_test(name, label, fetch, target, neighbours, P, t0_mjd, dur, depth_tess, g_target, comparisons=()):
    """The neighbour check with any ground-based survey: ``fetch(ra, dec, star)`` returns a
    light curve in the ZTF layout (oid, mjd, mag, catflags, filtercode). ``star`` is the
    neighbour/comparison dict (or None for the target), for fetchers that need more than a
    position (e.g. proper motions)."""
    ra, dec = target
    common = common_mode([fetch(c[0], c[1], c[2] if len(c) > 2 else None) for c in comparisons])
    mt = measure(fetch(ra, dec, None), P, t0_mjd, dur, common=common)
    stars = [{"source_id": "target", "sep": 0.0, "g": g_target, **mt}]
    for n in neighbours:
        m = measure(fetch(n["ra"], n["dec"], n), P, t0_mjd, dur, common=common)
        # Eclipse depth this neighbour would need to produce the TESS dip, ignoring PSF
        # weighting (an underestimate for distant neighbours).
        fr = 10 ** (-0.4 * (n["g"] - g_target))
        stars.append({"source_id": str(n["source_id"]), "sep": float(n["sep"]), "g": float(n["g"]),
                      "needed_depth": float(depth_tess * (1 + fr) / fr), **m})
    nums = {"n_comparison_exposures": len(common),
            "stars": [{k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in s.items()} for s in stars]}
    hits = [s for s in stars[1:] if s.get("n_points") and detected(s) and 0.3 <= s["depth"] / s["needed_depth"] <= 3]
    if mt.get("n_points", 0) == 0:
        if hits:        # a neighbour eclipsing at the ephemeris by the right depth convicts on its own
            h = max(hits, key=lambda s: s["snr"])
            return _verdict(name, "fail", f"{label} sees the dip on Gaia DR3 {h['source_id']} ({h['sep']:.1f}\" away, G={h['g']:.1f}): "
                            f"{100 * h['depth']:.1f}% deep (SNR {h['snr']:.0f}; it would need ~{100 * h['needed_depth']:.0f}%); "
                            "no usable data for the target itself (saturated or not covered)", **nums)
        return _verdict(name, "n/a", f"no usable {label} data for the target (saturated or not covered)", **nums)
    on_target = detected(mt) and 0.4 <= mt["depth"] / depth_tess <= 2.5
    excluded = (mt.get("n_in", 0) >= 5 and np.isfinite(mt.get("err", np.nan))
                and mt["depth"] + 3 * mt["err"] < 0.4 * depth_tess)
    t_txt = f"target {100 * mt.get('depth', np.nan):+.2f}% +- {100 * mt.get('err', np.nan):.2f}% vs TESS {100 * depth_tess:.2f}%"
    if np.isfinite(mt.get("depth", np.nan)) and mt["depth"] < -3 * mt["err"]:
        # A significant *brightening* at the ephemeris: the photometry is not trustworthy
        # here (saturation, crowding, systematics), so neither a dip nor its absence counts.
        return _verdict(name, "n/a", f"{label} photometry of the target unreliable here (a {100 * -mt['depth']:.2f}% "
                        f"brightening at the ephemeris, {-mt['depth'] / mt['err']:.0f} sigma)", **nums)
    if hits and not on_target:
        h = max(hits, key=lambda s: s["snr"])
        return _verdict(name, "fail", f"{label} sees the dip on Gaia DR3 {h['source_id']} ({h['sep']:.1f}\" away, G={h['g']:.1f}): "
                        f"{100 * h['depth']:.1f}% deep (SNR {h['snr']:.0f}; it would need ~{100 * h['needed_depth']:.0f}%); {t_txt}", **nums)
    if excluded:
        return _verdict(name, "fail", f"{label} rules out the dip on the target ({t_txt}): it comes from another star", **nums)
    if on_target and not hits:
        return _verdict(name, "pass", f"{label} sees the dip on the target ({t_txt}, SNR {mt['snr']:.1f}) and on none of "
                        f"{len(stars) - 1} neighbours", **nums)
    if on_target and hits:
        return _verdict(name, "warn", f"{label} sees the dip on the target and on a neighbour ({t_txt})", **nums)
    if detected(mt):
        return _verdict(name, "warn", f"{label} sees a dip on the target at the ephemeris but of the wrong depth ({t_txt})", **nums)
    return _verdict(name, "n/a", f"{label} not sensitive enough to tell ({t_txt}); no neighbour dips", **nums)


def ztf_check(search_job="halo-search-v1", statuses=None, workers=6, log=print, dispositions=("candidate",), out_name="ztf.json",
              tics=None, vet_job=None):
    """Run the ZTF test for the search job's results with these dispositions (default the
    candidates), writing jobs/<search_job>/<out_name> (ztf.json is what vet_report reads)."""
    from concurrent.futures import ThreadPoolExecutor

    from .gaia import all_targets
    from .jobs import job_results
    from .search import BTJD_TO_MJD  # noqa: F401  (t0 in the job results is already MJD)
    d = config.DATA_DIR / "jobs" / search_job
    kn = pd.read_parquet(d / "known.parquet")
    kn = kn[kn["disposition"].isin(dispositions)]
    if statuses:
        kn = kn[kn["status"].isin(statuses)]
    full = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth"]).drop_duplicates("object_id")
    c = kn[["object_id", "source_id", "status"]].merge(full, on="object_id")
    if tics is not None:
        c = c[c["object_id"].isin(set(tics))]
    targets = all_targets(log=lambda *a: None).set_index("source_id")
    nb = pd.read_parquet(config.DATA_DIR / "catalogs" / "near_gaia_all_r160.parquet")
    path = d / out_name
    done = json.loads(path.read_text()) if path.exists() else {}
    named = named_sources(vet_job)

    def one(r):
        key = str(int(r["object_id"]))
        if key in done and done[key].get("selection") == SELECTION:
            return key, done[key]
        sid = int(r["source_id"])
        t = targets.loc[sid]
        # ZTF positions are ~2018-2025: move Gaia (2016.0) positions to 2021.5.
        dt = 5.5
        ra = t["ra"] + t["pmra"] * dt / 3.6e6 / np.cos(np.radians(t["dec"]))
        dec = t["dec"] + t["pmdec"] * dt / 3.6e6
        g = float(t["phot_g_mean_mag"])
        near = capable_neighbours(nb, sid, g, float(r["depth"]), named.get(int(r["object_id"]), ()))
        comp = nb[(nb["sid"] == sid) & (nb["sep"] > 60) & ((nb["g"] - g).abs() < 2)].sort_values("sep").head(6)
        comps = [(float(n["ra"]) + (n["pmra"] if pd.notna(n["pmra"]) else 0) * dt / 3.6e6 / np.cos(np.radians(n["dec"])),
                  float(n["dec"]) + (n["pmdec"] if pd.notna(n["pmdec"]) else 0) * dt / 3.6e6) for n in comp.to_dict("records")]
        neigh = [{"source_id": str(int(n["source_id"])), "ra": float(n["ra"]) + (n["pmra"] if pd.notna(n["pmra"]) else 0) * dt / 3.6e6 / np.cos(np.radians(n["dec"])),
                  "dec": float(n["dec"]) + (n["pmdec"] if pd.notna(n["pmdec"]) else 0) * dt / 3.6e6, "g": float(n["g"]), "sep": float(n["sep"])}
                 for n in near.to_dict("records") if pd.notna(n["g"])]
        try:
            v = ztf_test((float(ra), float(dec)), neigh, float(r["period"]), float(r["t0"]), float(r["duration"]), float(r["depth"]), g, comps)
            v["selection"] = SELECTION
        except Exception as e:      # not cached: retried on the next run
            log(f"  TIC {key}: {type(e).__name__}: {str(e)[:100]}")
            return key, None
        return key, v
    rows = c.to_dict("records")
    log(f"ZTF check of {len(rows)} candidates ({sum(str(int(r['object_id'])) in done for r in rows)} cached)…")
    with ThreadPoolExecutor(workers) as ex:
        for i, (k, v) in enumerate(ex.map(one, rows)):
            if v is not None:
                done[k] = v
            if (i + 1) % 25 == 0:
                path.write_text(json.dumps(done))
                log(f"  {i + 1}/{len(rows)}")
    path.write_text(json.dumps(done))
    counts = pd.Series([v["verdict"] for v in done.values()]).value_counts().to_dict()
    missing = len(rows) - sum(str(int(r["object_id"])) in done for r in rows)
    log(f"ZTF check: {counts}{f'; {missing} failed, re-run to retry' if missing else ''} -> {path}")
    return done
