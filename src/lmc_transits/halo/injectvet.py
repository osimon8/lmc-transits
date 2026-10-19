"""Injection-recovery of the *vetting*: how many real planets would our tests throw away?

The calibration on known TOIs (halo/calibrate.py) answers this for the kinds of planets
already found by TESS (mostly deep, short-period). Here synthetic planets of chosen sizes
and periods are injected into random searched halo stars and vetted at the injected
ephemeris, exactly like a candidate. The transit is put everywhere a real on-target transit
would show (halo/vet.py: ``inject``):
- the light curves (limb-darkened model, multiplied in);
- all three QLP apertures equally (an on-target dip doesn't depend on the aperture);
- the TESScut pixel cubes, as the target's own PSF dimming.
Centroids are left untouched (an on-target dip doesn't move them). ZTF/ATLAS aren't
injected, so those tests are left out.

Any "fail" is a false rejection. ``report`` gives the rate per test and by planet size.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .. import config
from .calibrate import _finite_json
from .vet import transit_model

G_CGS = 6.674e-8


def draw_planet(rng, star, tmin, tmax):
    rstar = star.get("rad") if star.get("rad") and np.isfinite(star.get("rad")) else 1.0
    mstar = star.get("mass") if star.get("mass") and np.isfinite(star.get("mass")) else 1.0
    for _ in range(50):          # orbits closer than 2.5 stellar radii are not planets we'd look for
        P = float(np.exp(rng.uniform(np.log(1.0), np.log(min(15.0, max(1.5, (tmax - tmin) / 3))))))
        a = (G_CGS * mstar * 1.989e33 * (P * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3) / (rstar * 6.957e10)
        if a >= 2.5:
            break
    rp_rj = float(np.exp(rng.uniform(np.log(0.4), np.log(1.5))))
    p = rp_rj / 9.731 / rstar
    b = float(rng.uniform(0, 0.8))
    t0 = tmin + float(rng.uniform(0, P))
    x = np.sqrt(max((1 + p) ** 2 - b * b, 1e-4)) / a
    dur = P / np.pi * np.arcsin(min(x, 1.0))
    tt = np.linspace(t0 - dur, t0 + dur, 401)
    depth = float(1 - transit_model(tt, t0, P, p, a, b).min())
    return {"period": P, "t0_btjd": t0, "p": p, "a": float(a), "b": b, "rp_rjup": rp_rj, "duration": dur, "depth": depth}


def payloads(n=300, inventory_job="halo-inventory-v2", seed=11, log=print, kind="planet"):
    """kind "planet": a planet on the target. kind "neb": the same light-curve dip, but the
    light in the pixel cubes is lost by a Gaia neighbour 25-150" away (a nearby eclipsing
    binary), bright enough that its own eclipse stays below 60%."""
    from . import known
    from .gaia import all_targets
    from .jobs import search_targets
    rng = np.random.default_rng(seed)
    m = search_targets(inventory_job).drop_duplicates("tic")
    m = m.iloc[rng.permutation(len(m))[:n]]
    targets = all_targets(log=lambda *a: None).set_index("source_id")
    sids = m["source_id"].astype("int64").values
    nb = known.gaia_neighbours(sids, targets.loc[sids, "ra"].values, targets.loc[sids, "dec"].values, 160.0, log=log)
    info = known.gaia_star_info(sids, log=log)
    src = info[info["item"] == "source"].drop_duplicates("sid").set_index("sid")
    flame = known.gaia_flame(sids, log=log).drop_duplicates("sid").set_index("sid")
    src = src.join(flame, how="outer", rsuffix="_ap")
    out = []
    for r in m.to_dict("records"):
        sid = int(r["source_id"])
        t = targets.loc[sid]
        sectors = json.loads(r["sectors"])
        star = {"tic": int(r["tic"]), "source_id": str(sid), "sectors": sectors, "population": r.get("population")}
        for k in ("rad", "mass", "contratio", "Tmag", "Teff"):
            v = r.get(k)
            if v is not None and pd.notna(v):
                star[k] = float(v)
        gaia = {"ra": float(t["ra"]), "dec": float(t["dec"]), "pmra": float(t["pmra"]), "pmdec": float(t["pmdec"]),
                "g": float(t["phot_g_mean_mag"])}
        if sid in src.index:
            for k, v in src.loc[sid].items():
                v = v.item() if isinstance(v, np.generic) else v
                if k != "item" and v is not None and not (isinstance(v, float) and not np.isfinite(v)):
                    gaia[k] = v
        near = nb[nb["sid"].astype("int64") == sid].sort_values("sep")
        neighbours = [{"source_id": str(int(x["source_id"])), "ra": float(x["ra"]), "dec": float(x["dec"]),
                       "pmra": x["pmra"], "pmdec": x["pmdec"], "g": x["g"], "sep": float(x["sep"])} for x in near.to_dict("records")]
        # data span (BTJD) from the sector numbers: ~27.4 d per sector from sector 1 at BTJD ~1325
        secs = sorted(int(s["sector"]) for s in sectors)
        tmin = 1325.3 + 27.4 * (secs[0] - 1)
        tmax = 1325.3 + 27.4 * secs[-1]
        inj = draw_planet(rng, star, tmin, tmax)
        if kind == "neb":
            hosts = [x for x in neighbours if 25 <= x["sep"] <= 150 and x["g"] is not None and np.isfinite(x["g"])
                     and inj["depth"] * 10 ** (-0.4 * (gaia["g"] - x["g"])) < 0.6]
            if not hosts:
                continue
            h = hosts[int(rng.integers(len(hosts)))]
            inj["host"] = {k: (None if isinstance(h[k], float) and not np.isfinite(h[k]) else h[k])
                           for k in ("source_id", "ra", "dec", "pmra", "pmdec", "g", "sep")}
            inj["kind"] = "neb"
        cand = {"period": inj["period"], "t0_btjd": inj["t0_btjd"], "duration": inj["duration"], "depth": inj["depth"],
                "snr": None, "known_status": "injected" if kind == "planet" else "injected_neb", "inject": inj}
        out.append(_finite_json({"star": star, "cand": cand, "gaia": gaia, "neighbours": neighbours, "inject": inj}))
    return out


def submit(coord, job_id="inject-vet-v1", n=300, seed=11, log=print, kind="planet"):
    pl = payloads(n, seed=seed, log=log, kind=kind)
    r = coord.submit(job_id, "tess_vet", pl, description="injection-recovery of the vetting: synthetic planets on halo stars",
                     config={"cutout_size": 15, "max_pixel_sectors": 4}, priority=3, max_attempts=4)
    log(f"{job_id}: {r['submitted']} injected planets ({r['added']} new)")
    return r


DETECTABLE_SNR = 7.0


def report(coord, job_id="inject-vet-v1", log=print):
    """False-rejection rate of each test on injected (real, on-target) planets."""
    from .jobs import REJECT_ORDER, fetch_results
    from .vet import combine, reapply
    rows = fetch_results(coord, job_id)
    out = []
    for r in rows:
        rep = r["extra"]["report"]
        tests = reapply([t for t in rep["tests"] if t["test"] not in ("ztf", "atlas", "null")])
        inj = rep["cand"].get("inject") or {}
        ev = next((t for t in tests if t["test"] == "events"), {})
        out.append({"tic": int(r["object_id"]), "verdict": combine(tests), "rp_rjup": inj.get("rp_rjup"),
                    "snr": ev.get("snr_events"),
                    "period": inj.get("period"), "depth": inj.get("depth"), **{t["test"]: t["verdict"] for t in tests},
                    "first_fail": next((t for t in REJECT_ORDER if any(x["test"] == t and x["verdict"] == "fail" for x in tests)), None)})
    df = pd.DataFrame(out)
    d = config.DATA_DIR / "jobs" / job_id
    d.mkdir(parents=True, exist_ok=True)
    df.to_parquet(d / "injection_vetting.parquet")
    if len(df):
        # Injections are vetted at their true ephemeris whether or not the search could find
        # them; below the search threshold failing is correct, so the rate that matters is on
        # the detectable ones (v6: 48% overall but 21% at SNR >= 7).
        det = df[pd.to_numeric(df["snr"], errors="coerce") >= DETECTABLE_SNR]
        for name, d in ((f"detectable (SNR >= {DETECTABLE_SNR:g})", det), ("all", df)):
            log(f"{len(d)} injected planets, {name}: fail {(d.verdict == 'fail').mean():.0%}, "
                f"warn {(d.verdict == 'warn').mean():.0%}, pass {(d.verdict == 'pass').mean():.0%}; "
                "first failed test: " + str(d["first_fail"].value_counts().to_dict()))
    return df


def report_neb(coord, job_id="inject-neb-v1", log=print):
    """How well the pixel-level tests catch injected nearby eclipsing binaries, and whether
    they name the right star."""
    from .jobs import fetch_results
    rows = []
    for r in fetch_results(coord, job_id):
        rep = r["extra"]["report"]
        host = (rep["cand"].get("inject") or {}).get("host") or {}
        t = {x["test"]: x for x in rep["tests"]}
        px, db = t.get("pixels", {}), t.get("deblend", {})
        named_px = str(px.get("best_source")) == str(host.get("source_id"))
        cul = (db.get("culprits") or [{}])[0] if db.get("culprits") else {}
        named_db = str(cul.get("source_id")) == str(host.get("source_id"))
        rows.append({"tic": int(r["object_id"]), "sep": host.get("sep"), "host_g": host.get("g"), "depth": rep["cand"]["depth"],
                     "pixels": px.get("verdict"), "deblend": db.get("verdict"), "overall": rep["verdict"],
                     "pixels_named": named_px, "deblend_named": named_db})
    df = pd.DataFrame(rows)
    if df.empty:
        log("no results yet")
        return df
    caught = df["overall"] == "fail"
    log(f"{len(df)} injected NEBs: rejected overall {caught.mean():.0%}; pixels fail {(df.pixels == 'fail').mean():.0%} "
        f"(right star {df.pixels_named.mean():.0%}); deblend fail {(df.deblend == 'fail').mean():.0%} "
        f"(right star {df.deblend_named.mean():.0%}); either {((df.pixels == 'fail') | (df.deblend == 'fail')).mean():.0%}")
    df["sep_bin"] = pd.cut(df["sep"], [25, 42, 63, 105, 150])
    log(df.groupby("sep_bin", observed=False)[["overall"]].agg(lambda s: (s == "fail").mean()).to_string())
    d = config.DATA_DIR / "jobs" / job_id
    d.mkdir(parents=True, exist_ok=True)
    df.drop(columns="sep_bin").to_parquet(d / "neb_injection.parquet")
    return df
