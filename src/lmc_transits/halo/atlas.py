"""Ground-based neighbour check with ATLAS forced photometry, for stars ZTF can't see.

ATLAS (Tonry et al. 2018) images the whole sky every night or two with 1.86" pixels:
from Hawaii since 2015, and from Chile and South Africa since about 2022. Its forced
photometry server (https://fallingstar-data.com/forcedphot, Shingles et al. 2021) measures
the flux at any position on every exposure. Requests go through a public queue shared with
other users (1,577 jobs and 16 busy runners on 2026-10-18; a request took 15 minutes to
hours), so at most 2 of ours are on the server at a time, only the positions that matter are
requested, and every result is cached.

Photometry is on the *reduced* images (``use_reduced``), not the server's default
difference images. Halo stars move fast (up to ~1"/yr here), so on a difference image the
star sits somewhere else than on the reference image and leaves an epoch-dependent residual:
for TOI-6342.01's host that gave +-2,400 microjansky of scatter where the errors were a few.
On reduced images the flux is measured at the proper-motion-corrected position each
night; neighbours closer than a few arcseconds are blended in but constant. The light curve
is normalised per filter and camera unit, put in the ZTF layout, and judged by exactly the
same rules as the ZTF check (halo/ground.py: ground_test).

Needs an API token in ~/.config/lmc-transits/atlas-token (from the server's API token
page after registering); docs/vetting.md.
"""

from __future__ import annotations

import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config

BASE = "https://fallingstar-data.com/forcedphot"
TOKEN_FILE = Path.home() / ".config" / "lmc-transits" / "atlas-token"
CACHE = config.DATA_DIR / "catalogs" / "atlas_lc"
SOUTH_START_MJD = 59500.0      # ATLAS's southern units started observing around late 2021


def _headers():
    return {"Authorization": f"Token {TOKEN_FILE.read_text().strip()}", "Accept": "application/json"}


def _key(ra, dec):
    return f"{ra:.5f}_{dec:+.5f}"


def cached(ra, dec):
    p = CACHE / f"{_key(ra, dec)}_red.txt"
    return p if p.exists() else None


def fetch_raw(ra, dec, pmra=None, pmdec=None, mjd_min=57000.0, log=print, poll=20):
    """Queue one forced-photometry request, wait for it, cache and return the raw text."""
    import httpx
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"{_key(ra, dec)}_red.txt"
    if p.exists():
        return p.read_text()
    data = {"ra": ra, "dec": dec, "mjd_min": mjd_min, "use_reduced": True, "send_email": False}
    if pmra is not None and pmdec is not None and np.isfinite(pmra) and np.isfinite(pmdec):
        data.update(radec_epoch_year=2016.0, propermotion_ra=float(pmra), propermotion_dec=float(pmdec))
    H = _headers()
    while True:
        r = httpx.post(f"{BASE}/queue/", headers=H, data=data, timeout=120)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 30)))
            continue
        r.raise_for_status()
        url = r.json()["url"]
        break
    while True:
        r = httpx.get(url, headers=H, timeout=120)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 30)))
            continue
        r.raise_for_status()
        s = r.json()
        if s.get("finishtimestamp"):
            break
        time.sleep(poll)
    if s.get("error_msg"):
        httpx.delete(url, headers=H, timeout=60)
        raise RuntimeError(f"ATLAS: {s['error_msg']}")
    txt = httpx.get(s["result_url"], headers=H, timeout=300).text
    tmp = p.with_suffix(".part")
    tmp.write_text(txt)
    tmp.replace(p)
    httpx.delete(url, headers=H, timeout=60)
    return txt


def to_ztf_layout(txt, g_mag=None):
    """ATLAS reduced-image photometry -> the ZTF light-curve layout (oid, mjd, mag, catflags,
    filtercode) that halo/ground.py measures. One "oid" per filter and camera unit, each
    normalised to its median flux."""
    if not txt or not txt.strip():
        return pd.DataFrame(columns=["oid", "mjd", "mag", "catflags", "filtercode"])
    df = pd.read_csv(io.StringIO(txt.replace("###", "")), sep=r"\s+")
    if not len(df):
        return pd.DataFrame(columns=["oid", "mjd", "mag", "catflags", "filtercode"])
    oid = df["F"].astype(str) + "_" + df["Obs"].astype(str).str[:3]
    flux = df["uJy"].astype(float)
    # Poor exposures (clouds, moon, saturation) are dropped by error, flags and 5-sigma depth.
    mag_star = -2.5 * np.log10(flux.clip(lower=1.0) / 3631e6)
    good = (df["err"] == 0) & (flux > 0) & (df["duJy"] > 0) & (df["duJy"] < 0.1 * flux) & (df["mag5sig"] > mag_star + 1.5)
    # Outliers per filter/unit: ATLAS has occasional absurd fluxes (cosmic rays, satellite
    # trails, bad frames). Clip brightenings beyond 5 robust sigma; keep dips down to half the
    # flux, so real eclipses survive.
    med = flux.where(good).groupby(oid).transform("median")
    rel = flux / med
    mad = (rel - 1).abs().where(good).groupby(oid).transform("median") * 1.4826
    good &= (rel < 1 + 5 * mad.clip(lower=0.005)) & (rel > 0.5)
    return pd.DataFrame({"oid": oid, "mjd": df["MJD"], "mag": mag_star,
                         "catflags": np.where(good, 0, 1), "filtercode": "a" + df["F"].astype(str)})


def lightcurve(ra, dec, star=None, fetch=True):
    """ZTF-layout light curve at a Gaia (2016.0) position, moved along the proper motion in
    ``star`` (or the target's, passed by the caller). Uses the cache; queues a request only
    if ``fetch``."""
    pmra = (star or {}).get("pmra")
    pmdec = (star or {}).get("pmdec")
    p = cached(ra, dec)
    if p is None and not fetch:
        return pd.DataFrame(columns=["oid", "mjd", "mag", "catflags", "filtercode"])
    txt = p.read_text() if p is not None else fetch_raw(ra, dec, pmra, pmdec)
    return to_ztf_layout(txt)


def atlas_check(tics, search_job="halo-search-v1", out_name="atlas.json", dispositions=("candidate",),
                parallel=2, max_neighbours=4, n_comparisons=2, log=print, vet_job=None):
    """The ATLAS neighbour check for chosen TICs (e.g. southern shortlist and halo EBs).
    Queues every needed position (target, neighbours within 30" that could fake the signal,
    2 comparison stars) a few at a time, then judges each TIC with halo/ground.py's rules.
    Writes jobs/<search_job>/<out_name>; resumable (light curves are cached)."""
    from .gaia import all_targets
    from .ground import SELECTION, capable_neighbours, ground_test, named_sources
    from .jobs import job_results
    d = config.DATA_DIR / "jobs" / search_job
    kn = pd.read_parquet(d / "known.parquet")
    kn = kn[kn["disposition"].isin(dispositions) & kn["object_id"].isin(set(tics))]
    eph = job_results(search_job, columns=["object_id", "period", "t0", "duration", "depth"]).drop_duplicates("object_id")
    c = kn[["object_id", "source_id"]].merge(eph, on="object_id")
    targets = all_targets(log=lambda *a: None).set_index("source_id")
    nb = pd.read_parquet(config.DATA_DIR / "catalogs" / "near_gaia_all_r160.parquet")
    named = named_sources(vet_job)
    plans = []
    for r in c.to_dict("records"):
        sid = int(r["source_id"])
        t = targets.loc[sid]
        g = float(t["phot_g_mean_mag"])
        me = {"ra": float(t["ra"]), "dec": float(t["dec"]), "pmra": float(t["pmra"]), "pmdec": float(t["pmdec"])}
        near = capable_neighbours(nb, sid, g, float(r["depth"]), named.get(int(r["object_id"]), ()), max_n=max_neighbours)
        comp = nb[(nb["sid"] == sid) & (nb["sep"] > 60) & ((nb["g"] - g).abs() < 1.5)].sort_values("sep").head(n_comparisons)
        neigh = [{"source_id": str(int(n["source_id"])), "ra": float(n["ra"]), "dec": float(n["dec"]),
                  "pmra": n["pmra"], "pmdec": n["pmdec"], "g": float(n["g"]), "sep": float(n["sep"])}
                 for n in near.to_dict("records") if pd.notna(n["g"])]
        comps = [(float(n["ra"]), float(n["dec"]), {"pmra": n["pmra"], "pmdec": n["pmdec"]}) for n in comp.to_dict("records")]
        plans.append((r, me, g, neigh, comps))
    jobs = []
    for r, me, g, neigh, comps in plans:
        jobs.append((me["ra"], me["dec"], me))
        jobs += [(n["ra"], n["dec"], n) for n in neigh]
        jobs += [(a, b, s) for a, b, s in comps]
    todo = [j for j in jobs if cached(j[0], j[1]) is None]
    log(f"ATLAS: {len(plans)} targets, {len(jobs)} positions, {len(todo)} to request ({parallel} at a time, ~15-20 min each)")

    def one(j):
        try:
            fetch_raw(j[0], j[1], j[2].get("pmra"), j[2].get("pmdec"), log=log)
            return True
        except Exception as e:
            log(f"  ATLAS request at {j[0]:.5f} {j[1]:+.5f} failed: {e}")
            return False
    done = 0
    with ThreadPoolExecutor(parallel) as ex:
        for ok in ex.map(one, todo):
            done += 1
            if done % 5 == 0:
                log(f"  {done}/{len(todo)} requests done")
    path = d / out_name
    res = json.loads(path.read_text()) if path.exists() else {}
    for r, me, g, neigh, comps in plans:
        fetch = (lambda ra, dec, star, me=me: lightcurve(ra, dec, star if star is not None else me, fetch=False))
        v = ground_test("atlas", "ATLAS", fetch, (me["ra"], me["dec"]), neigh, float(r["period"]), float(r["t0"]),
                        float(r["duration"]), float(r["depth"]), g, comps)
        v["selection"] = SELECTION
        res[str(int(r["object_id"]))] = v
        log(f"  TIC {int(r['object_id'])}: {v['verdict']}: {v['reason'][:140]}")
    path.write_text(json.dumps(res, default=lambda o: None))
    return res
