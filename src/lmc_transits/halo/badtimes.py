"""A data-driven map of bad times: moments when many unrelated stars on the same TESS camera
dim together (scattered light, pointing jitter, momentum dumps, thermal events). Those dips
are systematics by construction; masking them before a search removes false alarms at the
source instead of rejecting them afterwards.

Input: every individual dip the single-transit search (`halo-single-v1`) found on every star
(`single_events`, including stars whose events were flagged as noise). Each event is
placed on its sector's camera with tess-point (Burke et al. 2020). Within a sector and camera,
a window of +-``half_width`` days is bad when at least ``min_stars`` distinct stars have a dip
in it and that is ``min_excess`` times more than the camera's average event rate predicts.

    lmc halo badtimes                 -> <data>/halo/bad_times.parquet + a summary
Applied by searches with TessSearchConfig.bad_times (search-v4 onwards): each star's payload
carries the bad windows of its own sectors and cameras.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .. import config

OUT = config.DATA_DIR / "halo" / "bad_times.parquet"
BTJD_MJD = 2457000.0 - 2400000.5


def cameras(ra, dec, sectors):
    """Camera of each (ra, dec, sector), via tess-point; -1 where the star is off-silicon."""
    from tess_stars2px import tess_stars2px_function_entry
    ra, dec, sectors = map(np.asarray, (ra, dec, sectors))
    ids = np.arange(len(ra))
    out = np.full(len(ra), -1)
    for s in np.unique(sectors):
        m = sectors == s
        res = tess_stars2px_function_entry(ids[m], ra[m], dec[m], trySector=int(s))
        got = {int(i): int(c) for i, sec, c in zip(res[0], res[3], res[4]) if int(sec) == int(s)}
        out[m] = [got.get(int(i), -1) for i in ids[m]]
    return out


def events(job="halo-single-v1", log=print):
    from .gaia import all_targets
    from .jobs import job_results
    r = job_results(job, columns=["tic", "single_events", "star_source_id"])
    pos = all_targets(log=lambda *a: None).set_index("source_id")[["ra", "dec"]]
    rows = []
    for x in r.to_dict("records"):
        evs = json.loads(x["single_events"]) if isinstance(x["single_events"], str) else x["single_events"]
        if not isinstance(evs, list):          # stars without dips store NaN
            continue
        sid = x["star_source_id"]
        if sid is None or int(sid) not in pos.index:
            continue
        ra, dec = pos.loc[int(sid)]
        for e in evs:
            rows.append({"tic": int(x["tic"]), "t_btjd": e["t"] - BTJD_MJD, "sector": int(str(e["sector"]).lstrip("s")),
                         "snr": e["snr"], "ra": ra, "dec": dec})
    ev = pd.DataFrame(rows)
    ev["camera"] = cameras(ev["ra"].values, ev["dec"].values, ev["sector"].values)
    log(f"{job}: {len(ev)} dips on {ev['tic'].nunique()} stars")
    return ev[ev["camera"] > 0]


def bad_windows(ev, half_width=0.25, min_stars=3, min_excess=5.0):
    out = []
    for (sec, cam), g in ev.groupby(["sector", "camera"]):
        g = g.sort_values("t_btjd")
        t, tic = g["t_btjd"].values, g["tic"].values
        span = max(t.max() - t.min(), 1.0)
        n_stars_cam = g["tic"].nunique()
        rate = len(g) / span                                   # events per day on this camera
        lo, hi = np.searchsorted(t, t - half_width), np.searchsorted(t, t + half_width)
        n = np.array([len(np.unique(tic[a:b])) for a, b in zip(lo, hi)])
        expect = rate * 2 * half_width
        bad = (n >= min_stars) & (n >= min_excess * max(expect, 0.2))
        if not bad.any():
            continue
        # merge overlapping windows
        starts, ends = t[bad] - half_width, t[bad] + half_width
        order = np.argsort(starts)
        cur = [starts[order[0]], ends[order[0]], n[bad][order[0]]]
        for s, e, k in zip(starts[order][1:], ends[order][1:], n[bad][order][1:]):
            if s <= cur[1]:
                cur[1], cur[2] = max(cur[1], e), max(cur[2], k)
            else:
                out.append((sec, cam, *cur, n_stars_cam, expect))
                cur = [s, e, k]
        out.append((sec, cam, *cur, n_stars_cam, expect))
    return pd.DataFrame(out, columns=["sector", "camera", "t_start", "t_end", "n_stars", "stars_on_camera", "expected"])


def build(job="halo-single-v1", log=print):
    ev = events(job, log=log)
    w = bad_windows(ev)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    w.to_parquet(OUT)
    if len(w):
        tot = (w["t_end"] - w["t_start"]).sum()
        log(f"{len(w)} bad windows on {w.groupby(['sector', 'camera']).ngroups} sector-cameras, {tot:.1f} days in all "
            f"(~{tot / max(w.groupby(['sector', 'camera']).ngroups, 1):.2f} d per sector-camera, of ~27) -> {OUT}")
        covered = ev.merge(w, on=["sector", "camera"])
        inside = covered[(covered["t_btjd"] >= covered["t_start"]) & (covered["t_btjd"] <= covered["t_end"])]
        log(f"they contain {inside[['tic', 't_btjd']].drop_duplicates().shape[0]} of {len(ev)} single dips "
            f"({100 * inside[['tic', 't_btjd']].drop_duplicates().shape[0] / len(ev):.0f}%)")
    return w


def windows_for(star_sectors, ra, dec, table=None):
    """Bad windows [[t_start, t_end], ...] (BTJD) for one star's sectors."""
    w = table if table is not None else (pd.read_parquet(OUT) if OUT.exists() else pd.DataFrame())
    if w.empty:
        return []
    secs = sorted({int(s["sector"]) for s in star_sectors})
    cams = cameras(np.full(len(secs), ra), np.full(len(secs), dec), np.array(secs))
    out = []
    for s, c in zip(secs, cams):
        g = w[(w["sector"] == s) & (w["camera"] == c)]
        out += [[float(a), float(b)] for a, b in zip(g["t_start"], g["t_end"])]
    return out


def verdict(events, ra, dec, table=None):
    """Vetting test from a report's per-transit events: the share of the transits (and of
    their SNR) that fall inside bad windows of the star's own camera."""
    from .vet import _verdict
    w = table if table is not None else (pd.read_parquet(OUT) if OUT.exists() else pd.DataFrame())
    if w.empty or not events:
        return _verdict("badtimes", "n/a", "no bad-time map or no transits")
    secs = sorted({int(e["sector"]) for e in events})
    cams = dict(zip(secs, cameras(np.full(len(secs), ra), np.full(len(secs), dec), np.array(secs))))
    inside, snr_in, snr_all = 0, 0.0, 0.0
    for e in events:
        g = w[(w["sector"] == int(e["sector"])) & (w["camera"] == cams[int(e["sector"])])]
        hit = bool(((g["t_start"] <= e["t"]) & (g["t_end"] >= e["t"])).any())
        inside += hit
        s = max(float(e.get("snr") or 0), 0.0)
        snr_all += s
        snr_in += s if hit else 0.0
    frac, sfrac = inside / len(events), (snr_in / snr_all if snr_all > 0 else 0.0)
    nums = dict(n_in_bad=inside, n_events=len(events), frac_in_bad=frac, snr_frac_in_bad=sfrac)
    if sfrac > 0.5:
        return _verdict("badtimes", "fail", f"{100 * sfrac:.0f}% of the signal comes from times when many stars on this "
                        f"camera dim together ({inside} of {len(events)} transits): systematics", **nums)
    if sfrac > 0.25 or frac > 0.25:
        return _verdict("badtimes", "warn", f"{inside} of {len(events)} transits ({100 * sfrac:.0f}% of the SNR) "
                        "fall in camera-wide bad times", **nums)
    return _verdict("badtimes", "pass", f"{inside} of {len(events)} transits in camera-wide bad times", **nums)
