"""Injection-recovery on real TESS light curves: how complete is the search?

For a star, take its real light curves, multiply in a synthetic box-shaped transit of known
period, epoch and size, and run the exact search used on the real data. Repeat with
different planets. The fraction recovered, as a function of period and planet size (and
of the star's brightness and number of sectors), is the search's completeness. Comparing
planet occurrence between populations (accreted halo vs disc) needs it, because the
samples differ in what TESS could detect around them.

A planet counts as recovered when the search reports a candidate (disposition
"candidate", SNR >= the job's threshold) at the injected period, or at half or double it,
within 0.5% (and with the transit at the injected phase). A box shape ignores limb
darkening, which makes injected transits slightly easier to find than real ones.
"""

from __future__ import annotations

import numpy as np

from .search import TessSearchConfig, inject_box, search

RSUN_RJUP = 9.731       # solar radii in Jupiter radii
G_SI, MSUN, RSUN = 6.674e-11, 1.989e30, 6.957e8


def transit_duration(period, rstar, mstar, b):
    """Total duration (days) of a central-ish transit for a circular orbit."""
    a = (G_SI * mstar * MSUN * (period * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3)
    x = (rstar * RSUN / a) * np.sqrt(max(1 - b * b, 0.01))
    return period / np.pi * np.arcsin(min(x, 1.0))


def draw(rng, n, pmin, pmax, rp_min=0.3, rp_max=2.0):
    """n planets, log-uniform in period and radius (R_J), uniform impact parameter 0-0.9 and phase."""
    P = np.exp(rng.uniform(np.log(pmin), np.log(pmax), n))
    return [{"period": float(P[i]), "phase": float(rng.uniform()), "rp_rjup": float(np.exp(rng.uniform(np.log(rp_min), np.log(rp_max)))),
             "b": float(rng.uniform(0, 0.9))} for i in range(n)]


def matches(found_p, found_t0, inj_p, inj_t0, dur, tol=0.005):
    """Recovered at P, P/2 or 2P, with the transit at the injected time."""
    for k in (1.0, 0.5, 2.0):
        if abs(found_p / (inj_p * k) - 1) < tol:
            # phase check at the injected period: the found epoch lines up with an injected transit
            ph = ((found_t0 - inj_t0) / inj_p) % 1.0
            ph = min(ph, 1 - ph)
            if ph * inj_p < max(dur, 0.1) or k == 0.5:
                return k
    return None


def tess_inject(payload, ctx):
    """payload: {"star": search-payload star, "planets": [{"period", "phase", "rp_rjup", "b"}]}"""
    import pandas as pd
    import pyarrow as pa

    from ..cluster.tasks import TaskResult
    from . import tess
    from .search import BTJD_TO_MJD
    cfg = TessSearchConfig.from_dict(ctx.job_config)
    cfg.with_null = False                 # not needed for injections
    if ctx.gpu and ctx.job_config.get("backend", "auto") in ("auto", "gpu"):
        cfg.backend = "gpu"
    star = payload["star"]
    tic = int(star["tic"])
    sectors = []
    tess.prefetch(star["sectors"], ctx.cache_dir)          # parallel; the loop below hits the cache
    for s in star["sectors"]:
        path = tess.download(s["uri"], ctx.cache_dir)
        t, f, e = tess.read_lightcurve(path, s["provenance"])
        sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
    rstar = star.get("rad") if star.get("rad") and np.isfinite(star.get("rad")) else 1.0
    mstar = star.get("mass") if star.get("mass") and np.isfinite(star.get("mass")) else 1.0
    tmin = min((t.min() for _, t, *_ in sectors if len(t)), default=0.0)
    rows = []
    for pl in payload["planets"]:
        P = pl["period"]
        t0 = tmin + pl["phase"] * P
        depth = (pl["rp_rjup"] / RSUN_RJUP / rstar) ** 2
        dur = transit_duration(P, rstar, mstar, pl["b"])
        row, _, _ = search(tic, inject_box(sectors, P, t0, depth, dur), star, cfg)
        found_p, found_t0 = row.get("period"), row.get("t0")
        k = k_red = None
        if found_p and np.isfinite(found_p):
            km = matches(found_p, found_t0 - BTJD_TO_MJD, P, t0, dur)
            k = km if row.get("disposition") == "candidate" else None
            k_red = km if row.get("disposition_red") == "candidate" else None
        rows.append({"tic": tic, "source_id": str(star.get("source_id")), "population": star.get("population"),
                     "tmag": star.get("Tmag"), "rstar": rstar, "n_sectors": len(sectors),
                     "inj_period": P, "inj_rp_rjup": pl["rp_rjup"], "inj_depth": depth, "inj_duration": dur, "inj_b": pl["b"],
                     "found_period": found_p, "found_snr": row.get("snr"), "found_disposition": row.get("disposition"),
                     "found_flags": row.get("flags"), "pmax_searched": row.get("pmax_searched"),
                     "recovered": k is not None, "alias": k,
                     "found_disposition_red": row.get("disposition_red"), "found_flags_red": row.get("flags_red"),
                     "recovered_red": k_red is not None,
                     "found_disposition_masked_white": row.get("disposition_masked_white"),
                     "found_disposition_masked_red": row.get("disposition_masked_red"),
                     "found_flags_masked": row.get("flags_masked"), "found_snr_pink": row.get("snr_pink")})
    df = pd.DataFrame(rows)
    df["alias"] = df["alias"].astype("float64")
    return TaskResult(table=pa.Table.from_pandas(df, preserve_index=False),
                      summary={"n_objects": len(rows), "recovered": int(df["recovered"].sum())})
