"""Minimal synthetic Rubin-like light curves for tests and benchmarks.

This is deliberately simple and independent of the full simulator in
``lmc_transits.simulate``: random nights inside yearly LMC seasons, 1-3
visits per night in random bands, Gaussian noise, and an optional box /
trapezoid transit or eclipsing binary. Not a substitute for injection-
recovery on the real simulator output.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config
from ..schema import mag_to_njy

BAND_FRACTIONS = {"u": 0.07, "g": 0.09, "r": 0.22, "i": 0.22, "z": 0.20, "y": 0.20}
LD_FACTORS = {"u": 1.13, "g": 1.07, "r": 1.00, "i": 0.96, "z": 0.94, "y": 0.93}


def rubin_sigma(mag_r, floor=0.004, m5=24.5):
    """Relative single-visit error in r: systematic floor plus sky-limited term (5 sigma at m5)."""
    return float(np.hypot(floor, 0.2 * 10 ** (0.4 * (mag_r - m5))))


def cadence(rng, n_visits=800, years=10, season_days=240, mjd0=61000.0):
    """Sorted visit times (MJD) and bands for a sparse multi-year survey."""
    nights = []
    for yr in range(years):
        start = mjd0 + 365.25 * yr
        nights.append(start + rng.integers(0, season_days, size=200))
    nights = np.unique(np.concatenate(nights))
    times, bands = [], []
    names = list(BAND_FRACTIONS)
    p = np.array(list(BAND_FRACTIONS.values()))
    p /= p.sum()
    while len(times) < n_visits:
        night = rng.choice(nights)
        nvis = rng.integers(1, 4)
        base = night + rng.uniform(0.05, 0.35)  # local night ~ fixed MJD fraction
        for v in range(nvis):
            times.append(base + v * rng.uniform(0.01, 0.03))
            bands.append(rng.choice(names, p=p))
    times = np.array(times[:n_visits])
    bands = np.array(bands[:n_visits])
    o = np.argsort(times)
    return times[o], bands[o]


def trapezoid(t, period, t0, duration, ingress_frac=0.0):
    """Unit-depth trapezoid (box if ingress_frac == 0); returns 0..1 dip profile."""
    ph = (t - t0) / period
    dt = np.abs(ph - np.round(ph)) * period
    half = duration / 2
    if ingress_frac <= 0:
        return (dt < half).astype(float)
    tin = ingress_frac * duration
    prof = np.clip((half - dt) / tin, 0, 1)
    return prof


def make_lightcurve(rng, object_id=0, mag_r=21.0, sigma_r=None, n_visits=800, kind="none",
                    period=3.0, t0=None, depth=0.01, duration=None, ingress_frac=0.1,
                    secondary_depth=0.0, odd_even_ratio=1.0, ellipsoidal=0.0,
                    chromatic=True, zp_scatter=0.002, flag_frac=0.01):
    """One star in schema long format. ``sigma_r`` is relative error in r (default from mag)."""
    t, b = cadence(rng, n_visits)
    if sigma_r is None:
        sigma_r = rubin_sigma(mag_r)
    band_sigma_scale = {"u": 3.0, "g": 1.2, "r": 1.0, "i": 1.1, "z": 1.5, "y": 2.5}
    rel = np.ones(len(t))
    if t0 is None:
        t0 = t.min() + rng.uniform(0, period)
    if duration is None:
        duration = 0.5417 * (period / 365.25) ** (1 / 3) * rng.uniform(0.9, 1.3)
    k = np.array([LD_FACTORS[x] for x in b]) if chromatic else np.ones(len(t))
    if kind in ("planet", "eb"):
        prof = trapezoid(t, period, t0, duration, ingress_frac)
        if kind == "eb":
            epoch = np.round((t - t0) / period).astype(int)
            dep = np.where(epoch % 2 == 0, depth, depth * odd_even_ratio)
            rel -= dep * prof
            if secondary_depth > 0:
                rel -= secondary_depth * trapezoid(t, period, t0 + period / 2, duration, ingress_frac)
            if ellipsoidal > 0:
                rel -= ellipsoidal * np.cos(4 * np.pi * (t - t0) / period)
        else:
            rel -= depth * k * prof
    sig = sigma_r * np.array([band_sigma_scale[x] for x in b])
    zp = {x: 1 + rng.normal(0, zp_scatter) for x in config.BANDS}
    base = mag_to_njy(mag_r)
    flux = base * rel * np.array([zp[x] for x in b]) * (1 + rng.normal(0, 1, len(t)) * sig)
    flux_err = base * sig
    flag = rng.random(len(t)) < flag_frac
    flux[flag] *= rng.uniform(0.0, 3.0, flag.sum())
    df = pd.DataFrame({"object_id": np.int64(object_id), "mjd": t, "band": b, "flux": flux,
                       "flux_err": flux_err, "flag": flag})
    truth = dict(object_id=object_id, kind=kind if kind != "none" else "none", period=period if kind != "none" else np.nan,
                 t0=t0 if kind != "none" else np.nan, depth=depth if kind != "none" else 0.0,
                 duration=duration if kind != "none" else np.nan, mag_r=mag_r)
    return df, truth


def make_dataset(rng, n_stars, planet_frac=0.3, eb_frac=0.1, **kw):
    """Small dataset: (lightcurves, objects, truth) DataFrames."""
    lcs, truths, objs = [], [], []
    for i in range(n_stars):
        u = rng.random()
        mag = rng.uniform(19.5, 22.5)
        P = float(np.exp(rng.uniform(np.log(0.6), np.log(15))))
        if u < planet_frac:
            df, tr = make_lightcurve(rng, i, mag, kind="planet", period=P,
                                     depth=float(rng.uniform(0.003, 0.02)), **kw)
        elif u < planet_frac + eb_frac:
            df, tr = make_lightcurve(rng, i, mag, kind="eb", period=P, depth=float(rng.uniform(0.02, 0.2)),
                                     secondary_depth=float(rng.uniform(0.0, 0.05)),
                                     odd_even_ratio=float(rng.uniform(0.5, 1.0)), **kw)
        else:
            df, tr = make_lightcurve(rng, i, mag, **kw)
        lcs.append(df)
        truths.append(tr)
        objs.append({"object_id": i, "ra": 80.9, "dec": -69.8, "mag_r": mag})
    return pd.concat(lcs, ignore_index=True), pd.DataFrame(objs), pd.DataFrame(truths)
