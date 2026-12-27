"""Rubin observing cadence for LMC sky positions.

Primary source: the official Rubin scheduler (OpSim) baseline survey
simulation, an SQLite database of every simulated visit. We download it once
into ``DATA_DIR/opsim/``, extract the visits near the LMC into a small parquet
cache, and pick the visits whose field of view covers each star.

The LSSTCam field of view is approximated as a circle of radius 1.75 deg
(9.6 deg^2). Chip and raft gaps are modelled statistically with a fill
factor (each star/visit pair is kept with probability ``fill_factor``), which
is not spatially coherent like real gaps but gives the right visit count.

Fallback: :func:`synthetic_visits` builds a clearly-labelled synthetic
cadence if the OpSim database is unavailable.
"""

from __future__ import annotations

import shutil
import sqlite3
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config

OPSIM_BASE_URL = "https://s3df.slac.stanford.edu/data/rubin/sim-data"
# Current baseline as of 2026-10-16 (rubin_scheduler 3.22, released 2026-08-28).
DEFAULT_OPSIM = "sims_featureScheduler_runs5.3/baseline/baseline_v5.3.7_10yrs.db"

FOV_RADIUS_DEG = 1.75
FILL_FACTOR = 0.91  # approximate LSSTCam science-sensor fill factor

# Region cached from the OpSim db: generous box around the LMC.
_CACHE_DEC_RANGE = (-80.0, -58.0)

VISIT_COLUMNS = ["visit_id", "mjd", "band", "ra", "dec", "m5", "seeing", "airmass", "exptime"]


def opsim_path(name: str = DEFAULT_OPSIM) -> Path:
    return config.DATA_DIR / "opsim" / Path(name).name


def download_opsim(name: str = DEFAULT_OPSIM, force: bool = False) -> Path:
    """Download an OpSim database into DATA_DIR/opsim (~740 MB for a 10-yr run)."""
    path = opsim_path(name)
    if path.exists() and not force:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(path.suffix + ".part")
    url = f"{OPSIM_BASE_URL}/{name}"
    with urllib.request.urlopen(url, timeout=60) as r, open(part, "wb") as f:
        shutil.copyfileobj(r, f, length=1 << 22)
    part.rename(path)
    return path


def _cache_path(name: str, dec_range=_CACHE_DEC_RANGE) -> Path:
    if tuple(dec_range) == _CACHE_DEC_RANGE:
        return config.DATA_DIR / "opsim" / (Path(name).stem + "_lmc_visits.parquet")
    lo, hi = dec_range
    return config.DATA_DIR / "opsim" / (Path(name).stem + f"_dec{lo:+.0f}_{hi:+.0f}_visits.parquet")


def dec_range_for(dec: float, radius: float) -> tuple:
    """The cached declination strip that covers a field: the LMC strip if it fits, else
    a strip rounded out to whole degrees."""
    lo, hi = dec - radius - FOV_RADIUS_DEG - 0.5, dec + radius + FOV_RADIUS_DEG + 0.5
    if _CACHE_DEC_RANGE[0] <= lo and hi <= _CACHE_DEC_RANGE[1]:
        return _CACHE_DEC_RANGE
    return (float(np.floor(lo)), float(np.ceil(hi)))


def load_opsim_visits(name: str = DEFAULT_OPSIM, download: bool = True, dec_range=_CACHE_DEC_RANGE) -> pd.DataFrame:
    """All baseline visits in a declination strip (default: the LMC's), as a DataFrame.

    Columns: visit_id, mjd (mid-exposure), band, ra, dec (pointing, deg),
    m5 (fiveSigmaDepth), seeing (seeingFwhmEff, arcsec), airmass, exptime (s).
    Cached as parquet next to the database.
    """
    cache = _cache_path(name, dec_range)
    if cache.exists():
        df = pd.read_parquet(cache)
        df.attrs["source"] = f"opsim:{Path(name).name}"
        return df
    db = opsim_path(name)
    if not db.exists():
        if not download:
            raise FileNotFoundError(db)
        download_opsim(name)
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        cols = {r[1] for r in con.execute("PRAGMA table_info(observations)")}
        band_col = "band" if "band" in cols else "filter"
        q = (
            f"SELECT observationId, observationStartMJD, visitExposureTime, {band_col}, "
            "fieldRA, fieldDec, fiveSigmaDepth, seeingFwhmEff, airmass "
            "FROM observations WHERE fieldDec BETWEEN ? AND ?"
        )
        raw = pd.read_sql(q, con, params=tuple(dec_range))
    finally:
        con.close()
    df = pd.DataFrame(
        {
            "visit_id": raw["observationId"].astype("int64"),
            # observationStartMJD is the start of the visit; use mid-exposure.
            # (Visits are 1x30 s or 1x38 s snaps in current baselines; readout
            # gaps are ignored.)
            "mjd": raw["observationStartMJD"] + 0.5 * raw["visitExposureTime"] / 86400.0,
            "band": raw[band_col].astype(str),
            "ra": raw["fieldRA"],
            "dec": raw["fieldDec"],
            "m5": raw["fiveSigmaDepth"],
            "seeing": raw["seeingFwhmEff"],
            "airmass": raw["airmass"],
            "exptime": raw["visitExposureTime"],
        }
    ).sort_values("mjd", ignore_index=True)
    cache.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(cache, index=False)
    df.attrs["source"] = f"opsim:{Path(name).name}"
    return df


def angular_sep_deg(ra1, dec1, ra2, dec2):
    """Great-circle separation in degrees (haversine; broadcasts)."""
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1))))


def visits_near(visits: pd.DataFrame, ra: float, dec: float, radius: float) -> pd.DataFrame:
    """Visits whose pointing lies within ``radius`` deg of (ra, dec)."""
    sep = angular_sep_deg(ra, dec, visits["ra"].to_numpy(), visits["dec"].to_numpy())
    return visits[sep < radius].reset_index(drop=True)


def restrict_years(visits: pd.DataFrame, years: float) -> pd.DataFrame:
    t0 = visits["mjd"].min()
    return visits[visits["mjd"] < t0 + years * 365.25].reset_index(drop=True)


def visits_for_position(ra: float, dec: float, visits: pd.DataFrame | None = None, years: float = 10.0):
    """Visits covering one sky position (circular FOV, no fill factor)."""
    if visits is None:
        visits = load_opsim_visits(dec_range=dec_range_for(dec, 0.0))
    v = visits_near(visits, ra, dec, FOV_RADIUS_DEG)
    return restrict_years(v, years) if years is not None else v


def per_band_counts(visits: pd.DataFrame) -> dict:
    return {b: int((visits["band"] == b).sum()) for b in config.BANDS}


# ---------------------------------------------------------------------------
# Synthetic fallback
# ---------------------------------------------------------------------------

# WFD-like band split (fraction of visits) and median single-visit depths
# from the LSST overview paper (Ivezić et al. 2019, Table 1).
_SYN_BAND_FRAC = {"u": 0.07, "g": 0.10, "r": 0.22, "i": 0.22, "z": 0.20, "y": 0.19}
_SYN_M5 = {"u": 23.9, "g": 25.0, "r": 24.7, "i": 24.0, "z": 23.3, "y": 22.1}
CERRO_PACHON_LAT = -30.24


def synthetic_visits(
    ra: float = config.LMC_RA_DEG,
    dec: float = config.LMC_DEC_DEG,
    years: float = 10.0,
    n_visits: int = 800,
    seed: int = 0,
    mjd_start: float = 61208.0,
) -> pd.DataFrame:
    """SYNTHETIC (not OpSim) cadence for one field.

    Visits fall only at night when the field is above airmass 2 from Cerro
    Pachón. The LMC (dec -70) is circumpolar there, so visibility is limited
    by night length and by the field's hour angle: the season peaks around
    December-January and the LMC is low but observable in June-July.
    Visits come mostly in same-night pairs ~30 min apart, as in the WFD.
    """
    rng = np.random.default_rng(seed)
    lat = np.radians(CERRO_PACHON_LAT)
    d = np.radians(dec)
    nights = np.arange(int(years * 365.25)) + mjd_start
    # Candidate times on a 10-min grid in each night (local midnight ~ MJD+0.2 for Chile)
    grid = (np.arange(-6, 6.01, 1 / 6) / 24.0)[None, :] + (nights[:, None] + 0.2)
    t = grid.ravel()
    # Sun RA approx, local sidereal time approx (good to ~1 deg; fine here).
    days = t - 51544.5
    sun_ra = np.radians((280.46 + 0.9856474 * days) % 360)  # ecliptic longitude ~ RA for this purpose
    lst = np.radians((280.46061837 + 360.98564736629 * days - 70.74) % 360)
    sun_dec = np.arcsin(np.sin(np.radians(23.44)) * np.sin(sun_ra))
    sun_alt = np.arcsin(np.sin(lat) * np.sin(sun_dec) + np.cos(lat) * np.cos(sun_dec) * np.cos(lst - sun_ra))
    alt = np.arcsin(np.sin(lat) * np.sin(d) + np.cos(lat) * np.cos(d) * np.cos(lst - np.radians(ra)))
    ok = (np.degrees(sun_alt) < -12) & (np.degrees(alt) > 30)
    t_ok = t[ok]
    airmass = 1 / np.sin(alt[ok])
    # ~1/3 of nights lost to weather; pick visit nights then pairs.
    night_ok = np.unique(np.floor(t_ok - 0.2 + 0.5))
    night_ok = night_ok[rng.random(night_ok.size) > 0.3]
    n_nights = min(n_visits // 2, night_ok.size)
    chosen = rng.choice(night_ok, n_nights, replace=False)
    rows = []
    bands = np.array(list(_SYN_BAND_FRAC))
    p = np.array(list(_SYN_BAND_FRAC.values()))
    for night in chosen:
        sel = np.flatnonzero(np.abs(np.floor(t_ok - 0.2 + 0.5) - night) < 0.5)
        if sel.size == 0:
            continue
        j = rng.choice(sel)
        b1, b2 = rng.choice(bands, 2, p=p)
        for k, (dt, b) in enumerate(((0.0, b1), (33 / 1440, b2))):
            if k == 1 and len(rows) >= n_visits:
                break
            rows.append((t_ok[j] + dt, b, airmass[j]))
    df = pd.DataFrame(rows[:n_visits], columns=["mjd", "band", "airmass"]).sort_values("mjd", ignore_index=True)
    n = len(df)
    df["visit_id"] = np.arange(n, dtype="int64")
    df["ra"] = ra + rng.normal(0, 0.3, n) / np.cos(d)
    df["dec"] = dec + rng.normal(0, 0.3, n)
    df["seeing"] = np.clip(rng.lognormal(np.log(0.85), 0.25, n) * df["airmass"] ** 0.6, 0.5, 3.0)
    m5_med = df["band"].map(_SYN_M5).to_numpy()
    df["m5"] = m5_med - 1.25 * np.log10(df["seeing"] / 0.7) - 0.1 * (df["airmass"] - 1) + rng.normal(0, 0.25, n)
    df["exptime"] = 30.0
    df = df[VISIT_COLUMNS]
    df.attrs["source"] = "synthetic"
    return df
