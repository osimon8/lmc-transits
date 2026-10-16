"""Shared table layouts.

Every data source (simulated, MACHO, NSC, Rubin RSP) is converted to these
layouts so detection code never needs to know where data came from. They
mirror Rubin's ForcedSource/Object tables: fluxes in nJy, MJD timestamps.

Light curves (long format, one row per measurement):
    object_id  int64    unique within a dataset
    mjd        float64  mid-exposure time, TAI MJD
    band       str      one of config.BANDS (or source-native band names)
    flux       float64  nJy
    flux_err   float64  nJy, 1-sigma
    flag       bool     True = measurement should be ignored

Objects (one row per star):
    object_id  int64
    ra, dec    float64  degrees
    mag_<band> float64  reference AB magnitude per band (NaN if unknown)

Truth (simulations only, one row per star; never read by detection code):
    object_id, kind ("none" | "planet" | "eb" | "blend_eb" | ...),
    period, t0, depth, duration, plus kind-specific parameters.

Light-curve files should be sorted by (object_id, mjd); readers stream them
in that order and fall back to a slower path otherwise.

Datasets are stored as parquet files under DATA_DIR/<dataset>/:
    lightcurves.parquet, objects.parquet, truth.parquet (optional)
"""

import numpy as np

LIGHTCURVE_COLUMNS = {
    "object_id": "int64",
    "mjd": "float64",
    "band": "object",
    "flux": "float64",
    "flux_err": "float64",
    "flag": "bool",
}

OBJECT_COLUMNS = {"object_id": "int64", "ra": "float64", "dec": "float64"}

AB_ZEROPOINT_NJY = 3.631e12  # flux of an AB mag 0 source in nJy


def mag_to_njy(mag):
    return AB_ZEROPOINT_NJY * 10 ** (-0.4 * np.asarray(mag))


def njy_to_mag(flux):
    return -2.5 * np.log10(np.asarray(flux) / AB_ZEROPOINT_NJY)


def validate_lightcurves(df):
    missing = set(LIGHTCURVE_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"light curve table missing columns: {sorted(missing)}")
    return df.astype(LIGHTCURVE_COLUMNS)
