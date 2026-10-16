"""Light-curve preprocessing for the transit search.

Takes one star's long-format light curve (schema.LIGHTCURVE_COLUMNS) and
returns a :class:`PreparedLC`: relative flux per point (each band normalised
to its own median, so per-band zero points drop out), relative errors, and a
band index. Dips are never clipped; only upward outliers are.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import config

# Robust sigma from the median absolute deviation.
MAD_TO_SIGMA = 1.4826


@dataclass
class PrepConfig:
    clip_sigma_upper: float = 4.0      # clip points this far ABOVE the band median
    clip_iterations: int = 3
    min_relative_flux: float = 0.3     # drop absurd points (flux < 30% of median)
    season_offsets: bool = True        # subtract a per-band, per-season median
    season_gap_days: float = 60.0      # gap that separates observing seasons
    season_min_points: int = 10        # fewer points in a band-season: no offset
    inflate_errors: bool = True        # scale errors up (never down) to match robust scatter
    min_points_per_band: int = 5       # drop bands with fewer usable points


@dataclass
class PreparedLC:
    """Preprocessed light curve of one star.

    t      days relative to ``t_ref`` (weighted mean time, keeps phase drift small)
    y      relative flux minus one, centred to zero weighted mean in each band
    sigma  relative 1-sigma error (after any inflation)
    band   integer band index into ``bands``
    """

    object_id: int
    t: np.ndarray
    y: np.ndarray
    sigma: np.ndarray
    band: np.ndarray
    bands: tuple
    t_ref: float
    n_raw: int
    err_scale: dict = field(default_factory=dict)
    band_median_flux: dict = field(default_factory=dict)

    @property
    def n(self):
        return len(self.t)

    @property
    def w(self):
        return 1.0 / self.sigma**2

    @property
    def baseline(self):
        return float(self.t.max() - self.t.min()) if self.n else 0.0


def _band_order(names):
    known = [b for b in config.BANDS if b in names]
    extra = sorted(b for b in names if b not in config.BANDS)
    return tuple(known + extra)


def season_ids(mjd, gap_days):
    """Integer season label per point, splitting the sorted times at gaps > gap_days."""
    order = np.argsort(mjd)
    breaks = np.diff(mjd[order]) > gap_days
    lab_sorted = np.concatenate([[0], np.cumsum(breaks)])
    out = np.empty(len(mjd), dtype=np.int64)
    out[order] = lab_sorted
    return out


def _robust_sigma(x):
    med = np.median(x)
    return MAD_TO_SIGMA * np.median(np.abs(x - med))


def prepare(object_id, mjd, band, flux, flux_err, flag=None, cfg: PrepConfig | None = None):
    """Clean and normalise one star's light curve. Arrays are 1-D, one entry per visit."""
    cfg = cfg or PrepConfig()
    mjd = np.asarray(mjd, dtype=float)
    flux = np.asarray(flux, dtype=float)
    flux_err = np.asarray(flux_err, dtype=float)
    band = np.asarray(band).astype(str)
    n_raw = len(mjd)
    good = np.isfinite(mjd) & np.isfinite(flux) & np.isfinite(flux_err) & (flux_err > 0)
    if flag is not None:
        good &= ~np.asarray(flag, dtype=bool)
    mjd, flux, flux_err, band = mjd[good], flux[good], flux_err[good], band[good]

    names = _band_order(set(band.tolist()))
    keep = np.zeros(len(mjd), dtype=bool)
    y = np.zeros(len(mjd))
    sig = np.zeros(len(mjd))
    seasons = season_ids(mjd, cfg.season_gap_days) if len(mjd) else np.zeros(0, int)
    err_scale, medians = {}, {}

    for b in names:
        idx = np.flatnonzero(band == b)
        med = np.median(flux[idx])
        if not np.isfinite(med) or med <= 0 or len(idx) < cfg.min_points_per_band:
            continue
        medians[b] = float(med)
        yb = flux[idx] / med - 1.0
        sb = flux_err[idx] / med
        ok = yb > (cfg.min_relative_flux - 1.0)

        if cfg.season_offsets:
            for s in np.unique(seasons[idx]):
                m = ok & (seasons[idx] == s)
                if m.sum() >= cfg.season_min_points:
                    yb[seasons[idx] == s] -= np.median(yb[m])

        # Iterative upward-only clip in units of (inflated) per-point errors.
        scale = 1.0
        for _ in range(cfg.clip_iterations):
            if ok.sum() < cfg.min_points_per_band:
                break
            z = (yb - np.median(yb[ok])) / sb
            if cfg.inflate_errors:
                scale = max(1.0, _robust_sigma(z[ok]))
            new_ok = ok & (z < cfg.clip_sigma_upper * scale)
            if new_ok.sum() == ok.sum():
                break
            ok = new_ok
        if ok.sum() < cfg.min_points_per_band:
            continue
        err_scale[b] = float(scale)
        sel = idx[ok]
        keep[sel] = True
        y[sel] = yb[ok]
        sig[sel] = sb[ok] * scale

    t_all, y, sig, band_s = mjd[keep], y[keep], sig[keep], band[keep]
    names = tuple(b for b in names if b in err_scale)
    bidx = np.array([names.index(b) for b in band_s], dtype=np.int64) if len(band_s) else np.zeros(0, np.int64)

    # Centre each band on its weighted mean: this is the profiled per-band offset
    # in a "constant + box" model, which the search statistic assumes.
    w = 1.0 / sig**2
    for i in range(len(names)):
        m = bidx == i
        y[m] -= np.sum(w[m] * y[m]) / np.sum(w[m])

    t_ref = float(np.sum(w * t_all) / np.sum(w)) if len(t_all) else 0.0
    order = np.argsort(t_all)
    return PreparedLC(
        object_id=int(object_id),
        t=(t_all - t_ref)[order],
        y=y[order],
        sigma=sig[order],
        band=bidx[order],
        bands=names,
        t_ref=t_ref,
        n_raw=n_raw,
        err_scale=err_scale,
        band_median_flux=medians,
    )


def prepare_frame(df, cfg: PrepConfig | None = None):
    """Prepare from a single-object DataFrame in schema.LIGHTCURVE_COLUMNS layout."""
    oid = int(df["object_id"].iloc[0])
    flag = df["flag"].to_numpy() if "flag" in df else None
    return prepare(oid, df["mjd"].to_numpy(), df["band"].to_numpy(), df["flux"].to_numpy(),
                   df["flux_err"].to_numpy(), flag, cfg)
