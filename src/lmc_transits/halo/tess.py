"""TESS light curves for halo stars: TIC cross-match, inventory, download, reading.

Per sector we keep one light curve, preferring (best first):
  SPOC 2-min (PDCSAP)  >  TESS-SPOC FFI (PDCSAP, 200/600/1800 s)  >  QLP FFI (KSPSAP)
  >  TGLC FFI (Han & Brandt 2023: Gaia-prior PSF photometry, to T ~ 16; mostly used for stars
     fainter than QLP's T ~ 13.5)
20-s "fast" cadence is skipped: it adds volume, not sensitivity, for this search.
"""

from __future__ import annotations

import os
import threading
import time
import urllib.parse
from pathlib import Path

import numpy as np

MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
# The same files in the AWS open-data bucket (us-east-1, anonymous). Faster under parallel
# load than MAST's download service, and free and fast from inside AWS.
S3_BASE = os.environ.get("LMC_S3_BASE", "https://stpubdata.s3.amazonaws.com/")
PREFERENCE = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2, "TGLC": 3}
TIC_COLUMNS = ["ID", "GAIA", "Tmag", "Teff", "logg", "rad", "mass", "contratio", "disposition", "Vmag"]


def tic_for_gaia_dr2(dr2_ids):
    """TIC rows for a list of Gaia DR2 source ids (one MAST query)."""
    from astroquery.mast import Catalogs
    ids = [str(int(x)) for x in dr2_ids]
    tab = Catalogs.query_criteria(catalog="Tic", GAIA=ids)
    if len(tab) == 0:
        return []
    cols = [c for c in TIC_COLUMNS if c in tab.colnames]
    df = tab[cols].to_pandas()
    # Drop TIC "artifact"/"duplicate" entries; keep the main entry per Gaia id.
    if "disposition" in df:
        df = df[~df["disposition"].fillna("").isin(["ARTIFACT", "DUPLICATE", "SPLIT"])]
    df = df.drop_duplicates("GAIA")
    return df.to_dict("records")


def lightcurve_inventory(tic_ids):
    """{tic: [{sector, provenance, exptime, uri}, ...]} choosing the best product per sector."""
    from astroquery.mast import Observations
    tic_ids = [str(int(t)) for t in tic_ids]
    obs = Observations.query_criteria(target_name=tic_ids, dataproduct_type="timeseries",
                                      obs_collection=["TESS", "HLSP"],
                                      provenance_name=list(PREFERENCE))
    best = {}
    for r in obs:
        prov = str(r["provenance_name"])
        uri = str(r["dataURL"])
        exp = float(r["t_exptime"])
        if prov == "SPOC" and exp < 60:     # skip 20-s fast cadence
            continue
        # Light-curve files only: skips multi-sector data-validation (_dvt) series and the like.
        if not (uri.endswith("_lc.fits") or uri.endswith("_llc.fits")):
            continue
        key = (str(r["target_name"]), int(r["sequence_number"]))
        rank = (PREFERENCE[prov], exp)
        if key not in best or rank < best[key][0]:
            best[key] = (rank, {"sector": key[1], "provenance": prov, "exptime": exp, "uri": uri})
    out = {t: [] for t in tic_ids}
    for (tic, _), (_, rec) in sorted(best.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        out.setdefault(tic, []).append(rec)
    return out


def s3_key(uri):
    """Key of a MAST product in the stpubdata bucket, or None if the layout is unknown.

    mast:HLSP/qlp/...                         -> mast/hlsp/qlp/...
    mast:TESS/product/tess...-s0091-<16-digit TIC>-..._lc.fits
                                              -> tess/public/tid/s0091/0000/0000/0070/5264/<file>
    """
    if uri.startswith("mast:HLSP/"):
        return "mast/hlsp/" + uri[len("mast:HLSP/"):]
    if uri.startswith("mast:TESS/product/"):
        name = uri.rsplit("/", 1)[-1]
        parts = name.split("-")
        if len(parts) >= 4 and parts[1].startswith("s") and len(parts[2]) == 16:
            tid = parts[2]
            return f"tess/public/tid/{parts[1]}/{tid[0:4]}/{tid[4:8]}/{tid[8:12]}/{tid[12:16]}/{name}"
    return None


_CLIENT = None


def _client():
    """One keep-alive HTTP client per process: each new connection to S3/MAST costs a TLS
    handshake (~0.3 s), which was most of the time of a ~0.5 MB light-curve download."""
    global _CLIENT
    if _CLIENT is None:
        import httpx
        _CLIENT = httpx.Client(timeout=120, follow_redirects=True,
                               limits=httpx.Limits(max_connections=16, max_keepalive_connections=16))
    return _CLIENT


def prefetch(sectors, cache_dir, workers=8):
    """Download a star's light curves in parallel (the per-sector loops that follow then hit
    the cache). Sequential fetching spent ~0.7 s per sector, almost all of it latency.
    Failures are left for the normal download path to retry and report."""
    from concurrent.futures import ThreadPoolExecutor
    todo = [s["uri"] for s in sectors
            if not (Path(cache_dir) / "tess" / s["uri"].rsplit("/", 1)[-1]).exists()]
    if len(todo) < 2:
        return

    def one(uri):
        try:
            download(uri, cache_dir, retries=1)
        except Exception:
            pass
    with ThreadPoolExecutor(min(workers, len(todo))) as ex:
        list(ex.map(one, todo))


def _fetch(url, path):
    tmp = path.with_suffix(f".{os.getpid()}.{threading.get_ident()}.part")
    with _client().stream("GET", url) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in r.iter_bytes(1 << 16):
                f.write(chunk)
    os.replace(tmp, path)


def all_products(tic):
    """Every TESS light curve of one star: [{sector, provenance, exptime, uri}], all products
    per sector (not just the preferred one), for cross-checks between reductions."""
    from astroquery.mast import Observations
    for attempt in range(4):
        try:
            obs = Observations.query_criteria(target_name=str(int(tic)), dataproduct_type="timeseries",
                                              obs_collection=["TESS", "HLSP"], provenance_name=list(PREFERENCE))
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(5 * 2 ** attempt)
    out = []
    for r in obs:
        uri, exp, prov = str(r["dataURL"]), float(r["t_exptime"]), str(r["provenance_name"])
        if prov == "SPOC" and exp < 60:
            continue
        if not (uri.endswith("_lc.fits") or uri.endswith("_llc.fits")):
            continue
        out.append({"sector": int(r["sequence_number"]), "provenance": prov, "exptime": exp, "uri": uri})
    return out


def download(uri, cache_dir, retries=4):
    """Fetch a TESS product into the worker cache (cached files are reused): from the AWS
    open-data bucket when the product is there, else from MAST."""
    name = uri.rsplit("/", 1)[-1]
    path = Path(cache_dir) / "tess" / name
    if path.exists() and path.stat().st_size > 0:
        try:
            os.utime(path)            # "recently used", for the worker's cache trimming (DiskGuard)
        except OSError:
            pass
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    key = s3_key(uri)
    urls = ([S3_BASE + key] if key and S3_BASE else []) + [MAST_DOWNLOAD + urllib.parse.quote(uri, safe=":/")]
    for attempt in range(retries):
        for url in urls:
            try:
                _fetch(url, path)
                return path
            except Exception as e:
                err = e
        if attempt == retries - 1:
            raise err
        time.sleep(2 * 2 ** attempt)


def read_lightcurve(path, provenance):
    """Return (time [BTJD], relative flux, relative error) for good-quality points of one sector."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        cols = d.columns.names
        if provenance == "TGLC":
            return _read_tglc(d, cols)
        t = np.asarray(d["TIME"], dtype=float)
        if provenance == "QLP":
            fcol = "KSPSAP_FLUX" if "KSPSAP_FLUX" in cols else "SAP_FLUX"
            ecol = next((c for c in ("KSPSAP_FLUX_ERR", "SAP_FLUX_ERR") if c in cols), None)
        else:
            fcol, ecol = "PDCSAP_FLUX", "PDCSAP_FLUX_ERR"
        f = np.asarray(d[fcol], dtype=float)
        e = np.asarray(d[ecol], dtype=float) if ecol else np.full_like(f, np.nan)
        q = np.asarray(d["QUALITY"]) if "QUALITY" in cols else np.zeros(len(t), int)
    good = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f, e = t[good], f[good], e[good]
    if len(f) < 50:
        return t[:0], f[:0], e[:0]
    med = np.nanmedian(f)
    if not np.isfinite(med) or med <= 0:
        return t[:0], f[:0], e[:0]
    rel, rerr = f / med, e / med
    if not np.isfinite(rerr).any() or np.nanmedian(rerr) <= 0:
        # QLP files without errors: point-to-point scatter as a constant error.
        rerr = np.full_like(rel, 1.4826 * np.nanmedian(np.abs(np.diff(rel))) / np.sqrt(2))
    ok = np.isfinite(rerr) & (rerr > 0)
    return t[ok], rel[ok], rerr[ok]


def _read_tglc(d, cols):
    """TGLC light curve: calibrated PSF flux where usable, else calibrated aperture flux
    (already normalised to ~1); good points have TESS_flags == 0 and TGLC_flags == 0. No
    per-point errors: the point-to-point scatter is used."""
    t = np.asarray(d["time"], dtype=float)
    psf = np.asarray(d["cal_psf_flux"], dtype=float) if "cal_psf_flux" in cols else np.full(len(t), np.nan)
    aper = np.asarray(d["cal_aper_flux"], dtype=float) if "cal_aper_flux" in cols else np.full(len(t), np.nan)
    f = psf if np.isfinite(psf).mean() > 0.8 else aper
    q = np.zeros(len(t), bool)
    for c in ("TESS_flags", "TGLC_flags"):
        if c in cols:
            q |= np.asarray(d[c]) != 0
    good = np.isfinite(t) & np.isfinite(f) & ~q
    t, f = t[good], f[good]
    if len(f) < 50:
        return t[:0], f[:0], f[:0]
    med = np.nanmedian(f)
    if not np.isfinite(med) or med <= 0:
        return t[:0], f[:0], f[:0]
    rel = f / med
    err = np.full_like(rel, 1.4826 * np.nanmedian(np.abs(np.diff(rel))) / np.sqrt(2))
    return t, rel, err
