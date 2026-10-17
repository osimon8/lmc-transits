"""TESS light curves for halo stars: TIC cross-match, inventory, download, reading.

Per sector we keep one light curve, preferring (best first):
  SPOC 2-min (PDCSAP)  >  TESS-SPOC FFI (PDCSAP, 200/600/1800 s)  >  QLP FFI (KSPSAP)
20-s "fast" cadence is skipped: it adds volume, not sensitivity, for this search.
"""

from __future__ import annotations

import os
import time
import urllib.parse
from pathlib import Path

import numpy as np

MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
PREFERENCE = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}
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


def download(uri, cache_dir, retries=4):
    """Fetch a MAST file into the worker cache (resumable: cached files are reused)."""
    import httpx
    name = uri.rsplit("/", 1)[-1]
    path = Path(cache_dir) / "tess" / name
    if path.exists() and path.stat().st_size > 0:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    url = MAST_DOWNLOAD + urllib.parse.quote(uri, safe=":/")
    for attempt in range(retries):
        try:
            tmp = path.with_suffix(".part")
            with httpx.stream("GET", url, timeout=120, follow_redirects=True) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_bytes(1 << 16):
                        f.write(chunk)
            os.replace(tmp, path)
            return path
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * 2 ** attempt)


def read_lightcurve(path, provenance):
    """Return (time [BTJD], relative flux, relative error) for good-quality points of one sector."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        cols = d.columns.names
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
