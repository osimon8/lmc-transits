"""Statistical validation with TRICERATOPS (Giacalone et al. 2021, 2022).

TRICERATOPS computes the probability that a transit signal is a planet on the target versus
every astrophysical false-positive scenario it knows: an eclipsing binary on the target, a
hierarchical EB, a background/foreground EB, and planets or EBs on each nearby TIC star,
using the light curve's shape, the star's parameters and the neighbours' fluxes in the
aperture. Results: FPP (false-positive probability) and NFPP (probability that it is on a
nearby star). The literature's thresholds (Giacalone et al. 2021):
  validated planet:          FPP < 0.015 and NFPP < 0.001
  likely planet:             FPP < 0.5   and NFPP < 0.001
  likely false positive:     FPP > 0.5   or  NFPP > 0.1

TRICERATOPS pins numpy<2 and scipy<1.14, so it runs in its own virtual environment
(~/.local/share/lmc-transits/tri-venv) through scripts/triceratops_run.py. It also queries
MAST itself, and takes minutes per candidate: it is meant for the shortlist.
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .. import config

TRI_PY = Path.home() / ".local" / "share" / "lmc-transits" / "tri-venv" / "bin" / "python"
SCRIPT = Path(__file__).resolve().parents[3] / "scripts" / "triceratops_run.py"


def classify(fpp, nfpp):
    if fpp is None or nfpp is None:
        return "n/a"
    if fpp < 0.015 and nfpp < 0.001:
        return "validated"
    if fpp < 0.5 and nfpp < 0.001:
        return "likely planet"
    if fpp > 0.5 or nfpp > 0.1:
        return "likely false positive"
    return "inconclusive"


MAX_TRI_SECTORS = 4


def run(payload, timeout=3600, log=print, contrast_curve=None, contrast_filter="TESS"):
    """TRICERATOPS for one vetting payload (star + cand). Returns a verdict dict."""
    from . import tess
    from .vet import VetTaskConfig, _verdict, prepare
    star, cand = payload["star"], payload["cand"]
    sectors = []
    tess.prefetch(star["sectors"], config.DATA_DIR / "cache")          # parallel; the loop below hits the cache
    for s in star["sectors"]:
        path = tess.download(s["uri"], config.DATA_DIR / "cache")
        t, f, e = tess.read_lightcurve(path, s["provenance"])
        sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
    lc = prepare(sectors, VetTaskConfig())
    if lc is None:
        return _verdict("triceratops", "n/a", "no usable light curve")
    P, t0, dur = float(cand["period"]), float(cand["t0_btjd"]), float(cand["duration"])
    x = (lc["t"] - t0 + 0.5 * P) % P - 0.5 * P
    z = np.abs(x) < 3 * dur
    # TRICERATOPS evaluates ~1e6 model draws against every point: pass a binned fold
    # (~120 bins, as its authors recommend), not tens of thousands of raw points (8-sector
    # stars ran past an hour).
    edges = np.linspace(-3 * dur, 3 * dur, 121)
    k = np.digitize(x[z], edges) - 1
    yb, xb, eb = [], [], []
    for i in range(120):
        m = k == i
        if m.sum() >= 3:
            w = 1 / lc["e"][z][m] ** 2
            yb.append(float(np.sum(w * lc["y"][z][m]) / w.sum()))
            xb.append(float(np.mean(x[z][m])))
            eb.append(float(max(1 / np.sqrt(w.sum()), np.std(lc["y"][z][m]) / np.sqrt(m.sum()))))
    # TRICERATOPS models the aperture and neighbours per sector (a TESScut query each); with
    # 8+ sectors that ran past an hour. Four sectors spread over the data are enough for the
    # flux ratios; the folded light curve below still uses every sector.
    secs = sorted({int(s["sector"]) for s in star["sectors"]})
    if len(secs) > MAX_TRI_SECTORS:
        secs = [secs[i] for i in np.linspace(0, len(secs) - 1, MAX_TRI_SECTORS).round().astype(int)]
    inp = {"tic": int(star["tic"]), "sectors": secs,
           "period": P, "depth": float(cand["depth"]), "time": xb, "flux": (1 + np.array(yb)).tolist(),
           "flux_err": float(np.median(eb))}
    if contrast_curve:
        inp["contrast_curve"], inp["contrast_filter"] = [list(map(float, x)) for x in contrast_curve], contrast_filter
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(inp, fh)
        path = fh.name
    try:
        r = subprocess.run([str(TRI_PY), str(SCRIPT), path], capture_output=True, text=True, timeout=timeout)
        out = json.loads(r.stdout.strip().splitlines()[-1]) if r.stdout.strip() else {"error": r.stderr[-500:]}
    except Exception as e:
        out = {"error": f"{type(e).__name__}: {e}"}
    finally:
        Path(path).unlink(missing_ok=True)
    if "error" in out:
        return _verdict("triceratops", "n/a", f"TRICERATOPS failed: {out['error'][:150]}", **out)
    cls = classify(out["FPP"], out["NFPP"])
    verdict = {"validated": "pass", "likely planet": "pass", "inconclusive": "warn", "likely false positive": "fail"}[cls]
    return _verdict("triceratops", verdict, f"{cls}: FPP {out['FPP']:.3g}, NFPP {out['NFPP']:.3g}", classification=cls, **out)
