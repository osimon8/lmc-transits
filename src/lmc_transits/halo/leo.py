"""LEO-Vetter (Kunimoto et al. 2025) as an independent second vetter.

LEO-Vetter is the published, Robovetter-style automated vetter for TESS. On its authors'
simulations it keeps 91% of planets and rejects 99.9% of false alarms. Its flux-level tests
include several we don't have: model-shift uniqueness against red noise, the tertiary event
and the strongest positive event; Chases; single-event domination; transit asymmetry; the
transit-vs-line ΔAIC; SWEET; and odd/even timing. Running it on our own light curves gives
a calibrated, external second opinion and a baseline to compare our rules with
(docs/literature-comparison.md).

It's GPL-3.0 and runs in its own venv (~/.local/share/lmc-transits/leo-venv) through
scripts/leo_run.py, like TRICERATOPS: nothing of it is imported here. Pixel-level tests are
not run (they need SPOC-style cutouts; our pixel test covers that ground).

    lmc halo leo --job halo-search-v2            # the job's vetted candidates
    lmc halo leo --calib                         # the calibration TOIs (how it does on our data)
"""
from __future__ import annotations

import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from .. import config

LEO_PY = Path.home() / ".local" / "share" / "lmc-transits" / "leo-venv" / "bin" / "python"
SCRIPT = Path(__file__).resolve().parents[3] / "scripts" / "leo_run.py"


def _fin(x):
    return x is not None and isinstance(x, (int, float)) and np.isfinite(x) and x > 0


def run(payload, timeout=900):
    """LEO-Vetter's verdict for one vetting payload (star, cand, gaia)."""
    from . import tess
    from .vet import VetTaskConfig, prepare
    star, cand, gaia = payload["star"], payload["cand"], payload.get("gaia") or {}
    P, t0, dur = float(cand["period"]), float(cand["t0_btjd"]), float(cand["duration"])
    sectors = []
    tess.prefetch(star["sectors"], config.DATA_DIR / "cache")          # parallel; the loop below hits the cache
    for s in star["sectors"]:
        path = tess.download(s["uri"], config.DATA_DIR / "cache")
        t, f, e = tess.read_lightcurve(path, s["provenance"])
        sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
    lc = prepare(sectors, VetTaskConfig(), ephem=(P, t0, dur))       # transits masked while detrending
    if lc is None:
        return {"disposition": "n/a", "reason": "no usable light curve"}
    rad = gaia.get("radius_flame") if _fin(gaia.get("radius_flame")) else star.get("rad")
    mass = gaia.get("mass_flame") if _fin(gaia.get("mass_flame")) else star.get("mass")
    teff = star.get("Teff") if _fin(star.get("Teff")) else gaia.get("teff_gspphot")
    if not (_fin(rad) and _fin(mass)):
        return {"disposition": "n/a", "reason": "no stellar radius/mass"}
    if not _fin(teff):
        # Teff only sets the limb-darkening coefficients here, a small effect: a main-sequence
        # estimate from the radius (L ~ M^4) beats losing the candidate.
        teff = float(5772 * mass / rad ** 0.5)          # T ~ (L / R^2)^(1/4) = M / R^0.5
    logg = gaia.get("logg_gspphot") if _fin(gaia.get("logg_gspphot")) else float(np.log10(27420 * mass / rad**2))
    feh = gaia.get("mh_gspspec") if gaia.get("mh_gspspec") is not None else gaia.get("mh_gspphot")
    inp = {"tic": int(star["tic"]), "time": lc["t"].tolist(), "flux": (1 + lc["y"]).tolist(), "flux_err": lc["e"].tolist(),
           "per": P, "epo": t0, "dur": dur,
           "star": {"rad": float(rad), "mass": float(mass), "Teff": float(teff), "logg": float(logg),
                    "feh": float(feh) if feh is not None and np.isfinite(feh) else 0.0}}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(inp, fh)
        path = fh.name
    try:
        r = subprocess.run([str(LEO_PY), str(SCRIPT), path], capture_output=True, text=True, timeout=timeout)
        out = json.loads(r.stdout.strip().splitlines()[-1]) if r.stdout.strip() else {"error": r.stderr[-500:]}
    except subprocess.TimeoutExpired:
        out = {"error": "timeout"}
    finally:
        Path(path).unlink(missing_ok=True)
    if "error" in out:
        return {"disposition": "n/a", "reason": f"LEO-Vetter failed: {out['error'][:200]}"}
    reasons = [x.split(": ", 1)[-1] for x in out["fa_failed"] + out["fp_failed"] if "error" not in x]
    out["reason"] = "; ".join(reasons) if reasons else "passed every flux-level test"
    return out


def check(payloads, out_path, parallel=2, log=print):
    """Run on many payloads (cached per TIC in out_path, a json file)."""
    out_path = Path(out_path)
    done = json.loads(out_path.read_text()) if out_path.exists() else {}
    todo = [p for p in payloads if str(p["star"]["tic"]) not in done or done[str(p["star"]["tic"])].get("disposition") == "n/a"]
    log(f"LEO-Vetter: {len(payloads)} candidates, {len(todo)} to run")

    def one(p):
        try:
            return p, run(p)
        except Exception as e:          # one bad candidate must not stop the batch
            return p, {"disposition": "n/a", "reason": f"{type(e).__name__}: {e}"[:200]}
    with ThreadPoolExecutor(parallel) as ex:
        for i, (p, v) in enumerate(ex.map(one, todo), 1):
            done[str(p["star"]["tic"])] = {"toi": p["cand"].get("toi"), "known_status": p["cand"].get("known_status"), **v}
            if i % 10 == 0 or i == len(todo):
                out_path.write_text(json.dumps(done))
                log(f"  {i}/{len(todo)}")
    out_path.write_text(json.dumps(done))
    return done


# LEO-Vetter reasons that fail a candidate in vet_report; every other LEO objection warns.
# Chosen on the calibration TOIs (calib-vet-v6, 501 with LEO results, 2026-10-19): these two
# rejected no confirmed planet (0/253) and caught false positives our rules let through
# (unphysical duration +1.2%, radius too large +0.4%). Failing on *any* LEO objection
# would catch 5.2% more false positives but wrongly reject 4.0% more planets.
FAIL_REASONS = {"unphysical_duration", "large"}


def _duration_unphysical(m):
    """LEO's unphysical_duration without its ``isnan(sig_sec)`` clause. That clause treats a
    secondary-eclipse search that returned no number as an unphysical orbit: it fired on 17
    of 88 halo-search-v2 candidates and on none of 501 calibration TOIs (faint, sparse light
    curves). A missing measurement isn't evidence; the other clauses are kept as LEO has them
    (Kunimoto et al. 2025, leo_vetter/thresholds.py)."""
    g = lambda k: float(m[k]) if m.get(k) is not None else np.nan
    if not m:
        return True                       # no metrics stored: keep LEO's call
    low_ars = g("transit_aRs") < 1.5 or g("aRs") < 2
    long_dur = g("q") / g("trap_qtran") < 0.6 or g("trap_qtran") > 0.5
    return bool(low_ars or long_dur)


def verdict(entry):
    """vet_report test "leo" from one cached LEO-Vetter result."""
    from .vet import _verdict
    if not entry or entry.get("disposition") in (None, "n/a"):
        return _verdict("leo", "n/a", (entry or {}).get("reason") or "not run")
    reasons = {}
    for x in entry.get("fa_failed", []) + entry.get("fp_failed", []):
        if "error" not in x:
            reasons[x.split(":", 1)[0]] = x.split(": ", 1)[-1]
    if "unphysical_duration" in reasons and not _duration_unphysical(entry.get("metrics") or {}):
        del reasons["unphysical_duration"]          # it fired only because LEO's secondary search returned NaN
    nums = dict(leo_disposition=entry["disposition"], leo_failed=sorted(reasons))
    hard = sorted(set(reasons) & FAIL_REASONS)
    if hard:
        return _verdict("leo", "fail", "LEO-Vetter: " + "; ".join(reasons[k] for k in hard), **nums)
    if reasons:
        return _verdict("leo", "warn", f"LEO-Vetter calls it {entry['disposition']}: " + "; ".join(reasons.values()), **nums)
    return _verdict("leo", "pass", "LEO-Vetter: passed every flux-level test", **nums)
