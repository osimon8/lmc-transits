#!/usr/bin/env python
"""Run LEO-Vetter (Kunimoto et al. 2025, arXiv:2509.10619; github.com/mkunimoto/LEO-vetter,
GPL-3.0) on one candidate. Runs in its own venv (~/.local/share/lmc-transits/leo-venv),
like TRICERATOPS, and is driven by src/lmc_transits/halo/leo.py.

Input (JSON file): {"tic", "time", "flux", "flux_err" (detrended, transits masked),
"raw" (optional), "per", "epo", "dur" (days), "star": {"rad", "mass", "Teff", "logg", "feh",
"e_rad", "e_mass", "e_Teff"}}. Output (stdout, one JSON line): the metrics, the failed
false-alarm (FA) and false-positive (FP) checks by name, and LEO's disposition (PC/FA/FP).
"""
import contextlib
import io
import json
import sys

import numpy as np


def main(path):
    from leo_vetter import thresholds as th
    from leo_vetter.main import TCELightCurve
    from leo_vetter.stellar import quadratic_ldc

    inp = json.load(open(path))
    t, f, e = (np.asarray(inp[k], float) for k in ("time", "flux", "flux_err"))
    raw = np.asarray(inp.get("raw") or inp["flux"], float)
    s = dict(inp["star"])
    feh = s.get("feh") if s.get("feh") is not None else 0.0
    u1, u2 = quadratic_ldc(float(s["Teff"]), float(s["logg"]), float(feh))
    s.update(u1=float(u1), u2=float(u2))
    s["rho"] = 1.41 * s["mass"] / s["rad"] ** 3
    for k, v in (("e_rad", 0.1 * s["rad"]), ("e_mass", 0.1 * s["mass"]), ("e_Teff", 150.0)):
        s.setdefault(k, v)
        if s[k] is None:
            s[k] = v
    tce = TCELightCurve(inp["tic"], t, raw, f, e, float(inp["per"]), float(inp["epo"]), float(inp["dur"]))
    with contextlib.redirect_stdout(io.StringIO()):        # LEO prints progress
        tce.compute_flux_metrics(s, verbose=False)
    m = tce.metrics
    out = {"metrics": {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) and np.isfinite(v) else None)
                       for k, v in m.items() if isinstance(v, (int, float, np.floating, np.integer))}}
    for case, tests in (("FA", [th.weak, th.invalid_transits, th.bad_shape, th.non_unique, th.chases, th.dmm,
                                th.single_event, th.bad_fit, th.sinusoidal, th.unphysical_duration, th.asymmetric,
                                th.chi, th.data_gapped]),
                        ("FP", [th.odd_even, th.vshaped, th.large, th.secondary])):
        failed = []
        for test in tests:
            try:
                flag, msg = test(m, th._default_thresholds)
            except Exception as ex:              # a missing metric: record, don't count as a fail
                failed.append(f"{test.__name__}: error {type(ex).__name__}")
                continue
            if bool(flag):
                failed.append(f"{test.__name__}: {msg}")
        out[f"{case.lower()}_failed"] = failed
    fa = [x for x in out["fa_failed"] if "error" not in x]
    fp = [x for x in out["fp_failed"] if "error" not in x]
    out["disposition"] = "FA" if fa else ("FP" if fp else "PC")
    print(json.dumps(out))


if __name__ == "__main__":
    try:
        main(sys.argv[1])
    except Exception as ex:
        import traceback
        print(json.dumps({"error": f"{type(ex).__name__}: {ex}", "trace": traceback.format_exc()[-1500:]}))
