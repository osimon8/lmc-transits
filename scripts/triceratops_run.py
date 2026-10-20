"""Run TRICERATOPS (Giacalone et al. 2021) for one candidate. Runs in its own virtual
environment (~/.local/share/lmc-transits/tri-venv: TRICERATOPS pins numpy<2 / scipy<1.14),
called by lmc_transits.halo.validate with a JSON file:

    {"tic": int, "sectors": [int], "period": d, "depth": fraction, "time": [...], "flux": [...],
     "flux_err": float, "aperture_pixels": optional [[col,row],...] per sector,
     "contrast_curve": optional [[sep_arcsec, delta_mag], ...], "contrast_filter": "TESS"|"Vis"|"J"|"H"|"K"}

Prints a JSON result: {"FPP", "NFPP", "probs": {scenario: probability}} or {"error": ...}.
The light curve is phase-folded, in days from mid-transit.
"""
import json
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")


def main(path):
    import triceratops.triceratops as tr
    inp = json.load(open(path))
    target = tr.target(ID=int(inp["tic"]), sectors=np.array(inp["sectors"]), search_radius=10)
    # Aperture: given, or the 3x3 pixels around the target in each sector
    aps = []
    for i, sec in enumerate(inp["sectors"]):
        given = (inp.get("aperture_pixels") or {}).get(str(sec))
        if given:
            aps.append(np.array(given))
            continue
        col, row = target.pix_coords[i][0]          # the target's pixel position in this sector
        c0, r0 = int(round(col)), int(round(row))
        aps.append(np.array([[c0 + dc, r0 + dr] for dc in (-1, 0, 1) for dr in (-1, 0, 1)]))
    target.calc_depths(tdepth=float(inp["depth"]), all_ap_pixels=aps)
    t = np.array(inp["time"])
    f = np.array(inp["flux"])
    cc_file = None
    if inp.get("contrast_curve"):              # [[sep_arcsec, delta_mag], ...] from high-resolution imaging
        import tempfile
        fh = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False)
        for sep, dm in inp["contrast_curve"]:
            fh.write(f"{sep},{dm}\n")
        fh.close()
        cc_file = fh.name
    target.calc_probs(time=t, flux_0=f, flux_err_0=float(inp["flux_err"]), P_orb=float(inp["period"]), parallel=False,
                      contrast_curve_file=cc_file, filt=inp.get("contrast_filter", "TESS"))
    probs = target.probs
    out = {"FPP": float(target.FPP), "NFPP": float(target.NFPP),
           "probs": {str(s): float(p) for s, p in zip(probs["scenario"], probs["prob"])}}
    print(json.dumps(out))


if __name__ == "__main__":
    try:
        main(sys.argv[1])
    except Exception as e:      # report, don't crash the caller
        import traceback
        print(json.dumps({"error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-1500:]}))
