"""Follow-up planning: what to observe, when, from where, with what, for a strong candidate.

For each candidate (typically the shortlist) this produces:

1. **A refined ephemeris.** Every individually detected transit is timed (box slid across
   it), and a weighted line through epoch vs time gives the period and mid-time with
   uncertainties. Predictions use these, so the windows widen honestly with time.
2. **Upcoming transits** for the next ``days`` days: mid-time, ingress and egress, and the
   1-sigma timing uncertainty.
3. **Observability** of each transit from a list of sites (``SITES``, plus your own in
   ~/.config/lmc-transits/sites.json): the full transit with 30 min of baseline either side,
   with the target above 30 deg altitude and the Sun below -12 deg (nautical night).
4. **What to request**, from the vetting results and the star:
   - ground-based time-series photometry (TFOP SG1): to see the transit on target with
     arcsecond seeing and clear neighbours ("NEB check"). With the depth each neighbour
     within 2.5' would need, and the expected SNR on target for 0.4 m and 1 m telescopes;
   - high-resolution imaging (TFOP SG3: speckle / adaptive optics): if Gaia RUWE suggests
     a companion, or a star within a few arcsec could be the source;
   - reconnaissance spectroscopy (TFOP SG2): rules out stellar companions (km/s RV
     variations), gives Teff, log g and metallicity; for halo stars, the first check of
     the accreted/in-situ origin;
   - precise radial velocities (TFOP SG4): the mass. With the expected semi-amplitude K for
     a mass guessed from the radius, and the class of spectrograph that reaches it.
5. **A CTOI sheet**: the fields ExoFOP asks for when submitting a community TOI.

Writes jobs/<search_job>/followup/<tic>.json and the generated docs/followup-plan.md. The
how-to (who to ask, how to join TFOP, how to submit) is in docs/followup.md.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from .. import config

BTJD = 2457000.0
# Observatory sites (name, lat, lon, elevation m). The Las Cumbres Observatory network,
# which TFOP SG1 uses heavily, plus two well-known amateur-friendly latitudes. Add your
# own in ~/.config/lmc-transits/sites.json: [{"name": ..., "lat": ..., "lon": ..., "elev": ...}].
SITES = [
    {"name": "LCO Siding Spring (Australia)", "lat": -31.273, "lon": 149.071, "elev": 1116},
    {"name": "LCO CTIO (Chile)", "lat": -30.167, "lon": -70.805, "elev": 2198},
    {"name": "LCO SAAO (South Africa)", "lat": -32.380, "lon": 20.810, "elev": 1460},
    {"name": "LCO McDonald (Texas)", "lat": 30.680, "lon": -104.015, "elev": 2070},
    {"name": "LCO Teide (Tenerife)", "lat": 28.300, "lon": -16.512, "elev": 2390},
    {"name": "LCO Haleakala (Hawaii)", "lat": 20.707, "lon": -156.258, "elev": 3055},
]
USER_SITES = Path.home() / ".config" / "lmc-transits" / "sites.json"
G = 6.674e-11
MSUN, RSUN, MJUP, RJUP, MEARTH = 1.989e30, 6.957e8, 1.898e27, 7.149e7, 5.972e24


def sites():
    s = list(SITES)
    if USER_SITES.exists():
        try:
            s = json.loads(USER_SITES.read_text()) + s
        except Exception:
            pass
    return s


# ---------------------------------------------------------------- ephemeris

def refine_ephemeris(lc, period, t0, dur):
    """Weighted linear fit to individual transit times. Returns (P, sigma_P, t0, sigma_t0, n)
    with t0 moved to the middle of the data (smallest uncertainty) — or the inputs with a
    rough error if fewer than 3 transits are timed."""
    t, y, e = lc["t"], lc["y"], lc["e"]
    ep_all = np.round((t - t0) / period).astype(int)
    shifts = np.linspace(-0.6 * dur, 0.6 * dur, 61)
    E, T, S = [], [], []
    for n in np.unique(ep_all):
        tc = t0 + n * period
        m = np.abs(t - tc) < 2 * dur
        if m.sum() < 10:
            continue
        tt, yy, ww = t[m], y[m], 1 / e[m] ** 2
        snr = []
        for s in shifts:
            inn = np.abs(tt - tc - s) < dur / 2
            if inn.sum() < 2 or (~inn).sum() < 3:
                snr.append(-np.inf)
                continue
            d = np.sum(ww[~inn] * yy[~inn]) / ww[~inn].sum() - np.sum(ww[inn] * yy[inn]) / ww[inn].sum()
            snr.append(d / np.sqrt(1 / ww[inn].sum() + 1 / ww[~inn].sum()))
        snr = np.array(snr)
        k = int(np.argmax(snr))
        if snr[k] < 4:
            continue
        E.append(n)
        T.append(tc + shifts[k])
        S.append(max(dur / (2 * snr[k]), 3 * (shifts[1] - shifts[0])))
    if len(E) < 3:
        span = (t.max() - t.min()) / period
        return period, dur / max(span, 1) / 2, t0, dur / 4, len(E)
    E, T, S = np.array(E, float), np.array(T), np.array(S)
    w = 1 / S**2
    Em = np.sum(w * E) / w.sum()                     # reference epoch: weighted middle
    A = np.c_[np.ones_like(E), E - Em]
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    c = cov @ (A.T @ (w * T))
    resid = T - A @ c
    scale = max(1.0, np.sqrt(np.sum(w * resid**2) / max(len(E) - 2, 1)))   # inflate if timing scatter > errors
    t_mid, P = c
    sig_t, sig_P = np.sqrt(np.diag(cov)) * scale
    return float(P), float(sig_P), float(t_mid), float(sig_t), len(E)


def predict(P, sig_P, t_ref, sig_t, dur, start_bjd, days):
    """Upcoming transits between start_bjd and start_bjd + days (BJD_TDB)."""
    n0 = int(np.ceil((start_bjd - t_ref) / P))
    n1 = int(np.floor((start_bjd + days - t_ref) / P))
    out = []
    for n in range(n0, n1 + 1):
        mid = t_ref + n * P
        out.append({"epoch": n, "mid_bjd": float(mid), "ingress_bjd": float(mid - dur / 2), "egress_bjd": float(mid + dur / 2),
                    "sigma_min": float(np.hypot(sig_t, n * sig_P) * 1440)})
    return out


# ---------------------------------------------------------------- observability

def observability(ra, dec, transits, dur, site_list=None, min_alt=30.0, sun_max=-12.0, baseline_h=0.5):
    """For each transit and site: is the whole transit (plus baseline) observable at night
    with the target high enough? Returns {site: [bool per transit]} and a list of the
    observable (transit, site) pairs."""
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
    from astropy.time import Time
    site_list = site_list or sites()
    star = SkyCoord(ra * u.deg, dec * u.deg)
    good = []
    for tr in transits:
        pad = baseline_h / 24 + tr["sigma_min"] / 1440
        tt = Time(np.linspace(tr["ingress_bjd"] - pad, tr["egress_bjd"] + pad, 12), format="jd", scale="tdb")
        sun = get_sun(tt)
        tr["sites"] = []
        for s in site_list:
            loc = EarthLocation.from_geodetic(s["lon"] * u.deg, s["lat"] * u.deg, s.get("elev", 0) * u.m)
            frame = AltAz(obstime=tt, location=loc)
            alt = star.transform_to(frame).alt.deg
            salt = sun.transform_to(frame).alt.deg
            if np.all(alt > min_alt) and np.all(salt < sun_max):
                tr["sites"].append(s["name"])
                good.append((tr, s["name"], float(alt.min())))
    return good


# ---------------------------------------------------------------- what to ask for

def ground_snr(depth, dur_h, vmag, aperture_m):
    """Rough SNR of one transit seen from the ground: photon noise for the aperture (TESS-band
    star, ~45% total efficiency, 2-min cadence) plus scintillation (Young's formula, airmass
    1.3, 2000 m) and a 0.5 ppt systematic floor per 2 min. Good to a factor of ~2."""
    if not (vmag and np.isfinite(vmag)):
        return np.nan
    area = np.pi * (aperture_m / 2) ** 2                                  # m^2
    # A V = 0 star gives ~1e6 photons/s/cm^2 over a ~1000 A optical band = 1e10 /s/m^2;
    # ~45% overall throughput (atmosphere, optics, detector).
    phot_per_s = 1e10 * 10 ** (-0.4 * vmag) * area * 0.45
    n_ph = phot_per_s * 120
    sig_phot = 1 / np.sqrt(max(n_ph, 1))
    sig_scint = 0.09 * (aperture_m * 100) ** (-2 / 3) * 1.3**1.75 * np.exp(-2000 / 8000) / np.sqrt(2 * 120)
    sig = np.sqrt(sig_phot**2 + sig_scint**2 + 5e-4**2)
    n_in = dur_h * 30
    return float(depth / sig * np.sqrt(n_in))


def mass_guess(rp_rjup):
    """Rough planet mass (M_J) from radius: Chen & Kipping (2017)-like regimes. Giants are
    ~0.3-3 M_J at ~1 R_J (radius stops growing with mass), so their K is uncertain by ~10x."""
    if rp_rjup is None or not np.isfinite(rp_rjup):
        return np.nan
    re = rp_rjup * 11.21
    if re < 2.0:
        return float(re**3.7 * MEARTH / MJUP * 0.9)
    if re < 11:
        return float(17.0 * (re / 3.9) ** 1.7 * MEARTH / MJUP)          # Neptune-like regime, scaled from Neptune
    return 1.0


def rv_semi_amplitude(m_jup, period_d, mstar):
    """K (m/s) for a circular orbit, edge-on."""
    if not (np.isfinite(m_jup) and mstar and np.isfinite(mstar)):
        return np.nan
    return float((2 * np.pi * G / (period_d * 86400)) ** (1 / 3) * m_jup * MJUP / (mstar * MSUN) ** (2 / 3))


def recommendations(cand, report_tests, star, gaia, neighbours, rp_rjup):
    """The observations that would settle this candidate's open questions, with reasons."""
    t = {x["test"]: x for x in report_tests}
    depth, dur_h = cand["depth"], cand["duration"] * 24
    tmag = star.get("Tmag")
    vmag = tmag + 0.5 if tmag else gaia.get("g")
    recs = []
    # Ground photometry: always the first step.
    snr04, snr1 = ground_snr(depth, dur_h, vmag, 0.4), ground_snr(depth, dur_h, vmag, 1.0)
    neb = []
    g_t = gaia.get("g") or 12.0
    total = 1.0 + sum(10 ** (-0.4 * (n["g"] - g_t)) for n in neighbours if n.get("g") is not None and n["sep"] < 126)
    for n in neighbours:
        if n.get("g") is None or n["sep"] > 150:
            continue
        f = 10 ** (-0.4 * (n["g"] - g_t))
        need = depth * total / f
        if need < 1.0:
            neb.append({"source_id": n["source_id"], "sep_arcsec": round(n["sep"], 1), "g": round(n["g"], 2),
                        "eclipse_depth_needed": round(need, 4)})
    neb.sort(key=lambda r: r["sep_arcsec"])
    recs.append({"type": "ground photometry (TFOP SG1)", "priority": 1,
                 "why": "see the transit on the target with arcsecond seeing, and check every neighbour that could "
                        "mimic it (the 'NEB check'); also refines the ephemeris",
                 "feasibility": f"expected SNR per transit ~{snr04:.0f} with a 0.4 m, ~{snr1:.0f} with a 1 m telescope "
                                f"(depth {depth * 1e3:.2f} ppt, {dur_h:.1f} h, V ~ {vmag:.1f})" if np.isfinite(snr04) else "unknown",
                 "neighbours_to_check": neb[:15]})
    # High-resolution imaging.
    ruwe = gaia.get("ruwe")
    close = [n for n in neighbours if n.get("sep", 99) < 5]
    pix = t.get("pixels", {})
    if (ruwe and ruwe > 1.2) or close or "unresolved" in (pix.get("reason") or "") or "too close" in (pix.get("reason") or ""):
        recs.append({"type": "high-resolution imaging (TFOP SG3: speckle or adaptive optics)", "priority": 2,
                     "why": "look for companions closer than Gaia or TESS can resolve" +
                            (f" (Gaia RUWE {ruwe:.2f})" if ruwe else "") + (f"; {len(close)} Gaia star(s) within 5\"" if close else ""),
                     "feasibility": "speckle imagers on 4-8 m telescopes reach ~0.05\"; widely done for TOIs"})
    # Reconnaissance spectroscopy.
    recs.append({"type": "reconnaissance spectroscopy (TFOP SG2)", "priority": 2,
                 "why": "two or more spectra at opposite phases rule out a stellar companion (km/s velocity changes) "
                        "and give Teff, log g and metallicity" +
                        ("; for a halo star also [Fe/H] and [alpha/Fe], the test of a dwarf-galaxy origin"
                         if star.get("population") in ("accreted", "unclassified", "in_situ", "halo_vtan") else ""),
                 "feasibility": "1-2 m class spectrographs (e.g. TRES, CHIRON, FIES) reach V ~ 12-13 in under an hour"
                 if vmag and vmag < 13.5 else "faint for reconnaissance spectrographs (V > 13.5): needs a larger telescope"})
    # Precise RVs.
    mstar = gaia.get("mass_flame") or star.get("mass")
    mguess = mass_guess(rp_rjup)
    K = rv_semi_amplitude(mguess, cand["period"], mstar)
    if np.isfinite(K):
        inst = ("mid-precision spectrographs (~10-30 m/s: e.g. CHIRON, TRES, FEROS)" if K > 50
                else "high-precision spectrographs (~1-5 m/s: e.g. HARPS, NEID, ESPRESSO)" if K > 5
                else "the most precise spectrographs only (ESPRESSO-class), and many visits")
        recs.append({"type": "precise radial velocities (TFOP SG4)", "priority": 3,
                     "why": "measure the companion's mass: a planet, a brown dwarf or a star",
                     "feasibility": f"expected K ~ {K:.0f} m/s for ~{mguess:.2g} M_J (a guess from the radius; giants span "
                                    f"~0.3-3 M_J) -> {inst}; V ~ {vmag:.1f}"})
    return recs


def ctoi_sheet(tic, P, sig_P, t_ref, sig_t, cand, rp_rjup, notes):
    """The fields ExoFOP asks for when submitting a community TOI (CTOI), in its units. Copy them
    into ExoFOP's current CTOI upload form/template (docs/followup.md)."""
    return {"TIC ID": int(tic), "Period (days)": round(P, 7), "Period unc (days)": round(sig_P, 7),
            "Epoch (BJD_TDB)": round(t_ref + BTJD, 5), "Epoch unc (days)": round(sig_t, 5),
            "Depth (ppm)": int(round(cand["depth"] * 1e6)), "Duration (hours)": round(cand["duration"] * 24, 3),
            "Planet radius (R_Earth)": round(rp_rjup * 11.21, 2) if rp_rjup and np.isfinite(rp_rjup) else None,
            "Notes": notes}


# ---------------------------------------------------------------- finding chart

def finding_chart(path, tic, ra, dec, neighbours_to_check, fov_arcmin=5.0):
    """A finding chart for observers: DSS2 red image (CDS hips2fits) with the target, the
    neighbours to check for eclipses, a scale bar and north/east arrows."""
    import io

    import httpx
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    url = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"
    params = {"hips": "CDS/P/DSS2/red", "width": 600, "height": 600, "fov": fov_arcmin / 60, "ra": ra, "dec": dec,
              "projection": "TAN", "format": "png"}
    r = httpx.get(url, params=params, timeout=120)
    r.raise_for_status()
    img = plt.imread(io.BytesIO(r.content), format="png")
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.imshow(img, cmap="gray_r" if img.ndim == 2 else None, origin="upper")
    scale = 600 / (fov_arcmin * 60)                     # pixels per arcsec
    c = 300

    def xy(r_, d_):
        dx = (r_ - ra) * np.cos(np.radians(dec)) * 3600 * scale
        dy = (d_ - dec) * 3600 * scale
        return c - dx, c - dy                         # east left, north up
    ax.plot([c - 25, c - 8], [c, c], color="#00c8ff", lw=2)
    ax.plot([c, c], [c - 25, c - 8], color="#00c8ff", lw=2)
    ax.text(c + 12, c - 12, f"TIC {tic}", color="#00c8ff", fontsize=10, weight="bold")
    for n in neighbours_to_check[:12]:
        x, y = xy(n["ra"], n["dec"])
        ax.add_patch(plt.Circle((x, y), 12, fill=False, color="#ff4d6d", lw=1.4))
        ax.text(x + 14, y + 4, f"{n['sep_arcsec']:.0f}\"", color="#ff4d6d", fontsize=8)
    ax.plot([20, 20 + 60 * scale], [580, 580], color="k", lw=3)
    ax.text(20, 570, "1'", fontsize=9)
    ax.annotate("", xy=(570, 30), xytext=(570, 80), arrowprops={"arrowstyle": "->", "color": "w"})
    ax.annotate("", xy=(520, 80), xytext=(570, 80), arrowprops={"arrowstyle": "->", "color": "w"})
    ax.text(570, 22, "N", color="w", ha="center", va="bottom", fontsize=10)
    ax.text(510, 80, "E", color="w", ha="right", va="center", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"TIC {tic}: {fov_arcmin:.0f}' field, DSS2 red (epoch ~1990); markers at Gaia 2016 positions\n"
                 "cyan: target; red circles: neighbours to check for eclipses (sep)", fontsize=9)
    fig.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    return path


# ---------------------------------------------------------------- driver

def plan(tics, search_job="halo-search-v2", days=365, log=print):
    """Follow-up plans for the given TICs (from the search job's candidates)."""
    from astropy.time import Time

    from . import tess
    from .jobs import fetch_results, vet_payloads
    from .vet import VetTaskConfig, prepare
    d = config.DATA_DIR / "jobs" / search_job / "followup"
    d.mkdir(parents=True, exist_ok=True)
    pls = {p["star"]["tic"]: p for p in vet_payloads(search_job, tics=list(tics), log=lambda *a: None)}
    vet_rows = {}
    try:
        from ..cli import _coord
        coord = _coord(type("A", (), {"coordinator": None})())
        for r in fetch_results(coord, search_job):
            if r["object_id"] in tics:
                vet_rows[r["object_id"]] = r
    except Exception as e:
        log(f"(no vetting details from the coordinator: {e})")
    now_bjd = Time.now().tdb.jd
    out = []
    for tic in tics:
        p = pls.get(tic)
        if p is None:
            log(f"TIC {tic}: not a candidate of {search_job}")
            continue
        star, cand, gaia = p["star"], p["cand"], p["gaia"]
        sectors = []
        for s in star["sectors"]:
            path = tess.download(s["uri"], config.DATA_DIR / "cache")
            t, f, e = tess.read_lightcurve(path, s["provenance"])
            sectors.append((int(s["sector"]), t, f, e, float(s["exptime"])))
        lc = prepare(sectors, VetTaskConfig())
        P, sP, tref, st, n_timed = refine_ephemeris(lc, cand["period"], cand["t0_btjd"], cand["duration"])
        trs = predict(P, sP, tref + BTJD, st, cand["duration"], now_bjd, days)
        good = observability(gaia["ra"], gaia["dec"], trs, cand["duration"])
        r = vet_rows.get(tic, {})
        vd = r.get("vet_detail") or {}
        tests = vd.get("tests", [])
        rp = (r.get("extra") or {}).get("rp_rjup")
        recs = recommendations(cand, tests, star, gaia, p["neighbours"], rp)
        doubts = [f"{x['test']}: {x['reason']}" for x in tests if x["verdict"] in ("warn", "fail")]
        notes = (f"Halo star ({star.get('population')}), Gaia DR3 {star['source_id']}. Found in an independent BLS search of "
                 f"TESS FFI light curves of nearby halo stars; passed catalogue checks and pixel/aperture/ground-photometry "
                 f"vetting. Open questions: " + ("; ".join(doubts) if doubts else "none flagged"))[:900]
        res = {"tic": tic, "source_id": star["source_id"], "ra": gaia["ra"], "dec": gaia["dec"], "vmag_est": (star.get("Tmag") or np.nan) + 0.5,
               "g": gaia.get("g"), "population": star.get("population"),
               "ephemeris": {"period": P, "sigma_period": sP, "t_ref_bjd": tref + BTJD, "sigma_t_ref": st, "n_transits_timed": n_timed,
                             "duration_h": cand["duration"] * 24, "depth_ppm": cand["depth"] * 1e6},
               "transits": trs, "observable": [{"mid_bjd": tr["mid_bjd"], "utc": Time(tr["mid_bjd"], format="jd", scale="tdb").utc.iso[:16],
                                                "site": site, "min_alt": round(alt, 1), "sigma_min": round(tr["sigma_min"], 1)}
                                               for tr, site, alt in good],
               "recommendations": recs, "vetting_verdict": r.get("vet"), "open_questions": doubts,
               "ctoi": ctoi_sheet(tic, P, sP, tref, st, cand, rp, notes), "made": time.time()}
        try:
            nb_pos = {n["source_id"]: n for n in p["neighbours"]}
            chk = [{**nb_pos[x["source_id"]], **x} for x in recs[0].get("neighbours_to_check", []) if x["source_id"] in nb_pos]
            finding_chart(d / f"{tic}_chart.png", tic, gaia["ra"], gaia["dec"], chk)
            res["finding_chart"] = f"{tic}_chart.png"
        except Exception as ex:
            log(f"  finding chart failed: {ex}")
        (d / f"{tic}.json").write_text(json.dumps(res, default=lambda o: None if isinstance(o, float) and not np.isfinite(o) else str(o), indent=1))
        out.append(res)
        log(f"TIC {tic}: P = {P:.6f} +- {sP:.6f} d ({n_timed} transits timed); {len(trs)} transits in {days} d, "
            f"{len(good)} observable (transit, site) pairs")
    write_doc(out, search_job)
    return out


def write_doc(plans, search_job, out=None):
    from ..version import code_version
    L = [f"# Follow-up plan ({search_job})\n",
         f"Generated by `lmc halo followup` (code {code_version()}, {time.strftime('%Y-%m-%d %H:%M %Z')}); do not edit by hand. "
         "How to act on it: [followup.md](followup.md). Method: `src/lmc_transits/halo/followup.py`. Times are BJD_TDB / UTC; "
         "observability = whole transit + 30 min either side, target above 30 deg, Sun below -12 deg.\n"]
    for p in plans:
        e = p["ephemeris"]
        L.append(f"## TIC {p['tic']} (Gaia DR3 {p['source_id']}, {p['population']})\n")
        L.append(f"RA {p['ra']:.5f}, Dec {p['dec']:+.5f} (J2016), V ~ {p['vmag_est']:.1f}. Vetting: **{p.get('vetting_verdict')}**.\n")
        L.append(f"- Period **{e['period']:.6f} ± {e['sigma_period']:.6f} d**, mid-transit {e['t_ref_bjd']:.5f} ± "
                 f"{e['sigma_t_ref'] * 1440:.1f} min BJD_TDB ({e['n_transits_timed']} transits timed); depth {e['depth_ppm']:.0f} ppm; "
                 f"duration {e['duration_h']:.2f} h")
        if p["open_questions"]:
            L.append("- Open questions: " + "; ".join(q.replace("|", "/") for q in p["open_questions"]))
        L.append("\n**What to ask for**\n")
        for r in p["recommendations"]:
            L.append(f"{r['priority']}. **{r['type']}**: {r['why']}. *{r['feasibility']}*.")
            if r.get("neighbours_to_check"):
                L.append(f"   Neighbours to check for eclipses (within 150\"): " + ", ".join(
                    f"Gaia DR3 {n['source_id']} ({n['sep_arcsec']}\", G={n['g']}, needs {100 * n['eclipse_depth_needed']:.1f}%)"
                    for n in r["neighbours_to_check"][:8]))
        L.append("\n**Next observable transits**\n")
        if p["observable"]:
            L.append("| Mid-transit (UTC) | ± (min) | Site | Lowest altitude |")
            L.append("|---|---|---|---|")
            for o in p["observable"][:12]:
                L.append(f"| {o['utc']} | {o['sigma_min']:.0f} | {o['site']} | {o['min_alt']:.0f}° |")
        else:
            L.append("_None fully observable from the listed sites in the window._")
        L.append("\n**CTOI fields**\n")
        L.append("| Field | Value |")
        L.append("|---|---|")
        for k, v in p["ctoi"].items():
            L.append(f"| {k} | {str(v).replace('|', '/')} |")
        L.append("")
    path = Path(out) if out else Path(__file__).resolve().parents[3] / "docs" / "followup-plan.md"
    path.write_text("\n".join(L) + "\n")
    return path
