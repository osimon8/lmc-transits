"""Deblended light curves of the target and every neighbour, from TESScut cubes.

Each frame of the cutout is fitted as a sum of PSFs at the Gaia positions of the target
and its neighbours (proper motion applied; PSF width and offset calibrated on the direct
image), plus a background plane: forced, deblended photometry, one linear solve for all
frames. Each star's amplitude series is its own light curve. Folding them at the candidate's
ephemeris shows *which* star dims and *by how much*, which turns the pixel test's "where
is the source" into "this star eclipses by X%".

Stars closer than 0.3 px (~6") to a brighter one are merged into it: TESS can't separate
them. Stars within 1 px share light in the fit; a dip shared between such a pair is
reported as unresolved.

Verdict (test "deblend"):
- pass: the target's own light curve dips by roughly the light-curve depth (0.4-2.5x,
  >= 3 sigma) and no neighbour shows a significant eclipse that could make the dip;
- fail: a neighbour >= 1 px away shows the eclipse (>= 5 sigma) at a depth able to make
  the dip, and the target doesn't;
- warn: both dip, or the dipping neighbour is within 1 px of the target;
- n/a: no cutouts, or neither shows anything.
"""
from __future__ import annotations

import numpy as np

from .search import detrend
from .vet import (_psf, _verdict, epoch_year, fit_direct, star_pixels, transit_mask)

G_RANGE = 4.0          # neighbours down to G_target + 4
MERGE_PX = 0.3
UNRESOLVED_PX = 1.0


def _stars(ra, dec, gaia_target, neighbours):
    stars = [{"source_id": str(gaia_target.get("source_id")), "ra": ra, "dec": dec, "pmra": gaia_target.get("pmra"),
              "pmdec": gaia_target.get("pmdec"), "g": gaia_target.get("g"), "sep": 0.0}]
    stars += [dict(n) for n in neighbours]
    return stars


def deblend_sector(cube_t, cube, q, wcs, stars, g_target):
    """Amplitude light curves (n_frames x n_stars) for one sector. Returns (t, amps, kept
    star indices, x, y, sigma, merged [(star, merged into)]) or None."""
    good = (q == 0) & np.isfinite(cube_t) & np.all(np.isfinite(cube), axis=(1, 2))
    if good.sum() < 50:
        return None
    t, frames = cube_t[good], cube[good]
    direct = np.median(frames, axis=0)
    st = {k: np.array([s.get(k) if s.get(k) is not None else np.nan for s in stars], float)
          for k in ("ra", "dec", "pmra", "pmdec", "g")}
    xs, ys = star_pixels(wcs, st, epoch_year(np.nanmedian(t)))
    ny, nx = direct.shape
    g = np.nan_to_num(st["g"], nan=99.0)
    inside = (xs > -1) & (xs < nx) & (ys > -1) & (ys < ny)
    keep = np.flatnonzero(inside & (g < g_target + G_RANGE))
    keep = np.unique(np.r_[0, keep])
    rel = 10 ** (-0.4 * (g - g_target))
    dx, dy, sigma = fit_direct(direct, xs[keep], ys[keep], rel[keep])
    x, y = xs + dx, ys + dy
    # merge near-duplicates into the brighter star (the target always survives)
    order = sorted(keep, key=lambda i: (i != 0, g[i]))
    chosen, merged = [], []
    for i in order:
        near = [j for j in chosen if np.hypot(x[i] - x[j], y[i] - y[j]) <= MERGE_PX]
        if near:
            merged.append((int(i), int(near[0])))
        else:
            chosen.append(i)
    chosen = np.array(chosen)
    yy, xx = np.mgrid[0:ny, 0:nx]
    cols = [_psf(nx, ny, x[i], y[i], sigma).ravel() for i in chosen]
    cols += [np.ones(nx * ny), (xx - nx / 2).ravel() / nx, (yy - ny / 2).ravel() / ny]
    A = np.array(cols).T
    P = np.linalg.pinv(A)
    amps = frames.reshape(len(frames), -1) @ P.T          # (n_frames, n_cols)
    return t, amps[:, :len(chosen)], chosen, x, y, sigma, merged


def _box_depth(t, y, P, t0, dur):
    ph = np.abs((t - t0 + 0.5 * P) % P - 0.5 * P)
    inn, out = ph < 0.4 * dur, (ph > 0.75 * dur) & (ph < 3 * dur)
    if inn.sum() < 3 or out.sum() < 10:
        return np.nan
    return float(np.mean(y[out]) - np.mean(y[inn]))


def star_depth(t, flux, P, t0, dur, n_null=60, seed=0):
    """Depth at the ephemeris, with an error from the same box at random phases."""
    med = np.nanmedian(flux)
    if not np.isfinite(med) or med <= 0:
        return np.nan, np.nan
    y = flux / med
    ok, yd = detrend(t, y, max(0.75, 3 * dur), mask=transit_mask(t, (P, t0, dur)))
    t, y = t[ok], yd[ok] - 1.0
    d = _box_depth(t, y, P, t0, dur)
    rng = np.random.default_rng(seed)
    null = [_box_depth(t, y, P, t0 + P * (0.15 + 0.7 * rng.random()), dur) for _ in range(n_null)]
    null = np.array([v for v in null if np.isfinite(v)])
    err = float(1.4826 * np.median(np.abs(null - np.median(null)))) if len(null) > 10 else np.nan
    return d, err


def deblend_test(tic, ra, dec, gaia_target, neighbours, cubes, period, t0, dur, depth):
    """cubes: [(sector, cube_t, cube, quality, wcs)]. Returns (verdict, per-star table)."""
    stars = _stars(ra, dec, gaia_target, neighbours)
    g_t = gaia_target.get("g") if gaia_target.get("g") is not None else 12.0
    per, merged_into_target = {}, set()
    for sector, cube_t, cube, q, wcs in cubes:
        res = deblend_sector(cube_t, cube, q, wcs, stars, g_t)
        if res is None:
            continue
        t, amps, chosen, x, y, sigma, merged = res
        merged_into_target |= {i for i, j in merged if j == 0}
        f_target = float(np.nanmedian(amps[:, 0]))
        for k, i in enumerate(chosen):
            # A star that can't lose 0.3x the light the dip needs even by vanishing completely
            # can't be the source: keep it in the PSF fit, skip measuring its depth (each
            # measurement is a detrending; this was ~30% of a vetting task's compute).
            if k > 0 and float(np.nanmedian(amps[:, k])) < 0.3 * depth * f_target:
                continue
            d, e = star_depth(t, amps[:, k], period, t0, dur)
            if np.isfinite(d) and np.isfinite(e) and e > 0:
                per.setdefault(int(i), []).append((d, e, float(np.hypot(x[i] - x[0], y[i] - y[0])), float(np.nanmedian(amps[:, k]))))
    if 0 not in per:
        return _verdict("deblend", "n/a", "no usable cutouts"), []
    rows = []
    for i, v in per.items():
        d, e, sep_px, flux = np.array(v).T
        w = 1 / e**2
        dm, em = float(np.sum(w * d) / w.sum()), float(1 / np.sqrt(w.sum()))
        rows.append({"star": i, "source_id": str(stars[i].get("source_id")), "g": stars[i].get("g"),
                     "sep_arcsec": float(stars[i].get("sep") or 0.0), "sep_px": float(np.median(sep_px)),
                     "flux": float(np.median(flux)), "depth": dm, "err": em, "snr": dm / em if em > 0 else 0.0})
    tgt = next(r for r in rows if r["star"] == 0)
    f_t = max(tgt["flux"], 1e-9)
    # A neighbour can make the dip if the flux it loses ~ the flux the dip needs: depth_i * F_i ~ depth * F_t.
    for r in rows:
        r["flux_loss_ratio"] = (r["depth"] * r["flux"]) / (depth * f_t) if depth > 0 else np.nan
    ratio_t = tgt["depth"] / depth if depth > 0 else np.nan
    target_ok = tgt["snr"] >= 3 and 0.4 <= ratio_t <= 2.5
    # depth <= 1: a star can't lose more than all its light. Faint neighbours whose fitted flux
    # is near zero gave "801%" and "1374%" eclipses (inject-vet-v6, halo-search-v2-vet-v5).
    culprits = [r for r in rows if r["star"] != 0 and r["snr"] >= 5 and 0 < r["depth"] <= 1.0 and r["flux"] > 0
                and (r["flux_loss_ratio"] or 0) > 0.3]
    # Unresolved: neighbours merged into the target that are bright enough to make the dip.
    unresolved = []
    for i in sorted(merged_into_target):
        gi = stars[i].get("g")
        if gi is None:
            continue
        f_rel = 10 ** (-0.4 * (gi - g_t))
        if depth * (1 + f_rel) / f_rel < 1.0:
            unresolved.append({"source_id": str(stars[i].get("source_id")), "g": gi, "sep_arcsec": float(stars[i].get("sep") or 0)})
    nums = dict(target_depth=tgt["depth"], target_err=tgt["err"], target_snr=tgt["snr"], target_ratio=ratio_t,
                n_stars=len(rows), unresolved=unresolved,
                culprits=[{k: r[k] for k in ("source_id", "g", "sep_arcsec", "depth", "snr", "flux_loss_ratio")}
                          for r in sorted(culprits, key=lambda r: -r["snr"])[:3]])
    # The star losing the most light is the eclipser; a bright one's eclipse leaks into the
    # fitted amplitudes of everything near it (TIC 94043169: a 33% eclipse 101" away also
    # "dimmed" the target and two other neighbours).
    if culprits:
        c = max(culprits, key=lambda r: r["flux_loss_ratio"])
        if c["flux_loss_ratio"] > 3 * max(ratio_t if np.isfinite(ratio_t) else 0, 0.1) and c["sep_px"] >= UNRESOLVED_PX:
            return _verdict("deblend", "fail", f"the dimming star is Gaia DR3 {c['source_id']} ({c['sep_arcsec']:.0f}\", G={c['g']:.1f}): "
                            f"its own light curve shows a {100 * c['depth']:.2f}% eclipse ({c['snr']:.0f} sigma), losing "
                            f"{c['flux_loss_ratio']:.0f}x the light the dip needs; the target's dip is leakage", **nums), rows
    if unresolved and target_ok and not culprits:
        u = unresolved[0]
        return _verdict("deblend", "warn", f"the dip is on the target's PSF ({ratio_t:.2f}x, {tgt['snr']:.0f} sigma), but Gaia DR3 "
                        f"{u['source_id']} ({u['sep_arcsec']:.1f}\", G={u['g']:.1f}) is too close to separate and bright "
                        "enough to be the source", **nums), rows
    if culprits and not target_ok:
        c = max(culprits, key=lambda r: r["snr"])
        if c["sep_px"] < UNRESOLVED_PX:
            return _verdict("deblend", "warn", f"Gaia DR3 {c['source_id']} ({c['sep_arcsec']:.0f}\", G={c['g']:.1f}) dips by "
                            f"{100 * c['depth']:.2f}% ({c['snr']:.0f} sigma) and the target doesn't, but they're within a pixel "
                            "(not cleanly separable)", **nums), rows
        return _verdict("deblend", "fail", f"the dimming star is Gaia DR3 {c['source_id']} ({c['sep_arcsec']:.0f}\", G={c['g']:.1f}): "
                        f"its own light curve shows a {100 * c['depth']:.2f}% eclipse ({c['snr']:.0f} sigma); the target's "
                        f"{1e6 * tgt['depth']:.0f} +- {1e6 * tgt['err']:.0f} ppm", **nums), rows
    if target_ok and culprits:
        return _verdict("deblend", "warn", f"the target dips as expected ({ratio_t:.2f}x, {tgt['snr']:.0f} sigma) but so does "
                        f"Gaia DR3 {culprits[0]['source_id']} ({culprits[0]['sep_arcsec']:.0f}\")", **nums), rows
    if target_ok:
        return _verdict("deblend", "pass", f"the target's own deblended light curve dips by {1e6 * tgt['depth']:.0f} ppm "
                        f"({ratio_t:.2f}x the light-curve depth, {tgt['snr']:.0f} sigma); no neighbour does", **nums), rows
    return _verdict("deblend", "n/a" if tgt["snr"] < 3 else "warn",
                    f"target {1e6 * tgt['depth']:.0f} +- {1e6 * tgt['err']:.0f} ppm ({ratio_t:.2f}x expected); "
                    "no neighbour shows the eclipse either", **nums), rows


def recheck(test):
    """Re-apply the physical-depth rule (0 < depth <= 1) to a deblend verdict stored before
    it existed (2026-10-19): a fail whose named culprits are all unphysical becomes n/a."""
    if test.get("verdict") != "fail" or not test.get("culprits"):
        return test
    ok = [c for c in test["culprits"] if 0 < (c.get("depth") or 0) <= 1.0]
    if ok:
        return test
    return dict(test, verdict="n/a", reason="deblending unreliable: the blamed neighbour's measured eclipse is unphysical "
                f"({100 * test['culprits'][0]['depth']:.0f}%: its fitted flux is near zero); was: " + test["reason"][:120])
