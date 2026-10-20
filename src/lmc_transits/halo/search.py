"""Transit search on TESS light curves of one star, reusing the detect/ machinery.

Differences from the Rubin search:
- Each sector is detrended with a robust sliding biweight (wotan), which removes stellar
  variability and residual systematics slower than ~3x the longest transit we look for.
- Data are binned to ``bin_minutes`` (2-min cadence carries no extra transit information
  for planets with hour-long transits, and binning makes the search ~5x cheaper).
- Each sector is treated as a separate "band": it gets its own free offset, and the
  "chromatic" vetting test becomes a sector-to-sector depth consistency test (a depth
  that differs between sectors points to contamination that changes with the aperture).
- Stellar radius and mass come from the TIC, not from an LMC magnitude relation.
"""

from __future__ import annotations

import io
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ..detect.bls import SearchConfig
from ..detect.pipeline import PipelineConfig, process_star
from ..detect.preprocess import PrepConfig
from ..detect.vetting import VetConfig, phase

BTJD_TO_MJD = 2457000.0 - 2400000.5


@dataclass
class TessSearchConfig:
    window_days: float = 0.75       # biweight window; keeps transits up to ~6 h intact
    trim_after_gap_days: float = 0.25   # drop scattered-light/thermal ramps after data gaps
    bin_minutes: float = 10.0
    pmin: float = 0.5
    pmax: float = 20.0
    min_points_per_sector: int = 100
    backend: str = "cpu"
    snr_min: float = 9.0            # higher than Rubin's 8: TESS has more red noise
    plot_snr_min: float = 9.0       # make diagnostic plots for anything above this
    # Null test: "invert" searches 2 - flux (dips become bumps, bumps become dips), so every
    # "detection" is noise or systematics with the same statistics as the real search.
    # "scramble" shuffles the TESS orbits in time (scramble_orbits): it keeps dip-only
    # systematics such as scattered light, which inversion turns into bumps.
    null: str = ""
    # v2: also search the inverted light curve in the same task and record its best signal
    # (null_snr, null_period, null_disposition): a per-star noise reference for free.
    with_null: bool = False
    # v2: skip BLS peaks whose transits mostly sit at data-gap edges (see PipelineConfig).
    max_gap_frac: float | None = None
    # v3: re-evaluate the peak at P/3..3P and keep the most significant (PipelineConfig.alias_refit).
    alias_refit: float = 0.0
    # v3: signals with signal-to-pink-noise below this become noise (PipelineConfig.pink_snr_min).
    pink_snr_min: float = 0.0
    # v5: decide the EB tests with red noise in their errors (PipelineConfig.red_noise_eb).
    red_noise_eb: bool = False
    # Re-decide a found signal on a light curve detrended with its transits masked. The
    # search's own detrending can't mask (the ephemeris is unknown), and the trend pulled
    # down around deep, long transits leaves dips elsewhere in phase that the secondary-
    # eclipse tests read as an EB (injected planets on > 1.6 R_sun hosts, inject-v3-red).
    # The re-decision is always recorded (disposition_masked*). With this switch a signal is
    # set aside as an EB only if the unmasked test *and* the masked, red-noise test agree.
    # Chosen 2026-10-19 (docs/audit-2026-10-19.md): halo injections lost at this stage
    # 9.4% -> 3.1% (hosts > 2.5 R_sun: 32.6% -> 9.4%); 753 Prsa EBs kept as EB 92.8% -> 91.8%.
    remask_eb: bool = False
    # v6: the BLS trial durations and the detrending window follow the star's density instead
    # of the Sun's. Transit duration scales as rho^(-1/3), so a 3 R_sun subgiant's transits are
    # ~3x a solar-density star's: beyond the largest box (2.53 T_ref) and longer than a third of
    # the 0.75-d window. inject-v2, SNR 50-100: recovered 93% for transits < 2 h, 51% at 6-8 h,
    # 24% above 12 h. Solar-type stars are unchanged (scale ~1, window stays 0.75 d).
    density_scaled: bool = False
    # v4: drop the star's camera-wide bad times (payload star["bad_times"], halo/badtimes.py).
    bad_times: bool = False
    # Multi-signal search: the payload's star["mask"] lists known signals ({period, t0 (MJD),
    # duration}); their transits are cut out (+-mask_widths durations) before searching, and
    # up to ``multi`` further signals are found, each masked in turn (see search_masked).
    multi: int = 0
    mask_widths: float = 1.0
    # "single": skip BLS; look for individual transit-like dips (long periods: 1-2 transits)
    # with single_events(). Thresholds are in units of the sector's own box-depth scatter.
    mode: str = ""
    single_durations_h: tuple = (1.5, 3.0, 6.0, 12.0)
    single_snr_min: float = 8.0
    single_bump_ratio: float = 1.5
    vet: dict = field(default_factory=dict)

    @classmethod
    def from_dict(cls, d):
        return cls(**{k: v for k, v in (d or {}).items() if k in cls.__dataclass_fields__})


def detrend(t, f, window_days, mask=None):
    """Biweight detrending; ``mask`` (True = in transit) keeps known transits out of the
    trend, so they aren't partly flattened away (as LEO-Vetter / Bashi et al. 2026 do)."""
    from wotan import flatten
    flat = flatten(t, f, method="biweight", window_length=window_days, edge_cutoff=0.0,
                   break_tolerance=0.5, mask=mask)
    ok = np.isfinite(flat)
    return ok, flat


def after_gaps(t, trim_days, gap_days=0.5):
    """Mask points within ``trim_days`` after the start of the data or any gap > gap_days."""
    starts = np.r_[t[0], t[1:][np.diff(t) > gap_days]]
    idx = np.searchsorted(starts, t, side="right") - 1
    return t - starts[idx] < trim_days


def bin_lightcurve(t, f, e, minutes):
    """Inverse-variance weighted bins of fixed width."""
    w = 1.0 / e**2
    width = minutes / 1440.0
    idx = np.floor((t - t.min()) / width).astype(np.int64)
    uniq, inv, cnt = np.unique(idx, return_inverse=True, return_counts=True)
    sw = np.bincount(inv, weights=w)
    tb = np.bincount(inv, weights=w * t) / sw
    fb = np.bincount(inv, weights=w * f) / sw
    eb = 1.0 / np.sqrt(sw)
    keep = cnt >= max(1, int(0.5 * np.median(cnt)))
    return tb[keep], fb[keep], eb[keep]


def drop_bad_times(sectors, windows):
    """Remove points inside bad windows [[t_start, t_end], ...] (BTJD)."""
    if not windows:
        return sectors
    w = np.asarray(windows, float)
    out = []
    for sector, t, f, e, exptime in sectors:
        bad = np.zeros(len(t), bool)
        for a, b in w:
            bad |= (t >= a) & (t <= b)
        out.append((sector, t[~bad], f[~bad], e[~bad], exptime))
    return out


def build_frame(tic, sectors, cfg: TessSearchConfig, ephem=None):
    """Long-format light curve (schema layout) from [(sector, t, f, e, exptime), ...].
    ephem = (period, t0 [BTJD], duration): detrend with those transits masked and a window of
    at least 3 durations (for re-deciding a found signal; see TessSearchConfig.remask_eb)."""
    parts = []
    for sector, t, f, e, exptime in sectors:
        if len(t) < cfg.min_points_per_sector:
            continue
        o = np.argsort(t)
        t, f, e = t[o], f[o], e[o]
        keep = ~after_gaps(t, cfg.trim_after_gap_days)
        t, f, e = t[keep], f[keep], e[keep]
        if len(t) < cfg.min_points_per_sector:
            continue
        if ephem is not None:
            P, t0, dur = ephem
            mask = np.abs((t - t0 + 0.5 * P) % P - 0.5 * P) < dur
            ok, flat = detrend(t, f, max(cfg.window_days, 3 * dur), mask=mask)
            if not ok.any():                       # wotan can't trend a sector that is mostly transit
                ok, flat = detrend(t, f, max(cfg.window_days, 3 * dur))
        else:
            ok, flat = detrend(t, f, cfg.window_days)
        t, f, e = t[ok], flat[ok], e[ok]
        if exptime < cfg.bin_minutes * 60 * 0.75:
            t, f, e = bin_lightcurve(t, f, e, cfg.bin_minutes)
        if len(t) < cfg.min_points_per_sector // 4:
            continue
        parts.append(pd.DataFrame({"object_id": int(tic), "mjd": t + BTJD_TO_MJD, "band": f"s{sector:03d}",
                                   "flux": f, "flux_err": e, "flag": False}))
    if not parts:
        return None
    return pd.concat(parts, ignore_index=True).sort_values("mjd").reset_index(drop=True)


DEFAULT_DURATION_FACTORS = (0.5, 0.75, 1.125, 1.69, 2.53)


def duration_scale(star):
    """Transit-duration scale of this star relative to a solar-density one: R / M^(1/3)
    (T ~ rho^(-1/3)), clipped to 0.3-4. Missing mass: 0.9 M_sun (halo turnoff stars)."""
    r, m = star.get("rad"), star.get("mass")
    r = float(r) if r is not None and np.isfinite(r) and r > 0 else 1.0
    m = float(m) if m is not None and np.isfinite(m) and m > 0 else 0.9
    return float(np.clip(r / m ** (1 / 3), 0.3, 4.0))


def scaled_window(cfg, scale):
    """Detrending window: at least 3x the central transit duration at pmax for this star
    (Hippke et al. 2019), never shorter than cfg.window_days, at most 2.5 d."""
    from ..detect.grids import reference_duration
    return float(np.clip(3 * reference_duration(cfg.pmax) * scale, cfg.window_days, 2.5))


def pipeline_config(cfg: TessSearchConfig, df, scale=1.0):
    days_with_data = df["mjd"].round(0).nunique()
    pmax = float(min(cfg.pmax, max(1.0, days_with_data / 3.0)))
    vet = VetConfig(**{"snr_min": cfg.snr_min, "odd_even_frac_min": 0.1, "secondary_frac_min": 0.1,
                       "chromatic_frac_min": 0.25, "ellipsoidal_frac_min": 0.1, **cfg.vet})
    return PipelineConfig(
        prep=PrepConfig(season_offsets=False, min_points_per_band=20),
        search=SearchConfig(pmin=cfg.pmin, pmax=pmax, band_factors={}, backend=cfg.backend,
                            min_baseline=None, duration_factors=tuple(f * scale for f in DEFAULT_DURATION_FACTORS)),
        vet=vet, min_points=200, max_gap_frac=cfg.max_gap_frac, alias_refit=cfg.alias_refit,
        pink_snr_min=cfg.pink_snr_min, red_noise_eb=cfg.red_noise_eb)


def null_transform(sectors, mode, seed=0):
    """Sector list transformed for a null test (see TessSearchConfig.null)."""
    if not mode:
        return sectors
    if mode == "invert":
        # Fluxes are relative (median 1), so 2 - f mirrors each sector about its median.
        return [(sector, t, 2.0 - f, e, exptime) for sector, t, f, e, exptime in sectors]
    if mode == "scramble":
        return scramble_orbits(sectors, seed)
    raise ValueError(f"unknown null mode {mode!r}")


def scramble_orbits(sectors, seed=0, min_gap=0.5):
    """Kepler DR25 / LEO-Vetter-style scrambling: split each sector into its TESS orbits
    (at its largest gap), shuffle the orbits across the star's timeline, and lay them out
    again with the original gap pattern. Periodic transits lose their ephemeris (each orbit
    moves by a non-multiple of the period); orbit-phase systematics such as scattered light
    at the start of an orbit stay where they are, which inversion can't preserve."""
    segs = []
    for sector, t, f, e, exptime in sectors:
        o = np.argsort(t)
        t, f, e = t[o], f[o], e[o]
        d = np.diff(t)
        cut = [0, len(t)]
        if len(d) and d.max() > min_gap:
            k = int(np.argmax(d)) + 1
            cut = [0, k, len(t)]
        for a, b in zip(cut[:-1], cut[1:]):
            if b - a > 1:
                segs.append((sector, t[a:b], f[a:b], e[a:b], exptime))
    if len(segs) < 2:
        return sectors
    slots = sorted(seg[1][0] for seg in segs)
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(segs))
    while len(segs) > 1 and np.all(order == np.arange(len(segs))):
        order = rng.permutation(len(segs))
    segs_by_start = sorted(segs, key=lambda sg: sg[1][0])
    out, prev_end = [], -np.inf
    for k, i in enumerate(order):
        sector, t, f, e, exptime = segs_by_start[i]
        start = max(slots[k], prev_end + 0.2)
        tt = t - t[0] + start
        prev_end = tt[-1]
        out.append((sector * 100 + k, tt, f, e, exptime))   # unique pseudo-sector per orbit
    return out


def search(tic, sectors, star, cfg: TessSearchConfig):
    """Search one star. Returns (row dict, PreparedLC or None, BLSResult or None)."""
    scale = duration_scale(star) if cfg.density_scaled else 1.0
    if cfg.density_scaled:
        from dataclasses import replace
        cfg = replace(cfg, window_days=scaled_window(cfg, scale))
    df = build_frame(tic, null_transform(sectors, cfg.null, seed=int(tic)), cfg)
    if df is None:
        return {"object_id": int(tic), "disposition": "noise", "flags": "no_usable_data"}, None, None
    pcfg = pipeline_config(cfg, df, scale)
    rstar, mstar = star.get("rad"), star.get("mass")
    rstar = float(rstar) if rstar is not None and np.isfinite(rstar) else None
    mstar = float(mstar) if mstar is not None and np.isfinite(mstar) else None
    row, lc, res = process_star(df, np.nan, pcfg, return_details=True, rstar=rstar, mstar=mstar)
    row["n_sectors"] = int(df["band"].nunique())
    row["pmax_searched"] = pcfg.search.pmax
    if row.get("disposition") in ("likely_eb", "candidate") and np.isfinite(row.get("period") or np.nan):
        try:
            _remask(tic, sectors, cfg, pcfg, row, rstar, mstar)
        except Exception as e:                  # a re-decision must never lose the search result
            row["flags_masked"] = f"remask_failed:{type(e).__name__}"
    if cfg.with_null and not cfg.null:
        from dataclasses import replace
        nrow, _, _ = search(tic, sectors, star, replace(cfg, null="invert", with_null=False))
        row["null_snr"], row["null_period"] = nrow.get("snr"), nrow.get("period")
        row["null_disposition"] = nrow.get("disposition")
        row["null_snr_pink"] = nrow.get("snr_pink")
    return row, lc, res


def _remask(tic, sectors, cfg, pcfg, row, rstar, mstar):
    from ..detect.pipeline import revet
    P, t0, dur = float(row["period"]), float(row["t0"]), float(row["duration"])
    df2 = build_frame(tic, null_transform(sectors, cfg.null, seed=int(tic)), cfg, ephem=(P, t0 - BTJD_TO_MJD, dur))
    if df2 is None:
        return
    m = revet(df2, P, t0, dur, pcfg, rstar=rstar, mstar=mstar)
    if m is None:
        return
    use_red = cfg.red_noise_eb
    row["disposition_masked"] = m["disposition_red"] if use_red else m["disposition"]
    row["flags_masked"] = m["flags_red"] if use_red else m["flags"]
    row["disposition_masked_white"], row["disposition_masked_red"] = m["disposition"], m["disposition_red"]
    row["sec_snr_masked"], row["depth_masked"] = m.get("sec_snr"), m.get("depth")
    if cfg.remask_eb and row.get("disposition") == "likely_eb" and m["disposition_red"] != "likely_eb":
        row["flags_unmasked"], row["disposition_unmasked"] = row["flags"], row["disposition"]
        row["disposition"] = m["disposition_red"]
        row["flags"] = ",".join([f for f in (m["flags_red"] or "").split(",") if f] + ["eb_not_confirmed_masked"])


def _plain(v):
    """JSON-safe scalar (numpy ints aren't; NaN -> None)."""
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v) if np.isfinite(v) else None
    return v


def mask_transits(df, signals, widths=1.0):
    """Drop the points within +-widths transit durations of each signal's transits."""
    keep = np.ones(len(df), bool)
    t = df["mjd"].values
    for sg in signals:
        P, t0, dur = float(sg["period"]), float(sg["t0"]), float(sg["duration"])
        dt = (t - t0 + 0.5 * P) % P - 0.5 * P
        keep &= np.abs(dt) > widths * max(dur, 1 / 24)
    return df[keep].reset_index(drop=True)


def relation(sig, masked):
    """How a new signal relates to an already-masked one: harmonic (alias), secondary
    eclipse (same period, half a period off: the masked signal is an EB) or independent."""
    for m in masked:
        P1, P2 = float(m["period"]), float(sig["period"])
        r = max(P1, P2) / min(P1, P2)
        if abs(r - 1) < 2e-3:
            ph = ((float(sig["t0"]) - float(m["t0"])) / P1) % 1
            return "secondary_eclipse" if abs(ph - 0.5) < 0.05 else "same_period"
        n = round(r)
        if n <= 6 and abs(r - n) < 2e-3 * n:
            return f"harmonic_x{n}" if P2 < P1 else f"subharmonic_x{n}"
    # Near-resonant ratios (3:2, 2:1 within a few %) stay "independent": real systems have them.
    return "independent"


def search_masked(tic, sectors, star, cfg: TessSearchConfig):
    """Search after masking the star's known signals (star["mask"]); repeat ``multi`` times,
    masking each new signal. Returns (row of the first new signal, lc, res) with all the new
    signals in row["signals"]."""
    df = build_frame(tic, null_transform(sectors, cfg.null), cfg)
    if df is None:
        return {"object_id": int(tic), "disposition": "noise", "flags": "no_usable_data"}, None, None
    masked = [{k: float(m[k]) for k in ("period", "t0", "duration")} for m in star.get("mask", [])]
    rstar, mstar = star.get("rad"), star.get("mass")
    rstar = float(rstar) if rstar is not None and np.isfinite(rstar) else None
    mstar = float(mstar) if mstar is not None and np.isfinite(mstar) else None
    found, first = [], None
    for _ in range(max(cfg.multi, 1)):
        d = mask_transits(df, masked, cfg.mask_widths)
        if len(d) < 200:
            break
        pcfg = pipeline_config(cfg, d)
        row, lc, res = process_star(d, np.nan, pcfg, return_details=True, rstar=rstar, mstar=mstar)
        if row.get("period") is None or not np.isfinite(row.get("period") or np.nan):
            break
        row["relation"] = relation(row, masked)
        row["frac_masked"] = float(1 - len(d) / len(df))
        if first is None:
            first = (row, lc, res)
        found.append({k: _plain(row.get(k)) for k in ("period", "t0", "duration", "depth", "snr", "disposition",
                                                      "flags", "relation", "rp_rjup", "n_events")})
        if row.get("disposition") not in ("candidate", "likely_eb", "insufficient_events"):
            break                     # nothing significant left
        masked.append({k: float(row[k]) for k in ("period", "t0", "duration")})
    if first is None:
        return {"object_id": int(tic), "disposition": "noise", "flags": "nothing_after_masking",
                "signals": []}, None, None
    row, lc, res = first
    row["signals"] = found
    row["n_sectors"] = int(df["band"].nunique())
    row["n_masked"] = len(star.get("mask", []))
    return row, lc, res


def _box_snr(t, y, w, D, step):
    """Box depth significance on a grid of centres (one sector, sorted): in-box mean vs a
    baseline from both sides (D to 2.5 D from the centre). Returns centres, depth, snr, n_in."""
    cw, cwy = np.r_[0, np.cumsum(w)], np.r_[0, np.cumsum(w * y)]
    c = np.arange(t[0] + 2.5 * D, t[-1] - 2.5 * D, step)
    if len(c) == 0:
        return (np.array([]),) * 4

    def win(a, b):
        i, j = np.searchsorted(t, a), np.searchsorted(t, b)
        return cw[j] - cw[i], cwy[j] - cwy[i], j - i
    wi, yi, ni = win(c - D / 2, c + D / 2)
    wl, yl, nl = win(c - 2.5 * D, c - D)
    wr, yr, nr = win(c + D, c + 2.5 * D)
    cad = np.median(np.diff(t))
    exp_in, exp_side = D / cad, 1.5 * D / cad
    ok = (ni >= max(4, 0.6 * exp_in)) & (nl >= 0.4 * exp_side) & (nr >= 0.4 * exp_side)
    wo, yo = wl + wr, yl + yr
    with np.errstate(invalid="ignore", divide="ignore"):
        depth = yo / wo - yi / wi
        snr = depth / np.sqrt(1 / wi + 1 / wo)
    snr[~ok] = np.nan
    return c, depth, snr, ni


def single_events(df, cfg: TessSearchConfig, top=5):
    """Individual transit-like dips (for periods too long for BLS). Per sector and duration,
    the box SNR is divided by the robust scatter of all box SNRs in that sector (red noise
    calibrates itself). The same search for brightenings gives a per-star null: a real dip
    should beat the largest bump by ``single_bump_ratio``."""
    dips, bump_max = [], 0.0
    t_all = df["mjd"].values
    for band, g in df.groupby("band"):
        t, y, e = g["mjd"].values, g["flux"].values - 1.0, g["flux_err"].values
        o = np.argsort(t)
        t, y, e = t[o], y[o], e[o]
        if len(t) < 100:
            continue
        w = 1 / e**2
        for Dh in cfg.single_durations_h:
            D = Dh / 24
            c, depth, snr, ni = _box_snr(t, y, w, D, D / 4)
            good = np.isfinite(snr)
            if good.sum() < 30:
                continue
            scale = 1.4826 * np.median(np.abs(snr[good] - np.median(snr[good])))
            if not scale > 0:
                continue
            z = (snr - np.median(snr[good])) / scale
            bump_max = max(bump_max, float(np.nanmax(-z)))
            for k in np.flatnonzero(z >= cfg.single_snr_min):
                dips.append({"t": float(c[k]), "duration": float(D), "depth": float(depth[k]), "snr": float(z[k]),
                             "snr_white": float(snr[k]), "n_in": int(ni[k]), "sector": band})
    # One event per dip: keep the most significant (centre, duration) within +-1 duration.
    dips.sort(key=lambda d: -d["snr"])
    events = []
    for d in dips:
        if all(abs(d["t"] - x["t"]) > max(d["duration"], x["duration"]) for x in events):
            events.append(d)
    return events[:top], bump_max


def search_single(tic, sectors, star, cfg: TessSearchConfig):
    """Single-event search of one star (cfg.mode == "single")."""
    df = build_frame(tic, sectors, cfg)
    if df is None:
        return {"object_id": int(tic), "disposition": "noise", "flags": "no_usable_data"}, None, None
    events, bump = single_events(df, cfg)
    row = {"object_id": int(tic), "n_sectors": int(df["band"].nunique()), "bump_snr": bump,
           "single_events": [{k: _plain(v) for k, v in ev.items()} for ev in events]}
    if not events:
        row.update(disposition="noise", flags="")
        return row, None, None
    best = events[0]
    flags = []
    if best["snr"] < cfg.single_bump_ratio * bump:
        flags.append("bumps_as_strong")
    if len(events) >= 4:
        flags.append("many_events")          # a noisy star, or a periodic signal BLS handles
    rp = None
    rstar = star.get("rad")
    if rstar is not None and np.isfinite(rstar) and best["depth"] > 0:
        rp = float(np.sqrt(best["depth"]) * rstar * 9.731)
    row.update(disposition="single_event" if not flags else "noise", flags=",".join(flags),
               snr=best["snr"], depth=best["depth"], duration=best["duration"], t0=best["t"],
               period=None, rp_rjup=rp, n_events=len(events))
    return row, None, None


def inject_box(sectors, period, t0, depth, duration):
    """Copy of the sector list with a box transit multiplied in (for injection-recovery)."""
    out = []
    for sector, t, f, e, exptime in sectors:
        ph = (t - t0) / period
        ph -= np.floor(ph + 0.5)
        f2 = f * np.where(np.abs(ph) * period < duration / 2, 1.0 - depth, 1.0)
        out.append((sector, t, f2, e, exptime))
    return out


def diagnostic_png(row, lc, res, title=""):
    """Vetting figure: detrended light curve, periodogram, fold, transit zoom, odd/even."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    P, t0, dur = row["period"], row["t0"] - lc.t_ref, row["duration"]
    ph = phase(lc.t, P, t0)
    fig = plt.figure(figsize=(10, 10), constrained_layout=True)
    gs = fig.add_gridspec(4, 2)
    ax = fig.add_subplot(gs[0, :])
    # Sectors side by side (gaps between them compressed) so each is readable.
    x0 = 0.0
    for i, b in enumerate(lc.bands):
        m = lc.band == i
        tt = lc.t[m]
        ax.plot(tt - tt.min() + x0, lc.y[m], ".", ms=1.5, color="#2a6fdb" if i % 2 == 0 else "#1f9d55")
        intr = np.abs(ph[m]) * P < dur / 2
        ax.plot((tt - tt.min() + x0)[intr], lc.y[m][intr], ".", ms=2.5, color="#d64545")
        ax.text(x0 + 0.5, 1.02, b, transform=ax.get_xaxis_transform(), fontsize=7, color="#6b7385")
        x0 += tt.max() - tt.min() + 2.0
    ax.set_xlabel("days (sectors concatenated)")
    ax.set_ylabel("rel. flux − 1")
    ax = fig.add_subplot(gs[1, :])
    if res is not None:
        ax.plot(1 / res.freqs, np.sqrt(res.power), lw=0.5, color="#2a6fdb")
        ax.axvline(P, color="#d64545", lw=0.8, alpha=0.6)
        ax.set_xscale("log")
    ax.set_xlabel("period (d)")
    ax.set_ylabel("√Δχ² (coarse)")

    def binned(x, y, n):
        edges = np.linspace(x.min(), x.max(), n + 1)
        i = np.clip(np.digitize(x, edges) - 1, 0, n - 1)
        c = np.bincount(i, minlength=n)
        s = np.bincount(i, weights=y, minlength=n)
        ok = c > 0
        return 0.5 * (edges[1:] + edges[:-1])[ok], s[ok] / c[ok]

    ax = fig.add_subplot(gs[2, 0])
    ax.plot(ph, lc.y, ".", ms=1, color="#9aa3b5")
    bx, by = binned(ph, lc.y, 200)
    ax.plot(bx, by, ".", ms=3, color="#1d2330")
    ax.set_xlabel("phase")
    ax.set_ylabel("rel. flux − 1")
    ax = fig.add_subplot(gs[2, 1])
    hrs = ph * P * 24
    z = np.abs(hrs) < 3 * dur * 24
    ax.plot(hrs[z], lc.y[z], ".", ms=1.5, color="#9aa3b5")
    if z.sum() > 20:
        bx, by = binned(hrs[z], lc.y[z], 60)
        ax.plot(bx, by, "o", ms=3, color="#1d2330")
    ax.axhline(-row["depth"], color="#d64545", lw=0.8, ls=":")
    ax.set_xlabel("hours from mid-transit")
    epoch = np.round((lc.t - t0) / P).astype(int)
    for j, (name, sel) in enumerate((("odd", epoch % 2 == 1), ("even", epoch % 2 == 0))):
        ax = fig.add_subplot(gs[3, j])
        zz = z & sel
        ax.plot(hrs[zz], lc.y[zz], ".", ms=1.5, color="#9aa3b5")
        if zz.sum() > 20:
            bx, by = binned(hrs[zz], lc.y[zz], 40)
            ax.plot(bx, by, "o", ms=3, color="#1d2330")
        d = row.get(f"depth_{name}")
        if d is not None and np.isfinite(d):
            ax.axhline(-d, color="#d64545", lw=0.8, ls=":")
        ax.set_title(f"{name} transits", fontsize=9)
        ax.set_xlabel("hours from mid-transit")
    fig.suptitle(f"{title}  P={P:.5f} d  depth={row['depth'] * 1e3:.2f} ppt  dur={dur * 24:.2f} h  "
                 f"SNR={row['snr']:.1f}  {row['disposition']}\n[{row['flags']}]", fontsize=9)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=90)
    plt.close(fig)
    return buf.getvalue()
