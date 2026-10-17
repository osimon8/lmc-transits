"""Injection-recovery evaluation of a candidate table against simulation truth.

This is the ONLY detect module allowed to read truth tables.

Matching criteria (frequency tolerance ``tol_f = max(tol * f_true, 2e-5 c/d)``):

    correct       |f_det - f_true| < tol_f
    harmonic      P_det / P_true within tol of 1/3, 1/2, 2/3, 3/2, 2, 3
    daily_alias   |f_det - f_true| within tol_f of n / (sidereal or solar day), n = 1, 2
    yearly_alias  |f_det - f_true| within tol_f of n / 365.25 d, n = 1, 2
    wrong         anything else

The default tol (3e-4) is ~10x the expected relative period precision
(~T / baseline) and keeps tol_f below the yearly-alias spacing (1/365 c/d)
for every P > 0.5 d. See docs/detection.md.
"""

from __future__ import annotations

import multiprocessing as mp
from pathlib import Path

import numpy as np
import pandas as pd

from .bls import DEFAULT_BAND_FACTORS, band_factor_array
from .io import iter_objects, load_magnitudes
from .preprocess import PrepConfig, prepare_frame
from .vetting import SIDEREAL_DAY, box_fit, phase

HARMONICS = (1 / 3, 1 / 2, 2 / 3, 3 / 2, 2.0, 3.0)
SERIES = ("#2a78d6", "#eb6834", "#1baf7a")
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def match_period(p_det, p_true, tol=3e-4):
    """Classify a detected period against the true one (see module docstring)."""
    if not (np.isfinite(p_det) and np.isfinite(p_true)) or p_det <= 0 or p_true <= 0:
        return "none"
    f_det, f_true = 1 / p_det, 1 / p_true
    tol_f = max(tol * f_true, 2e-5)
    df = f_det - f_true
    if abs(df) < tol_f:
        return "correct"
    ratio = p_det / p_true
    if any(abs(ratio / h - 1) < tol for h in HARMONICS):
        return "harmonic"
    for n in (1, 2):
        if min(abs(abs(df) - n / SIDEREAL_DAY), abs(abs(df) - n)) < tol_f:
            return "daily_alias"
    for n in (1, 2):
        if abs(abs(df) - n / 365.25) < tol_f:
            return "yearly_alias"
    return "wrong"


# ------------------------------------------------------------- expected SNR

_TRUTH = None


def _init(truth):
    global _TRUTH
    _TRUTH = truth


def _snr_one(df):
    oid = int(df["object_id"].iloc[0])
    tr = _TRUTH.get(oid)
    if tr is None:
        return oid, np.nan, 0
    lc = prepare_frame(df, PrepConfig())
    if lc.n == 0:
        return oid, np.nan, 0
    k = band_factor_array(lc.bands, DEFAULT_BAND_FACTORS)
    P, t0, dur, depth = tr
    intr = np.abs(phase(lc.t, P, t0 - lc.t_ref)) * P < dur / 2
    f = box_fit(lc, k, intr)
    snr = depth / f["err"] if np.isfinite(f["err"]) else 0.0
    return oid, float(snr), int(intr.sum())


def expected_snr(lc_path, truth, workers=None, limit=None):
    """Noise-free expected SNR, depth * sqrt(sum_b k_b^2 Q_b), at the true ephemeris."""
    sig = truth[np.isfinite(truth["period"]) & (truth["depth"] > 0)]
    tmap = {int(r.object_id): (r.period, r.t0, r.duration, r.depth) for r in sig.itertuples()}
    gen = (g for g in iter_objects(lc_path, limit=limit) if int(g["object_id"].iloc[0]) in tmap)
    with mp.get_context("spawn").Pool(workers, initializer=_init, initargs=(tmap,)) as pool:
        res = list(pool.imap(_snr_one, gen, chunksize=32))
    return pd.DataFrame(res, columns=["object_id", "snr_expected", "n_in_true"])


# ------------------------------------------------------------- evaluation

def join(truth, cands, mags=None, tol=3e-4, snr_min=8.0):
    """Merge truth with candidates and add match / recovery columns."""
    c = cands.drop(columns=[x for x in ("top_periods", "top_dchi2") if x in cands]).copy()
    clash = (set(c.columns) & set(truth.columns)) - {"object_id"}
    c = c.rename(columns={k: f"det_{k}" for k in clash | {"period", "t0", "duration", "depth"}})
    df = truth.merge(c, on="object_id", how="left")
    if "mag_r" not in df and mags:
        df["mag_r"] = df["object_id"].map(mags)
    df["match"] = [match_period(pd_, pt, tol) for pd_, pt in zip(df["det_period"], df["period"])]
    # Correct-period detections whose epoch is also right (|dt0| mod P < true duration).
    dt = (df["det_t0"] - df["t0"]) / df["period"]
    dt = np.abs(dt - np.round(dt)) * df["period"]
    df["t0_ok"] = (df["match"] == "correct") & (dt < df["duration"])
    df["triggered"] = df["snr"] >= snr_min
    df["is_candidate"] = df["disposition"] == "candidate"
    df["recovered"] = df["is_candidate"] & (df["match"] == "correct")
    df["recovered_alias"] = df["is_candidate"] & df["match"].isin(["harmonic", "daily_alias", "yearly_alias"])
    df["triggered_correct"] = df["triggered"] & (df["match"] == "correct")
    return df


def _wilson(k, n, z=1.0):
    if n == 0:
        return np.nan, np.nan, np.nan
    n = float(n)
    p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
    den = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / den
    return p, centre - half, centre + half


def binned_rates(df, col, bins):
    """Recovery fractions of planets in bins of ``col``."""
    x = df[col].to_numpy(float)
    idx = np.digitize(x, bins) - 1
    rows = []
    for i in range(len(bins) - 1):
        m = idx == i
        n = int(m.sum())
        rec = int(df["recovered"][m].sum())
        trig = int(df["triggered_correct"][m].sum())
        ali = int(df["recovered_alias"][m].sum())
        p, lo, hi = _wilson(rec, n)
        pt, _, _ = _wilson(trig, n)
        rows.append(dict(variable=col, lo=bins[i], hi=bins[i + 1], n=n, recovered=rec,
                         frac=float(p), frac_lo=float(lo), frac_hi=float(hi),
                         triggered_correct=trig, frac_triggered=float(pt), recovered_alias=ali))
    return pd.DataFrame(rows)


def summarize(df):
    """Overall counts: planet recovery breakdown and false positives by truth kind."""
    out = {}
    pl = df[df["kind"] == "planet"]
    out["n_planets"] = len(pl)
    out["planet_recovered"] = int(pl["recovered"].sum())
    out["planet_recovered_alias"] = int(pl["recovered_alias"].sum())
    out["planet_triggered_correct"] = int(pl["triggered_correct"].sum())
    out["planet_rejected_as_eb"] = int(((pl["disposition"] == "likely_eb") & (pl["match"] == "correct")).sum())
    out["planet_match_counts"] = pl[pl["is_candidate"]]["match"].value_counts().to_dict()
    fp = (df[df["kind"] != "planet"].groupby("kind")["disposition"].value_counts()
          .unstack(fill_value=0))
    return out, fp


def plot_all(df, rates, fp, outdir, snr_min):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FormatStrFormatter, NullFormatter

    plt.rcParams.update({"axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                         "grid.linewidth": 0.6, "axes.spines.top": False,
                         "axes.spines.right": False, "font.size": 9})
    outdir = Path(outdir)
    labels = {"depth": "Injected depth", "period": "Period (d)", "mag_r": "r magnitude",
              "snr_expected": "Expected SNR"}
    variables = [v for v in labels if v in set(rates["variable"])]
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), constrained_layout=True)
    for ax, v in zip(axes.flat, variables):
        r = rates[(rates["variable"] == v) & (rates["n"] > 0)]
        xc = np.sqrt(r["lo"] * r["hi"]) if v in ("depth", "period", "snr_expected") else 0.5 * (r["lo"] + r["hi"])
        ax.plot(xc, r["frac_triggered"], "-o", color=SERIES[1], lw=2, ms=4,
                label=f"SNR ≥ {snr_min:g}, correct period")
        ax.errorbar(xc, r["frac"], yerr=[np.clip(r["frac"] - r["frac_lo"], 0, None), np.clip(r["frac_hi"] - r["frac"], 0, None)],
                    fmt="-o", color=SERIES[0], lw=2, ms=4, capsize=0, label="candidate, correct period")
        if v in ("depth", "period", "snr_expected"):
            ax.set_xscale("log")
            ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
            ax.xaxis.set_minor_formatter(NullFormatter())
        if v == "snr_expected":
            ax.axvline(snr_min, color=INK2, lw=1, ls=":")
        ax.set_xlabel(labels[v])
        ax.set_ylabel("Recovered fraction")
        ax.set_ylim(-0.02, 1.02)
    for ax in list(axes.flat)[len(variables):]:
        ax.set_visible(False)
    axes.flat[0].legend(frameon=False, loc="upper left")
    fig.suptitle("Planet recovery", color=INK)
    fig.savefig(outdir / "recovery.png", dpi=130)
    plt.close(fig)

    if len(fp):
        fig, ax = plt.subplots(figsize=(7, 0.6 + 0.5 * len(fp)), constrained_layout=True)
        order = [d for d in ("candidate", "likely_eb", "insufficient_events", "noise") if d in fp.columns]
        left = np.zeros(len(fp))
        frac = fp[order].div(fp.sum(axis=1), axis=0)
        cols = {"candidate": SERIES[1], "likely_eb": SERIES[0], "insufficient_events": SERIES[2],
                "noise": "#c3c2b7"}
        for d in order:
            ax.barh(fp.index, frac[d], left=left, color=cols[d], edgecolor="white", linewidth=2, label=d)
            left += frac[d].to_numpy()
        ax.set_xlabel("Fraction of non-planet stars")
        ax.set_xlim(0, 1)
        ax.legend(frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))
        fig.savefig(outdir / "false_positives.png", dpi=130)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    bins = np.linspace(0, max(30, np.nanpercentile(df["snr"], 99) if df["snr"].notna().any() else 30), 61)
    for kind, color in zip(["none", "planet"], SERIES):
        s = df.loc[df["kind"] == kind, "snr"].dropna()
        if len(s):
            ax.hist(s.clip(upper=bins[-1]), bins=bins, histtype="step", lw=2, color=color, label=kind)
    ax.axvline(snr_min, color=INK2, lw=1, ls=":")
    ax.set_yscale("log")
    ax.set_xlabel("Detection SNR (peak)")
    ax.set_ylabel("Stars")
    ax.legend(frameon=False)
    fig.savefig(outdir / "snr_hist.png", dpi=130)
    plt.close(fig)


def evaluate(dataset, candidates, outdir, tol=3e-4, snr_min=8.0, workers=None,
             compute_expected_snr=True, plots=True):
    """Full evaluation; writes joined table, summary CSVs and plots to ``outdir``."""
    dataset, outdir = Path(dataset), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    truth = pd.read_parquet(dataset / "truth.parquet")
    cands = pd.read_parquet(candidates)
    truth = truth[truth["object_id"].isin(cands["object_id"])]
    if "snr_expected" in truth:  # simulator's own definition; ours is recomputed below
        truth = truth.rename(columns={"snr_expected": "snr_expected_sim"})
    mags = load_magnitudes(dataset / "objects.parquet")
    df = join(truth, cands, mags, tol, snr_min)
    if compute_expected_snr and (dataset / "lightcurves.parquet").exists():
        es = expected_snr(dataset / "lightcurves.parquet", truth, workers)
        df = df.merge(es, on="object_id", how="left")
    pl = df[df["kind"] == "planet"]
    specs = {"depth": np.geomspace(1e-3, 0.1, 11), "period": np.geomspace(0.5, 20, 9),
             "mag_r": np.arange(18.0, 25.01, 0.5), "snr_expected": np.geomspace(0.5, 100, 15)}
    rates = pd.concat([binned_rates(pl, c, b) for c, b in specs.items() if c in pl], ignore_index=True)
    summary, fp = summarize(df)
    df.to_parquet(outdir / "joined.parquet", index=False)
    rates.to_csv(outdir / "recovery_rates.csv", index=False)
    fp.to_csv(outdir / "false_positives.csv")
    if plots:
        plot_all(df, rates, fp, outdir, snr_min)
    return summary, fp, rates, df
