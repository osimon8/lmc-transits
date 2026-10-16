#!/usr/bin/env python
"""Sanity plots for a simulated dataset: phase-folded planet and EB, S/N overview.

    python scripts/simulate_plots.py --name sim-dev-v1 [--planet ID] [--eb ID]

Writes PNGs to DATA_DIR/<name>/plots/.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from lmc_transits import config
from lmc_transits.simulate import signals

BAND_COLORS = dict(zip(config.BANDS, ("#6250d6", "#2a78d6", "#1baf7a", "#eda100", "#eb6834", "#e34948")))
INK, MUTED = "#0b0b0b", "#52514e"


def load_lc(path, oid):
    t = pq.read_table(path / "lightcurves.parquet", filters=[("object_id", "=", int(oid))])
    return t.to_pandas()


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(MUTED)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(alpha=0.15)


def fold_plot(lc, row, out, title, window=None):
    lc = lc[~lc.flag].copy()
    lc["norm"] = lc.flux / lc.groupby("band").flux.transform("median")
    lc["enorm"] = lc.flux_err / lc.groupby("band").flux.transform("median")
    ph = ((lc.mjd - row.t0) / row.period + 0.25) % 1 - 0.25  # primary at 0, secondary near 0.5
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw=dict(width_ratios=[1.6, 1]))
    for ax, xlim in zip(axes, ((-0.25, 0.75), (-window, window))):
        for b in config.BANDS:
            m = (lc.band == b).to_numpy()
            if m.any():
                ax.errorbar(ph[m], lc.norm[m], yerr=lc.enorm[m], fmt="o", ms=3, lw=0.6, alpha=0.6,
                            color=BAND_COLORS[b], label=b if ax is axes[0] else None)
        ax.set_xlim(*xlim)
        style(ax)
        ax.set_xlabel("phase", color=INK)
    # noise-free r-band model (host light only + dilution), for reference
    grid = np.linspace(-0.25, 0.75, 4000)
    t = row.t0 + grid * row.period
    ri = config.BANDS.index("r")
    if row.kind == "planet":
        rel, _ = signals.planet_flux(t, np.full(t.size, ri), np.full(t.size, row.star_teff),
                                     *(np.full(t.size, getattr(row, c)) for c in
                                       ("period", "t0", "rp_rs", "a_rs", "inc", "ecc", "omega")))
        model = 1 - (1 - rel) * row.dilution_r
        for ax in axes:
            ax.plot(grid, model, color=INK, lw=1.5, label="model (r)" if ax is axes[0] else None)
    lo = np.nanpercentile(lc.norm, 1)
    hi = np.nanpercentile(lc.norm, 99)
    for ax in axes:
        ax.set_ylim(min(lo, 1 - 1.3 * row.depth), hi)
    axes[0].set_ylabel("flux / median (per band)", color=INK)
    fig.suptitle(title, color=INK, fontsize=11, x=0.01, ha="left")
    fig.legend(ncol=7, fontsize=8, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out, dpi=130)
    plt.close(fig)


def snr_plot(truth, out):
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for kind, color in (("planet", "#2a78d6"), ("blend_eb", "#eb6834"), ("eb", "#1baf7a")):
        d = truth[truth.kind == kind]
        ax.scatter(d.star_mag_r, d.snr_expected.clip(lower=0.01), s=9, alpha=0.6, color=color, label=kind,
                   edgecolors="none")
    ax.axhline(7, color=MUTED, lw=1, ls="--")
    ax.text(19.05, 7.6, "S/N 7", color=MUTED, fontsize=8)
    ax.set_yscale("log")
    ax.set_xlabel("host r (intrinsic, AB)", color=INK)
    ax.set_ylabel("expected eclipse/transit S/N (all bands)", color=INK)
    style(ax)
    ax.legend(frameon=False, fontsize=9)
    ax.set_title("Optimal S/N of injected signals over 10 yr", color=INK, fontsize=11, loc="left")
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", default="sim-dev-v1")
    p.add_argument("--planet", type=int, help="object_id (default: best-S/N LMC planet)")
    p.add_argument("--eb", type=int, help="object_id (default: high-S/N circular EB with a clear secondary)")
    a = p.parse_args()
    path = config.DATA_DIR / a.name
    out = path / "plots"
    out.mkdir(exist_ok=True)
    truth = pd.read_parquet(path / "truth.parquet")

    pl = truth[(truth.kind == "planet") & (truth.population == "lmc")].sort_values("snr_expected", ascending=False)
    row = truth.set_index("object_id").loc[a.planet] if a.planet is not None else pl.set_index("object_id").iloc[0]
    oid = row.name
    fold_plot(load_lc(path, oid), row, out / "planet_fold.png",
              f"Planet, object {oid}: P={row.period:.3f} d, Rp={row.rp_rjup:.2f} RJ, R*={row.star_radius:.2f} Rsun, "
              f"r={row.star_mag_r:.2f}, depth(r)={row.depth:.4f}, expected S/N={row.snr_expected:.1f}",
              window=1.5 * row.duration / row.period)

    ebs = truth[(truth.kind == "eb") & (truth.ecc == 0) & (truth.depth_secondary > 0.02)]
    row = truth.set_index("object_id").loc[a.eb] if a.eb is not None else ebs.sort_values("snr_expected").set_index("object_id").iloc[-len(ebs) // 4]
    oid = row.name
    fold_plot(load_lc(path, oid), row, out / "eb_fold.png",
              f"EB, object {oid}: P={row.period:.3f} d, depth={row.depth:.3f}, secondary={row.depth_secondary:.3f}, "
              f"r={row.star_mag_r:.2f}, expected S/N={row.snr_expected:.0f}",
              window=1.5 * row.duration / row.period)

    snr_plot(truth, out / "snr_overview.png")
    print("wrote", *sorted(str(f) for f in out.glob("*.png")))


if __name__ == "__main__":
    main()
