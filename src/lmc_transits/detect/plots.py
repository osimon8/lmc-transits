"""Diagnostic plot for one star: periodogram and phase-folded light curve per band."""

from __future__ import annotations

import numpy as np

from .pipeline import PipelineConfig, process_star
from .vetting import phase

BAND_COLORS = {"u": "#6250d6", "g": "#1baf7a", "r": "#e34948", "i": "#eb6834", "z": "#52514e",
               "y": "#0b0b0b"}


def plot_star(df, mag_r=np.nan, cfg: PipelineConfig | None = None, path=None):
    """Run the search on one star's light curve and draw a vetting figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    row, lc, res = process_star(df, mag_r, cfg, return_details=True)
    fig, axes = plt.subplots(3, 1, figsize=(8, 9), constrained_layout=True)
    if res is not None:
        axes[0].plot(1 / res.freqs, np.sqrt(res.power), lw=0.5, color="#2a78d6")
        axes[0].set_xscale("log")
        axes[0].set_xlabel("Period (d)")
        axes[0].set_ylabel("sqrt(dchi2), coarse")
    P, t0, dur = row["period"], row["t0"] - lc.t_ref, row["duration"]
    if np.isfinite(P):
        ph = phase(lc.t, P, t0)
        for i, b in enumerate(lc.bands):
            m = lc.band == i
            for ax, x in ((axes[1], ph[m]), (axes[2], ph[m] * P * 24)):
                ax.errorbar(x, lc.y[m], lc.sigma[m], fmt="o", ms=2.5, lw=0.4,
                            color=BAND_COLORS.get(b, "#888"), label=b)
        axes[1].set_xlabel("Phase")
        axes[2].set_xlim(-2 * dur * 24, 2 * dur * 24)
        axes[2].set_xlabel("Hours from mid-transit")
        for ax in axes[1:]:
            ax.set_ylabel("Relative flux - 1")
            ax.axhline(-row["depth"], color="#52514e", lw=0.8, ls=":")
        axes[1].legend(ncol=6, frameon=False, fontsize=8)
    fig.suptitle(f"object {row['object_id']}: P={P:.5f} d  SNR={row['snr']:.1f}  "
                 f"{row['disposition']} [{row['flags']}]", fontsize=9)
    if path:
        fig.savefig(path, dpi=120)
        plt.close(fig)
    return fig, row
