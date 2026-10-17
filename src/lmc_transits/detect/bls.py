"""Multi-band box least squares (BLS) search.

Model for the relative flux y of a point in band b:

    y = a_b - d * k_b * box(t; P, t0, T) + noise

with a free offset a_b per band (zero-point / normalisation), one shared
depth d, and a fixed per-band depth factor k_b (limb darkening; k_r = 1, so
d is the r-band-equivalent depth). Fitting by inverse-variance weighted
least squares and profiling out the offsets gives, for the in-transit set,

    s_b = sum_in w y'        (y' = y minus the band's weighted mean)
    r_b = sum_in w,  W_b = sum_all w,  Q_b = r_b (1 - r_b / W_b)
    d   = -sum_b k_b s_b / sum_b k_b^2 Q_b
    dchi2 = (sum_b k_b s_b)^2 / sum_b k_b^2 Q_b,   sigma_d = (sum_b k_b^2 Q_b)^(-1/2)

so SNR = d / sigma_d = sqrt(dchi2). The coarse search drops the r_b/W_b
term (in-transit weight is a few percent of the total) so it only needs two
scalar sums per phase bin; the top peaks are then refined with the exact
expression.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numba import njit

from .grids import duration_bins, frequency_grid, reference_duration

# Central-transit depth relative to r band, from quadratic limb darkening for a
# ~6000 K dwarf (Claret 2013-like coefficients), averaged over impact parameter
# b < 0.7. Good to ~5%; set all to 1.0 to search for an achromatic box.
DEFAULT_BAND_FACTORS = {"u": 1.13, "g": 1.07, "r": 1.00, "i": 0.96, "z": 0.94, "y": 0.93}


@dataclass
class SearchConfig:
    pmin: float = 0.5
    pmax: float = 20.0
    duration_factors: tuple = (0.5, 0.75, 1.125, 1.69, 2.53)  # x T_ref(P)
    freq_oversample: float = 1.0
    phase_oversample: int = 3     # phase bins per shortest box
    min_in_transit: int = 3       # boxes with fewer points are ignored
    n_peaks: int = 5
    band_factors: dict = field(default_factory=lambda: dict(DEFAULT_BAND_FACTORS))
    min_baseline: float | None = None  # override baseline used for the grid
    backend: str = "cpu"          # "cpu" (numba) or "gpu" (CuPy; falls back to cpu if unusable)


@njit(cache=True, fastmath=True)
def _search_kernel(t, a, b, freqs, binw, mbins, min_in, power, best_s, best_m, best_nb):
    n = t.shape[0]
    nf = freqs.shape[0]
    mmax = mbins.max()
    nbmax = 0
    for i in range(nf):
        nb = int(1.0 / (freqs[i] * binw[i]))
        if nb > nbmax:
            nbmax = nb
    nbmax = max(nbmax, mmax + 1)
    A = np.zeros(nbmax + mmax)
    B = np.zeros(nbmax + mmax)
    C = np.zeros(nbmax + mmax)
    cA = np.zeros(nbmax + mmax + 1)
    cB = np.zeros(nbmax + mmax + 1)
    cC = np.zeros(nbmax + mmax + 1)
    J = np.empty(n, np.int64)
    for i in range(nf):
        f = freqs[i]
        nb = max(int(1.0 / (f * binw[i])), mmax + 1)
        for j in range(nb + mmax):
            A[j] = 0.0
            B[j] = 0.0
            C[j] = 0.0
        # Two passes: the bin-index pass vectorises, the scatter pass does not.
        fnb = float(nb)
        for p in range(n):
            ph = t[p] * f
            J[p] = min(int((ph - np.floor(ph)) * fnb), nb - 1)
        for p in range(n):
            j = J[p]
            A[j] += a[p]
            B[j] += b[p]
            C[j] += 1.0
        for j in range(mmax):
            A[nb + j] = A[j]
            B[nb + j] = B[j]
            C[nb + j] = C[j]
        for j in range(nb + mmax):
            cA[j + 1] = cA[j] + A[j]
            cB[j + 1] = cB[j] + B[j]
            cC[j + 1] = cC[j] + C[j]
        best = 0.0
        bs = 0
        bm = mbins[0]
        for k in range(mbins.shape[0]):
            m = mbins[k]
            for s in range(nb):
                S = cA[s + m] - cA[s]
                if S >= 0.0:
                    continue
                R = cB[s + m] - cB[s]
                if S * S > best * R and cC[s + m] - cC[s] >= min_in:
                    best = S * S / R
                    bs = s
                    bm = m
        power[i] = best
        best_s[i] = bs
        best_m[i] = bm
        best_nb[i] = nb


@njit(cache=True, fastmath=True)
def exact_stat(t, y, w, band, k, Wb, f, t0, dur, min_in):
    """Exact multi-band dchi2 and depth for one box (t0 relative to t_ref)."""
    nband = Wb.shape[0]
    r = np.zeros(nband)
    s = np.zeros(nband)
    half = 0.5 * dur * f
    cnt = 0
    for i in range(t.shape[0]):
        ph = (t[i] - t0) * f
        ph -= np.floor(ph + 0.5)
        if abs(ph) < half:
            bb = band[i]
            r[bb] += w[i]
            s[bb] += w[i] * y[i]
            cnt += 1
    if cnt < min_in:
        return 0.0, 0.0
    num = 0.0
    den = 0.0
    for bb in range(nband):
        if r[bb] > 0:
            num += k[bb] * s[bb]
            den += k[bb] * k[bb] * r[bb] * (1.0 - r[bb] / Wb[bb])
    if den <= 0.0 or num >= 0.0:
        return 0.0, 0.0
    return num * num / den, -num / den


@njit(cache=True)
def _refine_kernel(t, y, w, band, k, Wb, fs, durs, t0s, min_in):
    best = (0.0, 0.0, fs[0], durs[0], t0s[0])
    for f in fs:
        for d in durs:
            for t0 in t0s:
                st, dep = exact_stat(t, y, w, band, k, Wb, f, t0, d, min_in)
                if st > best[0]:
                    best = (st, dep, f, d, t0)
    return best


@dataclass
class Peak:
    period: float
    t0: float          # relative to t_ref
    duration: float
    dchi2: float
    depth: float
    coarse_dchi2: float


@dataclass
class BLSResult:
    freqs: np.ndarray
    power: np.ndarray
    peaks: list
    sde: float            # (sqrt(dchi2_best) - local median) / local robust sigma
    power_median: float   # median of the local sqrt(dchi2) baseline
    power_std: float      # median of the local robust sigma
    n_freq: int


def band_factor_array(bands, factors):
    return np.array([float(factors.get(b, 1.0)) for b in bands])


def _wrap_t0(t0, period):
    return t0 - period * np.floor(t0 / period + 0.5)


def refine_peak(lc, k, Wb, f0, t0, dur, df, binw, min_in, rounds=2):
    """Local grid refinement of (f, t0, T) with the exact statistic."""
    t, y, w, band = lc.t, lc.y, lc.w, lc.band
    span_f, span_t, ratio = 1.5 * df, binw, 1.6
    st = dep = 0.0
    for _ in range(rounds):
        fs = f0 + np.linspace(-span_f, span_f, 13)
        durs = dur * np.geomspace(1 / ratio, ratio, 9)
        nt = int(np.clip(np.ceil(2 * span_t / (dur / 12.0)), 5, 41))
        t0s = t0 + np.linspace(-span_t, span_t, nt)
        st, dep, f0, dur, t0 = _refine_kernel(t, y, w, band, k, Wb, fs, durs, t0s, min_in)
        span_f /= 4.0
        span_t = max(span_t / 4.0, dur / 24.0)
        ratio = np.sqrt(ratio)
    return f0, t0, dur, st, dep


def _gpu_ok(freqs, binw, mbins):
    from . import gpu
    return gpu.available() and gpu.fits_in_shared(gpu.max_bins(freqs, binw, int(np.max(mbins))), int(np.max(mbins)))


def multiband_bls(lc, cfg: SearchConfig | None = None):
    """Run the multi-band BLS on a PreparedLC. Returns a BLSResult."""
    cfg = cfg or SearchConfig()
    k = band_factor_array(lc.bands, cfg.band_factors)
    w = lc.w
    kp = k[lc.band]
    a = kp * w * lc.y
    b = kp * kp * w
    Wb = np.bincount(lc.band, weights=w, minlength=len(lc.bands)).astype(float)

    baseline = max(lc.baseline, cfg.min_baseline or 0.0)
    mbins, factors = duration_bins(cfg.duration_factors, cfg.phase_oversample)
    freqs = frequency_grid(baseline, cfg.pmin, cfg.pmax, factors[0], cfg.freq_oversample)
    binw = reference_duration(1.0 / freqs) * factors[0] / cfg.phase_oversample

    nf = len(freqs)
    power = np.zeros(nf)
    best_s = np.zeros(nf, np.int64)
    best_m = np.zeros(nf, np.int64)
    best_nb = np.zeros(nf, np.int64)
    if cfg.backend == "gpu" and _gpu_ok(freqs, binw, mbins):
        from .gpu import search_kernel_gpu
        power, best_s, best_m, best_nb = search_kernel_gpu(lc.t, a, b, freqs, binw, mbins, cfg.min_in_transit)
    else:
        _search_kernel(lc.t, a, b, freqs, binw, mbins, cfg.min_in_transit, power, best_s, best_m, best_nb)

    # Top peaks, excluding the main lobe (|df| < 2 q_max / B) of each accepted peak.
    q_max = reference_duration(1.0 / freqs) * factors[-1] * freqs
    lobe = 2.0 * q_max / baseline
    cand = np.argsort(power)[::-1][: max(2000, 50 * cfg.n_peaks)]
    chosen = []
    for i in cand:
        if power[i] <= 0:
            break
        if all(abs(freqs[i] - freqs[j]) > max(lobe[i], lobe[j]) for j in chosen):
            chosen.append(i)
            if len(chosen) >= cfg.n_peaks:
                break

    peaks = []
    df_local = np.gradient(freqs)
    for i in chosen:
        f0 = freqs[i]
        P0 = 1.0 / f0
        nb = best_nb[i]
        dur0 = best_m[i] * P0 / nb
        t0_0 = _wrap_t0((best_s[i] + 0.5 * best_m[i]) * P0 / nb, P0)
        f, t0, dur, st, dep = refine_peak(lc, k, Wb, f0, t0_0, dur0, df_local[i], P0 / nb,
                                          cfg.min_in_transit)
        P = 1.0 / f
        peaks.append(Peak(P, _wrap_t0(t0, P), dur, st, dep, power[i]))
    peaks.sort(key=lambda p: -p.dchi2)

    # SDE of sqrt(dchi2) against a running median / MAD (the noise floor rises
    # toward long periods, where there are more phase trials per frequency).
    amp = np.sqrt(power)
    nchunk = max(1, nf // 4000)
    edges = np.linspace(0, nf, nchunk + 1).astype(int)
    centres, meds, sigs = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        seg = amp[lo:hi]
        m = np.median(seg)
        centres.append(0.5 * (lo + hi))
        meds.append(m)
        sigs.append(1.4826 * np.median(np.abs(seg - m)))
    idx = np.arange(nf)
    base = np.interp(idx, centres, meds)
    scale = np.interp(idx, centres, sigs)
    med, std = float(np.median(base)), float(np.median(scale))
    if peaks:
        f_best = 1.0 / peaks[0].period
        i = int(np.clip(np.searchsorted(freqs, f_best), 0, nf - 1))
        sde = float((np.sqrt(peaks[0].dchi2) - base[i]) / scale[i]) if scale[i] > 0 else 0.0
    else:
        sde = 0.0
    return BLSResult(freqs, power, peaks, sde, med, std, nf)
