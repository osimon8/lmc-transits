"""CUDA version of the coarse BLS search (bls._search_kernel), via CuPy.

One thread block per trial frequency: threads fold the light curve into phase bins with
shared-memory atomics, then scan every (start bin, box width) pair and reduce to the best
box. It returns the same arrays as the CPU kernel, so peak refinement and vetting (which
are cheap) stay on the CPU in float64.

Accumulation is float32, so the inputs are rescaled to O(1) weights first; the coarse
statistic only has to rank peaks, and the refinement recomputes the exact value.
"""

from __future__ import annotations

import numpy as np

_SRC = r"""
extern "C" __global__
void bls_coarse(const double* t, const float* a, const float* b, const int n,
                const double* freqs, const double* binw, const int nf,
                const int* mbins, const int nm, const int mmax, const float min_in, const int nbmax,
                float* power, long long* best_s, long long* best_m, long long* best_nb)
{
    extern __shared__ float sh[];
    const int L = nbmax + mmax + 1;
    float* A = sh;
    float* B = sh + L;
    float* C = sh + 2 * L;
    __shared__ float red_p[256];
    __shared__ int red_s[256];
    __shared__ int red_m[256];
    const int tid = threadIdx.x, bd = blockDim.x;

    for (int i = blockIdx.x; i < nf; i += gridDim.x) {
        const double f = freqs[i];
        int nb = (int)(1.0 / (f * binw[i]));
        if (nb < mmax + 1) nb = mmax + 1;
        if (nb > nbmax) nb = nbmax;
        for (int j = tid; j < nb + mmax + 1; j += bd) { A[j] = 0.f; B[j] = 0.f; C[j] = 0.f; }
        __syncthreads();
        // Fold: bin j is stored at index j + 1 so the prefix sum has a zero at index 0.
        for (int p = tid; p < n; p += bd) {
            double ph = t[p] * f;
            ph -= floor(ph);
            int j = (int)(ph * nb);
            if (j > nb - 1) j = nb - 1;
            atomicAdd(&A[j + 1], a[p]);
            atomicAdd(&B[j + 1], b[p]);
            atomicAdd(&C[j + 1], 1.f);
        }
        __syncthreads();
        // Wrap the first mmax bins past the end so boxes can straddle phase 0.
        for (int j = tid; j < mmax; j += bd) {
            A[nb + 1 + j] = A[1 + j]; B[nb + 1 + j] = B[1 + j]; C[nb + 1 + j] = C[1 + j];
        }
        __syncthreads();
        if (tid == 0) {
            for (int j = 1; j < nb + mmax + 1; j++) { A[j] += A[j - 1]; B[j] += B[j - 1]; C[j] += C[j - 1]; }
        }
        __syncthreads();
        float best = 0.f;
        int bs = 0, bm = mbins[0];
        for (int q = tid; q < nm * nb; q += bd) {
            const int k = q / nb;
            const int s = q - k * nb;
            const int m = mbins[k];
            const float S = A[s + m] - A[s];
            if (S >= 0.f) continue;
            const float R = B[s + m] - B[s];
            if (R > 0.f && S * S > best * R && C[s + m] - C[s] >= min_in) {
                best = S * S / R; bs = s; bm = m;
            }
        }
        red_p[tid] = best; red_s[tid] = bs; red_m[tid] = bm;
        __syncthreads();
        for (int w = bd / 2; w > 0; w >>= 1) {
            if (tid < w && red_p[tid + w] > red_p[tid]) {
                red_p[tid] = red_p[tid + w]; red_s[tid] = red_s[tid + w]; red_m[tid] = red_m[tid + w];
            }
            __syncthreads();
        }
        if (tid == 0) {
            power[i] = red_p[0]; best_s[i] = red_s[0]; best_m[i] = red_m[0]; best_nb[i] = nb;
        }
        __syncthreads();
    }
}
"""

THREADS = 256
MAX_SHARED_BYTES = 48 * 1024
_kernel = None


def available():
    try:
        import cupy as cp
        return cp.cuda.runtime.getDeviceCount() > 0
    except Exception:
        return False


def _get_kernel():
    global _kernel
    if _kernel is None:
        import cupy as cp
        _kernel = cp.RawKernel(_SRC, "bls_coarse")
    return _kernel


def max_bins(freqs, binw, mmax):
    nb = (1.0 / (freqs * binw)).astype(np.int64)
    return int(max(nb.max(), mmax + 1))


def fits_in_shared(nbmax, mmax):
    return 3 * (nbmax + mmax + 1) * 4 <= MAX_SHARED_BYTES


def search_kernel_gpu(t, a, b, freqs, binw, mbins, min_in):
    """Same inputs/outputs as bls._search_kernel, returned as numpy arrays.

    Returns (power, best_s, best_m, best_nb).
    """
    import cupy as cp
    mbins = np.asarray(mbins, dtype=np.int32)
    mmax = int(mbins.max())
    nbmax = max_bins(freqs, binw, mmax)
    if not fits_in_shared(nbmax, mmax):
        raise ValueError(f"{nbmax} phase bins exceed GPU shared memory; use the CPU backend")
    scale = 1.0 / float(np.mean(b)) if np.mean(b) > 0 else 1.0
    nf = len(freqs)
    d_t = cp.asarray(t, dtype=cp.float64)
    d_a = cp.asarray(a * scale, dtype=cp.float32)
    d_b = cp.asarray(b * scale, dtype=cp.float32)
    d_f = cp.asarray(freqs, dtype=cp.float64)
    d_w = cp.asarray(binw, dtype=cp.float64)
    d_m = cp.asarray(mbins)
    power = cp.zeros(nf, dtype=cp.float32)
    bs = cp.zeros(nf, dtype=cp.int64)
    bm = cp.zeros(nf, dtype=cp.int64)
    bn = cp.zeros(nf, dtype=cp.int64)
    shared = 3 * (nbmax + mmax + 1) * 4
    blocks = int(min(nf, 16384))
    _get_kernel()((blocks,), (THREADS,),
                  (d_t, d_a, d_b, np.int32(len(t)), d_f, d_w, np.int32(nf), d_m, np.int32(len(mbins)),
                   np.int32(mmax), np.float32(min_in), np.int32(nbmax), power, bs, bm, bn),
                  shared_mem=shared)
    return (cp.asnumpy(power).astype(np.float64) / scale, cp.asnumpy(bs), cp.asnumpy(bm), cp.asnumpy(bn))


def self_test():
    """Compile and run the kernel on a tiny input; raises if the GPU stack is incomplete
    (e.g. CuPy without the CUDA headers NVRTC needs, as on a Windows PC with only a driver)."""
    t = np.linspace(0, 10, 500)
    a = np.zeros(500)
    b = np.ones(500)
    freqs = np.linspace(0.2, 1.0, 64)
    binw = 0.01 * np.ones(64)
    power, *_ = search_kernel_gpu(t, a, b, freqs, binw, np.array([1, 2], dtype=np.int32), 3)
    assert np.all(np.isfinite(power))
    return True
