"""Optional pure-Python + Numba backend for pooled-only Stage 1 and BGEN v1.2 decoding.

Provides drop-in equivalents of the compiled C++ ``PooledBinPlan`` kernels and
indexed layout-2 BGEN decoder using only Python stdlib, NumPy, and Numba.
Designed for environments without a C++ toolchain or where compiled extensions
cannot be imported (for example restricted Trusted Research Environments).
"""

from __future__ import annotations

import os
import struct
import zlib
from typing import List, Optional, Sequence, Tuple

import numpy as np

try:
    import numba as _nb
    HAVE_NUMBA = True
except ImportError:  # pragma: no cover - optional dependency
    _nb = None
    HAVE_NUMBA = False

try:
    import zstandard as _zstd
    HAVE_ZSTANDARD = True
except ImportError:  # pragma: no cover - optional dependency
    _zstd = None
    HAVE_ZSTANDARD = False

_REC_OK = 0
_REC_NON_BIALLELIC = 1
_REC_UNSUPPORTED = 2
_REC_CORRUPT = 3


def require_numba(context: str = "Numba Stage 1 backend") -> None:
    """Raise a clear ImportError if Numba is not installed."""
    if not HAVE_NUMBA:
        raise ImportError(
            f"{context} requires the optional 'numba' package. "
            "Install it with `pip install numba` or `pip install 'gmoq[numba]'`."
        )


def _set_numba_threads(n_threads: int) -> Optional[int]:
    """Set Numba thread count clamped to the configured maximum; return previous count."""
    if not HAVE_NUMBA:
        return None
    prev = _nb.get_num_threads()
    max_t = int(_nb.config.NUMBA_NUM_THREADS)
    target = max(1, min(int(n_threads), max_t))
    if target != prev:
        _nb.set_num_threads(target)
    return prev


# ---------------------------------------------------------------------------
# Numba-compiled inner kernels (defined lazily when Numba is available)
# ---------------------------------------------------------------------------

if HAVE_NUMBA:
    @_nb.njit(cache=False)
    def _accum_q_bin(Q: np.ndarray, bins: np.ndarray, n_bins: int) -> Tuple[np.ndarray, np.ndarray]:
        N, K = Q.shape
        Q_bin = np.zeros((n_bins, K), dtype=np.float64)
        w = np.zeros(K, dtype=np.float64)
        wc = np.zeros(K, dtype=np.float64)
        for i in range(N):
            b = bins[i]
            for k in range(K):
                x = Q[i, k]
                Q_bin[b, k] += x
                yv = w[k]
                t = yv + x
                if abs(yv) >= abs(x):
                    wc[k] += (yv - t) + x
                else:
                    wc[k] += (x - t) + yv
                w[k] = t
        for k in range(K):
            w[k] += wc[k]
        return Q_bin, w

    @_nb.njit(parallel=True, cache=False)
    def _pooled_bin_pass1(
        G: np.ndarray,
        bins_2d: np.ndarray,
        bin_cnt_2d: np.ndarray,
        rowmap: np.ndarray,
        use_rowmap: bool,
        pgen_raw: bool,
        min_mac: float,
        need_q: bool,
        T: int,
    ):
        """Pass 1 over variants: MAC filter, shifted variance, bin sums, and centred Gc_T."""
        M = G.shape[1]
        traits = bins_2d.shape[0]
        N = bins_2d.shape[1]
        width = T + 1

        keep = np.zeros(M, dtype=np.uint8)
        gmean_all = np.zeros(M, dtype=np.float64)
        gc2_all = np.zeros(M, dtype=np.float64)
        gc_dot_I = np.zeros((M, traits, T), dtype=np.float64)
        Gc_T = np.zeros((M, N), dtype=np.float64) if need_q else np.zeros((1, 1), dtype=np.float64)

        for j in _nb.prange(M):
            # Find first observed value as variance shift (matches C++ bin_four / scalar)
            g0 = 0.0
            found = False
            for k in range(N):
                idx = rowmap[k] if use_rowmap else k
                x = G[idx, j]
                obs = (x >= 0.0) if pgen_raw else np.isfinite(x)
                if obs:
                    g0 = x
                    found = True
                    break
            if not found:
                continue

            bsum = np.zeros((traits, width), dtype=np.float64)
            bmiss = np.zeros((traits, width), dtype=np.int64)
            d_sum = 0.0
            d_sum2 = 0.0
            n_valid = 0

            for k in range(N):
                idx = rowmap[k] if use_rowmap else k
                x = G[idx, j]
                obs = (x >= 0.0) if pgen_raw else np.isfinite(x)
                if obs:
                    v = x - g0
                    d_sum += v
                    d_sum2 += v * v
                    n_valid += 1
                    for h in range(traits):
                        bsum[h, bins_2d[h, k]] += v
                else:
                    for h in range(traits):
                        bmiss[h, bins_2d[h, k]] += 1

            if n_valid < 100:
                continue

            n_v = float(n_valid)
            d_mean = d_sum / n_v
            g_mean = g0 + d_mean
            g_sum = g0 * n_v + d_sum
            mac = g_sum if g_sum < (2.0 * n_v - g_sum) else (2.0 * n_v - g_sum)
            if mac < min_mac:
                continue

            gc2 = d_sum2 - n_v * d_mean * d_mean
            if gc2 < 0.0:
                gc2 = 0.0

            keep[j] = 1
            gmean_all[j] = g_mean
            gc2_all[j] = gc2

            for h in range(traits):
                prefix = 0.0
                for st in range(T):
                    cnt_valid = bin_cnt_2d[h, st] - float(bmiss[h, st])
                    prefix += bsum[h, st] - cnt_valid * d_mean
                    gc_dot_I[j, h, st] = prefix

            if need_q:
                for k in range(N):
                    idx = rowmap[k] if use_rowmap else k
                    x = G[idx, j]
                    obs = (x >= 0.0) if pgen_raw else np.isfinite(x)
                    Gc_T[j, k] = (x - g_mean) if obs else 0.0

        return keep, gmean_all, gc2_all, gc_dot_I, Gc_T

    @_nb.njit(cache=False)
    def _unpack_bgen_8bit(
        buf: np.ndarray,
        ploidy_off: int,
        prob_off: int,
        sample_idx: np.ndarray,
        phased: bool,
        out_col: np.ndarray,
    ) -> None:
        inv255 = 1.0 / 255.0
        n_sel = sample_idx.shape[0]
        if not phased:
            for k in range(n_sel):
                s = sample_idx[k]
                if buf[ploidy_off + s] & 0x80:
                    out_col[k] = np.nan
                else:
                    p = prob_off + 2 * s
                    out_col[k] = (2.0 * buf[p] + buf[p + 1]) * inv255
        else:
            for k in range(n_sel):
                s = sample_idx[k]
                if buf[ploidy_off + s] & 0x80:
                    out_col[k] = np.nan
                else:
                    p = prob_off + 2 * s
                    out_col[k] = (float(buf[p]) + float(buf[p + 1])) * inv255

    @_nb.njit(cache=False)
    def _unpack_bgen_16bit(
        buf: np.ndarray,
        ploidy_off: int,
        prob_off: int,
        sample_idx: np.ndarray,
        phased: bool,
        out_col: np.ndarray,
    ) -> None:
        inv65535 = 1.0 / 65535.0
        n_sel = sample_idx.shape[0]
        if not phased:
            for k in range(n_sel):
                s = sample_idx[k]
                if buf[ploidy_off + s] & 0x80:
                    out_col[k] = np.nan
                else:
                    p = prob_off + 4 * s
                    v0 = np.uint32(buf[p]) | (np.uint32(buf[p + 1]) << np.uint32(8))
                    v1 = np.uint32(buf[p + 2]) | (np.uint32(buf[p + 3]) << np.uint32(8))
                    out_col[k] = (2.0 * v0 + v1) * inv65535
        else:
            for k in range(n_sel):
                s = sample_idx[k]
                if buf[ploidy_off + s] & 0x80:
                    out_col[k] = np.nan
                else:
                    p = prob_off + 4 * s
                    v0 = np.uint32(buf[p]) | (np.uint32(buf[p + 1]) << np.uint32(8))
                    v1 = np.uint32(buf[p + 2]) | (np.uint32(buf[p + 3]) << np.uint32(8))
                    out_col[k] = (float(v0) + float(v1)) * inv65535

    @_nb.njit(cache=False)
    def _unpack_bgen_general(
        buf: np.ndarray,
        ploidy_off: int,
        prob_off: int,
        sample_idx: np.ndarray,
        bits: int,
        phased: bool,
        out_col: np.ndarray,
    ) -> None:
        mask = (np.uint64(1) << np.uint64(bits)) - np.uint64(1)
        inv_denom = 1.0 / float(mask)
        n_sel = sample_idx.shape[0]
        buf_len = buf.shape[0]
        for k in range(n_sel):
            s = sample_idx[k]
            if buf[ploidy_off + s] & 0x80:
                out_col[k] = np.nan
                continue
            bit_pos0 = np.int64(2) * s * bits
            byte_pos0 = prob_off + (bit_pos0 >> 3)
            bit_off0 = np.uint64(bit_pos0 & 7)
            val0 = np.uint64(0)
            nbytes0 = (int(bit_off0) + bits + 7) >> 3
            for b in range(nbytes0):
                if byte_pos0 + b < buf_len:
                    val0 |= np.uint64(buf[byte_pos0 + b]) << np.uint64(8 * b)
            v0 = (val0 >> bit_off0) & mask

            bit_pos1 = bit_pos0 + bits
            byte_pos1 = prob_off + (bit_pos1 >> 3)
            bit_off1 = np.uint64(bit_pos1 & 7)
            val1 = np.uint64(0)
            nbytes1 = (int(bit_off1) + bits + 7) >> 3
            for b in range(nbytes1):
                if byte_pos1 + b < buf_len:
                    val1 |= np.uint64(buf[byte_pos1 + b]) << np.uint64(8 * b)
            v1 = (val1 >> bit_off1) & mask

            if not phased:
                out_col[k] = (2.0 * float(v0) + float(v1)) * inv_denom
            else:
                out_col[k] = (float(v0) + float(v1)) * inv_denom


# ---------------------------------------------------------------------------
# NumbaPooledBinPlan
# ---------------------------------------------------------------------------

class NumbaPooledBinPlan:
    """Pure-Python + Numba counterpart of C++ ``PooledBinPlan``."""

    def __init__(
        self,
        Y: np.ndarray,
        taus: np.ndarray,
        q_tau: np.ndarray,
        fhat: np.ndarray,
        Q: np.ndarray,
        n_threads: int = 1,
        share: Optional["NumbaPooledBinPlan"] = None,
    ) -> None:
        require_numba("NumbaPooledBinPlan")
        Y_c = np.ascontiguousarray(Y, dtype=np.float64)
        taus_c = np.ascontiguousarray(taus, dtype=np.float64)
        q_c = np.ascontiguousarray(q_tau, dtype=np.float64)
        f_c = np.ascontiguousarray(fhat, dtype=np.float64)
        Q_c = np.ascontiguousarray(Q, dtype=np.float64)

        if Y_c.ndim != 1 or taus_c.ndim != 1 or q_c.ndim != 1 or f_c.ndim != 1 or Q_c.ndim != 2:
            raise RuntimeError(
                "NumbaPooledBinPlan expects y (N,), taus (T,), q_tau (T,), fhat (T,), Q (N, K)."
            )
        N = int(Y_c.shape[0])
        T = int(taus_c.shape[0])
        K = int(Q_c.shape[1])
        if N < 2:
            raise RuntimeError("NumbaPooledBinPlan requires N >= 2.")
        if T < 1 or T >= 65535:
            raise RuntimeError("NumbaPooledBinPlan requires 1 <= T < 65535.")
        if q_c.shape[0] != T or f_c.shape[0] != T or Q_c.shape[0] != N:
            raise RuntimeError("NumbaPooledBinPlan dimension mismatch.")
        if np.any(~np.isfinite(f_c)) or np.any(f_c <= 0.0):
            raise RuntimeError("fhat values must be finite and positive.")

        self.N = N
        self.T = T
        self.K = K

        tau_ord = np.argsort(q_c, kind="mergesort").astype(np.int64)
        q_sorted = q_c[tau_ord]
        inv_f_sorted = 1.0 / f_c[tau_ord]
        c_sorted = q_sorted + taus_c[tau_ord] * inv_f_sorted

        self.tau_ord = tau_ord
        self.inv_f_sorted = inv_f_sorted
        self.c_sorted = c_sorted

        # Quantile bin assignment: y_i <= q_sorted[st] iff bin[i] <= st
        bins = np.searchsorted(q_sorted, Y_c, side="left").astype(np.uint16)
        self.bin = bins
        bin_cnt = np.bincount(bins, minlength=T + 1).astype(np.float64)
        self.bin_cnt = bin_cnt
        cum_cnt = np.cumsum(bin_cnt[:T])
        self.cum_cnt = cum_cnt

        Q_bin, w = _accum_q_bin(Q_c, bins, T + 1)
        self.w = w

        w2 = float(np.dot(w, w))
        e_norm2 = max(0.0, float(N) - w2)
        has_intercept = e_norm2 <= 64.0 * float(np.finfo(np.float64).eps) * float(N)
        if has_intercept:
            e_norm2 = 0.0
        self.has_intercept = bool(has_intercept)
        self.e_norm2 = float(e_norm2)

        QtI_sorted = np.ascontiguousarray(np.cumsum(Q_bin[:T, :], axis=0).T)  # (K, T)
        QtR_sorted = np.ascontiguousarray(
            w[:, None] * c_sorted[None, :] - QtI_sorted * inv_f_sorted[None, :]
        )
        self.QtI_sorted = QtI_sorted
        self.QtR_sorted = QtR_sorted

        if not self.has_intercept:
            one_r = c_sorted * float(N) - cum_cnt * inv_f_sorted
            self.e_dot_R_sorted = np.ascontiguousarray(one_r - (w @ QtR_sorted))
        else:
            self.e_dot_R_sorted = np.zeros(T, dtype=np.float64)

        # Exact Sigma_0 = (1/N) (M RIF)^T (M RIF) in original tau order
        invN = 1.0 / float(N)
        if self.has_intercept:
            qdot = QtI_sorted.T @ QtI_sorted  # (T, T)
            n_min = np.minimum(cum_cnt[:, None], cum_cnt[None, :])
            sig_sorted = (n_min - qdot) * np.outer(inv_f_sorted, inv_f_sorted) * invN
        else:
            qdot = QtR_sorted.T @ QtR_sorted
            n_min = np.minimum(cum_cnt[:, None], cum_cnt[None, :])
            rtr = (
                float(N) * np.outer(c_sorted, c_sorted)
                - np.outer(c_sorted, cum_cnt * inv_f_sorted)
                - np.outer(cum_cnt * inv_f_sorted, c_sorted)
                + n_min * np.outer(inv_f_sorted, inv_f_sorted)
            )
            sig_sorted = (rtr - qdot) * invN

        sigma0_mat = np.empty((T, T), dtype=np.float64)
        sigma0_mat[np.ix_(tau_ord, tau_ord)] = sig_sorted
        # Enforce exact symmetry
        sigma0_mat = 0.5 * (sigma0_mat + sigma0_mat.T)
        self._sigma0 = sigma0_mat

        self.need_q = (K > 1) or (not self.has_intercept)
        if self.need_q:
            if share is not None:
                if share.N != N or share.K != K or share.Q is None:
                    raise RuntimeError("Incompatible pooled covariate basis.")
                if not np.array_equal(share.Q, Q_c):
                    raise RuntimeError("Pooled plans require identical covariates in sample order.")
                self.Q = share.Q
            else:
                self.Q = Q_c
        else:
            self.Q = None

    def sigma0(self) -> np.ndarray:
        return self._sigma0.copy()


# ---------------------------------------------------------------------------
# Pooled bin kernels (single trait and shared multi-trait)
# ---------------------------------------------------------------------------

def _pooled_bin_group_numba(
    G: np.ndarray,
    plans: Sequence[NumbaPooledBinPlan],
    min_mac: float = 5.0,
    min_var: float = 1e-8,
    n_threads: int = 1,
    rowmap: Optional[np.ndarray] = None,
    *,
    pgen_raw: bool = False,
) -> List[Tuple[np.ndarray, np.ndarray]]:
    require_numba("compute_pooled_binned_numba")
    if not plans:
        raise RuntimeError("Expected at least one pooled plan.")
    plan0 = plans[0]
    traits = len(plans)

    G_arr = np.asfortranarray(G, dtype=np.float64)
    if G_arr.ndim != 2:
        raise RuntimeError("G must be 2-D.")
    N_src, M = G_arr.shape
    N = plan0.N
    T = plan0.T
    K = plan0.K

    use_rowmap = rowmap is not None
    if use_rowmap:
        rm = np.ascontiguousarray(rowmap, dtype=np.int64)
        if rm.ndim != 1 or rm.shape[0] != N:
            raise RuntimeError("rowmap must have one entry per plan sample.")
        if np.any(rm < 0) or np.any(rm >= N_src):
            raise RuntimeError("rowmap entry out of range of G's rows.")
    else:
        if N_src != N:
            raise RuntimeError("G has a different number of rows than NumbaPooledBinPlan.")
        rm = np.empty(0, dtype=np.int64)

    for cur in plans:
        if (cur.N != N or cur.T != T or cur.K != K
                or cur.has_intercept != plan0.has_intercept
                or (cur.Q is not plan0.Q)):
            raise RuntimeError("Pooled plans must share a basis and dimensions.")

    d_resid = np.full(M, np.nan, dtype=np.float64)
    betas = [np.full((M, T), np.nan, dtype=np.float64, order="F") for _ in range(traits)]
    if M == 0:
        return [(b, d_resid) for b in betas]

    bins_2d = np.ascontiguousarray(np.vstack([p.bin for p in plans]), dtype=np.uint16)
    bin_cnt_2d = np.ascontiguousarray(np.vstack([p.bin_cnt for p in plans]), dtype=np.float64)

    prev_threads = _set_numba_threads(n_threads)
    try:
        keep, gmean_all, gc2_all, gc_dot_I, Gc_T = _pooled_bin_pass1(
            G_arr, bins_2d, bin_cnt_2d, rm, use_rowmap, bool(pgen_raw),
            float(min_mac), plan0.need_q, T,
        )
    finally:
        if prev_threads is not None:
            _nb.set_num_threads(prev_threads)

    kept_idx = np.flatnonzero(keep)
    if kept_idx.size == 0:
        return [(b, d_resid) for b in betas]

    if not plan0.need_q:
        D_kept = gc2_all[kept_idx]
        ok = D_kept >= min_var
        valid_idx = kept_idx[ok]
        if valid_idx.size > 0:
            D_valid = D_kept[ok]
            d_resid[valid_idx] = D_valid
            invD = 1.0 / D_valid
            for h, cur in enumerate(plans):
                b_sorted = (-gc_dot_I[valid_idx, h, :] * cur.inv_f_sorted[None, :]) * invD[:, None]
                betas[h][np.ix_(valid_idx, cur.tau_ord)] = b_sorted
        return [(b, d_resid) for b in betas]

    # Pass 2: BLAS covariate projection shared across all traits in the group
    QtGc = Gc_T[kept_idx] @ plan0.Q  # (M_kept, K)
    q2 = np.einsum("ij,ij->i", QtGc, QtGc)
    D_kept = gc2_all[kept_idx] - q2
    if not plan0.has_intercept:
        gm_kept = gmean_all[kept_idx]
        w_qtg = QtGc @ plan0.w
        D_kept = D_kept - 2.0 * gm_kept * w_qtg + (gm_kept * gm_kept) * plan0.e_norm2

    ok = D_kept >= min_var
    if not np.any(ok):
        return [(b, d_resid) for b in betas]

    valid_idx = kept_idx[ok]
    D_valid = D_kept[ok]
    QtGc_valid = QtGc[ok]
    gm_valid = gmean_all[valid_idx]
    d_resid[valid_idx] = D_valid
    invD = 1.0 / D_valid

    for h, cur in enumerate(plans):
        num = -gc_dot_I[valid_idx, h, :] * cur.inv_f_sorted[None, :] - QtGc_valid @ cur.QtR_sorted
        if not plan0.has_intercept:
            num += np.outer(gm_valid, cur.e_dot_R_sorted)
        betas[h][np.ix_(valid_idx, cur.tau_ord)] = num * invD[:, None]

    return [(b, d_resid) for b in betas]


def compute_pooled_binned_numba(
    G: np.ndarray,
    plan: NumbaPooledBinPlan,
    min_mac: float = 5.0,
    min_var: float = 1e-8,
    n_threads: int = 1,
    rowmap: Optional[np.ndarray] = None,
    *,
    pgen_raw: bool = False,
) -> Tuple[np.ndarray, np.ndarray]:
    """Single-trait Numba pooled bin-prefix kernel."""
    return _pooled_bin_group_numba(
        G, (plan,), min_mac=min_mac, min_var=min_var,
        n_threads=n_threads, rowmap=rowmap, pgen_raw=pgen_raw,
    )[0]


def compute_pooled_binned_many_numba(
    G: np.ndarray,
    plans: Sequence[NumbaPooledBinPlan],
    min_mac: float = 5.0,
    min_var: float = 1e-8,
    n_threads: int = 1,
    rowmap: Optional[np.ndarray] = None,
    *,
    pgen_raw: bool = False,
) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Multi-trait Numba pooled bin-prefix kernel sharing one genotype projection."""
    return _pooled_bin_group_numba(
        G, plans, min_mac=min_mac, min_var=min_var,
        n_threads=n_threads, rowmap=rowmap, pgen_raw=pgen_raw,
    )


# ---------------------------------------------------------------------------
# Pure-Python + zlib/zstd + Numba layout-2 BGEN block decoder
# ---------------------------------------------------------------------------

def _decode_raw_record_numba(
    raw: bytes,
    sample_arr: np.ndarray,
    out_col: np.ndarray,
    compression: int,
    n_samples: int,
    zstd_dctx,
) -> Tuple[int, str, str, int, str, str, str]:
    sz = len(raw)
    pos_b = 0
    try:
        lid_len = struct.unpack_from("<H", raw, pos_b)[0]
        pos_b += 2 + lid_len
        rsid_len = struct.unpack_from("<H", raw, pos_b)[0]
        pos_b += 2
        rsid = raw[pos_b:pos_b + rsid_len].decode("utf-8", errors="replace")
        pos_b += rsid_len
        chr_len = struct.unpack_from("<H", raw, pos_b)[0]
        pos_b += 2
        chrom = raw[pos_b:pos_b + chr_len].decode("utf-8", errors="replace")
        pos_b += chr_len
        bp, n_alleles = struct.unpack_from("<IH", raw, pos_b)
        pos_b += 6
        if n_alleles != 2:
            return (_REC_NON_BIALLELIC, rsid, chrom, int(bp), "", "", "")
        a0_len = struct.unpack_from("<I", raw, pos_b)[0]
        pos_b += 4
        a0 = raw[pos_b:pos_b + a0_len].decode("utf-8", errors="replace")
        pos_b += a0_len
        a1_len = struct.unpack_from("<I", raw, pos_b)[0]
        pos_b += 4
        a1 = raw[pos_b:pos_b + a1_len].decode("utf-8", errors="replace")
        pos_b += a1_len
        comp_len = struct.unpack_from("<I", raw, pos_b)[0]
        pos_b += 4
    except struct.error as exc:
        return (_REC_CORRUPT, "", "", 0, "", "", f"truncated header: {exc}")

    if pos_b + comp_len > sz:
        return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "truncated probability block")

    if compression == 0:
        payload = raw[pos_b:pos_b + comp_len]
    elif compression == 1:
        if comp_len < 4:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "truncated zlib header")
        uncomp_len = struct.unpack_from("<I", raw, pos_b)[0]
        try:
            payload = zlib.decompress(raw[pos_b + 4:pos_b + comp_len])
        except zlib.error as exc:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, f"zlib error: {exc}")
        if len(payload) != uncomp_len:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "decompressed size mismatch")
    elif compression == 2:
        if zstd_dctx is None:
            return (
                _REC_UNSUPPORTED, rsid, chrom, int(bp), a0, a1,
                "zstd compression requires the optional 'zstandard' package",
            )
        if comp_len < 4:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "truncated zstd header")
        uncomp_len = struct.unpack_from("<I", raw, pos_b)[0]
        try:
            payload = zstd_dctx.decompress(
                raw[pos_b + 4:pos_b + comp_len], max_output_size=uncomp_len
            )
        except Exception as exc:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, f"zstd error: {exc}")
        if len(payload) != uncomp_len:
            return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "decompressed size mismatch")
    else:
        return (_REC_UNSUPPORTED, rsid, chrom, int(bp), a0, a1, f"unsupported compression {compression}")

    if len(payload) < 10 + n_samples:
        return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "truncated probability payload")

    n_samp_rec, n_al_rec, min_pl, max_pl = struct.unpack_from("<IHBB", payload, 0)
    if n_samp_rec != n_samples or n_al_rec != 2:
        return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "sample or allele count mismatch")
    if min_pl != 2 or max_pl != 2:
        return (_REC_UNSUPPORTED, rsid, chrom, int(bp), a0, a1, "non-diploid ploidy")

    ploidy_off = 8
    phased_byte = payload[ploidy_off + n_samples]
    bits = payload[ploidy_off + n_samples + 1]
    if phased_byte not in (0, 1):
        return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, f"invalid phased flag {phased_byte}")
    if bits < 1 or bits > 32:
        return (_REC_UNSUPPORTED, rsid, chrom, int(bp), a0, a1, f"unsupported bit depth {bits}")

    prob_off = ploidy_off + n_samples + 2
    expected_prob_bytes = (2 * n_samples * bits + 7) // 8
    if prob_off + expected_prob_bytes > len(payload):
        return (_REC_CORRUPT, rsid, chrom, int(bp), a0, a1, "truncated probability bytes")

    buf_u8 = np.frombuffer(payload, dtype=np.uint8)
    phased = bool(phased_byte)
    if bits == 8:
        _unpack_bgen_8bit(buf_u8, ploidy_off, prob_off, sample_arr, phased, out_col)
    elif bits == 16:
        _unpack_bgen_16bit(buf_u8, ploidy_off, prob_off, sample_arr, phased, out_col)
    else:
        _unpack_bgen_general(buf_u8, ploidy_off, prob_off, sample_arr, bits, phased, out_col)

    return (_REC_OK, rsid, chrom, int(bp), a0, a1, "")


def bgen_decode_block_numba(
    raw_records: Sequence[bytes],
    sample_idx: np.ndarray,
    out: np.ndarray,
    compression: int,
    n_samples: int,
    n_threads: int = 1,
) -> List[Tuple[int, str, str, int, str, str, str]]:
    """Pure-Python + Numba counterpart of C++ ``bgen_decode_block``."""
    require_numba("Numba BGEN decoder")
    del n_threads
    sample_arr = np.ascontiguousarray(sample_idx, dtype=np.int64)
    zstd_dctx = _zstd.ZstdDecompressor() if (compression == 2 and HAVE_ZSTANDARD) else None
    return [
        _decode_raw_record_numba(raw, sample_arr, out[:, j], compression, n_samples, zstd_dctx)
        for j, raw in enumerate(raw_records)
    ]


def bgen_decode_file_block_numba(
    fd: int,
    offsets: np.ndarray,
    sizes: np.ndarray,
    sample_idx: np.ndarray,
    out: np.ndarray,
    compression: int,
    n_samples: int,
    n_threads: int = 1,
) -> List[Tuple[int, str, str, int, str, str, str]]:
    """Pure-Python + Numba counterpart of C++ ``bgen_decode_file_block``.

    Decodes a block of layout-2 biallelic diploid BGEN records into ``out[:, j]``
    using only stdlib ``os.pread`` + ``zlib`` (or optional ``zstandard``) + Numba.
    """
    require_numba("Numba BGEN decoder")
    del n_threads
    offsets_arr = np.ascontiguousarray(offsets, dtype=np.int64)
    sizes_arr = np.ascontiguousarray(sizes, dtype=np.int64)
    sample_arr = np.ascontiguousarray(sample_idx, dtype=np.int64)
    zstd_dctx = _zstd.ZstdDecompressor() if (compression == 2 and HAVE_ZSTANDARD) else None

    meta: List[Tuple[int, str, str, int, str, str, str]] = []
    for j in range(int(offsets_arr.shape[0])):
        off = int(offsets_arr[j])
        sz = int(sizes_arr[j])
        raw = os.pread(fd, sz, off)
        if len(raw) != sz:
            meta.append((_REC_CORRUPT, "", "", 0, "", "", "short read"))
            continue
        meta.append(
            _decode_raw_record_numba(raw, sample_arr, out[:, j], compression, n_samples, zstd_dctx)
        )
    return meta
