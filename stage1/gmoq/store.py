"""Reader, writer, and Stage 1 converter for the .gmoq v1.0 distributional standard.

Implements the specification in docs/GMOQ_STANDARD_V1.md:
- Quantile-delta int16 (0.01 Z-score resolution) Pcodec compression with optional
  sparse float32 overflow patching for |Z| > 320 or |delta| > 32000.
- Self-describing manifest.json carrying c_grid, p_exceed, S0_cdf, and per-chromosome
  MHC-masked trimmed genetic covariance matrices C_trim_chr.
- Exact downstream reconstruction of LOCO genetic PCs and dose-specific weights
  g_j(c_k) = cov(G_j_std, 1(Y > c_k)) for stratification-free nonlinear MR.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib
import json
import os
from pathlib import Path
import tempfile
import zlib
from typing import Iterable, Optional, Sequence

import numpy as np


SPEC_VERSION = "1.0.0"
DEFAULT_SCALE = 100.0
DEFAULT_COMPRESSION_LEVEL = 8
OVERFLOW_LIMIT = 32000  # int16 clamp => |Z| > 320.0 at scale=100
STORE_CODEC_AUTO = "auto"
STORE_CODEC_PCODEC = "pcodec"
STORE_CODEC_ZLIB = "zlib"
STORE_CODECS = (STORE_CODEC_AUTO, STORE_CODEC_PCODEC, STORE_CODEC_ZLIB)
VALID_TRAIT_CLASSES = (
    "continuous",
    "censored_lod",
    "med_km",
    "survival_km",
    "recurrent_mcf",
    "curve",
    "ordinal",
    "stratified",
)
VALID_SIGN_CONVENTIONS = ("value_increasing", "risk_increasing")


class GmoqStoreError(ValueError):
    """Raised when a .gmoq store is malformed, incomplete, or incompatible."""


def _require_pcodec():
    try:
        pcodec = importlib.import_module("pcodec")
        standalone = importlib.import_module("pcodec.standalone")
        return pcodec, standalone
    except ImportError as exc:
        raise ImportError(
            "Writing or reading .gmoq Pcodec stores requires optional codec dependencies; "
            "install them with: pip install 'gmoq[pcodec]'"
        ) from exc


def _atomic_write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    finally:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass


def format_chrom(chrom: int | str) -> str:
    """Format chromosome identifier as zero-padded two-char string ('01'..'22', 'X')."""
    s = str(chrom).strip().upper()
    if s.startswith("CHR"):
        s = s[3:]
    if s.isdigit():
        return f"{int(s):02d}"
    return s


def resolve_store_codec(codec: str = STORE_CODEC_AUTO) -> str:
    """Resolve 'auto', 'pcodec', or 'zlib' into the concrete store codec name."""
    if codec not in STORE_CODECS:
        raise ValueError(f"Unknown .gmoq store codec {codec!r}; expected one of {STORE_CODECS}")
    if codec == STORE_CODEC_PCODEC:
        _require_pcodec()
        return STORE_CODEC_PCODEC
    if codec == STORE_CODEC_ZLIB:
        return STORE_CODEC_ZLIB
    try:
        _require_pcodec()
        return STORE_CODEC_PCODEC
    except ImportError:
        return STORE_CODEC_ZLIB


def _compress_int16_zlib_shuffle(flat: np.ndarray, level: int = 6) -> bytes:
    """Byte-shuffle int16 deltas (high bytes then low bytes) and compress with stdlib zlib."""
    u8 = np.ascontiguousarray(flat, dtype="<i2").view(np.uint8).reshape(-1, 2)
    shuffled = np.concatenate([u8[:, 1], u8[:, 0]]).tobytes()
    zlevel = max(1, min(int(level), 9))
    return zlib.compress(shuffled, level=zlevel)


def _decompress_int16_zlib_shuffle(raw: bytes, n_elem: int) -> np.ndarray:
    """Decompress a byte-shuffled int16 zlib payload back to int16 (n_elem,)."""
    buf = zlib.decompress(raw)
    if len(buf) != 2 * n_elem:
        raise GmoqStoreError(
            f"Decoded byte length {len(buf)} != expected {2 * n_elem} in zlib-shuffle payload"
        )
    raw_u8 = np.frombuffer(buf, dtype=np.uint8)
    out_u8 = np.empty((n_elem, 2), dtype=np.uint8)
    out_u8[:, 1] = raw_u8[:n_elem]
    out_u8[:, 0] = raw_u8[n_elem:]
    return out_u8.reshape(-1).view("<i2").astype(np.int16, copy=False)


def write_ztau_pco(
    path: Path | str,
    z_tau: np.ndarray,
    *,
    scale: float = DEFAULT_SCALE,
    compression_level: int = DEFAULT_COMPRESSION_LEVEL,
    codec: str = STORE_CODEC_PCODEC,
) -> dict:
    """Write an (M, K) Z-score matrix as a quantile-delta int16 file (Pcodec or zlib-shuffle).

    Returns a dictionary summarizing compression stats and whether a sparse
    float32 overflow patch (.exc.npz) was written alongside the payload file.
    """
    resolved_codec = resolve_store_codec(codec)
    z = np.asarray(z_tau, dtype=np.float32)
    if z.ndim != 2:
        raise GmoqStoreError(f"z_tau must be 2D (M, K), got shape {z.shape}")
    m_rows, k_cols = z.shape
    z_clean = np.nan_to_num(z, nan=0.0, posinf=0.0, neginf=0.0)

    # Quantize to integer ticks (default 0.01 Z)
    q_i64 = np.rint(z_clean.astype(np.float64) * float(scale)).astype(np.int64)
    overflow_val = np.abs(q_i64) > OVERFLOW_LIMIT
    q_clamped = np.clip(q_i64, -OVERFLOW_LIMIT, OVERFLOW_LIMIT).astype(np.int32)

    # Adjacent-quantile delta coding along axis=1
    delta_i32 = np.empty_like(q_clamped)
    delta_i32[:, 0] = q_clamped[:, 0]
    if k_cols > 1:
        delta_i32[:, 1:] = q_clamped[:, 1:] - q_clamped[:, :-1]
    overflow_delta = np.abs(delta_i32) > OVERFLOW_LIMIT
    delta_i16 = np.clip(delta_i32, -OVERFLOW_LIMIT, OVERFLOW_LIMIT).astype(np.int16)

    # Column-major flatten so each quantile-delta column compresses cleanly
    flat = np.ascontiguousarray(delta_i16.T.reshape(-1), dtype=np.int16)
    if resolved_codec == STORE_CODEC_PCODEC:
        pcodec, standalone = _require_pcodec()
        cfg = pcodec.ChunkConfig(compression_level=int(compression_level))
        payload = bytes(standalone.simple_compress(flat, cfg))
    else:
        payload = _compress_int16_zlib_shuffle(flat, level=min(int(compression_level), 9))

    pco_path = Path(path)
    _atomic_write_bytes(pco_path, payload)

    # Reconstruct decoded baseline to find any entry needing sparse float32 patching
    reconstructed = np.cumsum(delta_i16, axis=1, dtype=np.int32).astype(np.float32) / float(scale)
    needs_patch = overflow_val | overflow_delta | (np.abs(reconstructed - z_clean) > (0.6 / float(scale)))
    exc_path = pco_path.with_suffix(".exc.npz")
    n_overflow = int(np.count_nonzero(needs_patch))
    if n_overflow > 0:
        rows, cols = np.nonzero(needs_patch)
        np.savez_compressed(
            exc_path,
            idx=rows.astype(np.uint32),
            k=cols.astype(np.uint8),
            z=z_clean[rows, cols].astype(np.float32),
        )
    elif exc_path.exists():
        exc_path.unlink()

    return {
        "m_rows": m_rows,
        "k_cols": k_cols,
        "codec": "pco-1.0" if resolved_codec == STORE_CODEC_PCODEC else "zlib-shuffle",
        "pco_bytes": len(payload),
        "bits_per_value": round(8.0 * len(payload) / max(m_rows * k_cols, 1), 3),
        "n_overflow": n_overflow,
        "has_overflow": n_overflow > 0,
    }


def read_ztau_pco(
    path: Path | str,
    m_rows: int,
    k_cols: int,
    *,
    scale: float = DEFAULT_SCALE,
    codec: Optional[str] = None,
) -> np.ndarray:
    """Decode a quantile-delta .ztau.pco or .ztau.zlib file (+ optional .exc.npz) to float32 (M, K)."""
    pco_path = Path(path)
    if not pco_path.exists():
        raise FileNotFoundError(f"Missing .gmoq payload: {pco_path}")
    raw = pco_path.read_bytes()
    use_zlib = (codec == "zlib-shuffle" or codec == STORE_CODEC_ZLIB or pco_path.suffix == ".zlib")
    if use_zlib:
        flat = _decompress_int16_zlib_shuffle(raw, m_rows * k_cols)
    else:
        _, standalone = _require_pcodec()
        flat = standalone.simple_decompress(raw)
        if flat.size != m_rows * k_cols:
            raise GmoqStoreError(
                f"Decoded element count {flat.size} != expected {m_rows} * {k_cols} in {pco_path}"
            )
    delta = flat.reshape(k_cols, m_rows).T
    z = np.cumsum(delta, axis=1, dtype=np.int32).astype(np.float32) / float(scale)
    exc_path = pco_path.with_suffix(".exc.npz")
    if exc_path.exists():
        exc = np.load(exc_path)
        z[exc["idx"], exc["k"]] = exc["z"]
    return z


def compute_trimmed_cov(
    z_tau: np.ndarray,
    s0_cdf: np.ndarray,
    *,
    bp: Optional[np.ndarray] = None,
    chrom: Optional[int | str] = None,
    z_trim: float = 15.0,
    mask_mhc: bool = True,
    mhc_start: int = 25_000_000,
    mhc_end: int = 34_000_000,
) -> dict:
    """Compute MHC-masked trimmed whitened genetic covariance C_trim for a chromosome."""
    s0 = np.asarray(s0_cdf, dtype=np.float64)
    sd = np.sqrt(np.maximum(np.diag(s0), 1e-15))
    r0 = s0 / np.outer(sd, sd)
    ev, ec = np.linalg.eigh(r0)
    keep = ev > 1e-6 * max(float(ev[-1]), 1e-12)
    inv_sqrt = (ec[:, keep] / np.sqrt(ev[keep])) @ ec[:, keep].T

    zw = np.asarray(z_tau, dtype=np.float64) @ inv_sqrt
    ok = np.all(np.isfinite(zw), axis=1) & (np.max(np.abs(zw), axis=1) < float(z_trim))
    if mask_mhc and bp is not None and chrom is not None and format_chrom(chrom) == "06":
        bp_arr = np.asarray(bp, dtype=np.int64)
        ok = ok & ~((bp_arr >= mhc_start) & (bp_arr <= mhc_end))

    n_trim = int(np.count_nonzero(ok))
    k_cols = z_tau.shape[1]
    if n_trim == 0:
        c_mat = np.eye(k_cols, dtype=np.float64)
    else:
        c_mat = (zw[ok].T @ zw[ok]) / float(n_trim)
    return {"n_trim": n_trim, "C": np.round(c_mat, 6).tolist()}


def write_manifest(store_dir: Path | str, manifest: dict) -> Path:
    """Validate and atomically write manifest.json inside a .gmoq bundle."""
    required = ("spec_version", "trait_id", "trait_class", "sign_convention", "n_total", "K", "c_grid", "p_exceed", "S0_cdf", "encoding")
    missing = [k for k in required if k not in manifest]
    if missing:
        raise GmoqStoreError(f"manifest missing required fields: {missing}")
    if manifest["trait_class"] not in VALID_TRAIT_CLASSES:
        raise GmoqStoreError(f"Invalid trait_class: {manifest['trait_class']!r}")
    if manifest["sign_convention"] not in VALID_SIGN_CONVENTIONS:
        raise GmoqStoreError(f"Invalid sign_convention: {manifest['sign_convention']!r}")
    k = int(manifest["K"])
    if len(manifest["c_grid"]) != k or len(manifest["p_exceed"]) != k:
        raise GmoqStoreError("c_grid and p_exceed lengths must equal K")
    s0 = np.asarray(manifest["S0_cdf"], dtype=np.float64)
    if s0.shape != (k, k):
        raise GmoqStoreError(f"S0_cdf must have shape ({k}, {k}), got {s0.shape}")

    out_path = Path(store_dir) / "manifest.json"
    _atomic_write_bytes(out_path, (json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    return out_path


class GmoqStore:
    """Reader for a .gmoq v1.0 distributional GWAS summary-statistic bundle."""

    def __init__(self, store_dir: Path | str):
        self.root = Path(store_dir)
        m_path = self.root / "manifest.json"
        if not m_path.exists():
            raise GmoqStoreError(f"No manifest.json found in {self.root}")
        self.manifest = json.loads(m_path.read_text(encoding="utf-8"))
        self.K = int(self.manifest["K"])
        self.n_total = int(self.manifest["n_total"])
        self.c_grid = np.asarray(self.manifest["c_grid"], dtype=np.float64)
        self.p_exceed = np.asarray(self.manifest["p_exceed"], dtype=np.float64)
        self.S0_cdf = np.asarray(self.manifest["S0_cdf"], dtype=np.float64)
        self.scale = float(self.manifest.get("encoding", {}).get("scale", DEFAULT_SCALE))
        self.codec = str(self.manifest.get("encoding", {}).get("codec", "pco-1.0"))
        self.m_by_chr = {format_chrom(k): int(v) for k, v in self.manifest.get("m_by_chr", {}).items()}

    def chromosomes(self) -> list[str]:
        return sorted(self.m_by_chr.keys())

    def read_chr(self, chrom: int | str) -> np.ndarray:
        cc = format_chrom(chrom)
        if cc not in self.m_by_chr:
            raise GmoqStoreError(f"Chromosome {cc} not present in manifest m_by_chr")
        ext = ".ztau.zlib" if self.codec == "zlib-shuffle" else ".ztau.pco"
        pco_path = self.root / f"chr{cc}{ext}"
        return read_ztau_pco(pco_path, self.m_by_chr[cc], self.K, scale=self.scale, codec=self.codec)

    def loco_pc_weights(self, chrom: int | str, r: int = 2) -> np.ndarray:
        """Compute exact LOCO whitened genetic PCA projection weights (K, r) for chrom."""
        c_by_chr = self.manifest.get("C_trim_chr")
        if not c_by_chr:
            raise GmoqStoreError("manifest.json lacks C_trim_chr required for LOCO PCA")
        cc = format_chrom(chrom)
        c_sum = np.zeros((self.K, self.K), dtype=np.float64)
        n_sum = 0
        c_tot = np.zeros((self.K, self.K), dtype=np.float64)
        n_tot = 0
        for ch_key, entry in c_by_chr.items():
            nt = int(entry["n_trim"])
            cm = np.asarray(entry["C"], dtype=np.float64)
            c_tot += cm * nt
            n_tot += nt
            if format_chrom(ch_key) != cc:
                c_sum += cm * nt
                n_sum += nt
        if n_sum == 0:
            c_use = c_tot / max(n_tot, 1)
        else:
            c_use = c_sum / float(n_sum)

        _, ev_ref = np.linalg.eigh(c_tot / max(n_tot, 1))
        v_ref = ev_ref[:, ::-1][:, :r]
        _, ev_loco = np.linalg.eigh(c_use)
        v_loco = ev_loco[:, ::-1][:, :r]
        for j in range(r):
            if np.dot(v_loco[:, j], v_ref[:, j]) < 0:
                v_loco[:, j] *= -1.0

        sd0 = np.sqrt(np.maximum(np.diag(self.S0_cdf), 1e-15))
        r0 = self.S0_cdf / np.outer(sd0, sd0)
        ev0, ec0 = np.linalg.eigh(r0)
        keep = ev0 > 1e-6 * max(float(ev0[-1]), 1e-12)
        inv_sqrt = (ec0[:, keep] / np.sqrt(ev0[keep])) @ ec0[:, keep].T
        return inv_sqrt @ v_loco

    def project_loco_pcs(self, chrom: int | str, r: int = 2) -> np.ndarray:
        """Project chromosome Z_tau onto the top r LOCO whitened genetic PCs."""
        z_tau = self.read_chr(chrom).astype(np.float64)
        weights = self.loco_pc_weights(chrom, r=r)
        return (z_tau @ weights).astype(np.float32)

    def tchetgen_weights(
        self,
        chrom: int | str,
        indices: Optional[Sequence[int]] = None,
        *,
        orient_positive: bool = True,
    ) -> dict:
        """Recover exact dose-specific weights g_j(c_k) = cov(G_j_std, 1(Y > c_k))
        and Result 3 non-crossing diagnostics (Tchetgen Tchetgen, 2026).
        """
        z_tau = self.read_chr(chrom).astype(np.float64)
        if indices is not None:
            z_tau = z_tau[np.asarray(indices, dtype=int), :]
        sd_k = np.sqrt(np.maximum(self.p_exceed * (1.0 - self.p_exceed), 1e-12))
        da = np.zeros(self.K, dtype=np.float64)
        if self.K == 1:
            da[0] = 1.0
        else:
            da[0] = 0.5 * (self.c_grid[1] - self.c_grid[0])
            da[-1] = 0.5 * (self.c_grid[-1] - self.c_grid[-2])
            da[1:-1] = 0.5 * (self.c_grid[2:] - self.c_grid[:-2])
        g = (z_tau / np.sqrt(float(self.n_total))) * sd_k[None, :]
        if orient_positive:
            mean_eff = g @ da
            sgn = np.where(mean_eff >= 0.0, 1.0, -1.0)
            g = g * sgn[:, None]
            z_oriented = z_tau * sgn[:, None]
        else:
            z_oriented = z_tau
        min_z = np.min(z_oriented, axis=1)
        return {
            "c_grid": self.c_grid,
            "g": g,
            "min_z": min_z,
            "is_crossing_nominal": min_z < -1.96,
            "is_crossing_bonf": min_z < -abs(float(_norm_ppf(0.025 / max(self.K, 1)))),
        }


def _norm_ppf(p: float) -> float:
    from scipy.stats import norm
    return float(norm.ppf(p))


def open_store(store_dir: Path | str) -> GmoqStore:
    """Open an existing .gmoq v1.0 distributional summary-statistic bundle."""
    return GmoqStore(store_dir)


def convert_stage1_to_gmoq(
    stage1_path: Path | str,
    out_dir: Path | str,
    *,
    trait_id: str,
    n_total: int,
    c_grid: Sequence[float],
    p_exceed: Sequence[float],
    s0_cdf: np.ndarray,
    trait_class: str = "continuous",
    sign_convention: str = "value_increasing",
    units: str = "",
    spine_id: str = "custom",
    scale: float = DEFAULT_SCALE,
    compression_level: int = DEFAULT_COMPRESSION_LEVEL,
    codec: str = STORE_CODEC_AUTO,
) -> Path:
    """Convert a Stage 1 .stage1.tsv.gz or .stage1.pco table into a .gmoq v1.0 bundle."""
    resolved_codec = resolve_store_codec(codec)
    src = Path(stage1_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    # Support both .stage1.tsv.gz and lossless .stage1.pco archives
    tmp_tsv = None
    if src.suffix == ".pco":
        from . import archive as gmoq_archive
        tmp_fh = tempfile.NamedTemporaryFile(suffix=".tsv", delete=False)
        tmp_tsv = Path(tmp_fh.name)
        tmp_fh.close()
        gmoq_archive.unpack(src, tmp_tsv)
        opener = lambda p: open(p, "rt", encoding="utf-8")
        read_path = tmp_tsv
    elif src.suffix == ".gz":
        opener = lambda p: gzip.open(p, "rt", encoding="utf-8")
        read_path = src
    else:
        opener = lambda p: open(p, "rt", encoding="utf-8")
        read_path = src

    by_chr_z: dict[str, list[list[float]]] = {}
    by_chr_bp: dict[str, list[int]] = {}
    spine_hasher = hashlib.sha256()
    k_cols = len(c_grid)

    try:
        with opener(read_path) as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            z_cols = [i for i, col in enumerate(header) if col.startswith("z_tau_")]
            if len(z_cols) != k_cols:
                raise GmoqStoreError(
                    f"Found {len(z_cols)} z_tau_* columns in {src}, expected K={k_cols}"
                )
            i_chr = header.index("chr")
            i_bp = header.index("bp")
            i_ea = header.index("effect_allele")
            i_oa = header.index("other_allele")
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\r\n").split("\t")
                cc = format_chrom(parts[i_chr])
                bp = int(parts[i_bp])
                spine_hasher.update(f"{cc}:{bp}:{parts[i_oa]}:{parts[i_ea]}\n".encode("utf-8"))
                vals = [float(parts[j]) for j in z_cols]
                by_chr_z.setdefault(cc, []).append(vals)
                by_chr_bp.setdefault(cc, []).append(bp)
    finally:
        if tmp_tsv is not None and tmp_tsv.exists():
            tmp_tsv.unlink()

    m_by_chr: dict[str, int] = {}
    c_trim_chr: dict[str, dict] = {}
    any_overflow = False
    ext = ".ztau.pco" if resolved_codec == STORE_CODEC_PCODEC else ".ztau.zlib"
    manifest_codec = "pco-1.0" if resolved_codec == STORE_CODEC_PCODEC else "zlib-shuffle"
    for cc in sorted(by_chr_z.keys()):
        z_arr = np.asarray(by_chr_z[cc], dtype=np.float32)
        bp_arr = np.asarray(by_chr_bp[cc], dtype=np.int64)
        stats = write_ztau_pco(
            out / f"chr{cc}{ext}",
            z_arr,
            scale=scale,
            compression_level=compression_level,
            codec=resolved_codec,
        )
        any_overflow = any_overflow or stats["has_overflow"]
        m_by_chr[cc] = stats["m_rows"]
        c_trim_chr[cc] = compute_trimmed_cov(z_arr, s0_cdf, bp=bp_arr, chrom=cc)

    manifest = {
        "spec_version": SPEC_VERSION,
        "trait_id": trait_id,
        "trait_class": trait_class,
        "units": units,
        "sign_convention": sign_convention,
        "spine_id": spine_id,
        "spine_sha256": spine_hasher.hexdigest(),
        "n_total": int(n_total),
        "K": int(k_cols),
        "c_grid": [float(x) for x in c_grid],
        "p_exceed": [float(x) for x in p_exceed],
        "S0_cdf": np.asarray(s0_cdf, dtype=np.float64).tolist(),
        "m_by_chr": m_by_chr,
        "encoding": {
            "codec": manifest_codec,
            "compression_level": int(compression_level),
            "dtype": "int16",
            "scale": float(scale),
            "layout": "column_major_quantile_delta",
            "overflow_threshold": float(OVERFLOW_LIMIT) / float(scale),
            "has_overflow": bool(any_overflow),
        },
        "mhc_mask": {
            "masked_in_C_trim": True,
            "chr": 6,
            "start_bp": 25_000_000,
            "end_bp": 34_000_000,
        },
        "C_trim_chr": c_trim_chr,
    }
    write_manifest(out, manifest)
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="gmoq-store",
        description="Inspect or convert .gmoq v1.0 distributional summary-statistic stores.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_info = sub.add_parser("info", help="Print metadata and storage summary for a .gmoq store")
    p_info.add_argument("store_dir", help="Path to a .gmoq store directory")

    args = parser.parse_args(argv)
    if args.command == "info":
        st = open_store(args.store_dir)
        m = st.manifest
        total_m = sum(st.m_by_chr.values())
        print(f"trait_id:        {m['trait_id']}")
        print(f"spec_version:    {m['spec_version']}")
        print(f"trait_class:     {m['trait_class']} ({m['sign_convention']})")
        print(f"n_total:         {st.n_total:,}")
        print(f"K / variants:    K={st.K}, M={total_m:,} across {len(st.m_by_chr)} chr(s)")
        print(f"encoding:        {m['encoding']['codec']} {m['encoding']['layout']} scale={st.scale}")
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
