"""Parity tests for the optional pure-Python + Numba Stage 1 backend and BGEN decoder."""

import gzip
import os
import sqlite3
import struct
import zlib

import numpy as np
import pytest

numba = pytest.importorskip("numba")

from gmoq import core
from gmoq import cli as gmoq_cli
from gmoq.numba_backend import (
    NumbaPooledBinPlan,
    bgen_decode_block_numba,
    bgen_decode_file_block_numba,
    compute_pooled_binned_many_numba,
    compute_pooled_binned_numba,
)


def _make_synthetic_inputs(N=600, M=12, K=4, T=9, seed=123, include_intercept=True):
    rng = np.random.default_rng(seed)
    Y1 = rng.normal(0.0, 1.5, size=N)
    Y2 = 0.5 * Y1 + rng.normal(0.0, 1.0, size=N)
    if include_intercept:
        X = np.column_stack([np.ones(N), rng.normal(size=(N, K - 1))])
    else:
        X = rng.normal(size=(N, K))
    Q, _ = np.linalg.qr(X)
    taus = np.linspace(0.1, 0.9, T)
    G = rng.binomial(2, 0.3, size=(N, M)).astype(np.float64)
    # Add fractional dosages and missing values
    G[:, 0] = rng.uniform(0.0, 2.0, size=N)
    G[rng.random((N, M)) < 0.02] = np.nan
    # Make last column monomorphic to test filtering
    G[:, -1] = 0.0
    return Y1, Y2, Q, taus, G


@pytest.mark.skipif(not core.HAVE_CPP, reason="C++ reference extension not compiled")
@pytest.mark.parametrize("include_intercept", [True, False])
@pytest.mark.parametrize("K", [1, 5])
def test_numba_pooled_bin_parity_with_cpp(include_intercept, K):
    Y1, Y2, Q, taus, G = _make_synthetic_inputs(
        N=500, M=10, K=K, T=11, seed=42 + K + int(include_intercept),
        include_intercept=include_intercept,
    )
    q1, f1 = core.compute_rif_nuisance(Y1, taus)
    q2, f2 = core.compute_rif_nuisance(Y2, taus)

    # C++ reference
    prev = core.get_compute_backend()
    try:
        core.set_compute_backend("cpp")
        cpp_plan1 = core.make_pooled_bin_plan(Y1, taus, Q, q_tau=q1, fhat=f1, n_threads=2)
        cpp_plan2 = core.make_pooled_bin_plan(Y2, taus, Q, q_tau=q2, fhat=f2, n_threads=2, share=cpp_plan1)
        cpp_b1, cpp_d1 = core.compute_pooled_binned(G, cpp_plan1, n_threads=2)
        cpp_many = core._compute_pooled_many(G, [cpp_plan1, cpp_plan2], 2, None, False)

        # Numba backend
        nb_plan1 = NumbaPooledBinPlan(Y1, taus, q1, f1, Q, n_threads=2)
        nb_plan2 = NumbaPooledBinPlan(Y2, taus, q2, f2, Q, n_threads=2, share=nb_plan1)
        nb_b1, nb_d1 = compute_pooled_binned_numba(G, nb_plan1, n_threads=2)
        nb_many = compute_pooled_binned_many_numba(G, [nb_plan1, nb_plan2], n_threads=2)
    finally:
        core.set_compute_backend(prev)

    np.testing.assert_allclose(nb_plan1.sigma0(), cpp_plan1.sigma0(), rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose(nb_plan2.sigma0(), cpp_plan2.sigma0(), rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose(nb_b1, cpp_b1, rtol=1e-11, atol=1e-12, equal_nan=True)
    np.testing.assert_allclose(nb_d1, cpp_d1, rtol=1e-11, atol=1e-12, equal_nan=True)

    for (nb_b, nb_d), (cpp_b, cpp_d) in zip(nb_many, cpp_many):
        np.testing.assert_allclose(nb_b, cpp_b, rtol=1e-11, atol=1e-12, equal_nan=True)
        np.testing.assert_allclose(nb_d, cpp_d, rtol=1e-11, atol=1e-12, equal_nan=True)


@pytest.mark.skipif(not core.HAVE_CPP, reason="C++ reference extension not compiled")
def test_numba_pooled_bin_rowmap_and_pgen_raw():
    Y1, _, Q, taus, G_full = _make_synthetic_inputs(N=400, M=8, K=4, T=7, seed=99)
    # Build a superset G with extra rows and permuted rowmap
    rng = np.random.default_rng(7)
    G_sup = np.vstack([G_full, rng.binomial(2, 0.25, size=(100, G_full.shape[1])).astype(np.float64)])
    rowmap = rng.permutation(G_sup.shape[0])[:400].astype(np.int64)

    # PGEN raw sentinel (-9.0 for missing)
    G_pgen = np.where(np.isnan(G_sup), -9.0, G_sup)

    q1, f1 = core.compute_rif_nuisance(Y1, taus)
    prev = core.get_compute_backend()
    try:
        core.set_compute_backend("cpp")
        cpp_plan = core.make_pooled_bin_plan(Y1, taus, Q, q_tau=q1, fhat=f1, n_threads=1)
        cpp_b, cpp_d = core.compute_pooled_binned(G_pgen, cpp_plan, rowmap=rowmap, pgen_raw=True)

        core.set_compute_backend("numba")
        nb_plan = core.make_pooled_bin_plan(Y1, taus, Q, q_tau=q1, fhat=f1, n_threads=1)
        assert isinstance(nb_plan, NumbaPooledBinPlan)
        nb_b, nb_d = core.compute_pooled_binned(G_pgen, nb_plan, rowmap=rowmap, pgen_raw=True)
    finally:
        core.set_compute_backend(prev)

    np.testing.assert_allclose(nb_b, cpp_b, rtol=1e-11, atol=1e-12, equal_nan=True)
    np.testing.assert_allclose(nb_d, cpp_d, rtol=1e-11, atol=1e-12, equal_nan=True)


def _write_minimal_bgen_v12(path, n_samples, records_spec, compression=1):
    """Write a valid layout-2 BGEN + .bgi with embedded sample IDs.

    records_spec: list of (rsid, chrom, bp, a0, a1, bits, phased, probs, missing_mask)
      where probs has shape (n_samples, 2) with integer values in [0, 2^bits - 1].
    """
    samples = [f"S{i:04d}" for i in range(n_samples)]
    # Header
    header_len = 20
    flags = (compression & 0x3) | (2 << 2) | (1 << 31)  # layout 2 + sample IDs
    sb_body = bytearray()
    for s in samples:
        b = s.encode("utf-8")
        sb_body += struct.pack("<H", len(b)) + b
    sb_len = 8 + len(sb_body)
    offset = header_len + sb_len

    header = struct.pack(
        "<IIII4sI", offset, header_len, len(records_spec), n_samples, b"bgen", flags
    )
    sample_block = struct.pack("<II", sb_len, n_samples) + bytes(sb_body)

    bgi_rows = []
    with open(path, "wb") as fh:
        fh.write(header)
        fh.write(sample_block)
        for rsid, chrom, bp, a0, a1, bits, phased, probs, missing in records_spec:
            start_pos = fh.tell()
            vid_b = rsid.encode("utf-8")
            rsid_b = rsid.encode("utf-8")
            chr_b = chrom.encode("utf-8")
            a0_b = a0.encode("utf-8")
            a1_b = a1.encode("utf-8")

            # Pack probabilities
            ploidy = bytearray([2 | (0x80 if m else 0) for m in missing])
            total_bits = 2 * n_samples * bits
            prob_bytes = bytearray((total_bits + 7) // 8)
            bit_cursor = 0
            for i in range(n_samples):
                for v in (int(probs[i, 0]), int(probs[i, 1])):
                    for b in range(bits):
                        if (v >> b) & 1:
                            byte_i = bit_cursor >> 3
                            prob_bytes[byte_i] |= 1 << (bit_cursor & 7)
                        bit_cursor += 1

            payload = (
                struct.pack("<IHBB", n_samples, 2, 2, 2)
                + bytes(ploidy)
                + bytes([1 if phased else 0, bits])
                + bytes(prob_bytes)
            )
            if compression == 0:
                comp_block = payload
            elif compression == 1:
                comp_block = struct.pack("<I", len(payload)) + zlib.compress(payload)
            else:
                raise ValueError(compression)

            rec = (
                struct.pack("<H", len(vid_b)) + vid_b
                + struct.pack("<H", len(rsid_b)) + rsid_b
                + struct.pack("<H", len(chr_b)) + chr_b
                + struct.pack("<IH", bp, 2)
                + struct.pack("<I", len(a0_b)) + a0_b
                + struct.pack("<I", len(a1_b)) + a1_b
                + struct.pack("<I", len(comp_block)) + comp_block
            )
            fh.write(rec)
            bgi_rows.append((chrom, bp, rsid, 2, a0, a1, start_pos, len(rec)))

    con = sqlite3.connect(f"{path}.bgi")
    try:
        con.execute(
            "CREATE TABLE Variant ("
            "chromosome TEXT, position INTEGER, rsid TEXT, "
            "number_of_alleles INTEGER, allele1 TEXT, allele2 TEXT, "
            "file_start_position INTEGER, size_in_bytes INTEGER)"
        )
        con.executemany("INSERT INTO Variant VALUES (?,?,?,?,?,?,?,?)", bgi_rows)
        con.commit()
    finally:
        con.close()
    return samples, bgi_rows


@pytest.mark.skipif(not core.HAVE_CPP, reason="C++ reference extension not compiled")
def test_numba_bgen_decoder_parity_with_cpp(tmp_path):
    rng = np.random.default_rng(2026)
    n_samples = 220
    specs = []
    for idx, (bits, phased) in enumerate([(8, False), (8, True), (16, False), (10, False)]):
        maxv = (1 << bits) - 1
        p0 = rng.integers(0, maxv // 2 + 1, size=n_samples)
        p1 = rng.integers(0, maxv - p0 + 1, size=n_samples) if not phased else rng.integers(0, maxv + 1, size=n_samples)
        missing = rng.random(n_samples) < 0.03
        specs.append((f"rs{idx+1}", "22", 10000 + idx * 100, "A", "G", bits, phased,
                      np.column_stack([p0, p1]), missing))

    bgen_path = str(tmp_path / "test.bgen")
    _, bgi_rows = _write_minimal_bgen_v12(bgen_path, n_samples, specs, compression=1)

    offsets = np.array([r[6] for r in bgi_rows], dtype=np.int64)
    sizes = np.array([r[7] for r in bgi_rows], dtype=np.int64)
    sample_idx = np.array([0, 5, 17, 100, 219, 3, 42], dtype=np.int64)

    out_cpp = np.empty((len(sample_idx), len(bgi_rows)), dtype=np.float64, order="F")
    out_nb = np.empty_like(out_cpp)
    out_blk = np.empty_like(out_cpp)

    fd = os.open(bgen_path, os.O_RDONLY)
    try:
        meta_cpp = core.cpp_ext.bgen_decode_file_block(
            fd, offsets, sizes, sample_idx, out_cpp, 1, n_samples, 1
        )
        meta_nb = bgen_decode_file_block_numba(
            fd, offsets, sizes, sample_idx, out_nb, 1, n_samples, 1
        )
        raw_list = [os.pread(fd, int(sz), int(off)) for off, sz in zip(offsets, sizes)]
        meta_blk = bgen_decode_block_numba(raw_list, sample_idx, out_blk, 1, n_samples, 1)
    finally:
        os.close(fd)

    assert meta_nb == meta_cpp
    assert meta_blk == meta_cpp
    np.testing.assert_allclose(out_nb, out_cpp, rtol=0.0, atol=1e-15, equal_nan=True)
    np.testing.assert_allclose(out_blk, out_cpp, rtol=0.0, atol=1e-15, equal_nan=True)


@pytest.mark.skipif(not core.HAVE_CPP, reason="C++ reference extension not compiled")
def test_cli_pooled_numba_matches_cpp(tmp_path):
    rng = np.random.default_rng(77)
    n_samples = 240
    specs = []
    for idx in range(5):
        p0 = rng.integers(0, 128, size=n_samples)
        p1 = rng.integers(0, 255 - p0 + 1, size=n_samples)
        missing = rng.random(n_samples) < 0.01
        specs.append((f"rs{idx+1}", "22", 20000 + idx * 50, "C", "T", 8, False,
                      np.column_stack([p0, p1]), missing))

    bgen_path = str(tmp_path / "cli.bgen")
    samples, _ = _write_minimal_bgen_v12(bgen_path, n_samples, specs, compression=1)

    pheno_path = tmp_path / "pheno.txt"
    covar_path = tmp_path / "covar.txt"
    y1 = rng.normal(10.0, 2.0, size=n_samples)
    y2 = rng.normal(5.0, 1.0, size=n_samples)
    c1 = rng.normal(0.0, 1.0, size=n_samples)
    with open(pheno_path, "w") as fh:
        fh.write("FID\tIID\ty1\ty2\n")
        for s, a, b in zip(samples, y1, y2):
            fh.write(f"{s}\t{s}\t{a:.6f}\t{b:.6f}\n")
    with open(covar_path, "w") as fh:
        fh.write("FID\tIID\tc1\n")
        for s, c in zip(samples, c1):
            fh.write(f"{s}\t{s}\t{c:.6f}\n")

    out_cpp = str(tmp_path / "cpp_out")
    out_nb = str(tmp_path / "nb_out")
    common = [
        "--bgen", bgen_path,
        "--pheno", str(pheno_path),
        "--pheno-cols", "y1,y2",
        "--covar", str(covar_path),
        "--cov-mode", "pooled-only",
        "--blocks", "20",
        "--taus", "0.2,0.5,0.8",
        "--fast-inputs",
        "--threads", "1",
    ]
    prev = core.get_compute_backend()
    try:
        gmoq_cli.main(common + ["--backend", "cpp", "--bgen-decoder", "native", "--out", out_cpp])
        gmoq_cli.main(common + ["--backend", "numba", "--bgen-decoder", "numba", "--out", out_nb])
    finally:
        core.set_compute_backend(prev)

    for trait in ("y1", "y2"):
        with gzip.open(f"{out_cpp}.{trait}.stage1.tsv.gz", "rt") as f1, \
             gzip.open(f"{out_nb}.{trait}.stage1.tsv.gz", "rt") as f2:
            lines1 = f1.readlines()
            lines2 = f2.readlines()
        assert lines1[0] == lines2[0]
        assert len(lines1) == len(lines2) == 6
        for l1, l2 in zip(lines1[1:], lines2[1:]):
            p1, p2 = l1.strip().split("\t"), l2.strip().split("\t")
            assert p1[:5] == p2[:5]
            np.testing.assert_allclose(
                [float(x) for x in p1[5:]], [float(x) for x in p2[5:]],
                rtol=1e-6, atol=1e-6, equal_nan=True,
            )


def test_gmoq_store_zlib_shuffle_roundtrip_and_parity(tmp_path):
    from gmoq.store import open_store, read_ztau_pco, write_manifest, write_ztau_pco

    rng = np.random.default_rng(1234)
    M, K = 500, 15
    Z = rng.normal(0.0, 2.0, size=(M, K)).astype(np.float32)
    Z[0, 3] = 350.25  # force overflow patch (.exc.npz)

    z_path = tmp_path / "chr22.ztau.zlib"
    stats_z = write_ztau_pco(z_path, Z, codec="zlib")
    assert stats_z["codec"] == "zlib-shuffle"
    assert stats_z["has_overflow"] is True
    dec_z = read_ztau_pco(z_path, M, K, codec="zlib")
    np.testing.assert_allclose(dec_z, Z, atol=0.006)
    assert dec_z[0, 3] == np.float32(350.25)

    # Verify GmoqStore reads zlib-shuffle transparently
    taus = np.linspace(0.1, 0.9, K)
    write_manifest(tmp_path, {
        "spec_version": "1.0.0",
        "trait_id": "test_trait",
        "trait_class": "continuous",
        "sign_convention": "value_increasing",
        "n_total": 10000,
        "K": K,
        "c_grid": taus.tolist(),
        "p_exceed": (1.0 - taus).tolist(),
        "S0_cdf": np.eye(K).tolist(),
        "m_by_chr": {"22": M},
        "encoding": {"codec": "zlib-shuffle", "scale": 100.0},
    })
    store = open_store(tmp_path)
    np.testing.assert_array_equal(store.read_chr("22"), dec_z)

    # If pcodec is installed, verify bit-identical decoded output
    try:
        p_path = tmp_path / "chr22.ztau.pco"
        write_ztau_pco(p_path, Z, codec="pcodec")
        dec_p = read_ztau_pco(p_path, M, K, codec="pcodec")
        np.testing.assert_array_equal(dec_z, dec_p)
    except ImportError:
        pass
