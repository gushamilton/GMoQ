"""Regression test for native zstd BGEN layout-2 decoding."""

import struct
import zlib

import numpy as np
import pytest

from gmoq import _stage1_cpp as cpp


def _make_layout2_record(payload: bytes, comp_code: int) -> bytes:
    hdr = (
        struct.pack("<H", 3) + b"v01"
        + struct.pack("<H", 5) + b"rs123"
        + struct.pack("<H", 2) + b"01"
        + struct.pack("<IH", 1000, 2)
        + struct.pack("<I", 1) + b"A"
        + struct.pack("<I", 1) + b"G"
    )
    if comp_code == 1:
        comp = zlib.compress(payload)
        block = struct.pack("<I", len(payload)) + comp
    elif comp_code == 2:
        zstd = pytest.importorskip("zstandard")
        comp = zstd.ZstdCompressor(level=3).compress(payload)
        block = struct.pack("<I", len(payload)) + comp
    else:
        block = payload
    return hdr + struct.pack("<I", len(block)) + block


def test_bgen_decode_zstd_matches_zlib():
    if not cpp.bgen_built_with_zstd():
        pytest.skip("Extension built without libzstd")

    rng = np.random.default_rng(42)
    n_samples = 500
    p0 = rng.integers(0, 256, size=n_samples, dtype=np.uint8)
    p1 = np.minimum(rng.integers(0, 256, size=n_samples, dtype=np.uint8), 255 - p0)
    ploidy = np.full(n_samples, 2, dtype=np.uint8)
    ploidy[17] = 0x82  # missing sample flag

    probs = np.empty(2 * n_samples, dtype=np.uint8)
    probs[0::2] = p0
    probs[1::2] = p1
    payload = (
        struct.pack("<IHBB", n_samples, 2, 2, 2)
        + ploidy.tobytes()
        + struct.pack("<BB", 0, 8)
        + probs.tobytes()
    )

    idx = np.arange(n_samples, dtype=np.int64)
    out_zlib = np.empty((n_samples, 1), dtype=np.float64, order="F")
    out_zstd = np.empty((n_samples, 1), dtype=np.float64, order="F")

    m_zlib = cpp.bgen_decode_block([_make_layout2_record(payload, 1)], idx, out_zlib, 1, n_samples, 1)
    m_zstd = cpp.bgen_decode_block([_make_layout2_record(payload, 2)], idx, out_zstd, 2, n_samples, 1)

    assert m_zlib[0][0] == 0
    assert m_zstd[0][0] == 0
    assert np.isnan(out_zstd[17, 0])
    assert np.array_equal(out_zlib, out_zstd, equal_nan=True)
