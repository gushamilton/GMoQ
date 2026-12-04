"""Unit tests for the .gmoq v1.0 distributional summary-statistic store."""

from __future__ import annotations

import gzip
import json
import numpy as np
import pytest

from gmoq import store


@pytest.fixture
def codec():
    pytest.importorskip("pcodec")


def test_ztau_pco_roundtrip_and_overflow(tmp_path, codec):
    rng = np.random.default_rng(42)
    m_rows, k_cols = 2000, 25
    # Realistic correlated quantile Z-scores plus extreme overflow entries (> 320)
    base = rng.normal(0.0, 1.0, size=(m_rows, 1))
    noise = rng.normal(0.0, 0.35, size=(m_rows, k_cols))
    z = (base + np.cumsum(noise, axis=1) * 0.25).astype(np.float32)
    z[10, 5] = 412.75
    z[99, 24] = -510.25

    pco_path = tmp_path / "chr01.ztau.pco"
    stats = store.write_ztau_pco(pco_path, z, scale=100.0)
    assert stats["m_rows"] == m_rows
    assert stats["k_cols"] == k_cols
    assert stats["has_overflow"] is True
    assert stats["n_overflow"] >= 2
    assert (tmp_path / "chr01.ztau.exc.npz").exists()

    z_dec = store.read_ztau_pco(pco_path, m_rows, k_cols, scale=100.0)
    assert z_dec.shape == (m_rows, k_cols)
    # Normal entries accurate to 0.005 Z; overflow entries exact float32
    assert np.max(np.abs(z_dec - z)) <= 0.0055
    assert np.isclose(z_dec[10, 5], 412.75, atol=1e-4)
    assert np.isclose(z_dec[99, 24], -510.25, atol=1e-4)


def test_ztau_pco_no_overflow_omits_exc(tmp_path, codec):
    rng = np.random.default_rng(7)
    z = rng.normal(0.0, 1.5, size=(500, 10)).astype(np.float32)
    pco_path = tmp_path / "chr22.ztau.pco"
    stats = store.write_ztau_pco(pco_path, z)
    assert stats["has_overflow"] is False
    assert not (tmp_path / "chr22.ztau.exc.npz").exists()
    z_dec = store.read_ztau_pco(pco_path, 500, 10)
    assert np.max(np.abs(z_dec - z)) <= 0.0055


def test_convert_stage1_loco_pcs_and_tchetgen_weights(tmp_path, codec):
    rng = np.random.default_rng(123)
    k_cols = 5
    taus = [0.1, 0.3, 0.5, 0.7, 0.9]
    c_grid = [2.0, 3.0, 3.5, 4.0, 5.0]
    p_exceed = [0.9, 0.7, 0.5, 0.3, 0.1]

    # Build exact correlation matrix for 5 threshold indicators
    s0 = np.zeros((k_cols, k_cols), dtype=np.float64)
    for i in range(k_cols):
        for j in range(k_cols):
            pi, pj = p_exceed[i], p_exceed[j]
            s0[i, j] = (min(pi, pj) - pi * pj) / np.sqrt(pi * (1 - pi) * pj * (1 - pj))

    # Synthetic 2-chromosome Stage 1 .tsv.gz with a strong PC1 + dispersive (crossing) variant
    tsv_gz = tmp_path / "syn.stage1.tsv.gz"
    header = ["snp_id", "chr", "bp", "effect_allele", "other_allele"] + [f"z_tau_{t:.3f}" for t in taus] + ["d_resid"]
    with gzip.open(tsv_gz, "wt", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for chrom in (1, 2):
            for i in range(60):
                if chrom == 1 and i == 0:
                    # Purely dispersive / crossing SNP: negative at low quantiles, positive at high
                    vals = [-4.0, -2.5, 0.0, 2.5, 5.0]
                else:
                    sig = rng.normal(0.0, 1.5)
                    vals = [sig + rng.normal(0.0, 0.3) for _ in range(k_cols)]
                row = [f"rs{chrom}_{i}", str(chrom), str(1000 + i * 100), "A", "G"] + [f"{v:.3f}" for v in vals] + ["100.0"]
                fh.write("\t".join(row) + "\n")

    out_store = tmp_path / "syn.gmoq"
    store.convert_stage1_to_gmoq(
        tsv_gz,
        out_store,
        trait_id="syn_trait",
        n_total=100000,
        c_grid=c_grid,
        p_exceed=p_exceed,
        s0_cdf=s0,
        trait_class="continuous",
        units="mmol/L",
    )

    st = store.open_store(out_store)
    assert st.chromosomes() == ["01", "02"]
    assert st.K == k_cols
    assert st.n_total == 100000

    # LOCO PC projection
    pcs = st.project_loco_pcs("01", r=2)
    assert pcs.shape == (60, 2)
    assert np.all(np.isfinite(pcs))

    # Tchetgen Tchetgen dose-specific weights & non-crossing flag
    tw = st.tchetgen_weights("01", indices=[0, 1])
    assert tw["g"].shape == (2, k_cols)
    assert bool(tw["is_crossing_nominal"][0]) is True
    assert bool(tw["is_crossing_bonf"][0]) is True

    # CLI info command
    assert store.main(["info", str(out_store)]) == 0
