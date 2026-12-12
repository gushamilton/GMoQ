"""Tests for experimental Direct CDF exceedance Stage 1 (--mode cdf / --thresholds).

Verifies:
- Exact finite-sample RIF <-> CDF algebraic identities (positive sign, Sigma_0 scaling,
  and exact whitened / pooled-GLS T^2 invariance).
- Agreement across all Stage 1 kernels (pooled-only O(N) bin-prefix, fast jackknife
  block kernel, and exact panel kernel).
- Strict monotone transformation invariance: 1(T(Y) > T(c)) == 1(Y > c).
- Explicit --thresholds on a left-censored (LOD point-mass) phenotype.
- CLI validation guards, Sigma_0 metadata/fingerprint isolation, and --gmoq-store export.
"""

import csv
import gzip
import json

import numpy as np
import pytest

from gmoq import cli, core, pooled_cov
from gmoq.store import open_store

N = 600
TAUS = np.array([0.1, 0.25, 0.5, 0.75, 0.9])
TAU_ARG = ",".join(f"{t:g}" for t in TAUS)
RSIDS = [f"rs{j}" for j in range(1, 5)]


def _probs(dosage_allele1):
    p = np.zeros((len(dosage_allele1), 3))
    p[np.arange(len(dosage_allele1)), (2 - dosage_allele1).astype(int)] = 1.0
    return p


@pytest.fixture(scope="module")
def cdf_data(tmp_path_factory):
    from bgen import BgenWriter

    d = tmp_path_factory.mktemp("cdf_stage1")
    rng = np.random.default_rng(202612)
    samples = [f"S{i:04d}" for i in range(N)]
    G = np.column_stack([rng.binomial(2, p, N) for p in (0.15, 0.25, 0.35, 0.45)])
    C = rng.normal(size=(N, 2))
    y = (1.0 + 0.35 * G[:, 0] + 0.4 * C[:, 0] - 0.25 * C[:, 1]
         + rng.standard_normal(N) * np.sqrt(1.0 + 0.5 * G[:, 1]))
    y_exp = np.exp(0.25 * y)
    # Left-censored phenotype with a ~35% point mass at LOD = 0.0
    y_lod = np.maximum(0.0, y - 0.6)

    bgen = d / "geno.bgen"
    with BgenWriter(str(bgen), n_samples=N, samples=samples, compression="zlib") as w:
        for j, rsid in enumerate(RSIDS):
            w.add_variant(
                varid=f"v{j}", rsid=rsid, chrom="22", pos=1000 * (j + 1),
                alleles=["A", "G"], genotypes=_probs(G[:, j]), bit_depth=8,
            )

    pheno = d / "pheno.txt"
    with open(pheno, "w") as fh:
        fh.write("FID IID Y Y_EXP Y_LOD\n")
        for s, yi, ye, yl in zip(samples, y, y_exp, y_lod):
            fh.write(f"{s} {s} {yi:.17g} {ye:.17g} {yl:.17g}\n")

    covar = d / "covar.txt"
    with open(covar, "w") as fh:
        fh.write("FID IID C1 C2\n")
        for s, (c1, c2) in zip(samples, C):
            fh.write(f"{s} {s} {c1:.17g} {c2:.17g}\n")

    return {
        "bgen": str(bgen),
        "pheno": str(pheno),
        "covar": str(covar),
        "G": G,
        "C": C,
        "y": y,
        "y_exp": y_exp,
        "y_lod": y_lod,
    }


def _read_tsv(path):
    with gzip.open(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_cdf_vs_rif_exact_finite_sample_identities(cdf_data, tmp_path):
    """beta_CDF = fhat * beta_RIF, Sigma0_CDF = F Sigma0_RIF F, and whitened T^2 matches."""
    out_rif = tmp_path / "rif"
    out_cdf = tmp_path / "cdf"

    base_args = [
        "--bgen", cdf_data["bgen"],
        "--pheno", cdf_data["pheno"],
        "--pheno-col", "Y",
        "--covar", cdf_data["covar"],
        "--taus", TAU_ARG,
        "--blocks", "20",
        "--seed", "42",
        "--no-seek-variants",
        "--no-pipeline",
    ]
    cli.main(base_args + ["--out", str(out_rif)])
    cli.main(base_args + ["--mode", "cdf", "--out", str(out_cdf)])

    rows_rif = _read_tsv(f"{out_rif}.stage1.tsv.gz")
    rows_cdf = _read_tsv(f"{out_cdf}.stage1.tsv.gz")
    assert len(rows_rif) == len(RSIDS)
    assert len(rows_cdf) == len(RSIDS)

    _, fhat = core.compute_rif_nuisance(cdf_data["y"], TAUS)
    meta_rif, s0_rif_map = pooled_cov.read_sigma0(str(out_rif))
    meta_cdf, s0_cdf_map = pooled_cov.read_sigma0(str(out_cdf))
    s0_rif = s0_rif_map["ALL"]
    s0_cdf = s0_cdf_map["ALL"]

    # Sigma_0 identity: Sigma0_CDF = F_KDE @ Sigma0_RIF @ F_KDE
    F = np.diag(fhat)
    np.testing.assert_allclose(s0_cdf, F @ s0_rif @ F, rtol=1e-12, atol=1e-13)

    # Per-SNP beta identity (same positive sign!) and exact whitened T^2 invariance
    s0_rif_inv = np.linalg.inv(s0_rif)
    s0_cdf_inv = np.linalg.inv(s0_cdf)
    for rr, rc in zip(rows_rif, rows_cdf):
        b_rif = np.array([float(rr[f"beta_tau_{t:.3f}"]) for t in TAUS])
        b_cdf = np.array([float(rc[f"beta_tau_{t:.3f}"]) for t in TAUS])
        d_rif = float(rr["d_resid"])
        d_cdf = float(rc["d_resid"])
        np.testing.assert_allclose(d_cdf, d_rif, rtol=1e-14)
        # Stage 1 TSV formats beta_tau_* to 5 decimals; verify exact match to TSV precision.
        np.testing.assert_allclose(b_cdf, fhat * b_rif, rtol=1e-3, atol=2e-5)

        t2_rif = d_rif * float(b_rif @ s0_rif_inv @ b_rif)
        t2_cdf = d_cdf * float(b_cdf @ s0_cdf_inv @ b_cdf)
        np.testing.assert_allclose(t2_cdf, t2_rif, rtol=2e-3, atol=1e-3)

    # Metadata and fingerprint isolation
    assert "response_mode" not in meta_rif
    assert meta_cdf["response_mode"] == "cdf"
    assert meta_cdf["density_method"] is None
    assert meta_rif["fingerprint"] != meta_cdf["fingerprint"]

    with open(f"{out_rif}.cov.meta.json") as fh:
        cov_meta_rif = json.load(fh)
    with pytest.raises(ValueError, match="Sigma_0 does not match"):
        pooled_cov.check_fingerprint(meta_cdf, cov_meta_rif)


def test_cdf_kernel_agreement(cdf_data, tmp_path):
    """pooled-only O(N) bin plan, fast block kernel, and exact kernel agree in CDF mode."""
    out_fast = tmp_path / "cdf_fast"
    out_exact = tmp_path / "cdf_exact"
    out_pooled = tmp_path / "cdf_pooled"

    common = [
        "--bgen", cdf_data["bgen"],
        "--pheno", cdf_data["pheno"],
        "--pheno-col", "Y",
        "--covar", cdf_data["covar"],
        "--taus", TAU_ARG,
        "--blocks", "20",
        "--seed", "42",
        "--mode", "cdf",
        "--no-seek-variants",
        "--no-pipeline",
    ]
    cli.main(common + ["--out", str(out_fast)])
    cli.main(common + ["--exact-kernel", "--out", str(out_exact)])
    cli.main(common + ["--cov-mode", "pooled-only", "--out", str(out_pooled)])

    rows_fast = _read_tsv(f"{out_fast}.stage1.tsv.gz")
    rows_exact = _read_tsv(f"{out_exact}.stage1.tsv.gz")
    rows_pooled = _read_tsv(f"{out_pooled}.stage1.tsv.gz")
    _, s0_fast = pooled_cov.read_sigma0(str(out_fast))
    _, s0_exact = pooled_cov.read_sigma0(str(out_exact))
    _, s0_pooled = pooled_cov.read_sigma0(str(out_pooled))

    np.testing.assert_allclose(s0_fast["ALL"], s0_exact["ALL"], rtol=1e-13, atol=1e-14)
    np.testing.assert_allclose(s0_pooled["ALL"], s0_exact["ALL"], rtol=1e-13, atol=1e-14)
    sd_pooled = np.sqrt(np.diag(s0_pooled["ALL"]))

    for rf, re, rp in zip(rows_fast, rows_exact, rows_pooled):
        bf = np.array([float(rf[f"beta_tau_{t:.3f}"]) for t in TAUS])
        be = np.array([float(re[f"beta_tau_{t:.3f}"]) for t in TAUS])
        zp = np.array([float(rp[f"z_tau_{t:.3f}"]) for t in TAUS])
        dp = float(rp["d_resid"])
        bp = zp * (sd_pooled / np.sqrt(dp))
        np.testing.assert_allclose(bf, be, rtol=1e-12, atol=1e-13)
        # pooled-only writes z_tau_* rounded in the TSV; recover beta to TSV precision.
        np.testing.assert_allclose(bp, be, rtol=1e-3, atol=5e-5)


def test_cdf_strict_monotone_scale_invariance(cdf_data, tmp_path):
    """Direct CDF Stage 1 is strictly invariant under Y -> exp(0.25 * Y)."""
    out_raw = tmp_path / "cdf_raw"
    out_exp = tmp_path / "cdf_exp"

    common = [
        "--bgen", cdf_data["bgen"],
        "--pheno", cdf_data["pheno"],
        "--covar", cdf_data["covar"],
        "--taus", TAU_ARG,
        "--blocks", "20",
        "--seed", "42",
        "--mode", "cdf",
        "--no-seek-variants",
        "--no-pipeline",
    ]
    cli.main(common + ["--pheno-col", "Y", "--out", str(out_raw)])
    cli.main(common + ["--pheno-col", "Y_EXP", "--out", str(out_exp)])

    rows_raw = _read_tsv(f"{out_raw}.stage1.tsv.gz")
    rows_exp = _read_tsv(f"{out_exp}.stage1.tsv.gz")
    _, s0_raw = pooled_cov.read_sigma0(str(out_raw))
    _, s0_exp = pooled_cov.read_sigma0(str(out_exp))

    np.testing.assert_allclose(s0_exp["ALL"], s0_raw["ALL"], rtol=1e-13, atol=1e-14)
    for rr, re in zip(rows_raw, rows_exp):
        br = np.array([float(rr[f"beta_tau_{t:.3f}"]) for t in TAUS])
        be = np.array([float(re[f"beta_tau_{t:.3f}"]) for t in TAUS])
        np.testing.assert_allclose(be, br, rtol=1e-13, atol=1e-14)


def test_cdf_explicit_thresholds_lod_and_gmoq_store(cdf_data, tmp_path):
    """Explicit --thresholds handles LOD point masses natively and exports a valid .gmoq store."""
    thresholds = np.array([0.0, 0.5, 1.0, 1.5])
    out_lod = tmp_path / "cdf_lod"

    cli.main([
        "--bgen", cdf_data["bgen"],
        "--pheno", cdf_data["pheno"],
        "--pheno-col", "Y_LOD",
        "--covar", cdf_data["covar"],
        "--mode", "cdf",
        "--thresholds", ",".join(f"{c:g}" for c in thresholds),
        "--cov-mode", "pooled-only",
        "--gmoq-store",
        "--blocks", "20",
        "--no-seek-variants",
        "--no-pipeline",
        "--out", str(out_lod),
    ])

    meta, s0_map = pooled_cov.read_sigma0(str(out_lod))
    assert meta["response_mode"] == "cdf"
    assert meta["density_method"] is None
    np.testing.assert_allclose(meta["thresholds"], thresholds)

    # Check exact OLS slope at the LOD wall c_1 = 0.0: 1(Y_LOD > 0) ~ G + X
    X = np.column_stack([np.ones(N), cdf_data["C"]])
    Q, _ = np.linalg.qr(X)
    S = (cdf_data["y_lod"][:, None] > thresholds[None, :]).astype(float)
    S_resid = S - Q @ (Q.T @ S)
    expected_s0 = (S_resid.T @ S_resid) / float(N)
    np.testing.assert_allclose(s0_map["ALL"], expected_s0, rtol=1e-12, atol=1e-13)

    rows = _read_tsv(f"{out_lod}.stage1.tsv.gz")
    tau_cols = [f"z_tau_{t:.3f}" for t in meta["taus"]]
    sd0 = np.sqrt(np.diag(s0_map["ALL"]))
    for j, row in enumerate(rows):
        g = cdf_data["G"][:, j].astype(float)
        g_resid = g - Q @ (Q.T @ g)
        d_expected = float(np.sum(g_resid ** 2))
        b_expected = (g_resid @ S_resid) / d_expected
        z_obs = np.array([float(row[c]) for c in tau_cols])
        b_obs = z_obs * (sd0 / np.sqrt(float(row["d_resid"])))
        np.testing.assert_allclose(b_obs, b_expected, rtol=1e-3, atol=5e-5)

    # Verify .gmoq v1.0 store round-trip
    st = open_store(f"{out_lod}.gmoq")
    assert st.K == len(thresholds)
    assert st.n_total == N
    np.testing.assert_allclose(st.c_grid, thresholds)
    np.testing.assert_allclose(st.p_exceed, np.mean(S, axis=0))
    np.testing.assert_allclose(st.S0_cdf, expected_s0, rtol=1e-12, atol=1e-13)


def test_cdf_cli_validation_guards(cdf_data, tmp_path):
    """CLI rejects invalid combinations of --thresholds with --mode rif or multi-phenotype."""
    base = [
        "--bgen", cdf_data["bgen"],
        "--pheno", cdf_data["pheno"],
        "--out", str(tmp_path / "bad"),
    ]
    # --thresholds without --mode cdf
    with pytest.raises(SystemExit):
        cli.main(base + ["--pheno-col", "Y", "--thresholds", "0,1"])
    # Non-increasing --thresholds
    with pytest.raises(SystemExit):
        cli.main(base + ["--pheno-col", "Y", "--mode", "cdf", "--thresholds", "1,1"])
    # --thresholds with multiple phenotypes
    with pytest.raises(SystemExit):
        cli.main(base + ["--pheno-cols", "Y,Y_LOD", "--mode", "cdf", "--thresholds", "0,1"])
