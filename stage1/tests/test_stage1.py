"""Core checks for G-MoQ Stage 1.

Every test builds its own small simulated BGEN, so the suite needs no data files.
Expected values are computed directly from the documented formulas, not by
calling the code under test:

    RIF_i(tau) = q_tau + (tau - 1{y_i <= q_tau}) / f(q_tau)

with q_tau the type-8 (median-unbiased) sample quantile and f a Gaussian kernel
density with Silverman bandwidth 1.06 * sd(y) * N^(-1/5), and the Stage 1 slope
at each tau is the OLS coefficient of the genotype in RIF(tau) ~ G + covariates.
"""

import csv
import gzip
import logging
import sqlite3
import sys

import numpy as np
import pytest

from gmoq import cli, core, pooled_cov

N = 600
TAUS = np.array([0.1, 0.25, 0.5, 0.75, 0.9])
TAU_ARG = ",".join(f"{t:g}" for t in TAUS)
RSIDS = [f"rs{j}" for j in range(1, 7)]


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------

def _probs(dosage_allele1):
    """[P(11), P(12), P(22)] for an integer allele-1 dosage 0, 1 or 2."""
    p = np.zeros((len(dosage_allele1), 3))
    p[np.arange(len(dosage_allele1)), (2 - dosage_allele1).astype(int)] = 1.0
    return p


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """A BGEN with six SNPs plus one rsID split over two records, and inputs."""
    from bgen import BgenWriter

    d = tmp_path_factory.mktemp("stage1")
    rng = np.random.default_rng(2026)
    samples = [f"S{i:04d}" for i in range(N)]
    G = np.column_stack([rng.binomial(2, p, N) for p in (0.1, 0.2, 0.3, 0.4, 0.45, 0.5)])
    C = rng.normal(size=(N, 2))
    loco = 0.5 * C[:, 0] + rng.normal(scale=0.3, size=N)
    # a mean effect at rs1 and a variance effect at rs2
    y = (1.0 + 0.4 * G[:, 0] + 0.5 * C[:, 0] - 0.3 * C[:, 1] + 0.4 * loco
         + rng.standard_normal(N) * np.sqrt(1.0 + 0.6 * G[:, 1]))

    bgen = d / "geno.bgen"
    with BgenWriter(str(bgen), n_samples=N, samples=samples, compression="zlib") as w:
        for j, rsid in enumerate(RSIDS):
            w.add_variant(varid=f"v{j}", rsid=rsid, chrom="22", pos=1000 * (j + 1),
                          alleles=["A", "G"], genotypes=_probs(G[:, j]), bit_depth=8)
        # one rsID on two records (a split multiallelic site): excluded by default
        for k, alt in enumerate(("C", "T")):
            w.add_variant(varid=f"m{k}", rsid="rs_multi", chrom="22", pos=9000,
                          alleles=["A", alt], genotypes=_probs(rng.binomial(2, 0.3, N)),
                          bit_depth=8)

    pheno = d / "pheno.txt"
    with pheno.open("w") as fh:
        fh.write("FID IID y\n")
        for s, v in zip(samples, y):
            fh.write(f"{s} {s} {v:.17g}\n")
    covar = d / "covar.txt"
    with covar.open("w") as fh:
        fh.write("FID IID c1 c2\n")
        for s, (a, b) in zip(samples, C):
            fh.write(f"{s} {s} {a:.17g} {b:.17g}\n")
    loco_file = d / "y.loco"
    with loco_file.open("w") as fh:
        fh.write("FID_IID " + " ".join(f"{s}_{s}" for s in samples) + "\n")
        fh.write("22 " + " ".join(f"{v:.17g}" for v in loco) + "\n")
    return dict(dir=d, bgen=bgen, pheno=pheno, covar=covar, loco=loco_file,
                G=G.astype(float), C=C, y=y, L=loco)


def _stage1_args(data, out, *extra):
    return ["--bgen", str(data["bgen"]), "--pheno", str(data["pheno"]),
            "--pheno-col", "y", "--covar", str(data["covar"]), "--taus", TAU_ARG,
            "--blocks", "20", "--threads", "1", "--seed", "1", "--out", str(out), *extra]


def _run(monkeypatch, data, out, *extra):
    monkeypatch.setattr(sys, "argv", ["gmoq-stage1", *_stage1_args(data, out, *extra)])
    cli.main()
    with gzip.open(f"{out}.stage1.tsv.gz", "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _cols(rows, prefix):
    return np.array([[float(r[f"{prefix}_{t:.3f}"]) for t in TAUS] for r in rows])


def _effects_from_z(rows, out):
    """beta and se from a pooled-only file: se = sqrt(diag(Sigma_0) / d_resid), beta = z * se."""
    _, mats = pooled_cov.read_sigma0(str(out))
    sd0 = np.sqrt(np.diag(next(iter(mats.values()))))
    d = np.array([float(r["d_resid"]) for r in rows])
    se = sd0[None, :] / np.sqrt(d)[:, None]
    return _cols(rows, "z_tau") * se, se


def _assert_beta_at_output_precision(rows, beta):
    """beta_tau_* is written to 0.001 of its standard error."""
    got, se = _cols(rows, "beta_tau"), _cols(rows, "se_tau")
    assert np.all(np.abs(got - beta) <= 1e-3 * se), np.max(np.abs(got - beta) / se)


# ---------------------------------------------------------------------------
# direct computation
# ---------------------------------------------------------------------------

def direct_rif(y, taus):
    q = np.quantile(y, taus, method="median_unbiased")
    h = 1.06 * np.std(y) * len(y) ** -0.2
    f = np.array([np.mean(np.exp(-0.5 * ((y - qt) / h) ** 2)) / (h * np.sqrt(2 * np.pi))
                  for qt in q])
    return q + (taus - (y[:, None] <= q).astype(float)) / f


def direct_fit(y, G, X, taus):
    """Per-tau OLS slope of each SNP, residualised RIF, and D = sum g_resid^2."""
    rif = direct_rif(y, taus)
    X = np.column_stack([np.ones(len(y)), X])
    resid = lambda A: A - X @ np.linalg.lstsq(X, A, rcond=None)[0]
    psi = resid(rif)
    beta = np.array([np.linalg.lstsq(np.column_stack([G[:, j], X]), rif, rcond=None)[0][0]
                     for j in range(G.shape[1])])
    Gr = resid(G)
    return beta, psi, (Gr ** 2).sum(0), Gr


# ---------------------------------------------------------------------------
# estimates and covariance
# ---------------------------------------------------------------------------

def test_reproduces_direct_rif_ols_at_every_quantile(data, monkeypatch, tmp_path):
    rows = _run(monkeypatch, data, tmp_path / "full")
    assert [r["snp_id"] for r in rows] == RSIDS            # rs_multi excluded
    assert {(r["effect_allele"], r["other_allele"]) for r in rows} == {("A", "G")}

    beta, psi, D, Gr = direct_fit(data["y"], data["G"], data["C"], TAUS)
    _assert_beta_at_output_precision(rows, beta)
    np.testing.assert_allclose([float(r["d_resid"]) for r in rows], D, rtol=1e-8)
    assert np.all(beta[0] > 0.2)                          # the mean effect, every tau

    # jackknife SEs are a noisy estimate of the HC0 standard error
    hc0 = np.array([np.sqrt(np.sum((psi - np.outer(g, b)) ** 2 * g[:, None] ** 2, 0)) / Dj
                    for g, b, Dj in zip(Gr.T, beta, D)])
    ratio = _cols(rows, "se_tau") / hc0
    assert 0.7 < np.median(ratio) < 1.3


def test_pooled_covariance_matches_direct_computation(data, monkeypatch, tmp_path):
    out = tmp_path / "pooled"
    rows = _run(monkeypatch, data, out, "--cov-mode", "pooled-only")
    beta, psi, D, _ = direct_fit(data["y"], data["G"], data["C"], TAUS)

    meta, mats = pooled_cov.read_sigma0(str(out))
    sigma0 = mats["ALL"]
    np.testing.assert_allclose(sigma0, psi.T @ psi / N, rtol=1e-9)
    assert meta["n_samples"] == N
    np.testing.assert_allclose(meta["taus"], TAUS)

    # pooled-only writes z_tau; beta and se_tau = sqrt(diag(Sigma0) / D) are rebuilt
    got_beta, se = _effects_from_z(rows, out)
    np.testing.assert_allclose(se, np.sqrt(np.diag(sigma0)[None, :] / D[:, None]), rtol=1e-8)
    assert np.all(np.abs(got_beta - beta) <= 1e-3 * se)


def test_pcodec_pooled_scan_restores_native_table_and_sidecars(data, tmp_path):
    pytest.importorskip("pcodec")
    pytest.importorskip("zstandard")
    from gmoq.archive import unpack

    plain, packed = tmp_path / "native" / "scan", tmp_path / "compact" / "scan"
    pooled = ("--cov-mode", "pooled-only", "--batch-size", "2")
    cli.main(_stage1_args(data, plain, *pooled))
    cli.main(_stage1_args(data, packed, *pooled, "--output-format", "pcodec"))
    restored = tmp_path / "restored.tsv"
    unpack(packed.with_suffix(".stage1.pco"), restored)
    with gzip.open(plain.with_suffix(".stage1.tsv.gz"), "rb") as native:
        assert restored.read_bytes() == native.read()
    assert not packed.with_suffix(".stage1.tsv.gz").exists()
    for suffix in (".sigma0.meta.json", ".cov.meta.json"):
        assert plain.with_suffix(suffix).read_bytes() == packed.with_suffix(suffix).read_bytes()
    with gzip.open(plain.with_suffix(".sigma0.tsv.gz"), "rb") as native, \
         gzip.open(packed.with_suffix(".sigma0.tsv.gz"), "rb") as archived:
        assert native.read() == archived.read()
    for prefix, option in [(plain, "pcodec"), (packed, "gzip")]:
        with pytest.raises(SystemExit):
            cli.main(_stage1_args(data, prefix, *pooled, "--output-format", option))


@pytest.mark.parametrize("cov_mode", ["full", "pooled"])
def test_pcodec_requires_pooled_only_without_changing_estimator(tmp_path, cov_mode, capsys):
    with pytest.raises(SystemExit):
        cli.main(["--bgen", "unused", "--pheno", "unused", "--pheno-col", "y",
                  "--out", str(tmp_path / "scan"), "--cov-mode", cov_mode,
                  "--output-format", "pcodec"])
    assert "--output-format pcodec requires --cov-mode pooled-only" in capsys.readouterr().err
    assert not list(tmp_path.iterdir())


def test_pcodec_preserves_existing_scan_if_sidecar_write_fails(data, tmp_path, monkeypatch):
    pytest.importorskip("pcodec")
    pytest.importorskip("zstandard")
    out = tmp_path / "scan"
    args = _stage1_args(data, out, "--cov-mode", "pooled-only", "--output-format", "pcodec")
    cli.main(args)
    def prior_files():
        return {p.name: (p.stat().st_ino, p.read_bytes()) for p in tmp_path.iterdir()}
    before = prior_files()

    def fail(*args):
        raise OSError("test write failure")
    monkeypatch.setattr(cli, "write_cov_meta", fail)
    with pytest.raises(OSError, match="test write failure"):
        cli.main(args)
    assert prior_files() == before


def test_pcodec_publish_restores_sidecars_if_table_cannot_be_installed(tmp_path):
    stage = tmp_path / "staging"
    stage.mkdir()
    (tmp_path / "scan.sigma0.meta.json").write_text("previous sidecar")
    (tmp_path / "scan.stage1.pco").mkdir()
    (stage / "scan.sigma0.meta.json").write_text("new sidecar")
    (stage / "scan.cov.meta.json").write_text("new metadata")
    (stage / "scan.stage1.pco").write_bytes(b"new archive")
    with pytest.raises(OSError, match="Cannot replace non-file"):
        cli._publish_pcodec_outputs(stage, tmp_path)
    assert (tmp_path / "scan.sigma0.meta.json").read_text() == "previous sidecar"
    assert not (tmp_path / "scan.cov.meta.json").exists()
    assert (tmp_path / "scan.stage1.pco").is_dir()


def test_pooled_covariance_reproduces_the_hc0_sandwich():
    """Sigma0 / D equals the exact per-individual HC0 covariance in an i.i.d. sample."""
    rng = np.random.default_rng(20260914)
    n = 20000
    taus = np.linspace(0.1, 0.9, 9)
    X = np.column_stack([np.ones(n), rng.normal(size=(n, 3))])
    y = X @ np.array([1.0, 0.4, -0.2, 0.1]) + rng.gamma(3.0, 1.5, n)
    Q, _ = np.linalg.qr(X)
    psi = direct_rif(y, taus)
    psi -= Q @ (Q.T @ psi)
    sigma0 = pooled_cov.compute_sigma0(psi)
    ratios = []
    for _ in range(10):
        g = rng.binomial(2, rng.uniform(0.05, 0.5), n).astype(float)
        g -= Q @ (Q.T @ g)
        D = g @ g
        e = psi - np.outer(g, (g @ psi) / D)
        hc0 = (e * (g * g)[:, None]).T @ e / D ** 2
        ratios.append(np.diag(pooled_cov.sigma_for_variant(sigma0, D)) / np.diag(hc0))
    ratios = np.concatenate(ratios)
    assert abs(np.median(ratios) - 1) < 0.01
    assert np.max(np.abs(ratios - 1)) < 0.10


def test_loco_prediction_enters_as_a_covariate(data, monkeypatch, tmp_path):
    rows = _run(monkeypatch, data, tmp_path / "loco", "--loco-preds", str(data["loco"]),
                "--loco-mode", "covariate", "--cov-mode", "pooled-only")
    X = np.column_stack([data["C"], data["L"]])
    beta, psi, D, _ = direct_fit(data["y"], data["G"], X, TAUS)
    np.testing.assert_allclose([float(r["d_resid"]) for r in rows], D, rtol=1e-8)
    got_beta, se = _effects_from_z(rows, tmp_path / "loco")
    assert np.all(np.abs(got_beta - beta) <= 1e-3 * se)
    _, mats = pooled_cov.read_sigma0(str(tmp_path / "loco"))
    np.testing.assert_allclose(mats["22"], psi.T @ psi / N, rtol=1e-9)


# ---------------------------------------------------------------------------
# BGEN reading
# ---------------------------------------------------------------------------

def _write_bgi(bgen):
    """A bgenix-style .bgi index for a BGEN, from the record offsets."""
    from bgen import BgenReader

    size = bgen.stat().st_size
    with BgenReader(str(bgen), delay_parsing=True) as r:
        recs = [(v.chrom, v.pos, v.rsid, v.alleles, v.fileoffset) for v in r]
    con = sqlite3.connect(f"{bgen}.bgi")
    con.execute("CREATE TABLE Variant (chromosome TEXT NOT NULL, position INT NOT NULL, "
                "rsid TEXT NOT NULL, number_of_alleles INT NOT NULL, allele1 TEXT NOT NULL, "
                "allele2 TEXT NULL, file_start_position INT NOT NULL, "
                "size_in_bytes INT NOT NULL, PRIMARY KEY (chromosome, position, rsid, "
                "allele1, allele2, file_start_position))")
    ends = [rec[4] for rec in recs[1:]] + [size]
    con.executemany("INSERT INTO Variant VALUES (?,?,?,?,?,?,?,?)",
                    [(c, p, s, len(a), a[0], a[1], off, end - off)
                     for (c, p, s, a, off), end in zip(recs, ends)])
    con.commit()
    con.close()


def test_bgen_with_and_without_index_give_identical_output(data, monkeypatch, tmp_path):
    import shutil

    bgen = tmp_path / "copy.bgen"
    shutil.copy(data["bgen"], bgen)
    snps = tmp_path / "snps.txt"
    snps.write_text("rs5\nrs2\nrs_multi\nrs_absent\n")    # unordered, with a missing ID
    local = dict(data, bgen=bgen)

    no_index = _run(monkeypatch, local, tmp_path / "noidx", "--snps", str(snps))
    _write_bgi(bgen)
    indexed = _run(monkeypatch, local, tmp_path / "idx", "--snps", str(snps))
    whole = _run(monkeypatch, local, tmp_path / "whole")

    assert [r["snp_id"] for r in indexed] == ["rs2", "rs5"]   # file order, rs_multi dropped
    assert indexed == no_index
    assert indexed == [r for r in whole if r["snp_id"] in ("rs2", "rs5")]


def test_dosage_is_the_expected_count_of_allele_1(data):
    variants, samples, handle = cli.get_variants_bgen(str(data["bgen"]), None, ["rs3"])
    (v,) = list(variants)
    assert handle is not None and samples[0] == "S0000"
    np.testing.assert_allclose(cli.extract_dosage(v), data["G"][:, 2], atol=1e-6)


# ---------------------------------------------------------------------------
# input validation
# ---------------------------------------------------------------------------

def _write(path, header, rows):
    path.write_text("\n".join([header] + rows) + "\n")
    return str(path)


def test_dropped_rows_and_missing_codes_are_reported(tmp_path, caplog):
    pheno = _write(tmp_path / "p.txt", "FID IID y",
                   ["a a 1.0", "b b NA", "c c .", "d d -9", "e e 2.0", "f f 3.0"])
    covar = _write(tmp_path / "c.txt", "FID IID age",
                   ["a a 40", "b b 41", "c c 42", "d d 43", "e e NA"])  # f has no row
    with caplog.at_level(logging.WARNING):
        ids, *_ = cli.load_analysis_inputs(pheno, ["y"], covar)
    assert ids == ["a", "d"]
    for msg in ("Dropped 4 phenotype rows", "1 with a missing (NA) phenotype",
                "1 with a non-numeric or empty phenotype", "1 with a missing (NA) covariate",
                "1 with no row in the covariate file", "1 samples have the value -9 in column 'y'"):
        assert msg in caplog.text


def test_ambiguous_sample_ids_are_refused():
    with pytest.raises(ValueError, match="BGEN sample IDs are not unique"):
        cli.match_samples(["S1", "S1"], ["S1"])
    with pytest.raises(ValueError, match="Phenotype sample IDs are not unique"):
        cli.match_samples(["S1", "S2"], ["S1", "S1"])


def test_invalid_rif_inputs_are_refused():
    with pytest.raises(ValueError):
        core.compute_rif(np.array([1.0, np.nan, 2.0]), TAUS)
    with pytest.raises(ValueError):
        core.compute_rif(np.arange(10.0), np.array([0.0, 0.5]))
    with pytest.raises(ValueError):
        core.resolve_n_blocks(5, n_taus=len(TAUS) + 10)


# ---------------------------------------------------------------------------
# fast paths: same answers as the reference paths
# ---------------------------------------------------------------------------

def test_pooled_only_cli_fast_matches_exact(data, monkeypatch, tmp_path):
    loco_mode = "covariate"
    loco = [] if loco_mode is None else ["--loco-preds", str(data["loco"]), "--loco-mode", loco_mode]
    rows_fast = _run(monkeypatch, data, tmp_path / "p_fast", "--cov-mode", "pooled-only", *loco)
    rows_exact = _run(monkeypatch, data, tmp_path / "p_exact", "--cov-mode", "pooled-only",
                      "--exact-kernel", *loco)
    assert [r["snp_id"] for r in rows_fast] == [r["snp_id"] for r in rows_exact]
    assert np.max(np.abs(_cols(rows_fast, "z_tau") - _cols(rows_exact, "z_tau"))) <= 1e-3
    np.testing.assert_allclose([float(r["d_resid"]) for r in rows_fast],
                               [float(r["d_resid"]) for r in rows_exact], rtol=1e-8)


def test_block_kernel_bins_match_dense():
    case = "tied"
    rng = np.random.default_rng({"cov": 1, "int_only": 2, "tied": 3, "unsorted": 4, "no_int": 5}[case])
    n, m, B = 2500, 13, 40
    taus = np.linspace(0.05, 0.95, 15)
    if case == "unsorted":
        taus = taus[rng.permutation(len(taus))]
    y = rng.normal(size=n)
    if case == "tied":
        y = np.round(2 * y)
    if case == "int_only":
        X = np.ones((n, 1))
    elif case == "no_int":
        X = rng.normal(size=(n, 3))
    else:
        X = np.column_stack([np.ones(n), rng.normal(size=(n, 4))])
    Q, _ = np.linalg.qr(X)
    G = rng.binomial(2, 0.3, size=(n, m)).astype(float)
    G[rng.random(G.shape) < 0.02] = np.nan
    G[:, 0] = 0.0
    block_ids = rng.integers(0, B, size=n).astype(np.int32)
    rif, q_tau, fhat = core.compute_rif(y, taus)
    rif_resid = rif - Q @ (Q.T @ rif)

    dense = core.make_block_plan(rif_resid, Q, block_ids, B, n_threads=2)
    binned = core.make_block_plan(rif_resid, Q, block_ids, B, n_threads=2)
    binned.set_bins(y, taus, q_tau, fhat)
    assert binned.has_bins and not dense.has_bins
    ref = core.compute_block_scores_panel_fast(G, rif_resid, Q, block_ids, B, n_threads=2, plan=dense)
    got = core.compute_block_scores_panel_fast(G, rif_resid, Q, block_ids, B, n_threads=2, plan=binned)
    ref, got = np.asarray(ref), np.asarray(got)
    assert np.array_equal(np.isnan(ref), np.isnan(got))
    ok = ~np.isnan(ref)
    scale = np.nanmax(np.abs(ref), axis=(0, 1), keepdims=True)
    np.testing.assert_allclose((got / scale)[ok], (ref / scale)[ok], rtol=0, atol=1e-11)


def _write_bgen(path, probs_list, bit_depths, compression):
    from bgen import BgenWriter
    n = probs_list[0].shape[0]
    samples = [f"S{i:04d}" for i in range(n)]
    with BgenWriter(str(path), n_samples=n, samples=samples, compression=compression) as w:
        for j, (p, b) in enumerate(zip(probs_list, bit_depths)):
            w.add_variant(varid=f"v{j}", rsid=f"rs{j}", chrom="7", pos=100 * (j + 1),
                          alleles=["A", "T"], genotypes=p, bit_depth=b)
    return samples


def _indexed_copy(data, tmp_path):
    import shutil
    bgen = tmp_path / "indexed.bgen"
    shutil.copy(data["bgen"], bgen)
    _write_bgi(bgen)
    return dict(data, bgen=bgen)


def _snps_file(tmp_path):
    p = tmp_path / "snps.txt"
    p.write_text("\n".join(RSIDS + ["rs_multi"]) + "\n")
    return p


def _write_keep(path, ids):
    path.write_text("\n".join(f"{s} {s}" for s in ids) + "\n")
    return str(path)


def test_native_decoder_matches_bgen_package(tmp_path):
    if not hasattr(core.cpp_ext, "bgen_decode_block"):
        pytest.skip("extension built without the native BGEN decoder")
    rng = np.random.default_rng(7)
    n = 257
    bit_depths = [1, 3, 8, 8, 12, 16, 23, 32]
    probs_list = []
    for b in bit_depths:
        p = rng.dirichlet([0.6, 0.8, 1.0], size=n)
        p[rng.random(n) < 0.05] = np.nan           # missing samples
        probs_list.append(p)
    path = tmp_path / "g.bgen"
    _write_bgen(path, probs_list, bit_depths, "zlib")      # BgenWriter writes the .bgi too

    variants, _, handle = cli.get_variants_bgen(str(path), None, [f"rs{j}" for j in range(len(bit_depths))])
    assert isinstance(variants, cli.SeekingVariantGenerator)
    assert cli.native_bgen_decoder_reason(str(path), variants) is None

    idx = rng.permutation(n)[: n - 20]               # subset, out of order
    ref = {}
    for v in variants:
        bits = cli._variant_bit_depth(v, bgen_path=str(path))
        ref[v.rsid] = (bits, cli.extract_dosage(v, probability_bit_depth=bits)[idx])

    skipped = cli._SkipCount()
    # Yielded columns are views into a reused block buffer: copy before the next item.
    got = [(i, c, d.copy()) for i, c, d in
           cli._decode_variants_native(variants.records, str(path), idx, skipped,
                                       n_threads=2, block_size=3)]
    assert [g[0][0] for g in got] == sorted(ref, key=lambda r: int(r[2:]))
    for info, chrom, dos in got:
        bits, want = ref[info[0]]
        assert info[1:] == ("7", 100 * (int(info[0][2:]) + 1), "A", "T") and chrom == "7"
        assert np.array_equal(np.isnan(dos), np.isnan(want))
        ok = ~np.isnan(want)
        # bgen returns float32; native is the exact float64 of the stored integers
        np.testing.assert_allclose(dos[ok], want[ok], rtol=0, atol=1e-6 if bits <= 23 else 2e-6)
        assert np.all((dos[ok] >= 0) & (dos[ok] <= 2))


def test_cli_native_and_bgen_decoders_agree(data, monkeypatch, tmp_path):
    cov_mode, extra = "full", ["--batch-size", "4", "LOCO"]
    data = _indexed_copy(data, tmp_path)
    extra = [x for x in extra if x != "LOCO"] + (
        ["--loco-preds", str(data["loco"]), "--loco-mode", "covariate"] if "LOCO" in extra else [])
    rows_nat = _run(monkeypatch, data, tmp_path / "nat", "--cov-mode", cov_mode, *extra,
                    "--snps", str(_snps_file(tmp_path)), "--bgen-decoder", "native")
    rows_bgen = _run(monkeypatch, data, tmp_path / "pkg", "--cov-mode", cov_mode, *extra,
                     "--snps", str(_snps_file(tmp_path)), "--bgen-decoder", "bgen")
    if cov_mode == "full":
        import gzip as _gz
        for suffix in (".cov.gz", ".cov.ids.tsv.gz"):
            with _gz.open(f"{tmp_path / 'nat'}{suffix}", "rb") as a, _gz.open(f"{tmp_path / 'pkg'}{suffix}", "rb") as b:
                assert a.read() == b.read()
    assert rows_nat == rows_bgen        # hard-call genotypes: identical text output


def test_block_draws_preserve_legacy_sequence_without_global_state():
    before = np.random.get_state()
    expected = np.random.RandomState(2026).randint(0, 30, 2025).astype(np.int32)
    for seed in (2026, 37, 2026):
        blocks = core.assign_blocks(seed, 30, 2025)
        assert blocks.dtype == np.int32
        if seed == 2026:
            np.testing.assert_array_equal(blocks, expected)
    after = np.random.get_state()
    np.testing.assert_array_equal(before[1], after[1])
    assert before[0] == after[0] and before[2:] == after[2:]


@pytest.mark.parametrize("whole", [False, True])
def test_jobs_outputs_identical_to_separate_runs(data, monkeypatch, tmp_path, whole):
    # All analyses must use their own RNG, including the LOCO job.
    def no_global_seed(*args, **kwargs):
        pytest.fail("Concurrent CLI runs must leave the process RNG alone")

    monkeypatch.setattr(np.random, "seed", no_global_seed)
    threads = "2"
    local = _indexed_copy(data, tmp_path)
    rng = np.random.default_rng(5)
    samples = [f"S{i:04d}" for i in range(N)]
    keep_a = _write_keep(tmp_path / "keep_a.txt", [s for s in samples if rng.random() < 0.8])
    keep_b = _write_keep(tmp_path / "keep_b.txt", [s for s in samples if rng.random() < 0.7])
    pheno2 = tmp_path / "pheno2.txt"
    with pheno2.open("w") as fh:
        fh.write("FID IID y z\n")
        z = rng.gamma(2.0, size=N)
        for s, v, w in zip(samples, data["y"], z):
            fh.write(f"{s} {s} {v:.17g} {'NA' if rng.random() < 0.1 else f'{w:.17g}'}\n")
    snps = _snps_file(tmp_path)
    shared = ["--bgen", str(local["bgen"]), "--snps", str(snps), "--taus", TAU_ARG,
              "--blocks", "20", "--seed", "1", "--batch-size", "2", "--threads", threads]
    if whole:
        shared = ["--bgen", str(local["bgen"]), "--bgen-decoder", "native", "--taus", TAU_ARG,
                  "--blocks", "20", "--seed", "1", "--threads", threads, "--fast-inputs"]
    jobs = [
        f"--pheno {pheno2} --pheno-col y --covar {local['covar']} --keep {keep_a} "
        f"--loco-preds {local['loco']} --loco-mode covariate --cov-mode pooled --out {tmp_path / 'j1'}",
        f"--pheno {pheno2} --pheno-col z --covar {local['covar']} --covar-col c1 "
        f"--keep {keep_b} --cov-mode full --out {tmp_path / 'j2'}",
        f"--pheno {pheno2} --pheno-col z --cov-mode pooled-only --out {tmp_path / 'j3'}",
    ]
    jf = tmp_path / "jobs.txt"
    jf.write_text("# three analyses\n" + "\n".join(jobs) + "\n")
    monkeypatch.setattr(sys, "argv", ["gmoq-stage1", *shared, "--jobs", str(jf)])
    cli.main()
    import shlex
    for j, line in enumerate(jobs, 1):
        out_sep = tmp_path / f"s{j}"
        argv = shared + shlex.split(line.replace(f"--out {tmp_path / f'j{j}'}", f"--out {out_sep}"))
        monkeypatch.setattr(sys, "argv", ["gmoq-stage1", *argv])
        cli.main()
        _assert_jobs_products_equal(tmp_path / f"j{j}", out_sep)


def _assert_jobs_products_equal(job, separate, table_suffix=".stage1.tsv.gz"):
    import json

    products = {p.name[len(job.name):]: p for p in job.parent.glob(f"{job.name}.*")}
    other_products = {p.name[len(separate.name):]: p
                      for p in separate.parent.glob(f"{separate.name}.*")}
    assert products.keys() == other_products.keys()
    assert table_suffix in products
    assert ".sigma0.tsv.gz" in products
    for suffix, path in products.items():
        other = other_products[suffix]
        if suffix.endswith(".gz"):
            with gzip.open(path, "rb") as a, gzip.open(other, "rb") as b:
                assert a.read() == b.read(), suffix
        elif suffix.endswith(".json"):
            a, b = json.loads(path.read_text()), json.loads(other.read_text())
            if suffix == ".sigma0.meta.json":
                assert a.pop("matrix_file") == f"{job.name}.sigma0.tsv.gz"
                assert b.pop("matrix_file") == f"{separate.name}.sigma0.tsv.gz"
            assert a == b, suffix
        else:
            assert path.read_bytes() == other.read_bytes(), suffix


@pytest.mark.parametrize("covariates", [False, True])
def test_pooled_rowmap_with_missing_dosages(data, covariates):
    rng = np.random.default_rng(43)
    rows = rng.permutation(N)[:310]
    G = np.asfortranarray(data["G"].copy())
    G[rng.random(G.shape) < 0.1] = np.nan
    G[rows[:8], 0] = np.nan
    G[rows, 1] = np.nan                    # no finite observations
    G[rows[:-99], 2] = np.nan              # fewer than 100 observations
    G[rows, 3] = 0                          # below the MAC threshold
    X = np.ones((len(rows), 1))
    if covariates:
        X = np.column_stack((X, data["C"][rows]))
    Q, _ = np.linalg.qr(X)
    plan = core.make_pooled_bin_plan(data["y"][rows], TAUS, Q)
    mapped = core.compute_pooled_binned(G, plan, rowmap=rows)
    gathered = core.compute_pooled_binned(G[rows], plan)
    for got, want in zip(mapped, gathered):
        np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("raw", [False, True])
def test_pooled_ordered_subset_matches_gathered_rows(raw):
    """Exercise full and partial panels, a second row tile and excluded sites."""
    rng = np.random.default_rng(52)
    rows = np.sort(rng.choice(4133, 2051, replace=False))
    g = np.asfortranarray(rng.uniform(0., 2., size=(4133, 19)))
    missing = -9. if raw else np.nan
    g[::43] = missing
    g[:, 2] = missing
    g[:, 7] = 0.
    x = rng.normal(size=(len(rows), 11))
    x[:, 0] = 1.
    plan = core.make_pooled_bin_plan(rng.normal(size=len(rows)), TAUS, np.linalg.qr(x)[0])
    gathered = g[rows]
    if raw:
        gathered[gathered == -9.] = np.nan
    for width in (9, 10, 11, 19):
        got = core.compute_pooled_binned(g[:, :width], plan, rowmap=rows, pgen_raw=raw)
        want = core.compute_pooled_binned(gathered[:, :width], plan)
        for a, b in zip(got, want):
            np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("mode", ["binned", "dense", "mixed"])
def test_jobs_decode_final_sample_union(data, monkeypatch, tmp_path, mode):
    """Decode only matched rows, preserving each analysis's independent row order."""
    import shlex

    local = _indexed_copy(data, tmp_path)
    rng = np.random.default_rng(82)
    order = rng.permutation(N)
    pheno = tmp_path / "shuffled.txt"
    with pheno.open("w") as fh:
        fh.write("FID IID y z\n")
        for i in order:
            y = "NA" if i == 29 else f"{data['y'][i]:.17g}"
            z = "NA" if i == 399 else f"{data['y'][i] + data['C'][i, 0]:.17g}"
            fh.write(f"S{i:04d} S{i:04d} {y} {z}\n")
        fh.write("outside outside 1.0 2.0\n")  # complete inputs but absent from BGEN
    covar = tmp_path / "covar.txt"
    with covar.open("w") as fh:
        fh.write("FID IID c1 c2\n")
        for i in range(N - 1, -1, -1):
            if i == 411:
                continue
            c1 = "NA" if i == 61 else f"{data['C'][i, 0]:.17g}"
            fh.write(f"S{i:04d} S{i:04d} {c1} {data['C'][i, 1]:.17g}\n")
        fh.write("outside outside 0.1 0.2\n")
    keep_a = _write_keep(tmp_path / "a.keep", [f"S{i:04d}" for i in range(15, 240)] + ["outside"])
    keep_b = _write_keep(tmp_path / "b.keep", [f"S{i:04d}" for i in range(170, 425)])
    loco_ids = rng.permutation([i for i in range(20, 245) if i != 83])
    loco = tmp_path / "subset.loco"
    with loco.open("w") as fh:
        fh.write("FID_IID " + " ".join(f"S{i:04d}_S{i:04d}" for i in loco_ids) + " outside_outside\n")
        fh.write("22 " + " ".join(f"{data['L'][i]:.17g}" for i in loco_ids) + " 0.3\n")

    # Expected rows come from the input definitions, in phenotype-file order.
    matched_a = np.array([i for i in order if 20 <= i < 240 and i not in (29, 61, 83)])
    matched_b = np.array([i for i in order if 170 <= i < 425 and i not in (399, 411)])
    union = np.union1d(matched_a, matched_b)
    rowmaps = [tuple(np.searchsorted(union, rows)) for rows in (matched_a, matched_b)]
    shared = ["--bgen", str(local["bgen"]), "--snps", str(_snps_file(tmp_path)),
              "--taus", TAU_ARG, "--blocks", "20", "--seed", "1", "--batch-size", "2",
              "--threads", "2", "--pheno", str(pheno), "--covar", str(covar)]
    if mode == "dense":
        shared.append("--exact-kernel")
    jobs = [
        ["--pheno-col", "y", "--keep", keep_a, "--loco-preds", str(loco),
         "--loco-mode", "covariate", "--cov-mode", "pooled-only"],
        ["--pheno-col", "z", "--keep", keep_b,
         "--cov-mode", "full" if mode == "mixed" else "pooled-only"],
    ]
    job_file = tmp_path / "jobs.txt"
    job_file.write_text("\n".join(shlex.join(job + ["--out", str(tmp_path / f"job{j}")])
                                  for j, job in enumerate(jobs)) + "\n")
    decoded_indices, pooled_rows = [], []
    decode = cli._decode_batches_native
    pooled = cli.compute_pooled_binned

    def observe_decode(records, bgen_path, sample_indices, *args, **kwargs):
        decoded_indices.append(np.asarray(sample_indices).copy())
        return decode(records, bgen_path, sample_indices, *args, **kwargs)

    def observe_pooled(G, plan, *args, **kwargs):
        rowmap = kwargs.get("rowmap")
        pooled_rows.append((G.shape[0], tuple(range(G.shape[0])) if rowmap is None else tuple(rowmap)))
        return pooled(G, plan, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(cli, "_decode_batches_native", observe_decode)
        if mode != "dense":
            patch.setattr(cli, "compute_pooled_binned", observe_pooled)
        cli.main(shared + ["--jobs", str(job_file)])
    assert len(decoded_indices) == 1
    np.testing.assert_array_equal(decoded_indices[0], union)
    if mode != "dense":
        assert pooled_rows
        assert all(height == len(union) for height, _ in pooled_rows)
        expected = rowmaps[:1] if mode == "mixed" else rowmaps
        assert {rows for _, rows in pooled_rows} == set(expected)

    for j, job in enumerate(jobs):
        out = tmp_path / f"separate{j}"
        cli.main(shared + job + ["--out", str(out)])
        _assert_jobs_products_equal(tmp_path / f"job{j}", out)


@pytest.mark.parametrize("fallback", [False, True])
def test_jobs_share_numeric_inputs_across_keep_lists(data, monkeypatch, tmp_path, fallback):
    """Full and split scans share parsing but retain job-specific rows and warnings."""
    import shlex

    local = _indexed_copy(data, tmp_path)
    pheno = tmp_path / "pheno.txt"
    covar = tmp_path / "covar.txt"
    with pheno.open("w") as fh:
        fh.write("FID y\n")
        for i, y in enumerate(data["y"]):
            value = {11: "bad" if fallback else "NA", 14: "-9"}.get(i, f"{y:.17g}")
            fh.write(f"S{i:04d} {value}\n")
    with covar.open("w") as fh:
        fh.write("FID c1 c2\nS0002 0 0\n")  # final row per FID wins
        for i in reversed(range(N - 1)):  # one missing match
            c1, c2 = data["C"][i]
            fh.write(f"S{i:04d} {'NA' if i == 75 else c1} {c2}\n")
    shared = ["--bgen", str(local["bgen"]), "--snps", str(_snps_file(tmp_path)),
              "--pheno", str(pheno), "--pheno-col", "y", "--covar", str(covar),
              "--fast-inputs", "--taus", TAU_ARG, "--blocks", "20", "--threads", "3",
              "--cov-mode", "pooled-only"]
    jobs = [[]]
    for j in range(2):
        keep = _write_keep(tmp_path / f"{j}.keep", [f"S{i:04d}" for i in range(j, N, 2)])
        jobs.append(["--keep", keep])
    job_file = tmp_path / "jobs.txt"
    job_file.write_text("".join(shlex.join(job + ["--out", str(tmp_path / f"job{j}")]) + "\n"
                                for j, job in enumerate(jobs)))
    reads, warnings = [], []
    read = cli._read_numeric_table

    def observe(path, *args, **kwargs):
        reads.append(path)
        return read(path, *args, **kwargs)

    monkeypatch.setattr(cli, "_read_numeric_table", observe)
    monkeypatch.setattr(cli, "_warn_dropped_and_suspect",
                        lambda d, s: warnings.append((tuple(d.items()), tuple(s.items()))))
    cli.main(shared + ["--jobs", str(job_file)])
    assert reads == ([str(pheno)] if fallback else [str(pheno), str(covar)])
    job_warnings = sorted(warnings)
    warnings.clear()
    for j, job in enumerate(jobs):
        out = tmp_path / f"separate{j}"
        cli.main(shared + job + ["--out", str(out)])
        _assert_jobs_products_equal(tmp_path / f"job{j}", out)
    assert len(job_warnings) == len(jobs) and job_warnings == sorted(warnings)


def test_jobs_failure_before_sample_registration_exits(data, tmp_path):
    """A job with invalid inputs must also release jobs waiting at startup."""
    import shlex
    import subprocess
    from pathlib import Path

    local = _indexed_copy(data, tmp_path)
    job_file = tmp_path / "jobs.txt"
    job_file.write_text("\n".join(shlex.join([
        "--pheno", str(local["pheno"]), "--pheno-col", column,
        "--cov-mode", "pooled-only", "--out", str(tmp_path / f"job{j}"),
    ]) for j, column in enumerate(("y", "missing"))) + "\n")
    package_root = str(Path(cli.__file__).resolve().parents[1])
    script = f"import sys; sys.path.insert(0, {package_root!r}); from gmoq.cli import main; main()"
    result = subprocess.run([
        sys.executable, "-c", script, "--bgen", str(local["bgen"]),
        "--snps", str(_snps_file(tmp_path)), "--taus", TAU_ARG,
        "--jobs", str(job_file), "--threads", "2", "--batch-size", "2",
    ], capture_output=True, text=True, timeout=30)
    assert result.returncode != 0
    assert "Phenotype column 'missing' not found" in result.stderr
    assert not (tmp_path / "job0.cov.meta.json").exists()


@pytest.mark.parametrize("allow", [True, False])
def test_whole_file_native_windows(data, monkeypatch, tmp_path, allow):
    local = _indexed_copy(data, tmp_path)
    monkeypatch.setattr(cli.FullBgenIndex, "window", 2)
    extra = ["--allow-multiallelic-rsids"] if allow else []
    common = ["--bgen-decoder", "native", "--cov-mode", "pooled-only", *extra]
    selected = _run(monkeypatch, local, tmp_path/"selected", *common,
                    "--snps", str(_snps_file(tmp_path)))
    full = _run(monkeypatch, local, tmp_path/"full", *common, "--fast-inputs")
    assert selected == full and len(full) >= len(RSIDS)
    with sqlite3.connect(f"{local['bgen']}.bgi") as con:
        con.execute("UPDATE Variant SET position=1000000 WHERE rsid='rs1'")
    with pytest.raises(ValueError, match="disagrees with .bgi"):
        _run(monkeypatch, local, tmp_path/"wrong_index", *common)
    with sqlite3.connect(f"{local['bgen']}.bgi") as con:
        con.execute("DELETE FROM Variant WHERE rsid='rs1'")
    with pytest.raises(ValueError, match="record count"):
        _run(monkeypatch, local, tmp_path/"partial", *common)


def test_empty_snps_never_means_whole_genome(data, tmp_path, monkeypatch):
    ids = tmp_path/"empty.snps"
    ids.write_text("")
    with pytest.raises(ValueError, match="Empty SNP selection"):
        _run(monkeypatch, data, tmp_path/"none", "--snps", str(ids))


@pytest.mark.parametrize("bits", [8, 12, 16])
def test_native_phased_haplotype_dosage(tmp_path, bits):
    from bgen import BgenWriter
    path = tmp_path / "phased.bgen"
    rng = np.random.default_rng(52)
    n = 269
    # Exactly representable fractions in the specified on-disk grid.
    scale = (1 << bits) - 1
    hap = rng.integers(0, scale + 1, (n, 2)) / scale
    hap[:4] = [[0, 0], [1, 1], [0, 1], [1, 0]]
    hap[5] = np.nan
    prob = np.column_stack([hap[:, 0], 1 - hap[:, 0], hap[:, 1], 1 - hap[:, 1]])
    with BgenWriter(str(path), n_samples=n, samples=[f"s{i}" for i in range(n)],
                    compression="zlib") as writer:
        writer.add_variant(varid="v", rsid="rs1", chrom="1", pos=100, alleles=["G", "C"],
                           genotypes=prob, phased=True, ploidy=2, bit_depth=bits)
    records = cli.query_bgi_records_for_rsids(str(path), {"rs1"})
    idx = rng.permutation(n)
    got = list(cli._decode_variants_native(records, str(path), idx, cli._SkipCount(),
                                            n_threads=1, block_size=1))
    assert len(got) == 1
    np.testing.assert_allclose(got[0][2], hap.sum(axis=1)[idx], rtol=0, atol=5e-16,
                               equal_nan=True)


@pytest.mark.parametrize("raw", [False, True])
@pytest.mark.parametrize("rank", [1, 11])
def test_pooled_four_lane_bins_match_single_variants(raw, rank):
    """Check lane-specific shifts, missing counts, QC and incomplete groups."""
    rng = np.random.default_rng(542)
    g = np.asfortranarray(rng.uniform(0., 2., size=(841, 11)))
    missing = -9. if raw else np.nan
    g[rng.random(g.shape) < .02] = missing
    for p in range(g.shape[1]):
        g[:p + 1, p] = missing
    g[:, 1] = missing
    g[:, 2] = 0.
    g[99:, 4] = missing
    if not raw:
        g[14:33, 5] = np.inf
        g[33:44, 6] = -np.inf
    for rows in (None, np.sort(rng.choice(len(g), 420, replace=False))):
        n = len(g) if rows is None else len(rows)
        x = rng.normal(size=(n, rank))
        x[:, 0] = 1.
        plan = core.make_pooled_bin_plan(rng.normal(size=n), TAUS, np.linalg.qr(x)[0])
        result = core.compute_pooled_binned(g, plan, rowmap=rows, pgen_raw=raw, n_threads=2)
        for p in range(g.shape[1]):
            single = core.compute_pooled_binned(g[:, p:p+1], plan, rowmap=rows, pgen_raw=raw)
            for batch, ref in zip(result, single):
                np.testing.assert_array_equal(batch[p:p+1], ref)


@pytest.mark.parametrize("method", core.DENSITY_METHODS)
def test_nuisance_density_matches_kernel_formula(method):
    y = np.random.default_rng(217).normal(size=4099)[::2]
    y.flags.writeable = False
    taus = np.array([.9, .02, .5, .1, .75])
    q, density = core.compute_rif_nuisance(y, taus, density_method=method)
    h = 1.06 * np.std(y) * len(y) ** -0.2
    expected = []
    for point in q:
        u = (y - point) / h
        k = np.exp(-0.5 * u ** 2)
        if method == core.DENSITY_METHOD_FOURTH_ORDER_GAUSSIAN:
            k *= 1.5 - 0.5 * u ** 2
        expected.append(np.mean(k) / (h * np.sqrt(2 * np.pi)))
    np.testing.assert_array_equal(density, expected)


def test_many_traits_respect_common_rows_per_job(data, tmp_path):
    """A grouped fit uses the intersection within that job only."""
    import json
    import shlex

    table = tmp_path / "traits"
    with table.open("w") as f:
        print("FID IID a b c", file=f)
        for i, y in enumerate(data["y"]):
            sid = f"S{i:04d}"
            print(sid, sid, y if i >= 5 else "NA", y**2 if i < N-7 else "NA", -y, file=f)
    keep = tmp_path / "common"
    keep.write_text("".join(f"S{i:04d}\n" for i in range(5, N-7)))
    base = ["--bgen", str(data["bgen"]), "--snps", str(_snps_file(tmp_path)),
            "--pheno", str(table), "--covar", str(data["covar"]),
            "--taus", TAU_ARG, "--threads", "2", "--blocks", "20", "--seed", "1",
            "--cov-mode", "pooled-only", "--fast-inputs", "--batch-size", "4"]
    jobs = tmp_path / "jobs"
    jobs.write_text("\n".join(shlex.join(["--pheno-cols", cols, "--out", str(tmp_path / tag)])
                              for cols, tag in (("a,b", "pair"), ("c", "single"))) + "\n")
    cli.main(base + ["--jobs", str(jobs)])
    for col in ("a", "b", "c"):
        name = "single" if col == "c" else "pair." + col
        out = tmp_path / "independent" / name
        extra = [] if col == "c" else ["--keep", str(keep)]
        cli.main(base + ["--pheno-col", col, "--out", str(out), *extra])
        _assert_jobs_products_equal(tmp_path / name, out)
        meta = json.loads((tmp_path / (name + ".sigma0.meta.json")).read_text())
        assert meta["n_samples"] == (N if col == "c" else N-12)


@pytest.mark.parametrize("output_format", ["gzip", "pcodec"])
def test_per_trait_samples_share_one_pass_and_keep_eligible_rows(data, tmp_path, monkeypatch,
                                                               output_format):
    import json

    if output_format == "pcodec":
        pytest.importorskip("pcodec")
    table = tmp_path / "traits.txt"
    cov = tmp_path / "cov.txt"
    keep = tmp_path / "keep.txt"
    with table.open("w") as f:
        print("FID IID a b c", file=f)
        for i in reversed(range(N)):
            y = data["y"][i]
            # After the keep list and covariate exclusions a and c have
            # identical samples. b has the same N but different individuals.
            print(f"S{i:04d}", "z", "NA" if i % 10 == 0 else y,
                  "NA" if i % 10 == 1 else y**2,
                  "NA" if i % 10 == 0 or i in (2, 3) else -y, file=f)
    with cov.open("w") as f:
        print("FID IID age", file=f)
        for i in range(N):
            print(f"S{i:04d}", "z", "NA" if i == 2 else i, file=f)
    _write_keep(keep, [f"S{i:04d}" for i in range(N) if i != 3])
    args = ["--bgen", str(data["bgen"]), "--snps", str(_snps_file(tmp_path)),
            "--pheno", str(table), "--covar", str(cov), "--keep", str(keep),
            "--taus", TAU_ARG, "--threads", "2", "--blocks", "20", "--seed", "1",
            "--cov-mode", "pooled-only", "--batch-size", "4", "--output-format", output_format]
    reads, batches, groups = [], [], []
    read, decode, build = cli._read_numeric_table, cli._decode_batches_native, cli.compute_chr_pooled_plans

    def trace_read(path, *a, **kw):
        reads.append(path)
        return read(path, *a, **kw)

    def trace_decode(records, path, rows, *a, **kw):
        batches.append(rows.copy())
        yield from decode(records, path, rows, *a, **kw)

    def trace_plans(cols, *a, **kw):
        groups.append(tuple(cols))
        return build(cols, *a, **kw)

    with monkeypatch.context() as patch:
        patch.setattr(cli, "_read_numeric_table", trace_read)
        patch.setattr(cli, "_decode_batches_native", trace_decode)
        patch.setattr(cli, "compute_chr_pooled_plans", trace_plans)
        cli.main(args + ["--pheno-cols", "a,b,c", "--per-trait-samples",
                         "--out", str(tmp_path / "all")])
    assert reads == [str(table), str(cov)]
    assert sorted(groups) == [("a", "c"), ("b",)]
    assert len(batches) == 1
    np.testing.assert_array_equal(batches[0], np.delete(np.arange(N), [2, 3]))
    for col in "abc":
        solo = tmp_path / "separate" / ("all." + col)
        cli.main(args + ["--pheno-col", col, "--out", str(solo)])
        suffix = ".stage1.pco" if output_format == "pcodec" else ".stage1.tsv.gz"
        _assert_jobs_products_equal(tmp_path / ("all." + col), solo, suffix)
        meta = json.loads((tmp_path / f"all.{col}.sigma0.meta.json").read_text())
        assert meta["n_samples"] == N - 62
    # Ordinary --pheno-cols still has its usual complete-case interpretation.
    cli.main(args + ["--pheno-cols", "a,b,c", "--out", str(tmp_path / "common")])
    assert json.loads((tmp_path / "common.a.sigma0.meta.json").read_text())["n_samples"] == N - 122


@pytest.mark.parametrize("extra", [
    ["--pheno-cols", "a.b,a_b"], ["--pheno-cols", "a,a"],
    ["--pheno-cols", "a,,c"], ["--pheno-cols", "FID,a"],
    ["--pheno-cols", "a,b", "--jobs", "other.txt"],
    ["--pheno-cols", "a,b", "--loco-preds", "other.txt"],
    ["--pheno-cols", "a,b", "--cov-mode", "full"],
    ["--pheno-col", "a"],
])
def test_per_trait_rejects_ambiguous_requests(tmp_path, extra):
    with pytest.raises(SystemExit):
        cli.main(["--pfile", "unused", "--pheno", "unused", "--out", str(tmp_path / "trial"),
                  "--cov-mode", "pooled-only", "--per-trait-samples", *extra])
    assert not list(tmp_path.iterdir())


def test_trait_sample_budget_is_checked_after_shared_exclusions(data, tmp_path):
    panel = tmp_path / "panel"
    cols = [f"p{i}" for i in range(9)]
    with panel.open("w") as f:
        print("FID IID", *cols, file=f)
        for i, y in enumerate(data["y"]):
            print(f"S{i:04d}", "z", *("NA" if i == j else y for j in range(9)), file=f)
    args = ["--bgen", str(data["bgen"]), "--snps", str(_snps_file(tmp_path)),
            "--pheno", str(panel), "--pheno-cols", ",".join(cols), "--per-trait-samples",
            "--out", str(tmp_path / "out"), "--blocks", "60", "--cov-mode", "pooled-only"]
    with pytest.raises(ValueError, match="9 distinct samples"):
        cli.main(args)
    assert not list(tmp_path.glob("out.*"))
    keep = _write_keep(tmp_path / "keep", [f"S{i:04d}" for i in range(9, N)])
    cli.main(args + ["--keep", keep, "--max-sample-groups", "1"])
    assert len(list(tmp_path.glob("out.*.stage1.tsv.gz"))) == 9


@pytest.mark.parametrize("bad,reason", [
    ("1 x 2 NA", "No eligible"),
    ("1 x 2 3\n1 y 4 5", "unique phenotype"),
    ("1 x 2 inf", "Infinite phenotype"),
])
def test_per_trait_numeric_guards(bad, reason, tmp_path):
    panel = tmp_path / "panel"
    panel.write_text("FID IID a b\n" + bad + "\n")
    with pytest.raises(ValueError, match=reason):
        cli.main(["--pfile", "unused", "--pheno", str(panel), "--pheno-cols", "a,b",
                  "--cov-mode", "pooled-only", "--per-trait-samples", "--out", str(tmp_path / "bad")])
