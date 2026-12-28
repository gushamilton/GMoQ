"""PLINK 2 input tests. Exercise true fractional dosages and shuffled sample sets."""
import csv
import gzip
import numpy as np
import pytest

from gmoq import cli, core
from gmoq.pgen import PgenSource, default_width

pg = pytest.importorskip("pgenlib")


@pytest.fixture
def pfile(tmp_path):
    pre = tmp_path / "x"
    n, m = 321, 8
    rng = np.random.default_rng(162)
    a = rng.integers(0, 32769, size=(m, n)).astype(float) / 16384.
    a[rng.uniform(size=a.shape) < .1] = -9
    ids = [f"{j:04d}" for j in range(n)]
    # PGEN stores ALT. Stage 1 reports REF.
    with pg.PgenWriter(bytes(pre.with_suffix(".pgen")), n, variant_ct=m,
                       dosage_present=True, nonref_flags=False) as w:
        w.append_dosages_batch(a)
    pre.with_suffix(".psam").write_text(
        "#FID IID SEX\n" + "".join(f"fam {i} 0\n" for i in ids))
    pre.with_suffix(".pvar").write_text(
        "#CHROM\tPOS\tID\tREF\tALT\n" +
        "".join(f"{1+j//4}\t{j+1}\trs{j if j<7 else 6}\tC\tT\n" for j in range(m)))
    order = rng.permutation(n)[:275]
    y = rng.normal(size=len(order))
    (tmp_path / "ph.txt").write_text(
        "FID IID y\n" + "".join(f"{ids[i]} z {v}\n" for i,v in zip(order,y)))
    return pre, a[:, order].T, y


def run(pfile, name, *extra):
    pre = pfile[0]
    out = pre.parent / name
    cli.main(["--pfile", str(pre), "--pheno", str(pre.parent / "ph.txt"),
              "--pheno-col", "y", "--out", str(out), "--threads", "2",
              "--blocks", "60", "--batch-size", "3", "--cov-mode", "pooled-only", *extra])
    with gzip.open(str(out)+".stage1.tsv.gz", "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_pgen_dosages(pfile, tmp_path):
    _, alt, y = pfile
    rows = run(pfile, "normal")
    assert [r["snp_id"] for r in rows] == [f"rs{i}" for i in range(6)]
    assert [r["chr"] for r in rows] == ["1"]*4 + ["2"]*2
    taus = np.round(np.linspace(.02, .98, 45), 3)
    q = np.ones((len(y), 1)) / np.sqrt(len(y))
    plan = core.make_pooled_bin_plan(y, taus, q)
    ref = np.where(alt == -9, np.nan, 2-alt)
    beta, d = core.compute_pooled_binned(ref, plan)
    for i, row in enumerate(rows):
        assert (row["effect_allele"], row["other_allele"]) == ("C", "T")
        assert row["d_resid"] == f"{d[i]:.9g}"
        expected = beta[i] / np.sqrt(np.diag(plan.sigma0())/d[i])
        np.testing.assert_allclose([float(row[f"z_tau_{t:.3f}"]) for t in taus],
                                   expected, rtol=0, atol=.0005001)
    filt = tmp_path / "ids"
    filt.write_text("rs4\nrs2\nrs0\n")
    assert run(pfile, "selected", "--snps", str(filt)) == [rows[i] for i in (0,2,4)]
    assert len(run(pfile, "keepdup", "--allow-multiallelic-rsids")) == 8


@pytest.mark.parametrize("extra,legacy,expect_raw", [
    ([], False, True),
    (["--exact-kernel"], False, False),
    (["--cov-mode", "full"], False, False),
    ([], True, False),
])
def test_pgen_jobs(pfile, tmp_path, monkeypatch, extra, legacy, expect_raw):
    # Compare a full sample and two disjoint subsets against independent scans.
    # Only the last job overrides the shared kernel options.
    options = [[]]
    for half in range(2):
        keep = tmp_path / f"keep{half}"
        keep.write_text("".join(f"{i:04d}\n" for i in range(half, 321, 2)))
        options.append(["--keep", str(keep)])
    options[-1].extend(extra)
    for j, opts in enumerate(options):
        assert len(run(pfile, f"ref{j}", *opts)) == 6
    if legacy:
        monkeypatch.delattr(core.cpp_ext, "stage1_pooled_bin_pgen")
    reader_modes = []
    batches = PgenSource.batches

    def track_batches(self, *args, **kwargs):
        reader_modes.append(kwargs.get("raw_dosages", False))
        return batches(self, *args, **kwargs)

    monkeypatch.setattr(PgenSource, "batches", track_batches)
    jobs = tmp_path / "jobs"
    jobs.write_text("".join(f"--out {tmp_path}/j{j} {' '.join(opts)}\n"
                            for j, opts in enumerate(options)))
    cli.main(["--pfile", str(pfile[0]), "--pheno", str(tmp_path/"ph.txt"),
              "--pheno-col", "y", "--blocks", "60", "--batch-size", "3", "--cov-mode", "pooled-only",
              "--jobs", str(jobs), "--threads", "2"])
    assert reader_modes == [expect_raw]
    for path in tmp_path.glob("ref*.*.gz"):
        actual = tmp_path / path.name.replace("ref", "j", 1)
        with gzip.open(path) as a, gzip.open(actual) as b:
            assert a.read() == b.read(), path.name


def test_pgen_compressed_metadata(pfile):
    zstd = pytest.importorskip("zstandard")
    expected = run(pfile, "plain")
    pvar = pfile[0].with_suffix(".pvar")
    compressed = pvar.with_suffix(".pvar.zst")
    compressed.write_bytes(zstd.ZstdCompressor().compress(pvar.read_bytes()))
    with pytest.raises(ValueError, match="exactly one"):
        run(pfile, "ambiguous")
    pvar.unlink()
    assert run(pfile, "compressed", "--fast-inputs") == expected


def test_pgen_missing_and_reordered_samples_full_covariance(pfile, tmp_path):
    # Exercise the legacy NaN path with the jackknife in both scan modes.
    expected = run(pfile, "serial", "--cov-mode", "full", "--no-pipeline")
    actual = run(pfile, "parallel", "--cov-mode", "full", "--fast-inputs")
    assert actual == expected and len(actual) == 6
    for suffix in [".cov.gz", ".cov.scale.gz", ".cov.ids.tsv.gz", ".sigma0.tsv.gz"]:
        with gzip.open(tmp_path / ("serial" + suffix)) as a, gzip.open(tmp_path / ("parallel" + suffix)) as b:
            assert a.read() == b.read()


def test_pgen_errors(pfile):
    psam = pfile[0].with_suffix(".psam")
    original = psam.read_text()
    psam.write_text(original.replace("fam 0001", "fam 0000"))
    with pytest.raises(ValueError, match="PGEN sample IDs are not unique"):
        run(pfile, "dup")
    psam.write_text(original)
    var = pfile[0].with_suffix(".pvar")
    var.write_text(var.read_text().replace("1\t1\trs0", "X\t1\trs0"))
    with pytest.raises(ValueError, match="autosomes"):
        run(pfile, "haploid")
    assert default_width(753861)*753861*8 <= 256 << 20


@pytest.mark.parametrize("mapped", [True, False])
@pytest.mark.parametrize("rank", [1, 6])
def test_raw_dosages_match_nan_kernel(mapped, rank):
    rng = np.random.default_rng(22)
    n = 437
    raw = rng.integers(0, 32769, (n, 19)) / 16384.
    raw[rng.random(raw.shape) < .02] = -9.
    raw[:, 0] = -9.
    raw[:345, 1] = -9.
    raw[:3, 2] = -9.
    raw[:, 4] = 0.
    rows = rng.permutation(n)[:320] if mapped else None
    count = len(rows) if mapped else n
    x = rng.normal(size=(count, rank))
    x[:, 0] = 1
    q = np.linalg.qr(x)[0]
    plan = core.make_pooled_bin_plan(rng.normal(size=count), np.linspace(.05, .95, 19), q)
    expected = core.compute_pooled_binned(np.where(raw == -9., np.nan, raw), plan, rowmap=rows)
    result = core.compute_pooled_binned(raw, plan, rowmap=rows, n_threads=2, pgen_raw=True)
    for a, b in zip(expected, result):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("output", ["gzip", "pcodec"])
def test_store_uses_matched_grid_per_job(pfile, tmp_path, output):
    pytest.importorskip("pcodec")
    if output == "pcodec":
        pytest.importorskip("zstandard")
    from gmoq.store import open_store

    pre, _, y = pfile
    ph = tmp_path / "ph.txt"
    ids = [line.split()[0] for line in ph.read_text().splitlines()[1:]]
    with ph.open("a") as f:
        f.write("unmatched z 10000\n")
    keep = tmp_path / "keep"
    keep.write_text("\n".join(ids[:151] + ["unmatched"]) + "\n")
    out = tmp_path / "sub"
    jobs = tmp_path / "jobs"
    jobs.write_text(f"--out {tmp_path}/all\n--keep {keep} --out {out}\n")
    opts = ["--pfile", str(pre), "--pheno", str(ph), "--pheno-col", "y",
            "--taus", ".1,.5,.9", "--blocks", "20", "--fast-inputs",
            "--cov-mode", "pooled-only", "--output-format", output, "--gmoq-store"]
    cli.main(opts + ["--jobs", str(jobs)])
    cli.main(opts + ["--keep", str(keep), "--out", str(tmp_path/"alone")])
    for prefix, values in [("all", y), ("sub", y[:151]), ("alone", y[:151])]:
        bundle = open_store(tmp_path / (prefix+".gmoq"))
        assert bundle.n_total == len(values)
        expected = np.quantile(values, [.1, .5, .9], method="median_unbiased")
        np.testing.assert_array_equal(bundle.c_grid, expected)
    single = open_store(tmp_path/"alone.gmoq")
    shared = open_store(tmp_path/"sub.gmoq")
    assert shared.manifest == single.manifest
    for chrom in single.chromosomes():
        np.testing.assert_array_equal(single.read_chr(chrom), shared.read_chr(chrom))


def test_store_requires_one_pooled_covariance(pfile, tmp_path, capsys):
    pytest.importorskip("pcodec")
    with pytest.raises(SystemExit):
        run(pfile, "bad", "--cov-mode", "full", "--gmoq-store")
    assert "--gmoq-store requires --cov-mode pooled-only" in capsys.readouterr().err
    ids = [line.split()[0] for line in (tmp_path/"ph.txt").read_text().splitlines()[1:]]
    loco = tmp_path / "y.loco"
    rng = np.random.default_rng(17)
    with loco.open("w") as f:
        f.write("FID_IID " + " ".join(f"{s}_z" for s in ids) + "\n")
        for chrom in (1, 2):
            f.write(str(chrom) + " " + " ".join(map(str, rng.normal(size=len(ids)))) + "\n")
    with pytest.raises(ValueError, match="one chromosome at a time"):
        run(pfile, "multi", "--gmoq-store", "--loco-preds", str(loco))
    assert not (tmp_path/"multi.gmoq").exists()


@pytest.mark.parametrize("mode", ["different", "identical", "single"])
def test_per_trait_pgen_sample_matching(pfile, tmp_path, monkeypatch, mode):
    import json

    table = tmp_path / "panel"
    with table.open("w") as f:
        print("FID IID a b", file=f)
        # Preserve the shuffled order and zero-padded keys of the fixture.
        for j, row in enumerate((tmp_path / "ph.txt").read_text().splitlines()[1:]):
            fid, iid, value = row.split()
            print(fid, iid, "NA" if j < 6 else value,
                  "NA" if j < (6 if mode == "identical" else 13) else -float(value), file=f)
        print("unmatched z 0.7 -1", file=f)

    common = ["--pfile", str(pfile[0]), "--pheno", str(table), "--cov-mode", "pooled-only",
              "--blocks", "60", "--threads", "2", "--batch-size", "4"]
    cols = ["a"] if mode == "single" else ["a", "b"]
    reads = []
    batches = PgenSource.batches

    def count(self, *args, **kwargs):
        reads.append(len(args[0]))
        yield from batches(self, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(PgenSource, "batches", count)
        cli.main(common + ["--pheno-cols", ",".join(cols), "--per-trait-samples",
                           "--out", str(tmp_path / "combined")])
    assert reads == [269]
    for col in cols:
        prefix = "combined" if mode == "single" else f"combined.{col}"
        solo = tmp_path / "solo" / prefix
        cli.main(common + ["--pheno-col", col, "--out", str(solo)])
        for suffix in (".stage1.tsv.gz", ".sigma0.tsv.gz", ".sigma0.meta.json", ".cov.meta.json"):
            a = tmp_path / (prefix + suffix)
            b = solo.parent / a.name
            if suffix.endswith(".gz"):
                with gzip.open(a) as x, gzip.open(b) as y:
                    assert x.read() == y.read()
            else:
                assert json.loads(a.read_text()) == json.loads(b.read_text())
        expected = 262 if mode == "different" and col == "b" else 269
        assert json.loads((tmp_path / (prefix + ".sigma0.meta.json")).read_text())["n_samples"] == expected
