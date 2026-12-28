"""PLINK 2 input tests. Exercise true fractional dosages and shuffled sample sets."""
import csv
import gzip
import numpy as np
import pytest

from gmoq import cli, core
from gmoq.pgen import default_width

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
    if getattr(core.cpp_ext, "HAVE_BLOOD", False):
        assert run(pfile, "blood", "--blood") == rows


def test_pgen_jobs(pfile, tmp_path):
    keep = tmp_path / "keep"
    keep.write_text("".join(f"{i:04d}\n" for i in range(260)))
    a = run(pfile, "first")
    b = run(pfile, "second", "--keep", str(keep))
    jobs = tmp_path / "jobs"
    jobs.write_text(f"--out {tmp_path}/j1\n--keep {keep} --out {tmp_path}/j2\n")
    cli.main(["--pfile", str(pfile[0]), "--pheno", str(tmp_path/"ph.txt"),
              "--pheno-col", "y", "--blocks", "60", "--batch-size", "3", "--cov-mode", "pooled-only",
              "--jobs", str(jobs), "--threads", "2"])
    for j, ref in enumerate([a,b],1):
        with gzip.open(tmp_path / f"j{j}.stage1.tsv.gz","rt") as f:
            assert list(csv.DictReader(f, delimiter="\t")) == ref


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
    for blood in ([False, True] if getattr(core.cpp_ext, "HAVE_BLOOD", False) else [False]):
        result = core.compute_pooled_binned(raw, plan, rowmap=rows, n_threads=2,
                                            blood=blood, pgen_raw=True)
        for a, b in zip(expected, result):
            np.testing.assert_array_equal(a, b)
