"""The optional numeric reader preserves analysis rows, values and flags."""
import numpy as np
import pytest
from gmoq import cli


def compare(monkeypatch, *args):
    warnings = []
    monkeypatch.setattr(cli, "_warn_dropped_and_suspect",
                        lambda drop, suspect: warnings.append((drop, suspect)))
    ref = cli.load_analysis_inputs(*args)
    got = cli.load_analysis_inputs(*args, fast=True)
    assert ref[0] == got[0] and ref[4] == got[4]
    assert list(ref[2]) == list(got[2])
    for name in ref[2]:
        np.testing.assert_array_equal(ref[2][name], got[2][name])
    np.testing.assert_array_equal(ref[3], got[3])
    assert len(warnings) == 2 and warnings[0] == warnings[1]
    return got


def test_alignment_and_exclusions(tmp_path, monkeypatch):
    ph, cov, keep = (tmp_path / p for p in ("ph", "cov", "keep"))
    ph.write_text("IID FID y z ignored\n"
                  "a 01 1e-9 -9 #yes\nb 1 -9.0 NA no\nc id3 4 3 yes\n"
                  "d id4 3 4 no\ne id5 4 nan yes\nf id6 5 6 no\ng 007 7 8 no\n")
    cov.write_text("FID IID pc1 pc2 label\n"
                   "007 g .1 -.2 cat\n1 b 5 6 dog\n01 a 0 0 dog\n"
                   "id4 d NA 1 cat\n01 a 2 -9 dog\nid5 e nan 1 dog\n")
    keep.write_text("007\n01\nid3\n1\nid4\nid5\n")
    got = compare(monkeypatch, ph, ["z", "y"], cov, keep, ["pc2", "pc1"])
    assert got[0] == ["01", "007"]
    assert got[1] == []  # numeric path exercised
    assert got[4] == ["pc2", "pc1"]


@pytest.mark.parametrize("extra", ["", "b 2 NA\n", "b 2 1.25\n", "b bad 2\n", "b 2\n"])
def test_no_covariates_and_fallback(tmp_path, monkeypatch, extra):
    ph = tmp_path / "ph"
    ph.write_text("FID y z\na 1.2345678901234567 1\n" + extra)
    got = compare(monkeypatch, ph, ["y", "z"], None)
    if "bad" in extra or extra == "b 2\n":
        assert got[1]  # general reader


def test_duplicate_check_kept_for_identical_order():
    with pytest.raises(ValueError, match="not unique"):
        cli.match_samples(["01", "01"], ["01", "01"])
    keep, rows = cli.match_samples(["01", "1"], ["01", "1"])
    assert keep.tolist() == [True, True] and rows.tolist() == [0, 1]


def test_shared_sample_index_preserves_order_and_exclusions():
    samples = ["01", "1", "a", "b"]
    index = cli._index_genotype_samples(samples, "PGEN")
    for ids, mask, rows in [
        (["b", "missing", "01", "1"], [True, False, True, True], [3, 0, 1]),
        (["missing"], [False], []),
        (samples, [True] * 4, [0, 1, 2, 3]),
    ]:
        keep, indices = cli.match_samples(samples, ids, "PGEN", sample_index=index)
        assert keep.tolist() == mask and indices.tolist() == rows
        assert keep.dtype == np.bool_ and indices.dtype == np.int64
    with pytest.raises(ValueError, match="Phenotype sample IDs are not unique"):
        cli.match_samples(samples, ["b", "b"], "PGEN", sample_index=index)
    with pytest.raises(ValueError, match="PGEN sample IDs are not unique"):
        cli._index_genotype_samples(samples + ["01"], "PGEN")


@pytest.mark.parametrize("partial", [False, True])
def test_numeric_selection_owns_its_values(tmp_path, partial):
    ph, cov, keep = (tmp_path / p for p in ("ph", "cov", "keep"))
    ph.write_text("FID y z\n01 1 2\n1 3 4\n2 5 6\n")
    cov.write_text("FID a\n1 11\n2 12\n01 10\n")
    keep.write_text("01\n1\n")
    tables = {ph: cli._read_numeric_table(ph, ["z", "y"]),
              cov: cli._read_numeric_table(cov, None, covariates=True)}

    def reader(path, *args, **kwargs):
        return tables[path]

    for _ in range(2):
        ids, _, ys, x, _ = cli.load_analysis_inputs(
            ph, ["z", "y"], cov, keep if partial else None, fast=True, numeric_reader=reader)
        n = 2 if partial else 3
        assert ids == ["01", "1", "2"][:n]
        np.testing.assert_array_equal(x[:, 1], [10, 11, 12][:n])
        np.testing.assert_array_equal(ys["z"], [2, 4, 6][:n])
        np.testing.assert_array_equal(ys["y"], [1, 3, 5][:n])
        x[0, 1] = ys["y"][0] = 99.
