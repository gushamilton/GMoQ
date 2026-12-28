"""Common-sample pooled fits must reproduce independent trait estimates."""
import numpy as np
import pytest

from gmoq import core


@pytest.mark.parametrize("raw", [False, True])
@pytest.mark.parametrize("rank,intercept", [(1, True), (3, False), (11, True)])
@pytest.mark.parametrize("mapping", ["full", "subset", "permuted"])
def test_joint_bins_match_separate_plans(raw, rank, intercept, mapping):
    rng = np.random.default_rng(718)
    n = 2147
    rows = None
    if mapping != "full":
        rows = rng.choice(n + 57, size=n, replace=False)
        if mapping == "subset":
            rows.sort()
    x = rng.normal(size=(n, rank))
    if intercept:
        x[:, 0] = 1.
    q = np.linalg.qr(x)[0]
    taus = np.array([.75, .25, .9, .1, .5])
    traits = [rng.normal(size=n), rng.normal(size=n).round(1), x[:, -1] + rng.normal(size=n)]
    plans = []
    for y in traits:
        plans.append(core.make_pooled_bin_plan(y, taus, q, share=plans[0] if plans else None))
    missing = -9. if raw else np.nan
    g = rng.uniform(0, 2, size=(n if rows is None else n + 57, 19))
    g[rng.random(size=g.shape) < .075] = missing
    g[:, 0] = missing
    g[:, 1] = 1.
    g[:, 2] = 0.
    g[:2, 2] = 1.
    g[99:, 3] = missing
    g[:12, 4] = missing
    if not raw:
        g[100:109, 5] = np.inf
        g[110:119, 7] = -np.inf
    for cols in (0, 3, 19):
        block = g[:, :cols]
        joint = core._compute_pooled_many(block, plans, 2, rows, raw)
        assert len(joint) == len(traits)
        for y, plan, (beta, d) in zip(traits, plans, joint):
            standalone = core.make_pooled_bin_plan(y, taus, q)
            np.testing.assert_array_equal(standalone.sigma0(), plan.sigma0())
            expected = core.compute_pooled_binned(
                block, standalone, n_threads=2, rowmap=rows, pgen_raw=raw)
            np.testing.assert_array_equal(beta, expected[0])
            np.testing.assert_array_equal(d, expected[1])


def test_pooled_group_checks_basis_and_grid():
    rng = np.random.default_rng(717)
    q = np.linalg.qr(rng.normal(size=(250, 3)))[0]
    y = rng.normal(size=len(q))
    taus = np.array([.1, .5, .9])
    g = rng.uniform(0, 2, size=(len(q), 9))
    first = core.make_pooled_bin_plan(y, taus, q)
    with pytest.raises(RuntimeError, match="identical covariates"):
        core.make_pooled_bin_plan(y, taus, q[::-1], share=first)
    other = core.make_pooled_bin_plan(y, taus, -q)
    shorter = core.make_pooled_bin_plan(y, taus[:2], q, share=first)
    for incompatible in (other, shorter):
        with pytest.raises(RuntimeError, match="share a basis"):
            core._compute_pooled_many(g, [first, incompatible], 1, None, False)
    with pytest.raises(RuntimeError, match="Expected a pooled plan"):
        core._compute_pooled_many(g, [], 1, None, False)
    second = core.make_pooled_bin_plan(-y, taus, q, share=first)
    del first
    beta, d = core.compute_pooled_binned(g, second)
    assert np.isfinite(beta).all() and np.isfinite(d).all()
