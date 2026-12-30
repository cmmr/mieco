# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Tests of distances: the forms that distances, groups and terms can be given in.

That the results are R's is tested in test_parity.py.
"""

import numpy as np
import pytest

import mieco

POINTS = np.array([[(7 * i) % 11, (5 * i * i) % 13] for i in range(12)], np.float64)
D = np.sqrt(((POINTS[:, None] - POINTS[None]) ** 2).sum(-1)) / 20
GROUPS = ["a", "b", "c"] * 4
DATA = {"g": GROUPS, "v": np.arange(12.0), "w": POINTS[:, 1]}


def p(result):
    return result["p_value"].values[0]


def test_groups_and_models():
    r = mieco.permanova(D, groups=GROUPS, permutations=99, seed=3)
    assert p(r) == p(mieco.permanova(D, "~ g", DATA, permutations=99, seed=3)) == p(mieco.permanova(D, "g", DATA, permutations=99, seed=3))
    assert r["statistic"].names == ["F"] and np.shape(r.attrs["f_perm"]) == (99,)
    pairs = mieco.anosim(D, "g", DATA, permutations=19, pairwise=True)["pairwise"]
    assert pairs.dimnames[0] == ["a-b", "a-c", "b-c"]
    with pytest.raises(mieco.InputError, match="Not found in `data`: 'x'") as e:
        mieco.permanova(D, "~ x", DATA)
    assert e.value.arg == "formula"


def test_a_table_of_pandas():
    pd = pytest.importorskip("pandas")
    ids = [f"s{i}" for i in range(12)]
    df = pd.DataFrame(DATA, ids)
    r = mieco.mrpp(pd.DataFrame(D, ids, ids), "g", df.iloc[::-1], permutations=19)
    assert p(r) == p(mieco.mrpp(D, "g", DATA, permutations=19))


def test_what_distances_are_compared_with():
    other = np.abs(np.subtract.outer(DATA["v"], DATA["v"]))
    r = mieco.mantel(D, other, permutations=99)
    assert p(r) == p(mieco.mantel(D, DATA["v"], permutations=99)) == p(mieco.mantel(D, "v", DATA, permutations=99))
    # Terms by name, and those of a formula.
    r = mieco.mantel_regression(D, data=DATA, formula="~ w", far=other, permutations=9)
    assert r["coefficients"]["term"].values == ["(Intercept)", "w", "far"]
    # (As many as there are, by name: these are all one.)
    many = {f"t{k}": other for k in range(40)}
    with pytest.raises(mieco.InputError, match="Collinear terms: 't1', 't2'"):
        mieco.mantel_regression(D, **many)


def test_several_matrices():
    r = mieco.mirkat([D, D**2], "v", DATA, permutations=19)
    assert r["kernels"]["metric"].values == ["dm1", "dm2"]
    assert mieco.mirkat({"near": D, "far": D**2}, "v", DATA, permutations=19)["kernels"]["metric"].values == ["near", "far"]
