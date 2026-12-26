# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Functions of features and of other results, given what Python has.

test_parity.py holds their results to R's.
"""

import numpy as np
import pytest

from conftest import DATA
from test_parity import SAME_BITS, close, metadata, table

import mieco

X = (np.arange(56) * 7919 % 101).reshape(8, 7)
TWO = ["a", "b"] * 4


def test_a_table_in_any_layout_gives_the_same_tests():
    r = mieco.da_wilcoxon(X, TWO, norm="percent")
    assert r["feature"].values == [str(k) for k in range(1, 8)]
    for table in (np.asfortranarray(X), X.astype(float), X.tolist()):
        assert np.array_equal(mieco.da_wilcoxon(table, TWO, norm="percent")["p_value"].values, r["p_value"].values)
    turned = mieco.da_wilcoxon(X.T, TWO, norm="percent", margin=2)
    assert np.array_equal(turned["gfc"].values, r["gfc"].values)
    sparse = pytest.importorskip("scipy.sparse")
    assert np.array_equal(mieco.da_wilcoxon(sparse.csr_array(X), TWO, norm="percent")["w"].values, r["w"].values)


def test_a_level_that_lacks_a_feature_says_so():
    x = X.copy()
    x[:4, 1] = 0
    r = mieco.da_ttest(x, "g", {"g": TWO, "s": ["u"] * 4 + ["v"] * 4}, split="s", norm="percent")
    assert r["reason"].values[6] == "Absent: 0 in every sample of this level."
    assert r["feature"].values[6] == "2" and mieco.is_na(r["p_value"].values)[6]


def test_letters_of_p_values_and_of_results():
    pd = pytest.importorskip("pandas")
    assert mieco.pairwise_letters(pd.Series([0.01, 0.2, 0.03], ["a-b", "a-c", "b-c"]))["letters"].values == ["a", "b", "a"]
    pairs = pd.DataFrame({"group1": ["a", "a", "b"], "group2": ["b", "c", "c"], "p_value": [0.01, 0.2, 0.03]})
    assert mieco.pairwise_letters(pairs)["letters"].values == ["a", "b", "a"]
    k = mieco.alpha_kruskal(X.astype(float), ["a", "b", "c", "d"] * 2, pairwise=True)
    assert mieco.pairwise_letters({"u": k, "v": k})["test"].values == ["u"] * 28 + ["v"] * 28
    with pytest.raises(mieco.InputError) as e:
        mieco.pairwise_letters(mieco.alpha_kruskal(X.astype(float), TWO))
    assert e.value.arg == "x"


def test_power():
    assert mieco.alpha_power(effect_size=0.5, power=0.8).attrs["size_required"] == 64
    drawn = mieco.alpha_power(X[:, 0].astype(float), TWO, test="wilcoxon", n_draws=5)
    assert drawn.attrs["n_draws"] == 5


# Every model's predict(), against R's: data/predict-<model>-<type>.moxi.
PREDICTED = sorted(p.name[len("predict-"):-len(".moxi")].rsplit("-", 1) for p in DATA.glob("predict-*.moxi"))


@pytest.mark.parametrize("model,type", PREDICTED)
@pytest.mark.filterwarnings("ignore::mieco.MiecoWarning")
def test_a_fitted_model_says_of_new_samples_what_it_says_in_r(model, type):
    fit = mieco.read_result(DATA / f"{model}.moxi")
    new, args = table("new.tsv"), {"type": type}
    if model.startswith("splsda"):
        args["prediction"] = "centroids"
    if model.startswith("diablo"):
        new, args["vote"] = {"few": new, "first": new}, "majority"
    if model in ("coda_lasso", "elastic_net-given"):
        args["data"] = metadata("new_meta.tsv")
    got, want = fit.predict(new, **args).node, mieco.read_result(DATA / f"predict-{model}-{type}.moxi").node
    assert got.identical(want) if SAME_BITS else close(got, want, (1e-9, 1e-9))


def test_predict_says_what_is_wrong():
    fit = mieco.read_result(DATA / "random_forest.moxi")
    with pytest.raises(mieco.InputError, match="`counts` has no feature names, and 7 features where the forest has 8"):
        fit.predict(X)
    with pytest.raises(mieco.InputError, match=r"`predict\(\)` has no argument `typ`"):
        fit.predict(X, typ="prob")
    with pytest.raises(mieco.InputError, match="This result is not a model"):
        mieco.shannon(X).predict(X)


def test_valencia_has_its_own_centroids():
    r = mieco.valencia(table("vaginal.tsv"))
    assert r["type"].node.attrs["levels"].values[0] == "I-A"
    assert "args" not in r.history[0] and "centroids" not in str(r.history)


def test_a_number_that_sizes_memory_has_an_upper_bound():
    with pytest.raises(mieco.InputError, match="`n_trees` must be at most 1,000,000.") as e:
        mieco.random_forest(X, TWO, n_trees=3e9)
    assert e.value.arg == "n_trees"
