# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Functions of features and of other results, given what Python has.

test_parity.py holds their results to R's.
"""

import os
import platform
import subprocess
import sysconfig
from pathlib import Path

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


@pytest.mark.parametrize("model", ["coda_lasso", "elastic_net-given"])
def test_covariates_are_the_samples_by_name(model):
    """In any order; by position only without names; and of the types of the fit."""
    fit, new, meta = mieco.read_result(DATA / f"{model}.moxi"), table("new.tsv"), metadata("new_meta.tsv")
    want = fit.predict(new, data=meta).values
    assert len(set(want)) > 1
    assert (fit.predict(new, data=meta.iloc[::-1]).values == want).all()
    assert (fit.predict(new, given=meta.iloc[::-1]).values == want).all()
    assert (fit.predict(new.iloc[::-1], data=meta).values == want[::-1]).all()
    assert (fit.predict(new, data=meta.reset_index(drop=True)).values == want).all()
    assert (fit.predict(new, data={name: list(meta[name]) for name in meta}).values == want).all()
    with pytest.raises(mieco.InputError, match="1 sample in `counts` has no row in `data`: 'new2'") as e:
        fit.predict(new, data=meta.drop(index="new2"))
    assert (e.value.arg, e.value.samples) == ("data", ["new2"])
    for arg in ("data", "given"):
        with pytest.raises(mieco.InputError, match=f"Not found in `{arg}`: 'day'") as e:
            fit.predict(new, **{arg: meta.drop(columns="day")})
        assert e.value.arg == arg
    with pytest.raises(mieco.InputError, match="had in the fit: 'day' is text, not numbers") as e:
        fit.predict(new, data=meta.assign(day=[f"day {d}" for d in meta["day"]]))
    assert (e.value.arg, e.value.columns) == ("data", ["day"])


@pytest.mark.filterwarnings("ignore::mieco.MiecoWarning")
def test_a_study_of_new_samples():
    """A Dataset gives predict() its counts, and its metadata where it is ``data`` or ``given``."""
    study = mieco.Dataset(table("new.tsv"), data=metadata("new_meta.tsv").iloc[::-1])
    covariates = {"data": metadata("new_meta.tsv")}
    for model, args, more in (("coda_lasso", covariates, {"data": study}), ("coda_lasso", covariates, {"given": study}), ("random_forest", {}, {})):
        fit = mieco.read_result(DATA / f"{model}.moxi")
        assert fit.predict(study, **more).node.identical(fit.predict(table("new.tsv"), **args).node)


@pytest.mark.parametrize("model,type", PREDICTED)
def test_the_command_says_of_new_samples_what_predict_does(model, type, tmp_path):
    """``mieco predict`` on the same files: its table and its result file."""
    program = Path(sysconfig.get_path("scripts")) / ("mieco.exe" if os.name == "nt" else "mieco")
    if not program.exists():
        pytest.skip("built without it")
    new, more = str(DATA / "new.tsv"), []
    if model.startswith("splsda"):
        more = ["--prediction", "centroids"]
    if model in ("coda_lasso", "elastic_net-given"):
        # (By the samples' names, whatever their order.)
        head, *rows = (DATA / "new_meta.tsv").read_text(encoding="utf-8").splitlines()
        (tmp_path / "turned.tsv").write_text("\n".join([head, *rows[::-1]]) + "\n", encoding="utf-8")
        more = ["--data", "turned.tsv"]
    counts = [f"few={new}", f"first={new}", "--vote", "majority"] if model.startswith("diablo") else [new]
    words = ["predict", "--model", str(DATA / f"{model}.moxi"), "--counts", *counts, "--samples", "rows", "--type", type, *more]
    done = subprocess.run([str(program), *words, "--out", "-", "--result", "said.moxi"], cwd=tmp_path, check=True, capture_output=True, text=True, encoding="utf-8")
    got, want = mieco.read_result(tmp_path / "said.moxi").node, mieco.read_result(DATA / f"predict-{model}-{type}.moxi").node
    assert got.identical(want) if SAME_BITS else close(got, want, (1e-9, 1e-9))
    lines = [line.split("\t") for line in done.stdout.splitlines()]
    blocks = model.startswith("diablo") and type in ("scores", "dummy")
    assert lines[0][: 1 + blocks] == ["block", "sample"][1 - blocks :]
    assert [line[blocks] for line in lines[1:]] == [f"new{k}" for k in range(1, 6)] * (1 + blocks)


def test_predict_is_described():
    """``mieco.schema("predict")``: by its name alone, for it is no function."""
    entry = mieco.schema("predict")
    assert "predict" not in mieco.schema() and "predict" not in mieco.functions()
    assert set(entry["kinds"]) == {"coda_lasso", "coda_lasso_pairwise", "diablo", "elastic_net", "random_forest", "splsda"}
    assert [a["name"] for a in entry["kinds"]["random_forest"]["args"]] == ["type", "margin", "cpus"]
    fit = mieco.read_result(DATA / "random_forest.moxi")
    assert mieco.check("predict", {"type": "pr"}, kind=fit) == {"type": "prob"}
    with pytest.raises(mieco.InputError, match="has no argument `vote` for a result of kind \"random_forest\"") as e:
        mieco.check("predict", {"vote": "majority"}, kind=fit)
    assert (e.value.arg, e.value.code) == ("vote", "unknown_argument")
    with pytest.raises(mieco.InputError, match="`model` is not a fitted model") as e:
        mieco.check("predict", {}, kind=mieco.shannon(X))
    assert (e.value.arg, e.value.code) == ("model", "bad_kind")


@pytest.mark.filterwarnings("ignore::mieco.MiecoWarning")
def test_settings_of_the_forest():
    """feature_volatility() names those that R passes on in ``...``."""
    few = {"n_trees": 5, "n_bootstraps": 5, "seed": 1}
    days = [0.0, 1.0, 2.0, 3.0] * 2
    for folds in (0, 2):
        r = mieco.feature_volatility(X, "s", "day", data={"s": TWO, "day": days}, n_folds=folds, max_depth=1, test_size=0, **few)
        assert mieco.is_na(r["forest"]["predictions"]["predicted"].values).all() == (folds == 0)
    with pytest.raises(TypeError, match="class_weight"):
        mieco.feature_volatility(X, TWO, days, class_weight="balanced", **few)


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


def test_methods_text_says_who_ran_the_analyses():
    ord = mieco.read_result(DATA / "wide_ord.moxi")
    r = mieco.methods_text(ord)
    assert r.names[0] == "text" and r.names[-1] == "gower1966"
    last = f"Analyses were run with the Python package mieco (version {mieco._core.version()}) in Python {platform.python_version()}."
    assert r.values[0].endswith(last)
    assert "Samples were ordinated by Principal Coordinates Analysis (`pcoa(" in mieco.methods_text(ord, format="markdown").values[0]
    with pytest.raises(mieco.InputError, match="`x` has no history"):
        mieco.methods_text(mieco.list_norms())


def test_methods_text_has_the_columns_that_it_has_in_r():
    pytest.importorskip("pandas")
    assert list(mieco.methods_text(mieco.read_result(DATA / "wide_ord.moxi")).to_frame()) == ["key", "text"]


def test_what_lists_mieco_has_names_its_functions():
    assert mieco.list_dist_tests(val="func").values["permanova"] == "permanova"
    assert mieco.list_metrics(val="list").values["faith"]["func"] == "faith"
    assert set(mieco.list_metrics("alpha", val="id").values) <= set(mieco.functions())


def test_a_method_is_found_by_any_of_its_names():
    r = mieco.match_metric("otus").values
    assert r["id"] == "observed" and r["func"] == "observed" and r["phylo"] is False and "counts" in r["params"]
    assert mieco.match_da_test("ANCOM-BC2").values["id"] == "ancombc2"
    with pytest.raises(mieco.InputError, match='`test = "anosim"` does not match any option: mantel, ') as e:
        mieco.match_dist_test("anosim", groups="numeric")
    assert e.value.arg == "test"


def test_a_level_of_a_split_result_is_the_result_that_it_would_be_alone():
    r = mieco.read_result(DATA / "alpha_kruskal-split.moxi")
    one = mieco.split_level(r, "left")
    assert one.node == r.node.attrs["fits"].get("left") and mieco.split_level(r, 1) == one
    with pytest.raises(mieco.InputError, match="has no result"):
        mieco.split_level(r, "none")
