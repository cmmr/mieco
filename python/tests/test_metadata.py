# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Functions of sample metadata: the forms that it can be given in, and what a call says of it.

That the results are R's is tested in test_parity.py.
"""

import logging
import subprocess
import sys

import numpy as np
import pytest

import mieco

X = np.array([3.1, 2.2, 4.5, 1.7, 5.0, 2.9, 3.3, 0.4])
TWO = ["a", "b"] * 4


def test_a_dict_of_columns():
    data = {"site": TWO, "day": np.arange(8), "dose": [1.5, None] * 4, "used": [True, False] * 4}
    r = mieco.alpha_ttest(X, "site", data)
    assert r.fn == "alpha_ttest" and r["group1"].values == ["a"]
    assert np.array_equal(r["p_value"].values, mieco.alpha_ttest(X, TWO)["p_value"].values)
    assert mieco.alpha_ttest(X, "used", data)["group1"].values == ["FALSE"]
    assert mieco.alpha_ttest(X, np.array([2, 10] * 4))["group2"].values == ["10"]
    # Its samples by name: in `.sample`, whatever the order.
    pd = pytest.importorskip("pandas")
    x = pd.Series(X, [f"s{i}" for i in range(8)], name="richness")
    turned = {".sample": [f"s{i}" for i in range(8)][::-1], "site": TWO[::-1]}
    named = mieco.alpha_ttest(x, "site", turned)
    assert np.array_equal(named["p_value"].values, r["p_value"].values)
    # A Series is called by its name, and anything else "x".
    assert (named["metric"].values, r["metric"].values) == (["richness"], ["x"])
    # Rows for other samples are left out.
    assert mieco.alpha_ttest(x[:4], "site", turned).attrs["n_samples"] == 4


def test_what_is_no_table_of_columns():
    with pytest.raises(mieco.InputError, match="as many values as each other: 'a' has 8, 'b' has 1") as e:
        mieco.alpha_ttest(X, "a", {"a": TWO, "b": [1]})
    assert e.value.arg == "data"
    with pytest.raises(mieco.InputError, match="the column 'a'"):
        mieco.alpha_ttest(X, "a", {"a": [TWO]})
    with pytest.raises(mieco.InputError, match="must be a data.frame, matrix, vector, or factor") as e:
        mieco.alpha_ttest(X, "a", mieco.Node("list", []))
    assert e.value.arg == "data"


def test_categories_and_dates():
    pd = pytest.importorskip("pandas")
    df = pd.DataFrame(
        {
            "cat": pd.Categorical(TWO, ["c", "b", "a"]),
            "when": pd.to_datetime(["2024-02-29", "2023-12-31"] * 4),
        }
    )
    assert mieco.alpha_ttest(X, "cat", df)["group1"].values == ["b"]  # the levels' order, those that occur
    assert mieco.alpha_ttest(X, "when", df)["group1"].values == ["2023-12-31"]


def test_a_missing_value_leaves_its_sample_out():
    pd = pytest.importorskip("pandas")
    x = pd.Series(X, list("stuvwxyz"))
    with pytest.warns(mieco.MiecoWarning, match="1 sample with a missing value") as w:
        r = mieco.alpha_ttest(x, "site", pd.DataFrame({"site": [None, *TWO[1:]]}, list("stuvwxyz")))
    m = w[0].message
    assert (m.kind, m.samples, m.columns, m.n_dropped, m.n_used) == ("mieco_na_dropped", ["s"], ["site"], 1, 7)
    assert r.attrs["n_samples"] == 7
    # Without names: by position, from 1.
    with pytest.warns(mieco.MiecoWarning) as w:
        mieco.alpha_ttest(X, [None, *TWO[1:]])
    assert (w[0].message.samples, w[0].message.columns) == (["1"], ["groups"])


def test_an_error_names_its_samples_and_columns():
    pd = pytest.importorskip("pandas")
    x = pd.Series(X, list("stuvwxyz"))
    df = pd.DataFrame({"site": TWO}, list("stuvwxyz"))
    with pytest.raises(mieco.InputError, match="2 samples in `x` have no row in `data`: 's', 't'") as e:
        mieco.alpha_ttest(x, "site", df[2:])
    assert (e.value.kind, e.value.arg, e.value.sample, e.value.samples, e.value.columns) == ("mieco_match_error", "data", "s", ["s", "t"], None)
    with pytest.raises(mieco.InputError, match="Every sample has a missing value") as e:
        mieco.alpha_ttest(x, "site", pd.DataFrame({"site": [None] * 8}, list("stuvwxyz")))
    assert (e.value.kind, len(e.value.samples), e.value.columns) == ("mieco_na_error", 8, ["site"])


def test_messages_are_logged(caplog):
    with caplog.at_level(logging.INFO, "mieco"):
        mieco.alpha_wilcoxon(X, TWO, subjects=[1, 1, 2, 2, 3, 3, 4, 5])
    assert caplog.messages == ['2 subjects with a sample in only one of "a" and "b" were left out of the paired test.']


def test_a_split():
    data = {"site": TWO, "part": ["u"] * 4 + ["v"] * 3 + ["w"]}
    r = mieco.alpha_kruskal(X, "site", data, split="part")
    assert r.kind == ["alpha_kruskal", "alpha_test", "split"]
    assert r["part"].values == ["u", "v", "w"]
    assert r["reason"].values == [None, None, "It has one sample, and at least two are needed."]
    assert mieco.is_na(r["p_adjusted"].values).tolist() == [False, False, True]
    assert r.history[-1]["split"] == {"by": "part", "n_levels": 3, "n_tested": 2, "adjust": "all", "p_adjust": "holm"}
    fits = r.node.attrs["fits"]
    assert fits.names == ["u", "v"]
    assert mieco.Result(fits.get("u")).history[-1]["split"] == {"by": "part", "level": "u"}
    with pytest.raises(mieco.InputError, match="has one value in each level of the split"):
        mieco.alpha_kruskal(X, "site", data, split="site")
    pytest.importorskip("pandas")
    assert r.to_frame().shape == (3, 10)


def test_a_model():
    """A formula is text, and the values of other variables a dict."""
    data = {"g": ["p", "q", "r"] * 8, "day": [0, 1, 4, 9] * 6, "id": [k // 4 for k in range(24)]}
    x = np.arange(24) * 37 % 97 / 97
    r = mieco.alpha_lm(x, "~ g * day", data, term="g", pairwise=True, at={"day": [0, 9]})
    pairs = mieco.Result(r.node.attrs["pairwise"])
    assert pairs["day"].values.tolist() == [0, 0, 0, 9, 9, 9] and pairs["group2"].values == ["q", "r", "r"] * 2
    assert r.history[-1]["args"] == {"formula": "~ g * day", "term": "g", "pairwise": True}
    assert mieco.alpha_lm(x, "~ g + (1 | id)", data).attrs["random"] == "id"
    with pytest.raises(mieco.InputError, match="has a smooth term") as e:
        mieco.alpha_lm(x, "~ g + s(day)", data)
    assert e.value.arg == "formula"


def test_sets_by_name():
    """The sets of varpart(), as `sets` or as arguments of any other name (R's `...`)."""
    data = {"g": ["p", "q", "r"] * 8, "day": [0, 1, 4, 9] * 6, "age": [k * 31 % 23 for k in range(24)]}
    counts = np.arange(120).reshape(24, 5) * 7919 % 41
    a = mieco.varpart(counts, data=data, sets={"who": ["g", "day"], "age": ["age"]}, norm="hellinger")
    b = mieco.varpart(counts, data=data, who="~ g + day", age=np.array(data["age"]), norm="hellinger")
    assert a["sets"].values == ["who", "age", "who & age", "residuals"]
    assert a["r_squared"].values.tolist() == pytest.approx(b["r_squared"].values.tolist(), abs=1e-12)
    pytest.importorskip("pandas")
    assert a.to_frame().shape == (4, 6)


def test_only_r_orders_times():
    with pytest.raises(mieco.NotNativeError) as e:
        mieco.alpha_ttest(X, mieco.Node("double", np.array([1.0, 2.0] * 4), {"class": mieco.Node("string", ["POSIXct", "POSIXt"])}))
    assert e.value.arg == "groups"


def test_without_pandas():
    """A dict of columns needs no pandas."""
    code = (
        "import sys; sys.modules['pandas'] = None\n"
        "import mieco\n"
        "r = mieco.alpha_ttest([3., 2, 4, 1, 5], 'g', {'g': list('ababa')})\n"
        "print(r['group1'].values, isinstance(r.values, dict))"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert (out.stdout.split(), out.stderr) == (["['a']", "True"], "")
