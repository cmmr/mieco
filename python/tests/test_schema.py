# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""mieco.schema(), check() and resolve(): what R's functions of these names say, in Python."""

import json
import math
import pickle
from pathlib import Path

import pytest

import mieco
from mieco import _schema

DATA = Path(__file__).parent / "data"


def from_file():
    """The entries of schema.json with their arguments and choices in place."""
    doc = _schema.document()

    def values(x):
        if isinstance(x, dict):
            return {k: values(v) for k, v in x.items()}
        if isinstance(x, list):
            return [values(v) for v in x]
        return {"Inf": math.inf, "-Inf": -math.inf}.get(x, x) if isinstance(x, str) else x

    def argument(key):
        p = dict(doc["arguments"][key])
        if "from" in p:
            p["choices"] = [{k: v for k, v in doc["registries"][p["from"]][c].items()} for c in p["choices"]]
        return p

    def entry(e):
        e = dict(e)
        e["params"] = [argument(k) for k in e["params"]]
        if "args" in e.get("split", {}):
            e["split"] = {**e["split"], "args": [argument(k) for k in e["split"]["args"]]}
        for kind, k in e.get("kinds", {}).items():
            k = {**k, "args": [argument(a) for a in k["args"]]}
            if "args" in k.get("split", {}):
                k["split"] = {**k["split"], "args": [argument(a) for a in k["split"]["args"]]}
            e["kinds"] = {**e["kinds"], kind: k}
        return values(e)

    return {fn: entry(e) for fn, e in doc["functions"].items()}


def differences(a, b, at=""):
    """Where two values differ, the numbers to 15 digits."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                yield f"{at}.{k}: only in {'the file' if k in b else 'the core'}"
            else:
                yield from differences(a[k], b[k], f"{at}.{k}")
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            yield from differences(x, y, f"{at}[{i}]")
    elif isinstance(a, float) and isinstance(b, (int, float)) and not isinstance(b, bool):
        if a != b and not math.isclose(a, b, rel_tol=1e-14):
            yield f"{at}: {a} {b}"
    elif a != b:
        yield f"{at}: {a!r} {b!r}"


def test_schema():
    entries = mieco.schema()
    # Those that Python runs are among them.
    assert set(mieco.functions()) <= set(entries)
    wrong = [d for fn, e in from_file().items() for d in differences({k: v for k, v in entries[fn].items() if k != "schema_version"}, e, fn)]
    assert wrong == []
    assert set(entries) == set(from_file())
    assert {e["schema_version"] for e in entries.values()} == {_schema.document()["schema_version"]}
    assert mieco.schema("permanova") == entries["permanova"]
    # The caller's to change.
    mieco.schema("permanova")["params"].clear()
    assert mieco.schema("permanova") == entries["permanova"]
    json.dumps(entries)
    with pytest.raises(mieco.InputError, match="`nope` is not a function") as e:
        mieco.schema("nope")
    assert e.value.arg == "fn"


@pytest.mark.parametrize("call", [pytest.param(c, id=f"{i}-{c['fn']}") for i, c in enumerate(json.loads((DATA / "schema_calls.json").read_text(encoding="utf-8")))])
def test_same_as_r(call):
    asked = {k: call[k] for k in ("fn", "args", "data", "kind", "supplies")}
    out = mieco.resolve(**asked)
    assert out["ok"] == call["ok"]
    assert out["problems"] == call["problems"]
    assert {k: p["why"] for k, p in out["params"].items() if not p["active"]} == (call["off"] or {})
    assert {k: {i: why for i, why in ch.items() if why} for k, ch in out["choices"].items()} == {k: v or {} for k, v in (call["out"] or {}).items()}
    if out["ok"]:
        assert mieco.check(**asked) == out["args"]
        return
    with pytest.raises(mieco.InputError) as e:
        mieco.check(**asked)
    first = call["problems"][0]
    assert str(e.value) == first["message"] and e.value.problems == call["problems"]
    for field in ("arg", "code", "columns", "levels", "features"):
        assert getattr(e.value, field) == first.get(field)


def test_check():
    meta = {"site": ["gut", "gut", "oral", "oral", "skin", "skin"], "ph": [5.0, 6.0, 7.0, 5.5, 6.5, 7.0]}
    assert mieco.check("da_test", {"test": "Mann-Whitney", "groups": "site"}) == {"test": "da_wilcoxon", "groups": "site"}
    # A value that stays as it is is the caller's own.
    order = ("gut", "oral")
    assert mieco.check("alpha_test", {"test": "alpha_wilcoxon", "groups": "site", "contrast": order}, meta)["contrast"] is order
    with pytest.raises(mieco.InputError) as e:
        mieco.check("alpha_test", {"test": "alpha_wilcoxon", "groups": "site"}, meta)
    assert (e.value.arg, e.value.code, e.value.columns) == ("groups", "column_levels", ["site"])
    again = pickle.loads(pickle.dumps(e.value))
    assert (str(again), again.code, again.problems) == (str(e.value), e.value.code, e.value.problems)
    # A DataFrame is a dict of its columns.
    pd = pytest.importorskip("pandas")
    with pytest.raises(mieco.InputError) as same:
        mieco.check("alpha_test", {"test": "alpha_wilcoxon", "groups": "site"}, pd.DataFrame(meta))
    assert same.value.problems == e.value.problems
    # Python's names of arguments.
    lasso = next(p["name"] for p in mieco.schema("codacore")["params"] if p["name"] == "lambda") if "codacore" in mieco.schema() else None
    if lasso:
        assert mieco.resolve("codacore", {"lambda_": 1})["params"]["lambda"]["active"]


def test_resolve():
    form = mieco.resolve("dist_ord", {"method": "pcoa"}, {"n_samples": 40})
    assert form["ok"] is True and form["args"] == {"method": "pcoa"}
    assert form["params"]["n_axes"]["active"] is True
    assert form["choices"]["method"]["pcoa"] is None
    # Text is read, and never run.
    out = mieco.resolve("permanova", {"formula": "~ system('false')"}, supplies=["dm"])
    assert out["ok"] is False and out["problems"][0]["code"] == "formula"
    labels = {"norm": "Normalization", "transform": {"label": "Transform", "choices": {"log": "the logarithm"}}}
    out = mieco.resolve("maaslin2", {"groups": "a", "norm": "clr", "transform": "log"}, labels=labels)
    assert out["problems"][0]["message"] == "Normalization can't be Centered Log Ratio when Transform is the logarithm."


def test_bad_requests():
    for bad in ("nope", None, 5):
        with pytest.raises(mieco.InputError, match="is not a function"):
            mieco.check(bad)
    out = mieco.resolve("bray", {}, {"values": "reads"})
    assert [p["code"] for p in out["problems"]] == ["bad_data"]
    out = mieco.resolve("plot_volcano", {}, kind="nope")
    assert "bad_kind" in [p["code"] for p in out["problems"]]
