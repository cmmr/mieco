# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The functions that the core has give what R gives.

Each result file in data/ was written by R's command line and holds the call
that made it (its ``call`` member, plans/cli.md, "Call records"). For a function
that the core has, the same call is made here, and the file that its result is
saved in must be R's, byte for byte, but for two members: ``call``, which
records the files that the command line read, and ``methods``, a text that only R
writes. What is compared is thus the version, fn, kind, title, plots, norm and
the whole of ``value``: every bit of the values, names, attributes and
``.mieco``, its history included, in their order.

A function that the core lacks is skipped; nothing here changes when it comes.
"""

import json

import numpy as np
import pytest
from conftest import DATA, result_files

import mieco

RECORDS = {
    name: call
    for name in result_files()
    if (call := json.loads((DATA / f"{name}.json").read_text("utf-8")).get("call", {})).get("mieco_call")
}


def compared(path):
    """The lines of a result file that must be the same."""
    lines = path.read_bytes().split(b"\n")
    return [line for line in lines if not line.startswith((b'"call":', b'"methods":'))]


def table(name, order="C"):
    """A table of numbers, as the command line reads it: integers when all are."""
    pd = pytest.importorskip("pandas")
    rows = [line.split("\t") for line in (DATA / name).read_text("utf-8").splitlines()]
    cells = [row[1:] for row in rows[1:]]
    whole = all(c.lstrip("-").isdigit() for row in cells for c in row)
    values = np.array(cells, dtype=np.int32 if whole else np.float64, order=order)
    return pd.DataFrame(values, [row[0] for row in rows[1:]], rows[0][1:], copy=False)


def metadata(name):
    """A table of metadata, its columns typed as the command line types them."""
    pd = pytest.importorskip("pandas")
    df = pd.read_csv(DATA / name, sep="\t", index_col=0, dtype=str, keep_default_na=False, na_values=["", "NA"])
    for c in df:
        has = df[c].dropna()
        if has.isin(["TRUE", "FALSE"]).all():
            df[c] = df[c].map({"TRUE": True, "FALSE": False}).astype("boolean")
        elif has.str.fullmatch(r"-?\d+").all():
            df[c] = df[c].astype("Int64")
        elif has.str.fullmatch(r"-?[\d.]+").all():
            df[c] = df[c].astype(float)
    return df


def read(arg, record, order):
    name = record["file"]
    if name.endswith(".json"):
        return mieco.read_result(DATA / name)
    if name.endswith(".nwk"):  # the same tree as a result file: Python has no read_tree()
        return mieco.read_result((DATA / name).with_suffix(".json"))
    return metadata(name) if arg == "data" else table(name, order)


def skip_unless_native(call):
    if not mieco.has(call["fn"]):
        pytest.skip(f"{call['fn']}() is not in the core yet")


@pytest.mark.parametrize("order", ["C", "F"])
@pytest.mark.parametrize("name", RECORDS)
def test_the_same_call_gives_the_same_file(name, order, tmp_path):
    call = RECORDS[name]
    skip_unless_native(call)
    args = {arg: read(arg, record, order) for arg, record in call["inputs"].items()}
    result = mieco.call(call["fn"], **args, **call["args"])
    result.save(tmp_path / "x.json")
    assert compared(tmp_path / "x.json") == compared(DATA / f"{name}.json")


@pytest.mark.parametrize("format", ["csc", "csr"])
@pytest.mark.parametrize("name", [n for n, c in RECORDS.items() if list(c["inputs"]) == ["counts"]])
def test_sparse_tables_give_the_same_values(name, format):
    """SciPy's tables have no names, so a result has none: its values and history are compared."""
    sp = pytest.importorskip("scipy.sparse")
    call = RECORDS[name]
    skip_unless_native(call)
    counts = table(call["inputs"]["counts"]["file"]).to_numpy()
    result = mieco.call(call["fn"], counts=getattr(sp, f"{format}_array")(counts), **call["args"])
    expected = mieco.read_result(DATA / f"{name}.json")
    if result.node.type == "double":
        # Bit for bit, but for which NaN a value is: a file has one NaN, and
        # 0 / 0 gives another on some machines. NA stays apart from NaN.
        def bits(values):
            values = np.array(values, dtype=np.float64)
            values[np.isnan(values) & ~mieco.is_na(values)] = np.nan
            return values.view(np.int64).tolist()
        assert bits(result.node.values) == bits(expected.node.values)
    assert (result.history, result.title, result.kind, result.norm) == (expected.history, expected.title, expected.kind, expected.norm)
