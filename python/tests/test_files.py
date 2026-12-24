# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Result files: R's read and written back the same, and what Result gives of them."""

import gzip
import json
import os
import pickle
import shutil
import subprocess

import numpy as np
import pytest
from conftest import DATA, result_files

import mieco
from mieco import NA, Node, is_na
from mieco._numbers import number


@pytest.mark.parametrize("name", result_files())
def test_r_files_are_written_back_byte_for_byte(name, tmp_path):
    path = DATA / f"{name}.json"
    result = mieco.read_result(path)
    result.save(tmp_path / "back.json")
    assert (tmp_path / "back.json").read_bytes() == path.read_bytes()
    assert mieco.read_result(tmp_path / "back.json") == result
    # Through the core, too.
    assert mieco.call(".echo", x=result)["x"] == result
    assert pickle.loads(pickle.dumps(result)) == result
    assert repr(result).startswith("<mieco.Result")


def test_every_kind_of_node(data):
    x = mieco.read_result(data / "nodes.json")
    assert x["logical"].values.tolist() == [True, None, False]
    assert x["integer"].values.tolist() == [1, None, -5, 100000] and x["integer"].names == ["a", "b", "c", ""]
    v = x["double"].values
    assert v.tolist()[0] == 0.1 and v.tolist()[6:9] == [1e5, 1e15, 1e22] and v[9] == 1 / 3 and v[12] == 5e-324
    assert is_na(v[:3]).tolist() == [False, True, False] and np.isnan(v[2]) and np.signbit(v[5])
    assert x["string"].values[1:5] == [None, "NA", "", "caf\u00e9 \u4e2d \U0001f9a0"]
    assert x["string"].values[5] == '"\\/\b\f\n\r\t\x01\x1b\x7f'
    assert [len(e) for e in x["empty"]] == [0] * 6
    assert x["factor"].values == ["x", None, "y"]
    assert x["matrix"].values.tolist() == [[1, 3, 5], [2, 4, 6]] and x["matrix"].dimnames == [None, ["a", "b", "c"]]
    assert x["text"].values.tolist() == [["a", None], ["b", "d"]]
    assert x["array"].values.shape == (2, 2, 2) and x["array"].values[1, 0, 0] == 2
    assert np.isinf(x["long"].values[6]) and is_na(x["long"].values).sum() == 1 and np.isnan(x["long"].values).sum() == 2
    assert x["dist"].labels == ["p", "q", "r"] and x["dist"].to_square()[2, 0] == x["dist"].values[1]
    assert x["formula"].values == "y ~ x + `Body Site`"
    assert x["attribute"].attrs == {"units": "cm", "extra": [1, "b"]}
    with pytest.raises(KeyError, match="'nope'"):
        x["nope"]


def test_numbers():
    rng = np.random.default_rng(1)
    v = np.concatenate([rng.random(20000), rng.random(20000) * 10.0 ** rng.integers(-300, 300, 20000)])
    for x in v.tolist():
        s = number(x)
        assert float(s) == x and len(s) <= 24
    assert [number(x) for x in (0.1, 0.1 + 0.2, 1e5, 1e15, 123456789012345.0, 1e-5, -0.0)] == [
        "0.1", "0.30000000000000004", "100000", "1e+15", "123456789012345", "1e-05", "-0",
    ]  # fmt: skip


def test_a_result_made_here(tmp_path):
    result = mieco.call(".echo", x=np.array([1.5, NA, np.nan]), y="é")
    result.save(tmp_path / "x.json")
    assert (tmp_path / "x.json").read_text("utf-8") == (
        f'{{"mieco_result":1,\n"mieco_version":"{mieco._core.version()}",\n"fn":".echo",\n'
        '"value":{"type":"list","names":["x","y"],"values":'
        '[{"type":"double","values":[1.5,null,"NaN"]},{"type":"string","values":["é"]}]}}\n'
    )
    assert mieco.read_result(tmp_path / "x.json") == result

    # Gzipped by its name, and read whatever that is.
    result.save(tmp_path / "x.json.gz")
    assert gzip.decompress((tmp_path / "x.json.gz").read_bytes()) == (tmp_path / "x.json").read_bytes()
    os.rename(tmp_path / "x.json.gz", tmp_path / "x.dat")
    assert mieco.read_result(str(tmp_path / "x.dat")) == result
    # Complete or absent: nothing else is left.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["x.dat", "x.json"]


def test_members_that_a_later_mieco_adds_are_kept(data, tmp_path):
    text = (data / "shannon.json").read_text("utf-8").replace('"kind"', '"new":{"a":[1,0.5,true,null]},\n"kind"', 1)
    (tmp_path / "x.json").write_bytes(text.encode())
    mieco.read_result(tmp_path / "x.json").save(tmp_path / "y.json")
    assert (tmp_path / "y.json").read_text("utf-8") == text


@pytest.mark.parametrize(
    "text, words",
    [
        ("", "not valid JSON"),
        ("{", "not valid JSON"),
        ('{"a":1,"a":2}', "used twice"),
        ('{"mieco_result":NaN}', "not valid JSON"),
        ('{"a":1}', "not a result file"),
        ("[1]", "not a result file"),
        ('{"mieco_result":2,"value":{"type":"null"}}', "version 2 of the format, which a later mieco wrote"),
        ('{"mieco_result":1}', "damaged"),
        ('{"mieco_result":1,"value":3}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"odd"}}', 'unknown type "odd"'),
        ('{"mieco_result":1,"value":{"type":"double","values":["x"]}}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"integer","values":[3e9]}}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"logical","values":[1]}}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"string","values":[1]}}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"double","base64":"AAAA"}}', "damaged"),
        ('{"mieco_result":1,"value":{"type":"double","dim":[2,2],"values":[1]}}', "wrong number of values"),
        ('{"mieco_result":1,"value":{"type":"double","names":["a","b"],"values":[1]}}', "differ in number"),
    ],
)
def test_files_that_are_not_results(text, words, tmp_path):
    (tmp_path / "x.json").write_bytes(text.encode())
    with pytest.raises(mieco.InputError, match=words):
        mieco.read_result(tmp_path / "x.json")


# ---------------------------------------------------------------- what a result gives


def test_alpha(data):
    x = mieco.read_result(data / "shannon.json")
    assert (x.fn, x.kind, x.title, x.plots, x.norm) == ("shannon", ["alpha"], "Shannon Diversity Index", [], [])
    assert x.history == [{"fn": "shannon", "omitted": "counts"}]
    assert x.names[:2] == ["Saliva", "Gums"] and x.attrs == {"method": "shannon"} and x.r_class == ["mieco"]
    assert np.mean(x) == x.values.mean() and len(x) == 8 and x[0] == x.values[0]
    assert (np.asarray(x) == x.values).all() and np.array(x, dtype="f4").dtype == np.float32
    assert x == mieco.read_result(data / "shannon.json") and x != mieco.read_result(data / "simpson.json")


def test_distances(data):
    x = mieco.read_result(data / "bray-turned.json")
    assert x.norm == ["percent"] and x.plots == ["heatmap"] and x.history[0]["args"] == {"margin": 2, "norm": "percent"}
    m = x.to_square()
    assert m.shape == (8, 8) and (m == m.T).all() and (np.diag(m) == 0).all() and m[1, 0] == x.values[0] and m[2, 1] == x.values[7]
    distance = pytest.importorskip("scipy.spatial.distance")
    assert (distance.squareform(x.values) == m).all()
    with pytest.raises(TypeError, match="for distances"):
        mieco.read_result(data / "shannon.json").to_square()


@pytest.mark.parametrize("name", ["shannon", "bray", "da_test"])
def test_to_frame_is_the_table_of_the_command_line(name, data):
    pytest.importorskip("pandas")
    lines = (data / f"{name}.out.tsv").read_text("utf-8").splitlines()
    df = mieco.read_result(data / f"{name}.json").to_frame()

    def cell(v):
        return str(v).upper() if isinstance(v, (bool, np.bool_)) else v if isinstance(v, str) else number(v)

    assert ["\t".join(df.columns)] + ["\t".join(map(cell, row)) for row in df.itertuples(index=False)] == lines


def test_other_frames(data):
    pytest.importorskip("pandas")
    x = mieco.read_result(data / "rarefy.json")
    assert list(x.to_frame().index)[:2] == ["Saliva", "Gums"] and x.to_frame().loc["Gums"].sum() == 50
    x = mieco.read_result(data / "nodes.json")
    assert x["frame"].to_frame()["t"].isna().tolist() == [False, True, False]
    assert x["frame"].values["f"].tolist() == ["u", "v", "u"]
    assert list(x["rows"].to_frame().index) == ["r1", "r2"] and len(x["no_rows"].to_frame()) == 0
    # A list has none of its own, and its parts do.
    x = mieco.read_result(data / "permanova.json")
    with pytest.raises(NotImplementedError, match="permanova"):
        x.to_frame()
    with pytest.raises(TypeError, match="not an array"):
        np.asarray(x)
    assert list(x["table"].to_frame().index) == ["Model", "Residual", "Total"]


# ---------------------------------------------------------------- back in R
#
# With MIECO_CLI, the launcher of an installed R package (exec/mieco): the
# files that Python writes are read by R's command line.


@pytest.mark.skipif(not os.environ.get("MIECO_CLI"), reason="MIECO_CLI, R's command line, is not set")
def test_r_reads_what_python_writes(data, tmp_path):
    def run(*words):
        subprocess.run([os.environ["MIECO_CLI"], *map(str, words)], check=True, cwd=tmp_path)

    # Distances without the members that only R writes, as a result made here has none.
    x = mieco.Result(mieco.read_result(data / "bray.json").node)
    x.save(tmp_path / "python.json")
    assert not {"call", "methods"} & set(json.loads((tmp_path / "python.json").read_text("utf-8")))
    shutil.copy(data / "bray.json", tmp_path / "r.json")
    for name in ("python", "r"):
        run("pcoa", "--dm", f"{name}.json", "--n_axes", "2", "--result", f"{name}.pcoa.json")
    ours, theirs = (mieco.read_result(tmp_path / f"{name}.pcoa.json") for name in ("python", "r"))
    assert ours == theirs == mieco.read_result(data / "pcoa.json")

    # R's reader and writer give every node back as it was.
    x = mieco.read_result(data / "nodes.json")
    x.save(tmp_path / "nodes.json")
    code = (
        "x <- mieco:::cli_result_read('nodes.json', 'x')$value; mieco:::cli_result_write(x, list(fn = 'nodes'), 'back.json');"
        "y <- mieco:::node_read(mieco:::json_parse(mieco:::cli_text('nodes.json', 'x'))$value); stopifnot(identical(x, y))"
    )
    subprocess.run(["Rscript", "-e", code], check=True, cwd=tmp_path)
    assert mieco.read_result(tmp_path / "back.json") == x
