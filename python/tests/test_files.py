# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Result files: R's read and written back the same, and what Result gives of them."""

import base64
import gzip
import hashlib
import json
import os
import pickle
import platform
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA, result_files

import mieco
from mieco import NA, Node, is_na
from mieco._numbers import number


@pytest.mark.parametrize("name", result_files())
def test_r_files_are_written_back_byte_for_byte(name, tmp_path):
    path = DATA / f"{name}.moxi"
    result = mieco.read_result(path)
    result.save(tmp_path / "back.moxi")
    assert (tmp_path / "back.moxi").read_bytes() == path.read_bytes()
    # The result alone, written anew: the same object.
    mieco.Result(result.node).save(tmp_path / "new.moxi")
    again = mieco.read_result(tmp_path / "new.moxi")
    assert again == result and again.call is None and result.call["fn"]
    # Through the core, too.
    assert mieco.call(".echo", x=result)["x"] == result
    assert pickle.loads(pickle.dumps(result)) == result
    assert repr(result).startswith("<mieco.Result")


def test_every_kind_of_node(data):
    x = mieco.read_result(data / "nodes.moxi")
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


def test_a_result_made_here(tmp_path, monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    result = mieco.call(".echo", x=np.array([1.5, NA, np.nan]), y="é")
    result.save(tmp_path / "x.moxi")
    assert (tmp_path / "x.moxi").read_bytes()[:5] == b"\x89MOXI"
    assert mieco.read_result(tmp_path / "x.moxi") == result

    # Gzipped by its name, and read whatever that is.
    result.save(tmp_path / "x.moxi.gz")
    assert gzip.decompress((tmp_path / "x.moxi.gz").read_bytes()) == (tmp_path / "x.moxi").read_bytes()
    os.rename(tmp_path / "x.moxi.gz", tmp_path / "x.dat")
    assert mieco.read_result(str(tmp_path / "x.dat")) == result
    # What came from a gzipped file is saved by its new name.
    mieco.read_result(tmp_path / "x.dat").save(tmp_path / "y.moxi")
    assert (tmp_path / "y.moxi").read_bytes() == (tmp_path / "x.moxi").read_bytes()
    # Complete or absent: nothing else is left.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["x.dat", "x.moxi", "y.moxi"]


def test_a_result_with_its_study(tmp_path):
    study = mieco.Dataset([[4, 0, 2], [1, 3, 5]], data={"site": ["a", "b"]}, tree=None)
    for fn in ("shannon", "bray", "rarefy"):
        result = mieco.call(fn, counts=study)
        result.save(tmp_path / "x.moxi", study=study)
        assert mieco.read_result(tmp_path / "x.moxi") == result
        back = mieco.read_moxi(tmp_path / "x.moxi")
        assert back.counts.tolist() == study.counts.tolist() and back.samples == study.samples
    with pytest.raises(TypeError, match="must be a mieco.Dataset"):
        result.save(tmp_path / "x.moxi", study=[[1, 2]])


def test_the_methods_paragraph(tmp_path, monkeypatch):
    """The file has the content of the program in C's, but for its record of the call, the sentence that says who ran it, and
    when, with what and for how long it did."""
    import sysconfig

    from mieco._call import ask, binding
    from mieco._dataset import methods_of

    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    program = Path(sysconfig.get_path("scripts")) / ("mieco.exe" if os.name == "nt" else "mieco")
    if not program.exists():
        pytest.skip("the program is not beside this package")
    study = mieco.example()
    study.save(tmp_path / "study.moxi")
    subprocess.run([program, "bray", "--counts", "study.moxi", "--result", "c.moxi"], check=True, cwd=tmp_path)
    c = mieco.read_result(tmp_path / "c.moxi")
    study = mieco.read_moxi(tmp_path / "study.moxi")
    result = mieco.bray(study)
    assert result == c
    text, references = methods_of(result.node)
    assert text == mieco.methods_text(result).values[0] and "in Python 3." in text
    assert references.names == ["bray1957"] and references.values == mieco.methods_text(result).values[1:]

    def written(name, text, **more):
        more = {"study": study.node, "methods": text, "references": references, "binding": binding(), **more}
        ask(".write_result", x=result.node, out=str(tmp_path / name), date=1.7e15, **more)
        return tmp_path / name

    result.save(tmp_path / "py.moxi", study=study)
    assert (tmp_path / "py.moxi").read_bytes() == written("a.moxi", text).read_bytes()
    head = text[: text.index("Analyses were run with")]
    said = f"{head}Analyses were run with mieco (version {mieco.__version__.split('.post')[0]})."
    if mieco.__version__.count(".") == 2:  # (Of a version in development, the program says R's.)
        assert content(tmp_path / "c.moxi") == content(written("b.moxi", said, call=c._call))
    # A result without a history has none, nor one whose history the core can't tell.
    assert methods_of(mieco.call(".echo", x=1).node) == (None, None)
    info = Node("list", [Node("string", ["bray"])], {"names": Node("string", ["history"])})
    odd = Node(result.node.type, result.node.values, {**result.node.attrs, ".mieco": info})
    assert methods_of(odd) == (None, None)


CASES = Path(__file__).parents[2] / "src" / "cli" / "tests" / "cases.json"


@pytest.fixture(scope="module")
def cases():
    if not CASES.exists():
        pytest.skip("the cases of the command line are not here")
    return json.loads(CASES.read_text(encoding="utf-8"))


def content(path, plain=True):
    """All that a moxi file says, in its order, with every type and value; if plain, without when, with what and for how long
    mieco made it (src/core/moxi_text.h)."""
    from mieco._call import ask

    return ask(".moxi_text", file=str(path), plain=plain).values[0]


def test_one_study_has_one_content(tmp_path, cases):
    """The same study has the same content, whichever program writes it: the cases have that of R's files, and the
    program in C is held to these. The bytes are others: Python compresses the arrays anew, and each step says its own run."""
    if cases["version"] != mieco.__version__:
        pytest.skip("the cases are of another version of mieco, which the files name")
    for name, lines in cases["files"].items():
        data = base64.b64decode(lines["base64"]) if isinstance(lines, dict) else "".join(x + "\n" for x in lines).encode()
        (tmp_path / name).write_bytes(data)

    def table(name):
        pd = pytest.importorskip("pandas")
        return pd.read_csv(tmp_path / name, sep="\t", index_col=0)

    wanted = {tuple(c["words"][1:-2]): c["content"] for c in cases["cases"] if c["words"][0] == "convert" and "new.moxi" in c.get("files", {})}
    made = {
        # Files of moxi, with a matrix that is named, and with keys.
        ("--counts", "full.moxi"): lambda: (mieco.read_moxi(tmp_path / "full.moxi"), None),
        ("--counts", "full.moxi::proteome"): lambda: (mieco.read_moxi(tmp_path / "full.moxi", matrix="proteome"), None),
        ("--counts", "full.moxi", "--keys", "batch=site"): lambda: (mieco.read_moxi(tmp_path / "full.moxi"), {"batch": "site"}),
        ("--counts", "study.moxi"): lambda: (mieco.read_moxi(tmp_path / "study.moxi"), None),
        ("--counts", "named.moxi"): lambda: (mieco.read_moxi(tmp_path / "named.moxi"), None),
        ("--counts", "named.moxi", "--keys", "subject=who"): lambda: (mieco.read_moxi(tmp_path / "named.moxi"), {"subject": "who"}),
        # A BIOM table, and tables.
        ("--counts", "study.biom"): lambda: (mieco.read_biom(tmp_path / "study.biom"), None),
        ("--counts", "n20.tsv", "--data", "v20.tsv", "--keys", "subject=who", "time=visit"): lambda: (
            mieco.Dataset(table("n20.tsv").T, data=table("v20.tsv"), keys={"subject": "who", "time": "visit"}),
            None,
        ),
    }
    for words, make in made.items():
        study, keys = make()
        study.save(tmp_path / "x.moxi", keys=keys)
        assert hashlib.md5(content(tmp_path / "x.moxi").encode("utf-8")).hexdigest() == wanted[words], words


def test_what_a_step_says_of_its_run(tmp_path, monkeypatch):
    def step(path):
        """The values of the last step, by column: the texts, and the number."""
        text = content(path, plain=False)
        lines = text[text.index("\nhistory\n") :].splitlines()
        cells = {line.split()[0].strip('"'): line.split(": ", 1)[1].split("\t")[-1] for line in lines if line.startswith(' "')}
        return {name: json.loads(v) if v.startswith('"') else None if v == "-" else float(v) for name, v in cells.items() if name in ("environment", "duration", "time")}

    monkeypatch.delenv("SOURCE_DATE_EPOCH", raising=False)
    study = mieco.example()
    result = mieco.bray(study)
    for k in range(2):
        result.save(tmp_path / f"{k}.moxi")
        study.save(tmp_path / f"study{k}.moxi")
    for name in ("0", "study0"):
        said = step(tmp_path / f"{name}.moxi")
        environment = json.loads(said["environment"])
        assert list(environment) == ["os", "arch", "mieco", "core", "binding", "packages"]
        assert environment["binding"] == {"name": "Python", "version": platform.python_version()}
        assert environment["mieco"] == mieco.__version__ and environment["packages"]["numpy"] == np.__version__
        assert 0 <= said["duration"] < 60 and abs(said["time"] / 1e6 - time.time()) < 600
    # The call's own duration, however often it is written; a conversion's is another each time.
    assert step(tmp_path / "0.moxi")["duration"] == step(tmp_path / "1.moxi")["duration"]
    assert content(tmp_path / "study0.moxi") == content(tmp_path / "study1.moxi")
    assert content(tmp_path / "study0.moxi", plain=False) != content(tmp_path / "study1.moxi", plain=False)
    # A result that no call made here has none; nor any, where output is to be the same on every run.
    mieco.Result(result.node).save(tmp_path / "x.moxi")
    assert "duration" not in step(tmp_path / "x.moxi")
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    for k in range(2):
        study.save(tmp_path / f"study{k}.moxi")
    said = step(tmp_path / "study0.moxi")
    assert said["time"] == 1.7e15 and said.get("duration") is None and "Python" in said["environment"]
    assert (tmp_path / "study0.moxi").read_bytes() == (tmp_path / "study1.moxi").read_bytes()


def test_a_saved_study_keeps_everything(tmp_path, caplog, cases):
    """Of a file that it was read from: other matrices, tables, trees, attributes of any name, and the history."""
    (tmp_path / "full.moxi").write_bytes(base64.b64decode(cases["files"]["full.moxi"]["base64"]))
    study = mieco.read_moxi(tmp_path / "full.moxi")
    study.save(tmp_path / "new.moxi")
    for matrix in ("16s", "proteome"):
        a, b = (mieco.read_moxi(tmp_path / name, matrix=matrix) for name in ("full.moxi", "new.moxi"))
        assert a.keys == b.keys and a.tree == b.tree and a.samples == b.samples and a.features == b.features
        assert mieco.Result(a._part("data")) == mieco.Result(b._part("data"))
        np.testing.assert_array_equal(a.counts, b.counts)
    with caplog.at_level("INFO", logger="mieco"):
        study.save(tmp_path / "new.biom")
    (said,) = [r.getMessage() for r in caplog.records]
    for words in ("the matrices 'proteome', 'runs'", "the trees 'phylogeny', 'clusters'", "the tables 'subject'", "the history"):
        assert words in said, words
    # A result goes with all of it, too.
    mieco.bray(study).save(tmp_path / "bray.moxi", study=study)
    np.testing.assert_array_equal(mieco.read_moxi(tmp_path / "bray.moxi", matrix="proteome").counts, mieco.read_moxi(tmp_path / "full.moxi", matrix="proteome").counts)


def test_files_that_are_not_results(tmp_path):
    mieco.Dataset([[4, 0, 2], [1, 3, 5]]).save(tmp_path / "study.moxi")
    whole = (DATA / "shannon.moxi").read_bytes()
    for data, words in (
        (b"", "not a result file"),
        (b'{"a":1}', "not a result file"),
        ((tmp_path / "study.moxi").read_bytes(), "not a result file"),
        (whole[:900], "moxi file"),
        (whole[:1200] + bytes([whole[1200] ^ 1]) + whole[1201:], "checksum mismatch"),
    ):
        (tmp_path / "x.moxi").write_bytes(data)
        with pytest.raises(mieco.InputError, match=words):
            mieco.read_result(tmp_path / "x.moxi")


# ---------------------------------------------------------------- what a result gives


def test_alpha(data):
    x = mieco.read_result(data / "shannon.moxi")
    assert (x.fn, x.kind, x.title, x.plots, x.norm) == ("shannon", ["alpha"], "Shannon Diversity Index", [], [])
    assert x.history == [{"fn": "shannon", "omitted": "counts"}]
    assert x.names[:2] == ["Saliva", "Gums"] and x.attrs == {"method": "shannon"} and x.r_class == ["mieco"]
    assert np.mean(x) == x.values.mean() and len(x) == 8 and x[0] == x.values[0]
    assert (np.asarray(x) == x.values).all() and np.array(x, dtype="f4").dtype == np.float32
    assert x == mieco.read_result(data / "shannon.moxi") and x != mieco.read_result(data / "simpson.moxi")


def test_distances(data):
    x = mieco.read_result(data / "bray-turned.moxi")
    assert x.norm == ["percent"] and x.plots == ["heatmap"] and x.history[0]["args"] == {"margin": 2, "norm": "percent"}
    m = x.to_square()
    assert m.shape == (8, 8) and (m == m.T).all() and (np.diag(m) == 0).all() and m[1, 0] == x.values[0] and m[2, 1] == x.values[7]
    distance = pytest.importorskip("scipy.spatial.distance")
    assert (distance.squareform(x.values) == m).all()
    with pytest.raises(TypeError, match="for distances"):
        mieco.read_result(data / "shannon.moxi").to_square()


@pytest.mark.parametrize("name", ["shannon", "bray", "da_test"])
def test_to_frame_is_the_table_of_the_command_line(name, data):
    pytest.importorskip("pandas")
    lines = (data / f"{name}.out.tsv").read_text("utf-8").splitlines()
    df = mieco.read_result(data / f"{name}.moxi").to_frame()

    def cell(v):
        return str(v).upper() if isinstance(v, (bool, np.bool_)) else v if isinstance(v, str) else number(v)

    assert ["\t".join(df.columns)] + ["\t".join(map(cell, row)) for row in df.itertuples(index=False)] == lines


def test_other_frames(data):
    pytest.importorskip("pandas")
    x = mieco.read_result(data / "rarefy.moxi")
    assert list(x.to_frame().index)[:2] == ["Saliva", "Gums"] and x.to_frame().loc["Gums"].sum() == 50
    x = mieco.read_result(data / "nodes.moxi")
    assert x["frame"].to_frame()["t"].isna().tolist() == [False, True, False]
    assert x["frame"].values["f"].tolist() == ["u", "v", "u"]
    assert list(x["rows"].to_frame().index) == ["r1", "r2"] and len(x["no_rows"].to_frame()) == 0
    # A list has the tables that it has in R, and those of what it holds.
    x = mieco.read_result(data / "permanova.moxi")
    assert x.to_frame().columns.tolist()[:3] == ["test", "stat_name", "statistic"] and "table" in x.parts
    assert x.to_frame("table")["term"].tolist() == ["Model", "Residual", "Total"]
    with pytest.raises(mieco.InputError, match='has no part "nope"'):
        x.to_frame("nope")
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
    x = mieco.Result(mieco.read_result(data / "bray.moxi").node)
    x.save(tmp_path / "python.moxi")
    assert mieco.read_result(tmp_path / "python.moxi").call is None
    shutil.copy(data / "bray.moxi", tmp_path / "r.moxi")
    for name in ("python", "r"):
        run("pcoa", "--dm", f"{name}.moxi", "--n_axes", "2", "--result", f"{name}.pcoa.moxi")
    ours, theirs = (mieco.read_result(tmp_path / f"{name}.pcoa.moxi") for name in ("python", "r"))
    assert ours == theirs == mieco.read_result(data / "pcoa.moxi")

    # R's reader and writer give every node back as it was.
    x = mieco.read_result(data / "nodes.moxi")
    x.save(tmp_path / "nodes.moxi")
    code = (
        "x <- mieco:::cli_result_read('nodes.moxi', 'x')$value; mieco:::cli_result_write(x, list(fn = 'nodes'), 'back.moxi');"
        "y <- mieco:::cli_result_read('back.moxi', 'x')$value; stopifnot(identical(x, y))"
    )
    subprocess.run(["Rscript", "-e", code], check=True, cwd=tmp_path)
    assert mieco.read_result(tmp_path / "back.moxi") == x

    # A study's attributes, whatever their names, are as they were on everything that has some.
    shutil.copy(data / "studies" / "named.moxi", tmp_path)
    study = mieco.read_moxi(tmp_path / "named.moxi")
    study.save(tmp_path / "again.moxi")
    study.save(tmp_path / "who.moxi", keys={"subject": "who"})
    mieco.bray(study).save(tmp_path / "bray.moxi", study=study)
    code = (
        "a <- function (f) { x <- mieco::read_moxi(f); c(list(x$attributes, x$axes$sample$field_info[['Body Site']]$attributes),"
        " lapply(list(x$axes$sample, x$axes$feature, x$matrices$matrix, x$hierarchies$taxonomy, x$trees$phylogeny), `[[`, 'attributes')) };"
        "was <- a('named.moxi'); was[[1]][c('file_writer', 'file_written')] <- NULL;"
        "stopifnot('Sampling Site' %in% names(was[[1]]), all(lengths(was) > 0));"
        "for (f in c('again.moxi', 'who.moxi', 'bray.moxi')) { now <- a(f); now[[1]] <- now[[1]][names(was[[1]])]; stopifnot(identical(now, was)) }"
    )
    subprocess.run(["Rscript", "-e", code], check=True, cwd=tmp_path)
