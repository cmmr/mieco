# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The functions as a user meets them: help whose examples run, tables of every result, a README that is true."""

import doctest
import importlib.util
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

import mieco
from mieco import _functions
from mieco._call import ask

ROOT = Path(__file__).resolve().parents[2]
FLAGS = doctest.NORMALIZE_WHITESPACE | doctest.ELLIPSIS


def run_examples(thing, name):
    runner, said = doctest.DocTestRunner(optionflags=FLAGS, verbose=False), []
    found = doctest.DocTestFinder(recurse=False).find(thing, name, globs={})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", mieco.MiecoWarning)
        for test in found:
            runner.run(test, out=said.append)
    assert not runner.failures, "".join(said)
    return runner.tries


@pytest.mark.parametrize("fn", _functions.__all__)
def test_the_examples_of_the_help_run(fn):
    pytest.importorskip("pandas")
    tried = run_examples(getattr(mieco, fn), fn)
    assert tried or fn in ("geo_dist", "valencia")  # (NONE of data-raw/bindings/calls.py)


@pytest.mark.parametrize("name", ["mieco", "Result", "Dataset", "example"])
def test_the_examples_of_the_classes_run(name):
    pytest.importorskip("pandas", minversion="2")
    if np.lib.NumpyVersion(np.__version__) < "2.0.0":
        pytest.skip("NumPy 1 prints otherwise")
    assert run_examples(mieco if name == "mieco" else getattr(mieco, name), name)


def test_the_code_of_the_readme_runs(tmp_path, monkeypatch):
    """Every block of python/README.md marked ``python``, one after the other."""
    for needed in ("pandas", "scipy", "matplotlib"):
        pytest.importorskip(needed)
    readme = ROOT / "python" / "README.md"
    if not readme.exists():
        pytest.skip("no README beside the tests")
    monkeypatch.chdir(tmp_path)
    blocks = re.findall(r"^```python\n(.*?)^```", readme.read_text(encoding="utf-8"), re.M | re.S)
    assert len(blocks) > 5
    space = {}
    for block in blocks:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", mieco.MiecoWarning)
            exec(compile(block, "README.md:\n" + block, "exec"), space)


def test_the_functions_are_as_the_generator_writes_them(monkeypatch):
    """When this fails: python data-raw/bindings/python_functions.py."""
    monkeypatch.setattr(sys, "dont_write_bytecode", True)
    folder = ROOT / "data-raw" / "bindings"
    if not folder.is_dir():
        pytest.skip("not in mieco's repository")
    sys.path.insert(0, str(folder))
    try:
        spec = importlib.util.spec_from_file_location("python_functions", folder / "python_functions.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        files = module.files()
    finally:
        sys.path.remove(str(folder))
    made = {Path(path).name for path in files}
    assert made == {p.name for p in (ROOT / module.FOLDER).glob("*.py")}
    for path, text in files.items():
        assert (ROOT / path).read_text(encoding="utf-8") == text, f"{path} is stale"


# ---------------------------------------------------------------- tables


def test_every_result_has_the_tables_that_the_command_line_writes(data):
    """The names of the columns, and how many rows: a table made of nodes, and the same as text."""
    n = 0
    for path in sorted(data.glob("*.moxi")):
        x = mieco.read_result(path)
        if path.stem in ("nodes", "list_metrics-list") or "phylo" in x.r_class or x.node.type == "null":
            continue
        for part in [None, *x.parts]:
            if part == "matrix" or (part is None and x._is_table()):
                continue
            text = ask(".write_table", x=x.node, part=part).values[0].split("\n")
            table = x.to_dict(part)
            names = [k for k in text[0].split("\t")]
            assert list(dict.fromkeys(names)) == list(table), (path.name, part)
            assert all(len(v) == len(text) - 2 for v in table.values()), (path.name, part)
            n += 1
    assert n > 300


def test_a_table_of_the_kind_that_was_given():
    pd = pytest.importorskip("pandas")
    sparse = pytest.importorskip("scipy.sparse")
    study = mieco.example()
    x = study.to_frame()
    assert x.shape == (36, 30) and x.index[0] == "P01d00" and x.columns[0] == "Bacteroides"
    dense = mieco.normalize(x, "percent")
    assert dense.to_frame().index.tolist() == study.samples
    s = mieco.normalize(sparse.csr_array(x.to_numpy(float)), "percent")
    assert sparse.issparse(s.values) and np.array_equal(s.values.toarray(), dense.values)
    assert "36 x 30 sparse" in repr(s) and np.array_equal(np.asarray(s), dense.values)
    assert isinstance(s.to_frame(), pd.DataFrame) and np.array_equal(s.to_frame().to_numpy(), dense.values)
    assert sparse.issparse(dense.to_sparse()) and dense.to_sparse().format == "csr"
    with pytest.raises(TypeError, match="table of samples by features"):
        mieco.shannon(x).to_sparse()


def test_names_for_a_table_that_has_none():
    sparse = pytest.importorskip("scipy.sparse")
    x = np.array([[4, 0, 9], [0, 7, 1]])
    names = dict(samples=["S1", "S2"], features=["A", "B", "C"])
    for table, more in ((x, {}), (sparse.csr_array(x), {}), (sparse.csc_matrix(x), {}), (x.T, {"margin": 2}), (sparse.csr_array(x.T), {"margin": 2})):
        study = mieco.Dataset(table, **names, **more)
        assert study.samples == names["samples"] and study.features == names["features"]
        assert mieco.observed(study).names == ["S1", "S2"] and np.array_equal(study.counts, x)
    assert mieco.Dataset(x, samples=["S1", "S2"]).samples == ["S1", "S2"]
    with pytest.raises(mieco.InputError, match="3 names, and the table 2") as e:
        mieco.Dataset(x, samples=["S1", "S2", "S3"])
    assert e.value.arg == "samples"
    with pytest.raises(mieco.InputError, match="`counts` is required"):
        mieco.Dataset()


def test_a_sparse_table_stays_so_in_a_study():
    sparse = pytest.importorskip("scipy.sparse")
    x = np.where(np.arange(12 * 400).reshape(12, 400) * 7919 % 101 < 5, np.arange(12 * 400).reshape(12, 400) % 90 + 1, 0)
    study = mieco.Dataset(sparse.csr_array(x), samples=[f"S{i}" for i in range(12)], features=[f"F{i}" for i in range(400)])
    assert sparse.issparse(study.counts) and np.array_equal(study.counts.toarray(), x)
    assert np.array_equal(mieco.bray(study).values, mieco.bray(x).values)


def test_studies_as_blocks():
    study = mieco.example()
    x = mieco.diablo({"a": study, "b": study.to_frame()}, groups="diet", data=study, n_features=3) if has_pandas() else None
    if x is not None:
        assert x.kind[0] == "diablo"


def has_pandas():
    return importlib.util.find_spec("pandas") is not None


def test_trees_as_text():
    text = "((a:1,b:2)x:0.5,'c d':3);"
    tree = mieco.read_tree(text)
    assert tree.to_newick() == text
    with pytest.raises(TypeError, match="to_newick"):
        tree.to_frame()
    with pytest.raises(TypeError, match="for a tree"):
        mieco.shannon([[1, 2], [3, 4]]).to_newick()


def test_a_default_is_as_not_given():
    from mieco._types import DEFAULT

    study = mieco.example()
    assert mieco.shannon(study, cpus=DEFAULT) == mieco.shannon(study)
    assert repr(DEFAULT) == "<default>"


def test_an_error_names_the_argument_as_python_writes_it():
    with pytest.raises(mieco.InputError) as e:
        mieco.coda_lasso(mieco.example(), "diet", lambda_="x")
    assert e.value.arg == "lambda_"


# ---------------------------------------------------------------- the command


def test_the_command_that_comes_along(tmp_path):
    """The wheel has the C program, of the same version, and one reads what the other writes."""
    import os
    import subprocess
    import sysconfig

    program = Path(sysconfig.get_path("scripts")) / ("mieco.exe" if os.name == "nt" else "mieco")
    if not program.exists():
        pytest.skip("built without it")
    said = subprocess.run([str(program), "--version"], capture_output=True, text=True, check=True).stdout
    assert said.strip() == f"mieco {mieco._core.version()}"
    mieco.example().save(tmp_path / "study.moxi")
    subprocess.run([str(program), "bray", "--counts", "study.moxi", "--result", "bray.moxi"], cwd=tmp_path, check=True)
    assert np.array_equal(mieco.read_result(tmp_path / "bray.moxi").values, mieco.bray(mieco.example()).values)
