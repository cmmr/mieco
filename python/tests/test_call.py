# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Calls: errors, warnings, threads, interrupts, signatures; and the arguments that the core is given."""

import inspect
import logging
import os
import pickle
import signal
import subprocess
import sys
import textwrap
import threading
import time
import warnings
from pathlib import Path

import numpy as np
import pytest

import mieco
from mieco import _call, _core, _schema
from mieco._node import Node, pack, unpack


def test_errors():
    with pytest.raises(mieco.InputError, match="asked for an input error") as e:
        mieco.call(".fail", how="input")
    assert isinstance(e.value, ValueError) and (e.value.arg, e.value.sample) == ("how", "S1")
    with pytest.raises(mieco.Error, match="asked for an error") as e:
        mieco.call(".fail", how="error")
    assert isinstance(e.value, RuntimeError) and not isinstance(e.value, mieco.InputError)
    # The core is whole again after them.
    assert mieco.call(".echo", x=1)["x"].values.tolist() == [1]


def test_warnings():
    with pytest.warns(mieco.MiecoWarning, match="asked for a warning") as w:
        assert mieco.call(".fail", how="warning").values.tolist() == [True]
    assert len(w) == 1 and Path(w[0].filename) == Path(__file__)  # the caller's line
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(mieco.MiecoWarning):
            mieco.call(".fail", how="warning")


def test_a_warning_has_its_class_and_samples():
    with pytest.warns(mieco.MiecoWarning, match="a warning of a class") as w:
        mieco.call(".fail", how="class_warning")
    assert (w[0].message.kind, w[0].message.samples) == ("mieco_test_warning", ["S1", None])
    with pytest.warns(mieco.MiecoWarning) as w:
        mieco.call(".fail", how="warning")
    assert (w[0].message.kind, w[0].message.samples) == (None, None)


def test_messages_go_to_the_log(caplog):
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # it is no warning
        with caplog.at_level(logging.INFO, "mieco"):
            assert mieco.call(".fail", how="message").values.tolist() == [True]
    assert caplog.record_tuples == [("mieco", logging.INFO, "how = 2: it was asked for.")]


def test_messages_are_quiet_unless_asked_for():
    code = "import mieco; mieco.call('.fail', how='message')"
    done = subprocess.run([sys.executable, "-c", code], check=True, timeout=60, capture_output=True, text=True)
    assert (done.stdout, done.stderr) == ("", "")


def test_not_native_for_these_arguments():
    with pytest.raises(mieco.NotNativeError, match="asked for what the core lacks") as e:
        mieco.call(".fail", how="not_native")
    assert (e.value.fn, e.value.arg) == (".fail", "how") and not isinstance(e.value, mieco.InputError)


def test_clust():
    x = np.array([[1.0], [9], [2], [8]])
    d = mieco.call("euclidean", counts=x, clust="average")
    assert list(d.attrs["order"]) == [1, 3, 2, 4] and d.labels == ["1", "3", "2", "4"]
    assert d.values.tolist() == [1, 8, 7, 7, 6, 1]
    along = list(mieco.call("euclidean", counts=x, clust="pcoa").attrs["order"])
    assert along in ([1, 3, 4, 2], [2, 4, 3, 1])
    with pytest.raises(mieco.InputError, match="`clust` needs every distance") as e:
        mieco.call("euclidean", counts=x, clust="average", pairs=[1, 2])
    assert e.value.arg == "clust"
    with pytest.raises(mieco.InputError, match="`clust` must be NULL, FALSE, or one of") as e:
        mieco.call("bray", counts=x, clust="ward")
    assert e.value.arg == "clust"
    assert mieco.call("bray", counts=x, clust=False).values.shape == (6,)


def test_not_native():
    assert not mieco.has("no_such_function")
    with pytest.raises(mieco.NotNativeError, match=r"no function no_such_function\(\)") as e:
        mieco.call("no_such_function")
    assert (e.value.fn, e.value.arg) == ("no_such_function", None) and isinstance(e.value, (mieco.Error, NotImplementedError))
    only_r = next(fn for fn in mieco.schema() if not mieco.has(fn))
    with pytest.raises(mieco.NotNativeError, match="not in mieco's core yet"):
        mieco.call(only_r)
    with pytest.raises(AttributeError, match="not in mieco's core yet"):
        getattr(mieco, only_r)
    assert not hasattr(mieco, "no_such_function")


def test_errors_can_be_pickled():
    for e in (
        mieco.InputError("m", "a", "s"),
        mieco.Error("m"),
        mieco.NotNativeError("f"),
        mieco.NotNativeError("f", True, "a", "m"),
        mieco.MiecoWarning("m", "k", ["s"]),
    ):
        back = pickle.loads(pickle.dumps(e))
        assert type(back) is type(e) and str(back) == str(e) and vars(back) == vars(e)


def test_versions():
    root = Path(__file__).parents[2] / "DESCRIPTION"
    if root.exists():
        line = next(s for s in root.read_text("utf-8").splitlines() if s.startswith("Version:"))
        assert _core.version() == line.split()[1]
    from importlib.metadata import version

    from mieco._version import pep440

    # The wheel's name, which pyproject.toml works out, and the core's own version.
    assert version("mieco") == mieco.__version__
    assert pep440("0.1.0") == "0.1.0"
    assert pep440("0.1.0.9000") == pep440("0.1.0-9000") == "0.1.0.post0.dev9000"


def test_the_core_has_threads():
    assert _core.has_threads()


# ---------------------------------------------------------------- several threads


def test_threads():
    """Each thread gets its own result, error and warnings."""
    failures = []

    def work(k):
        try:
            for i in range(200):
                x = np.full(500, k * 1000.0 + i)
                assert np.array_equal(mieco.call(".echo", x=x)["x"].values, x)
                status, value, message, arg, _, warned, *_ = _core.call(
                    ".fail", pack(Node("list", [Node("string", ["input"])], {"names": Node("string", ["how"])}))
                )
                assert (status, value, arg, warned) == (_call.INPUT_ERROR, None, "how", [])
                status, value, message, _, _, warned, *_ = _core.call(
                    ".fail", pack(Node("list", [Node("string", ["warning"])], {"names": Node("string", ["how"])}))
                )
                assert (status, message, len(warned)) == (_call.OK, None, 1) and unpack(value).values.tolist() == [1]
        except BaseException as e:
            failures.append(e)

    threads = [threading.Thread(target=work, args=(k,)) for k in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not failures


def test_the_gil_is_released():
    """Python goes on while the core works."""
    done = []
    t = threading.Thread(target=lambda: done.append(_core.spin(0.5)))
    t.start()
    ticks = 0
    while not done:
        time.sleep(0.01)
        ticks += 1
    t.join()
    assert ticks > 3   # (Of some 50: a busy machine sleeps longer than it was asked to.)


# ---------------------------------------------------------------- interrupts
#
# `_core.spin(seconds)` is a guarded call that only asks, as a long kernel does,
# whether to stop: no function that the core has by name runs long enough.


@pytest.fixture
def heard():
    """Ctrl-C as Python has it by default, which a shell's background jobs are started without."""
    old = signal.signal(signal.SIGINT, signal.default_int_handler)
    yield
    signal.signal(signal.SIGINT, old)


@pytest.mark.skipif(os.name == "nt", reason="a process can't send itself Ctrl-C on Windows")
@pytest.mark.parametrize("own", [0, 1])
def test_ctrl_c(own, heard):
    timer = threading.Timer(0.2, os.kill, (os.getpid(), signal.SIGINT))
    timer.start()
    start = time.monotonic()
    with pytest.raises(KeyboardInterrupt):
        _core.spin(20, own)
    assert time.monotonic() - start < 5
    timer.join()
    assert mieco.call(".echo", x=1)["x"].values.tolist() == [1]


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs setitimer()")
def test_signal_handlers():
    seen = []

    def handler(*_):
        # Not mieco itself, which would wait for this very call to end.
        with pytest.raises(RuntimeError, match="signal's handler"):
            mieco.call(".echo", x=1)
        seen.append(1)
        if len(seen) == 2:
            raise LookupError("enough")

    old = signal.signal(signal.SIGALRM, handler)
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.1, 0.1)
        with pytest.raises(LookupError, match="enough"):
            _core.spin(20)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)
    assert len(seen) == 2


@pytest.mark.skipif(os.name == "nt", reason="a process can't send itself Ctrl-C on Windows")
def test_ctrl_c_while_another_thread_runs(heard):
    """A call that waits for its turn can be stopped too."""

    def hold():
        with _call._lock:
            _core.spin(1.5)

    t = threading.Thread(target=hold)
    t.start()
    time.sleep(0.2)
    timer = threading.Timer(0.2, os.kill, (os.getpid(), signal.SIGINT))
    timer.start()
    start = time.monotonic()
    with pytest.raises(KeyboardInterrupt):
        mieco.call(".echo", x=1)
    assert time.monotonic() - start < 1
    timer.join()
    t.join()


def test_text_goes_to_sys_stdout(capsys):
    _core.spin(0)
    assert capsys.readouterr().out == "spun for 0 seconds\n"


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs fork()")
def test_after_a_fork():
    code = """
        import os, mieco, numpy as np
        mieco.call(".echo", x=1)
        pid = os.fork()
        assert mieco.call(".echo", x=np.arange(3.0))["x"].values.tolist() == [0, 1, 2]
        if pid == 0: os._exit(0)
        assert os.waitpid(pid, 0)[1] == 0
    """
    subprocess.run([sys.executable, "-W", "ignore", "-c", textwrap.dedent(code)], check=True, timeout=60)


def test_numpy_is_enough():
    """Without pandas and SciPy, and without importing them."""
    code = """
        import sys
        for name in ("pandas", "scipy", "scipy.sparse"): sys.modules[name] = None
        import mieco, numpy as np
        r = mieco.call(".echo", x=[[1, 2.5], "a"], y=np.eye(2))
        assert r["y"].values.tolist() == [[1, 0], [0, 1]]
        frame = mieco.Node("list", [mieco.Node("double", np.ones(2))], {"names": mieco.Node("string", ["a"]), "class": mieco.Node("string", ["data.frame"])})
        assert mieco.Result(frame).values["a"].tolist() == [1, 1]
        repr(mieco.Result(frame))
    """
    subprocess.run([sys.executable, "-c", textwrap.dedent(code)], check=True, timeout=60)
    code = "import mieco, sys; mieco.call('.echo', x=1); assert not {'pandas', 'scipy'} & set(sys.modules)"
    subprocess.run([sys.executable, "-c", code], check=True, timeout=60)


# ---------------------------------------------------------------- signatures and help


def test_every_function_has_a_signature():
    """That of the schema: _functions/ is made of it, and a call checks its arguments against it."""
    for fn in mieco.functions():
        function = getattr(mieco, fn)
        assert function.__name__ == fn and "Parameters" in function.__doc__ and "Examples" in function.__doc__
        names = list(inspect.signature(function).parameters)
        page = ["width", "height"] if _schema.draws(fn) else []
        assert sorted(names) == sorted([*("kwargs" if n == "..." else _schema.python_name(n) for n in _schema.arguments(fn)), *page]), fn
    assert str(inspect.signature(mieco.shannon)) == "(counts: 'Counts', margin: 'Literal[1, 2]' = 1, cpus: 'int' = <default>) -> 'Result'"
    assert "Shannon" in mieco.shannon.__doc__
    assert "lambda_" in inspect.signature(mieco.coda_lasso).parameters


def test_native_functions_are_in_the_module():
    """When this fails, run data-raw/bindings/python_functions.py: the core has other functions than the package."""
    assert sorted(mieco._functions.__all__) == mieco.functions()
    for fn in mieco.functions():
        assert callable(getattr(mieco, fn)) and fn in mieco.__all__ and mieco.has(fn)
    assert not any(fn.startswith(".") for fn in mieco.functions())


# ---------------------------------------------------------------- what the core is given


@pytest.fixture
def fake(monkeypatch):
    """A core that has every function, keeps the arguments, and gives back `fake.result`."""

    class Fake:
        result = Node("null")
        status = _call.OK
        calls = []

        def call(self, fn, packed):
            args = unpack_given(packed)
            self.calls.append(args)
            return self.status, pack_back(self.result), "a message", None, None, [], None, None

    out = Fake()
    out.calls = []
    monkeypatch.setattr(_core, "has", lambda fn: True)
    monkeypatch.setattr(_core, "call", out.call)
    return out


def unpack_given(x):
    """As unpack(), for what pack() made: the arrays themselves."""
    code, values, attrs = x
    type = mieco._node.TYPES[code]
    if type == "list":
        values = [unpack_given(v) for v in values]
    return Node(type, values, {k: unpack_given(v) for k, v in (attrs or {}).items()})


def pack_back(node):
    code, values, attrs = pack(node)
    if node.type == "list":
        values = [pack_back(v) for v in node.values]
    elif isinstance(values, np.ndarray):
        values = bytearray(values.tobytes())
    return code, values, {k: pack_back(v) for k, v in node.attrs.items()} or None


def with_history(args):
    """A result whose last step has these arguments."""
    step = {"fn": "bray", **({"args": args} if args else {}), "omitted": "counts"}
    from mieco._convert import node

    info = Node("list", [node("bray"), Node("list", [node(step)])], {"names": node(["fn", "history"])})
    return Node("double", np.array([1.0]), {".mieco": info})


def test_rows_in_memory_are_given_as_they_lie(fake):
    pd = pytest.importorskip("pandas")
    x = np.arange(6.0).reshape(2, 3)
    fake.result = with_history({"norm": "percent"})
    out = mieco.call("bray", counts=x, norm="percent")
    counts = fake.calls[-1].get("counts")
    assert np.shares_memory(counts.values, x) and counts.dim == (3, 2)
    # The core is told where the samples are; `margin` is the caller's to give.
    assert counts.attrs[".margin"].values.tolist() == [2]
    assert fake.calls[-1].names == ["counts", "norm"]
    # The history is the core's, of the call as it was made.
    assert out.history == [{"fn": "bray", "args": {"norm": "percent"}, "omitted": "counts"}]

    fake.result = with_history({"margin": 2, "norm": "percent"})
    out = mieco.call("bray", counts=pd.DataFrame(x, ["a", "b"], ["x", "y", "z"], copy=False), norm="percent", margin=2)
    counts = fake.calls[-1].get("counts")
    assert counts.dimnames == [["x", "y", "z"], ["a", "b"]] and counts.attrs[".margin"].values.tolist() == [1]
    assert fake.calls[-1].get("margin").values.tolist() == [2]
    assert out.history == [{"fn": "bray", "args": {"margin": 2, "norm": "percent"}, "omitted": "counts"}]


def test_columns_in_memory_are_given_as_they_lie(fake):
    x = np.asfortranarray(np.arange(6.0).reshape(2, 3))
    mieco.call("bray", counts=x)
    counts = fake.calls[-1].get("counts")
    assert np.shares_memory(counts.values, x) and counts.dim == (2, 3)
    assert fake.calls[-1].names == ["counts"]  # Only what was given.


def test_a_function_for_pairs(fake):
    """It is called as R calls it: with two positions from 1, in the order of the distances."""
    asked = []

    def near(i, j):
        asked.append((i, j))
        return j - i == 1

    for x, margin in ((np.ones((4, 3)), 1), (np.ones((3, 4)), 2), (np.ones((4, 3), order="F"), 1)):
        asked.clear()
        mieco.call("bray", pairs=near, counts=x, margin=margin)
        assert asked == [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
        pairs = fake.calls[-1].get("pairs")
        assert pairs.type == "logical" and pairs.values.tolist() == [1, 0, 0, 1, 0, 1]
        assert pairs.attrs[".given"].type == "list"  # what history doesn't keep
    mieco.call("bray", counts=np.ones((4, 3)), pairs=lambda i, j: j)
    assert fake.calls[-1].get("pairs").type == "integer"
    with pytest.raises(ZeroDivisionError):
        mieco.call("bray", counts=np.ones((4, 3)), pairs=lambda i, j: 1 / 0)
    with pytest.raises(mieco.NotNativeError) as e:
        mieco.call("beta_div_rarefied", counts=np.ones((4, 3)), pairs=lambda i, j: True)
    assert e.value.arg == "pairs"


def test_covariates_as_a_formula(fake):
    """`given` names columns, or is a formula, which has a tilde."""
    for given, type in (("~ a + b", "formula"), (["a", "b"], "string"), ("a", "string")):
        mieco.call("elastic_net", counts=np.ones((4, 3)), y=[1, 2, 3, 4], given=given)
        assert fake.calls[-1].get("given").type == type


def test_several_tables(fake):
    """diablo()'s: a dict of them by name, or a list."""
    a, b = np.ones((4, 3)), np.zeros((4, 2))
    mieco.call("diablo", counts={"x": a, "y": b}, groups=["u", "v"] * 2, n_features=2)
    counts = fake.calls[-1].get("counts")
    assert counts.type == "list" and list(counts.names) == ["x", "y"]
    assert [v.dim for v in counts.values] == [[4, 3], [4, 2]] or [tuple(v.dim) for v in counts.values] == [(4, 3), (4, 2)]
    assert fake.calls[-1].get("n_features").type == "double"  # as R reads 2
    mieco.call("diablo", counts=[a, b], groups=["u", "v"] * 2)
    assert fake.calls[-1].get("counts").names is None


def test_a_result_that_has_the_shape_of_the_table_is_not_turned(fake):
    x = np.arange(6.0).reshape(2, 3)
    mieco.call("rarefy", counts=x)
    counts = fake.calls[-1].get("counts")
    assert counts.dim == (2, 3) and counts.values.tolist() == [0, 3, 1, 4, 2, 5]


def test_sparse_rows_are_given_as_they_lie(fake):
    sp = pytest.importorskip("scipy.sparse")
    x = sp.csr_array(np.array([[0, 1.5, 0], [2, 0, 3]]))
    mieco.call("bray", counts=x)
    counts = fake.calls[-1].get("counts")
    assert np.shares_memory(counts.get("x").values, x.data) and counts.get("Dim").values.tolist() == [3, 2]
    assert counts.attrs[".margin"].values.tolist() == [2] and fake.calls[-1].names == ["counts"]
    mieco.call("rarefy", counts=x)
    assert fake.calls[-1].get("counts").get("Dim").values.tolist() == [2, 3]


def test_an_error_is_of_the_table_as_given(fake):
    fake.status = _call.INPUT_ERROR
    with pytest.raises(mieco.InputError):
        mieco.call("bray", counts=np.arange(6.0).reshape(2, 3))
    assert [c.get("counts").dim for c in fake.calls] == [(3, 2), (2, 3)]
    assert fake.calls[1].names == ["counts"]


def test_types_of_arguments(fake):
    pd = pytest.importorskip("pandas")

    def given(fn, **args):
        mieco.call(fn, **args)
        return fake.calls[-1]

    # A number is a double and an integer an integer, however Python wrote them.
    assert given("hill", counts=np.eye(2), q=1).get("q").type == "double"
    assert given("rarefy", counts=np.eye(2), depth=1e3).get("depth").type == "integer"
    # Counts of true and false are 1 and 0; metadata is a data frame.
    assert given("shannon", counts=np.eye(2, dtype=bool)).get("counts").type == "integer"
    df = pd.DataFrame({"a": [1, 2]})
    assert given("shannon", counts=df).get("counts").dim is not None
    assert given("permanova", dm=np.eye(2), data=df).get("data").classes == ["data.frame"]
    assert given("shannon", counts=[[1, 2], [3, 4]]).get("counts").dim == (2, 2)
    # Names that Python can't write.
    assert given("coda_lasso", counts=np.eye(2), lambda_=1).names == ["counts", "lambda"]
    with pytest.raises(TypeError, match="has no argument 'depth'"):
        mieco.call("shannon", counts=np.eye(2), depth=1)
    with pytest.raises(TypeError, match=r"shannon\(\): missing a required argument: 'counts'"):
        mieco.shannon()
    with pytest.raises(mieco.InputError, match="'t' of the table does not hold numbers"):
        mieco.call("shannon", counts=pd.DataFrame({"t": ["a"]}))
    mieco.shannon(np.eye(2), cpus=1)
    assert fake.calls[-1].names[-1] == "cpus" and fake.calls[-1].get("cpus").type == "integer"


def test_numbers_and_words_in_one_list():
    """`[0.3, "sqrt"]` is R's c(0.3, "sqrt"), which is text."""
    study = mieco.example()
    want = mieco.random_forest(study, "age", n_trees=10, max_features=["0.3", "sqrt"])
    for v in ([0.3, "sqrt"], (np.float64(0.3), "sqrt")):
        assert mieco.random_forest(study, "age", n_trees=10, max_features=v) == want
        assert mieco.check("random_forest", {"y": "age", "max_features": v})["max_features"] == ["0.3", "sqrt"]
    want = mieco.feature_volatility(study, "subject", "day", n_trees=10, max_features=["5", "sqrt"])
    assert mieco.feature_volatility(study, "subject", "day", n_trees=10, max_features=[5, "sqrt"]) == want
    assert mieco.check("feature_volatility", {"states": "day", "subjects": "subject", "max_features": [5, "log2"]})["max_features"] == ["5", "log2"]
    for v in ([True, "sqrt"], [None, "sqrt"], [0.3, "x"], [[0.3], "sqrt"]):
        with pytest.raises(mieco.InputError, match="`max_features` must be") as e:
            mieco.random_forest(study, "age", n_trees=10, max_features=v)
        assert e.value.arg == "max_features"


def test_values_by_name():
    """Colours by what they are of, and parts of features that are summed; several names of features where a number would do."""
    study = mieco.example()
    col = {"Other": "black", "Blautia": "#ff0000"}
    assert mieco.check("plot_composition", {"col": col}) == {"col": col}
    figure = mieco.plot_composition(study, col=col)
    assert "#000000" in figure.svg() and "#ff0000" in figure.svg().lower()
    parts = {"a": ["Blautia", "Roseburia"], "b": "Bacteroides", "c": "Prevotella"}
    assert list(mieco.plot_ternary(study, parts=parts).table.to_dict())[1:4] == ["a", "b", "c"]
    names = ["Blautia", "Bacteroides"]
    assert mieco.check("plot_abundance", {"n_features": names}) == {"n_features": names}
    assert sorted(mieco.plot_abundance(study, n_features=names).table.to_dict()["feature"]) == sorted(names)
