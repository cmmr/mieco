# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Calls into the core."""

import functools
import inspect
import logging
import os
import platform
import sys
import threading
import time
import warnings
from importlib import resources
from typing import Any, Callable, List, TypeVar, cast

import numpy as np

from . import _convert, _core, _schema
from ._errors import Error, InputError, MiecoWarning, NotNativeError
from ._node import Node, integers, named_list, pack, strings, unpack
from ._options import options
from ._result import Dataset, Result
from ._types import DEFAULT
from ._version import pep440

F = TypeVar("F", bound=Callable[..., Any])

OK, ERROR, INPUT_ERROR, INTERRUPT, NO_FUNCTION, NOT_NATIVE = range(6)

# What mieco has to say that is no warning, such as the pseudocount that it
# chose. R prints it; a program in Python asks for it.
log = logging.getLogger("mieco")
log.addHandler(logging.NullHandler())

# The core runs one call at a time and has a lock of its own. This one is
# waited for in Python, where Ctrl-C ends the wait (in the core it couldn't),
# and it keeps other threads from making nodes during a call: without memory,
# value.c would take that for an error of the running call.
_lock = threading.RLock()


def _after_fork():
    global _lock
    _lock = threading.RLock()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_after_fork)


def has(fn: str) -> bool:
    """Whether the core has the function, so that Python can run it."""
    return _core.has(fn)


def functions() -> List[str]:
    """The names of the functions that Python can run, in order."""
    return sorted(fn for fn in _core.functions() if not fn.startswith("."))


def call(fn: str, /, **args: Any) -> Any:
    """Run the mieco function named ``fn``.

    ``mieco.call("bray", counts=x, norm="percent")`` is
    ``mieco.bray(x, norm="percent")``. Arguments have R's names (or, for
    those that Python can't write, ``lambda_`` for ``lambda`` and ``na_rm`` for
    ``na.rm``); those left out have their defaults.

    Returns a :class:`mieco.Result`, or a :class:`mieco.Figure` where the function draws one
    (``plot_composition()``), whose ``table`` is the result. Raises :class:`mieco.InputError`,
    :class:`mieco.Error`, or :class:`mieco.NotNativeError` for a function, or an
    argument's value, that only R has. A warning of mieco's is a
    :class:`mieco.MiecoWarning`; what it chose where an argument is ``"auto"``
    goes to the logger ``mieco``, at the level INFO.
    """
    return run(fn, args)


# predict() is a method of a result (Result.predict()), so the schema of functions
# doesn't have it: the types of its arguments, of whatever model.
PREDICT = {"object": {"type": "result"}, "counts": {"type": "counts"}, "data": {"type": "metadata"}, "given": {"type": "metadata"}}


def run(fn, args):
    began = time.perf_counter()
    if not has(fn):
        raise NotNativeError(fn, _schema.known(fn))
    specs = PREDICT if fn == ".predict" else _schema.arguments(fn)
    via = (specs or {}).get("...", {}).get("via")  # Whose arguments its `...` are too: da_sensitivity()'s, da_test()'s.
    if via:
        specs = {**_schema.arguments(via), **specs}
    if specs is not None and fn != ".predict":
        names = {_schema.python_name(name): name for name in specs}
        args = {names.get(name, name): value for name, value in args.items()}
        for name in args:
            if name not in specs and "..." not in specs:
                raise TypeError(f"{fn}() has no argument {name!r}. Its arguments: {', '.join(specs)}.")

    page = None
    if _schema.draws(fn):
        from . import _plot

        args = dict(args)
        page = _plot.page(args.pop("width", 7), args.pop("height", 7))
    nodes, turned = convert(fn, args, specs or {}, turn=True)
    if fn == "valencia" and "centroids" not in args:
        nodes["centroids"] = valencia_centroids()
    done = run_core(fn, nodes)
    if turned and done[0] in (ERROR, INPUT_ERROR):
        # Its words may be of rows and columns: those of the caller's table.
        nodes = {**nodes, **convert(fn, args, specs, turn=False)[0]}
        done = run_core(fn, nodes)
    node = finish(fn, done)
    if page is None:
        return Result(node, fn, took=time.perf_counter() - began)
    figure = _plot.drawn(node, fn, page)
    figure.table._took = time.perf_counter() - began
    return figure


@functools.lru_cache(maxsize=None)
def valencia_centroids():
    """VALENCIA's own centroids, data of the package as they are of R's: where none are given."""
    from ._dataset import read_result

    with resources.as_file(resources.files(__package__) / "valencia_centroids.moxi") as path:
        node = read_result(path).node
    node.attrs[".found"] = _convert.argument("found", True)  # history doesn't mention them
    return node


def finish(fn, done):
    """The node of a call's result, once what it said is passed on; or its error."""
    status, value, message, arg, sample, said, fields, kind = done

    for is_message, text, cls, samples, more in said:
        if is_message:
            log.info("%s", text)
        else:
            more = condition_fields(more)
            more.pop("arg", None)
            warn(text, cls, more.pop("samples", samples), **more)
    if status == INPUT_ERROR:
        more = condition_fields(fields)
        arg = None if arg is None else _schema.python_name(arg)  # as the caller writes it
        raise InputError(message, arg, sample, more.get("samples"), more.get("columns"), kind)
    if status == NO_FUNCTION:
        raise NotNativeError(fn, _schema.known(fn))
    if status == NOT_NATIVE:
        raise NotNativeError(fn, True, arg, message)
    if status == INTERRUPT:
        raise KeyboardInterrupt
    if status != OK:
        raise Error(message)

    return Node("null") if value is None else unpack(value)


def ask(name, /, **args):
    """One of the core's own functions for bindings (their names begin with a dot), as a node."""
    return finish(name, run_core(name, {k: _convert.argument(k, value) for k, value in args.items() if value is not None}))


def run_core(fn, nodes):
    args = named_list(nodes)
    if options.key_defaults is not None and not fn.startswith("."):  # (Else the core looks at the environment.)
        args.attrs[".key_defaults"] = _convert.argument("key_defaults", options.key_defaults)
    if fn == "methods_text":  # Who ran the analyses, in its last sentence.
        args.attrs[".software"] = strings([f"the Python package mieco (version {_core.version()}) in Python {platform.python_version()}"])
    packed = pack(args)
    with _lock:
        return _core.call(fn, packed)


def binding():
    """What a step of a file's history says that it ran with: the versions of Python and of what takes part."""
    versions = {"Python": platform.python_version(), "mieco": pep440(_core.version()), "numpy": np.__version__}
    return Node("string", list(versions.values()), {"names": strings(versions)})


def condition_fields(packed):
    """What a warning or an error has beside its text: samples and columns as lists of text, counts as int."""
    if packed is None:
        return {}
    node = unpack(packed)
    out = {}
    for name, value in zip(node.names or [], node.values):
        if name in ("n_dropped", "n_used"):
            out[name] = int(value.values[0])
        elif value.type == "string":
            out[name] = list(value.values)
        else:  # samples without names, by their positions from 1
            out[name] = [str(v) for v in value.values.tolist()]
    return out


def warn(text, kind=None, samples=None, **more):
    """The warning, at the line that called mieco."""
    level, frame = 2, sys._getframe(1)
    while frame.f_back is not None and frame.f_globals.get("__package__") == __package__:
        level, frame = level + 1, frame.f_back
    warnings.warn(MiecoWarning(text, kind, samples, **more), stacklevel=level)


# The types of arguments whose table is a matrix; other tables are data frames.
MATRICES = ("counts", "dist", "ordination", "alpha")


# The functions whose `counts` is several tables of the same samples: a dict of
# them by name, or a list.
TABLE_LISTS = ("diablo", "diablo_tune", "rpca_joint")


def table(x):
    """The node of one table of several: of a study, its counts, with their names."""
    if not isinstance(x, Dataset):
        return _convert.matrix(x)[0]
    node = _convert.matrix(x.counts)[0]
    names = Node("list", [strings(x.samples), strings(x.features)])
    if node.type != "list":
        node.attrs["dimnames"] = names
        return node
    return Node("list", [names if k == "Dimnames" else v for k, v in zip(node.names, node.values)], node.attrs)


def tables(name, value):
    """The list node of several tables."""
    each = [_convert.argument(name, v, table) for v in (value.values() if isinstance(value, dict) else value)]
    return named_list(dict(zip(map(str, value), each))) if isinstance(value, dict) else Node("list", each)


def convert(fn, args, specs, turn):
    """The arguments as nodes, and whether the table of counts was turned.

    NumPy's arrays lie row by row and R's matrices column by column, so a table
    of samples in rows is, as it lies, R's matrix with the samples in columns.
    For a function whose result is the same either way, it is given as that,
    with a note for the core of where its samples are, and nothing is copied.
    """
    counts = [name for name, a in specs.items() if a.get("type") == "counts"]
    margin = args.get("margin", 1)
    turn = (
        turn
        and counts == ["counts"]
        and "margin" in specs
        and isinstance(margin, (int, float))
        and margin in (1, 2)
        and bool(_schema.kinds(fn))
        and set(_schema.kinds(fn)) <= {"alpha", "dist"}
    )
    out, turned = {}, False
    if _schema.draws(fn):  # Its colours, and what every figure takes (`main`, `cex`).
        from . import _plot

        look = [name for name in args if name not in specs or name in _plot.COLORS]
        out = {name: _plot.argument(name, args[name]) for name in look}
        args = {name: value for name, value in args.items() if name not in out}
    for name, value in args.items():
        type = specs.get(name, {}).get("type")
        if "counts" in (specs.get(name, {}).get("forms") or ()):
            type = "counts"  # or distances (varpart())
        if name == "pairs" and callable(value):
            continue  # once there is a table
        if name == "counts" and (isinstance(value, (dict, list, tuple)) if fn in TABLE_LISTS else fn == ".predict" and isinstance(value, dict)):
            node = tables(name, value)
        elif type in MATRICES:
            node, flip = _convert.argument(name, value, lambda x, t=turn and name == "counts": _convert.matrix(x, t))
            turned = turned or flip
            if type == "alpha" and node.type in ("integer", "double") and node.dim is None:
                # A vector is called by its variable's name, which here only a Series has.
                label = getattr(value, "name", None)
                if isinstance(label, str) and ".mieco" not in node.attrs:
                    node.attrs[".label"] = strings([label])
        elif isinstance(value, str) and "~" in value and (
            name not in specs or (type != "formula" and "formula" in (specs[name].get("forms") or ()))
        ):
            # One of R's `...` (a set of varpart()), or an argument that names
            # columns or is a formula (`given`): a formula, which is text here.
            node = Node("formula", [value], {"class": strings(["formula"])})
        elif fn == "read_tree" and name == "newick":
            node = _convert.argument(name, value, _convert.newick)
        elif type == "metadata":
            node = _convert.argument(name, value, _convert.metadata)
        else:
            words = _schema.takes_words(specs.get(name, {}))
            node = _convert.argument(name, value, lambda x, t=type, w=words: _convert.typed(x, t, w))
        out[name] = node
    if turned:
        # The core is told where the node's samples are (`.margin`), and
        # `margin` stays as the caller gave it, which is what history keeps.
        out["counts"].attrs[".margin"] = integers([3 - int(margin)])
    if callable(args.get("pairs")):
        if fn == "beta_div_rarefied":  # Its samples are those that rarefying keeps, which only the core finds.
            message = "`pairs` of beta_div_rarefied() can't be a function in Python: give the positions of the pairs."
            raise NotNativeError(fn, True, "pairs", message)
        out["pairs"] = pairs_from(args["pairs"], out.get("counts"), margin)
    return out, turned


def pairs_from(function, counts, margin):
    """What a function says of each pair of samples, as R calls it.

    It gets the positions of two samples, from 1 and the lower one first, in the
    order of the distances, and says whether that pair is wanted (or returns
    numbers, the positions of pairs).
    """
    n = 0
    if counts is not None and counts.type != "null":
        if counts.type == "dataset":
            shape = ask(".dataset_parts", x=counts)
            counts, margin = shape.get("counts"), 3 - int(shape.get("margin").values[0])
        dim = counts.dim or (counts.get("Dim").values.tolist() if "dgCMatrix" in counts.classes else None)
        own = counts.attrs.get(".margin")
        margin = int(own.values[0]) if own is not None else margin
        if dim and len(dim) == 2 and isinstance(margin, (int, float)) and margin in (1, 2):
            n = dim[int(margin) - 1]
    # (Without two samples the core refuses the table, or the margin, first.)
    said = [function(i, j) for i in range(1, n) for j in range(i + 1, n + 1)]
    out = _convert.argument("pairs", said, lambda x: _convert.typed(x, "integer"))
    out.attrs[".given"] = Node("list", [])  # history keeps no function, nor this
    return out


def native(described: F) -> F:
    """The function of the core that ``described`` has the name, the signature and the help of (_functions/)."""
    fn = described.__name__

    @functools.wraps(described)
    def function(*args, **kwargs):
        signature = signature_of(described)
        try:
            bound = signature.bind(*args, **kwargs).arguments
        except TypeError as e:
            raise TypeError(f"{fn}(): {e}") from None
        # Only what was given: the core tells the two apart.
        more = bound.pop("kwargs", {}) if "kwargs" in signature.parameters else {}
        return run(fn, {name: value for name, value in (*bound.items(), *more.items()) if value is not DEFAULT})

    function.__module__ = __package__
    return cast(F, function)


@functools.lru_cache(maxsize=None)
def signature_of(function):
    return inspect.signature(function)
