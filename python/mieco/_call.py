# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Calls into the core."""

import os
import sys
import threading
import warnings

from . import _convert, _core, _schema
from ._errors import Error, InputError, MiecoWarning, NotNativeError
from ._node import Node, named_list, pack, unpack
from ._result import Result

OK, ERROR, INPUT_ERROR, INTERRUPT, NO_FUNCTION = range(5)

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


def has(fn):
    """Whether the core has the function, so that Python can run it."""
    return _core.has(fn)


def functions():
    """The names of the functions that Python can run, in order."""
    return sorted(fn for fn in _core.functions() if not fn.startswith("."))


def call(fn, /, **args):
    """Run the mieco function named ``fn``.

    ``mieco.call("bray", counts=x, norm="percent")`` is
    ``mieco.bray(x, norm="percent")``. Arguments have R's names (or, for
    those that Python can't write, ``lambda_`` for ``lambda`` and ``na_rm`` for
    ``na.rm``); those left out have their defaults.

    Returns a :class:`mieco.Result`. Raises :class:`mieco.InputError`,
    :class:`mieco.Error`, or :class:`mieco.NotNativeError` for a function that
    only R has. A warning of mieco's is a :class:`mieco.MiecoWarning`.
    """
    return run(fn, args)


def run(fn, args):
    if not has(fn):
        raise NotNativeError(fn, _schema.known(fn))
    specs = _schema.arguments(fn)
    if specs is not None:
        names = {_schema.python_name(name): name for name in specs}
        args = {names.get(name, name): value for name, value in args.items()}
        for name in args:
            if name not in specs and "..." not in specs:
                raise TypeError(f"{fn}() has no argument {name!r}. Its arguments: {', '.join(specs)}.")

    nodes, turned = convert(fn, args, specs or {}, turn=True)
    done = run_core(fn, nodes)
    if turned and done[0] in (ERROR, INPUT_ERROR):
        # Its words may be of rows and columns: those of the caller's table.
        done = run_core(fn, convert(fn, args, specs, turn=False)[0])
    status, value, message, arg, sample, warned = done

    for text in warned:
        warn(text)
    if status == INPUT_ERROR:
        raise InputError(message, arg, sample)
    if status == NO_FUNCTION:
        raise NotNativeError(fn, _schema.known(fn))
    if status == INTERRUPT:
        raise KeyboardInterrupt
    if status != OK:
        raise Error(message)

    out = Node("null") if value is None else unpack(value)
    if turned:
        restore_margin(out, args, specs)
    return Result(out, {"fn": fn})


def run_core(fn, nodes):
    packed = pack(named_list(nodes))
    with _lock:
        return _core.call(fn, packed)


def warn(text):
    """The warning, at the line that called mieco."""
    level, frame = 2, sys._getframe(1)
    while frame.f_back is not None and frame.f_globals.get("__package__") == __package__:
        level, frame = level + 1, frame.f_back
    warnings.warn(text, MiecoWarning, stacklevel=level)


# The types of arguments whose table is a matrix; other tables are data frames.
MATRICES = ("counts", "dist", "ordination", "alpha")


def convert(fn, args, specs, turn):
    """The arguments as nodes, and whether the table of counts was turned.

    NumPy's arrays lie row by row and R's matrices column by column, so a table
    of samples in rows is, as it lies, R's matrix with the samples in columns.
    For a function whose result is the same either way, it is given as that,
    with the other ``margin``, and nothing is copied.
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
    for name, value in args.items():
        type = specs.get(name, {}).get("type")
        if type in MATRICES:
            node, flip = _convert.argument(name, value, lambda x, t=turn and name == "counts": _convert.matrix(x, t))
            turned = turned or flip
        else:
            node = _convert.argument(name, value, lambda x, t=type: _convert.typed(x, t))
        out[name] = node
    if turned:
        out["margin"] = _convert.node(3 - int(margin))
        if "margin" not in args:  # in the function's order
            out = {name: out[name] for name in specs if name in out} | {k: v for k, v in out.items() if k not in specs}
    return out, turned


def restore_margin(out, args, specs):
    """Put the caller's margin in the last step of the result's history, this call's, for the one the core was given."""
    info = out.attrs.get(".mieco")
    history = info.get("history") if info is not None else None
    if history is None or not len(history):
        return
    step = history.values[-1]
    items = dict(zip(step.names, step.values))
    old = items.get("args")
    given = dict(zip(old.names, old.values)) if old is not None else {}
    given.pop("margin", None)
    if args.get("margin", 1) != specs["margin"].get("default", 1):
        given["margin"] = _convert.node(args["margin"])
    given = {name: given[name] for name in specs if name in given} | {k: v for k, v in given.items() if k not in specs}
    items.pop("args", None)
    new = {}
    for name, v in items.items():
        new[name] = v
        if name == "fn" and given:
            new["args"] = named_list(given)
    history.values[-1] = named_list(new)


def make_function(fn):
    """A Python function for one of the core's."""
    signature = _schema.signature(fn)
    if signature is None:

        def function(**args):
            return run(fn, args)

    else:

        def function(*args, **kwargs):
            try:
                bound = signature.bind(*args, **kwargs).arguments
            except TypeError as e:
                raise TypeError(f"{fn}(): {e}") from None
            # Only what was given: R's functions tell the two apart.
            more = bound.pop("kwargs", {}) if "kwargs" in signature.parameters else {}
            return run(fn, {**bound, **more})

        function.__signature__ = signature
    function.__name__ = function.__qualname__ = fn
    function.__module__ = __package__
    function.__doc__ = _schema.documentation(fn)
    return function
