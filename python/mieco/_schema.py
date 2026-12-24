# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What schema.json says of the functions: signatures, help, types of arguments.

The file is R's (``inst/schema/schema.json``; ``plans/fn_schema.md``,
"schema.json"), carried in the package.
"""

import functools
import inspect
import json
import keyword
import textwrap
from importlib import resources


@functools.lru_cache(maxsize=None)
def schema():
    return json.loads((resources.files(__package__) / "schema.json").read_text(encoding="utf-8"))


def known(fn):
    """Whether R's mieco has the function."""
    return fn in schema()["functions"]


@functools.lru_cache(maxsize=None)
def arguments(fn):
    """The function's arguments by name, in order; None for a function that the schema doesn't have."""
    entry = schema()["functions"].get(fn)
    if entry is None:
        return None
    all = schema()["arguments"]
    return {all[key]["name"]: all[key] for key in entry["params"]}


def kinds(fn):
    entry = schema()["functions"].get(fn)
    return entry["returns"].get("kind", []) if entry else []


class Default:
    """In a signature, the default of an argument that the function works out itself."""

    def __init__(self, text):
        self.text = text

    def __repr__(self):
        return f"<{self.text}>"


def python_name(name):
    """R's name of an argument as Python can write it: lambda_, na_rm."""
    name = name.replace(".", "_")
    return name + "_" if keyword.iskeyword(name) else name


def signature(fn):
    """An inspect.Signature, or None for a function that the schema doesn't have."""
    args = arguments(fn)
    if args is None:
        return None
    P = inspect.Parameter
    out, kind, dots = [], P.POSITIONAL_OR_KEYWORD, False
    for name, a in args.items():
        if name == "...":
            dots = True
            continue
        if a.get("required"):
            if out and out[-1].default is not P.empty:
                kind = P.KEYWORD_ONLY  # R lets a required argument follow others
            default = P.empty
        elif a.get("default_expr") is not None:
            default = Default(a["default_expr"])
        else:
            default = a.get("default")
        out.append(P(python_name(name), kind, default=default))
    if dots:
        out.append(P("kwargs", P.VAR_KEYWORD))
    return inspect.Signature(out)


def documentation(fn):
    """The help of a function, in NumPy's layout."""
    args = arguments(fn)
    if args is None:
        return f"mieco's {fn}(). It has no description here: mieco's schema doesn't list it."
    row = title(fn)
    lines = [f"{row or fn + '()'}.", "", "Parameters", "----------"]
    for name, a in args.items():
        lines.append(f"{'**kwargs' if name == '...' else python_name(name)} : {describe(a)}")
        text = plainer(a.get("desc", ""))
        for more in ("default_note", "auto"):
            if a.get(more) and a[more] not in text:
                text += (" Default: " if more == "default_note" else " ") + plainer(a[more])
        lines += textwrap.wrap(text.strip(), 76, initial_indent="    ", subsequent_indent="    ")
    kind = ", ".join(kinds(fn))
    lines += ["", "Returns", "-------", "mieco.Result" + (f", of kind {kind}" if kind else "")]
    lines += ["", f"R's help has more: https://cmmr.github.io/mieco/reference/ ({fn})."]
    return "\n".join(lines)


def title(fn):
    """The name of a metric or method."""
    for rows in schema()["registries"].values():
        for id, row in rows.items():
            if (row.get("fn") or id) in (fn, fn + "()") and row.get("name"):
                return row["name"]
    return None


TYPES = {
    "counts": "table (array, DataFrame or sparse matrix)",
    "metadata": "DataFrame",
    "dist": "mieco.Result or square array",
    "result": "mieco.Result",
    "number": "float",
    "integer": "int",
    "logical": "bool",
    "string": "str",
    "dots": "other arguments",
}


def describe(a):
    choices = [c for c in a.get("choices", []) if c is not None]
    out = "{" + ", ".join(map(repr, choices)) + "}" if 0 < len(choices) <= 12 else TYPES.get(a.get("type"), a.get("type", "object"))
    return out + ("" if a.get("required") or a.get("type") == "dots" else ", optional")


def plainer(text):
    """R's words for Python's."""
    for r, python in (("`NULL`", "None"), ("`TRUE`", "True"), ("`FALSE`", "False")):
        text = text.replace(r, python)
    return text
