# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What schema.json says of the functions: the types of their arguments, and their kinds of result.

The file is R's (``inst/schema/schema.json``; ``plans/fn_schema.md``,
"schema.json"), carried in the package.
"""

import functools
import json
import keyword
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


def python_name(name):
    """R's name of an argument as Python can write it: lambda_, na_rm."""
    name = name.replace(".", "_")
    return name + "_" if keyword.iskeyword(name) else name
