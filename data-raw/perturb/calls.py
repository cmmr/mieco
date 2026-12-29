# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The one call per native function of data-raw/bindings/calls.py as JSON, for study.r.

An argument is its value; {"of": "counts"}, "data", "tree" or a result's name; or
{"tables": {...}}, several of them by name.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bindings"))
import calls  # noqa: E402
import common  # noqa: E402


def plain(v):
    if isinstance(v, calls.Of):
        return {"of": v.name}
    if isinstance(v, dict):
        return {"tables": {k: plain(x) for k, x in v.items()}}
    return v


def listed(given):
    return {k: plain(v) for k, v in given.items()}


out = {
    "made": {name: {"fn": fn, "args": listed(given)} for name in calls.INPUTS for fn, given in [calls.made(name)]},
    "calls": {fn: listed(given) for fn in common.native() for given in [calls.call(fn)] if given is not None},
    "params": {fn: sorted(common.arguments(fn)) for fn in common.native()},
}
json.dump(out, sys.stdout)
