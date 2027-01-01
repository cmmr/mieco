# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Makes the results that the wrappers' tests are given (INPUTS of calls.py), in galaxy/test-data/.

    python data-raw/bindings/test_inputs.py <the C program>

Run it after example_study.py, and after a change of what a result file holds.
"""

import os
import subprocess
import sys

import calls
from common import ROOT, arguments

DATA = ROOT / "galaxy" / "test-data"


def word_list(fn, given):
    """The arguments of a call as the words of a command on the files of galaxy/test-data/."""
    out = [fn]
    for name, v in given.items():
        out.append(f"--{name}")
        if isinstance(v, dict):
            out += [f"{k}={one(x)}" for k, x in v.items()]
        elif isinstance(v, list):
            out += [one(x) for x in v]
        else:
            # (What can also be the name of a column is a file with an @.)
            named = isinstance(v, calls.Of) and arguments(fn)[name]["type"] in ("samples", "columns")
            out.append("@taxonomy.tsv::" + v if name == "feature_groups" else "@" * named + one(v))
    return out


def one(v):
    if isinstance(v, calls.Made):
        return f"{v.name}.moxi"
    if isinstance(v, calls.Of):
        return {"counts": "counts.tsv", "data": "metadata.tsv", "tree": "tree.nwk"}[v.name]
    return str(v).lower() if isinstance(v, bool) else str(v)


def main():
    program = os.path.abspath(sys.argv[1])
    # (What a step says of its run, told: a file is the same until its result changes. src/core/step_ran.h.)
    env = {**os.environ, "SOURCE_DATE_EPOCH": "1766707200", "MIECO_STEP_ENVIRONMENT": '{"made":"by test_inputs.py"}', "MIECO_STEP_DURATION": "1.5"}
    done = set()

    def make(name):
        fn, given = calls.made(name)
        for v in given.values():
            if isinstance(v, calls.Made) and v.name not in done:
                make(v.name)
        words = word_list(fn, given)
        subprocess.run([program, *words, "--result", f"{name}.moxi"], cwd=DATA, env=env, check=True)
        done.add(name)

    for name in calls.INPUTS:
        if name not in done:
            make(name)


if __name__ == "__main__":
    main()
