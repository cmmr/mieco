# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Doubles as text: plans/cli.md, "Numbers"."""


def number(x):
    """One finite number: a float with the fewest of 15, 16 and 17 digits that read back the same."""
    if isinstance(x, int):
        return str(x)
    s = "%.15g" % x
    if float(s) != x:
        s = "%.16g" % x
        if float(s) != x:
            s = "%.17g" % x
    return s


def number_text(values):
    return [number(v) for v in values.tolist()]
