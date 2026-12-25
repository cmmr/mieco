#!/usr/bin/env python3
# Expected values for the core's Wilcoxon tests (src/core/stats_tests.c), for
# src/core/tests/test_core.c, which runs without R on every platform:
#
#   python3 data-raw/expected/core_wilcoxon.py   # writes src/core/tests/wilcoxon_values.h
#
# The tests' definitions (plans/core_wilcoxon.md, "Decided") in exact
# arithmetic. The samples are fractions here, and the doubles nearest to them
# there: 0.3 - 0.1 and 0.9 - 0.7 tie here because they are equal, and there
# because only rounding separates them. Exact p-values are counts of every
# choice of the ranks (or of the signs), in whole numbers; those of the
# normal approximation are computed to 50 digits. Written from the
# definitions (Hollander & Wolfe 1973; Pratt 1959; Cureton 1967), not from R.
# Needs mpmath (run with 1.4.1).

import random
from fractions import Fraction as F

from mpmath import mp, mpf, ncdf, sqrt

mp.dps = 50


def ranks2(v):
    """Twice the average ranks."""
    s = sorted(v)
    first, last = {}, {}
    for i, a in enumerate(s, 1):
        first.setdefault(a, i)
        last[a] = i
    return [first[a] + last[a] for a in v]


def ties(v):
    return sum(t ** 3 - t for t in (v.count(a) for a in set(v)))


def tails(counts, at):
    """P(sum <= at), P(sum >= at) from {sum: number of ways}."""
    n = sum(counts.values())
    return (F(sum(c for s, c in counts.items() if s <= at), n),
            F(sum(c for s, c in counts.items() if s >= at), n))


def choices(scores, m):
    """How many ways to choose m of the scores have each sum."""
    rows = [{0: 1}] + [{} for _ in range(m)]
    for c in scores:
        for k in range(m, 0, -1):
            for s, w in rows[k - 1].items():
                rows[k][s + c] = rows[k].get(s + c, 0) + w
    return rows[m]


def signs(scores):
    row = {0: 1}
    for c in scores:
        new = dict(row)
        for s, w in row.items():
            new[s + c] = new.get(s + c, 0) + w
        row = new
    return row


def three(le, ge):
    return [min(F(1), 2 * min(le, ge)), le, ge]


def normal(dist, var, correct):
    """p-values of a normal with mean 0, given twice the distance and the variance."""
    if var == 0:
        return None
    sd = sqrt(mpf(var.numerator) / var.denominator)
    half = F(1, 2) if correct else F(0)
    z = lambda c: (mpf((dist - c).numerator) / (dist - c).denominator) / sd
    two = half if dist > 0 else -half if dist < 0 else F(0)
    return [2 * ncdf(-abs(z(two))), ncdf(z(-half)), ncdf(-z(half))]


def rank_sum(x, y, mu, exact, correct):
    v = [a - mu for a in x] + list(y)
    n1, n2, n = len(x), len(y), len(v)
    r = ranks2(v)
    w = F(sum(r[:n1]), 2) - F(n1 * (n1 + 1), 2)
    t = ties(v)
    if t == n ** 3 - n:              # One value: W is what it must be.
        p = [1, 1, 1]
    elif exact and n1 < 50 and n2 < 50:
        small = n1 <= n2
        at = sum(r[:n1] if small else r[n1:])
        le, ge = tails(choices(r, min(n1, n2)), at)
        p = three(le, ge) if small else three(ge, le)
    else:
        p = normal(w - F(n1 * n2, 2), F(n1 * n2, 12) * (n + 1 - F(t, n * (n - 1))), correct)
    return w, p, t > 0, t


def signed_rank(x, y, mu, exact, correct):
    d = [a - b - mu for a, b in zip(x, y)] if y else [a - mu for a in x]
    n = len(d)
    r = ranks2([abs(a) for a in d])
    v = F(sum(b for a, b in zip(d, r) if a > 0), 2)
    left = [b for a, b in zip(d, r) if a != 0]
    if not left:
        p = [1, 1, 1]
    elif exact and len(left) < 50:   # Fewer than 50 that differ, however many the zeros.
        p = three(*tails(signs(left), 2 * v))
    else:
        # Of a rank r that counts or doesn't: mean r / 2, variance r^2 / 4.
        p = normal(v - F(sum(left), 4), F(sum(b * b for b in left), 16), correct)
    size = [abs(a) for a in d]
    return v, p, len(left) < n or ties(size) > 0, ties(d)


random.seed(20261225)
CASES = []


def add(what, x, y=None, paired=False, mu=0, exact=1, correct=1):
    CASES.append((what, [F(a) for a in x], [F(a) for a in y] if y else None, paired, F(mu), exact, correct))


def draw(n, digits, shift=0.0, spread=1.0):
    return [f"{random.gauss(shift, spread):.{digits}f}" for _ in range(n)]


def shares(n, depth, top, zeros=0.0):
    return [F(0 if random.random() < zeros else random.randint(0, top), depth) for _ in range(n)]


add("one and one", ["1"], ["2"])
add("W, no ties", ["1.1", "2.3", "3.7"], ["0.4", "2.9", "5.2", "6"])
add("W, no ties, in the middle", ["1", "4", "5", "8"], ["2", "3", "6", "7"])
add("W, no ties, larger first", draw(12, 4, 1), draw(9, 4))
add("W, no ties, 49 and 49", draw(49, 5, 0.9), draw(49, 5))
add("W, no ties, every x above", [str(i + 100) for i in range(20)], [str(i) for i in range(20)])
add("W, ties", ["1", "3", "5", "7"], ["3", "8", "9", "10", "11"])
add("W, ties, larger first", ["3", "8", "9", "10", "11", "3", "3"], ["1", "3", "5", "7"])
add("W, ties, 49 and 30", draw(49, 0, 0.6, 2), draw(30, 0, 0, 2))
add("W, ties, 49 and 49", draw(49, 1, 0.5), draw(49, 1))
add("W, one value", ["2"] * 5, ["2"] * 6)
add("W, equal but for the twelfth digit", ["1", "2", "3"], ["1.000000000001", "2.000000000001", "3.000000000001"])
add("W, far from 0", [f"1000000{random.randint(1, 9)}.{random.randint(1, 99):02d}" for _ in range(8)],
    [f"1000000{random.randint(1, 9)}.{random.randint(1, 99):02d}" for _ in range(9)])
add("W, normal, no ties", draw(49, 5, 0.5), draw(50, 5))
add("W, normal, ties", draw(55, 1, 0.3), draw(60, 1))
add("W, normal, upper tail", draw(60, 4, 2.5), draw(60, 4))
add("W, normal, lower tail", draw(60, 4), draw(60, 4, 2.5))
add("W, normal, small, no correction", ["1", "3", "5", "7"], ["3", "8", "9", "10", "11"], exact=0, correct=0)
add("W less mu, ties by rounding", ["0.3", "0.4", "0.5", "0.7", "0.8"], ["0.1", "0.2", "0.3", "0.5", "0.9"], mu="0.2")
add("V, one", ["3"])
add("V, no ties", ["1.1", "-0.4", "2.3", "3.1", "-1.9", "0.2", "5"])
add("V, no ties, 49", draw(49, 5, 0.4))
add("V, ties and zeros", ["0", "0", "1", "2", "3", "-1", "4"])
add("V, zeros alone", ["0", "0", "0"])
add("V, small values are no zeros", ["1e-17", "-2e-17", "3e-17", "1", "-3e-17", "5"])
add("V less mu", ["0.3", "0.5", "0.1", "0.9", "0.2", "0.4", "0.8"], mu="0.3")
add("pairs, ties by rounding", ["0.3", "0.5", "0.9", "0.4", "0.8", "0.7"], ["0.1", "0.4", "0.7", "0.4", "0.7", "0.9"], True)
add("pairs, a tenth of whole numbers", ["0.4", "0.3", "0.2"], ["0.3", "0.2", "0.1"], True)
add("pairs, less mu", ["0.3", "0.5", "0.9", "0.4", "0.8", "0.7"], ["0.1", "0.4", "0.7", "0.4", "0.7", "0.9"], True, "0.1")
add("pairs, shares of 1000", shares(20, 1000, 30), shares(20, 1000, 25), True)
add("pairs, percent of 700", [100 * a for a in shares(30, 700, 60, 0.3)], [100 * a for a in shares(30, 700, 50, 0.3)], True)
add("pairs, shares, zeros, 49", shares(49, 10000, 40, 0.5), shares(49, 10000, 30, 0.6), True)
add("pairs, shares, zeros, 50", shares(50, 10000, 40, 0.5), shares(50, 10000, 30, 0.6), True)
add("pairs, near but not tied", ["1.00000000000001", "1.00000000000003", "0.99999999999998", "1.00000000000004"], ["1"] * 4, True)
add("pairs, far from 0", ["100000.1", "100000.5", "99999.9", "100000.7", "100000.2"], ["100000", "100000.2", "100000", "100000.4", "100000"], True)
add("V, normal, no ties", draw(60, 5, 0.3))
add("V, normal, ties", draw(80, 1, 0.2) + ["0.05"])
add("V, normal, zeros", draw(75, 0, 0.3, 1.2))
add("V, normal, one that is not 0", ["0"] * 59 + ["2"])
add("V, normal, upper tail", draw(90, 3, 2))
add("V, zeros, 50 that differ", ["0"] * 30 + [str(k * (-1) ** (k % 3)) for k in range(1, 51)])
add("V, zeros, 49 that differ, some tied", ["0"] * 40 + [str((k // 2 + 1) * (-1) ** (k % 4 == 1)) for k in range(49)])
add("pairs, zeros, 4 of 60 differ", ["1"] * 56 + ["3", "4", "5", "6"], ["1"] * 56 + ["2", "2", "2", "2"], True)
add("W, one value, 60 and 55", ["2.5"] * 60, ["2.5"] * 55)
add("W, one value, 3 and 4", ["2.5"] * 3, ["2.5"] * 4)
add("V, normal, zeros alone", ["0"] * 60)
add("V, normal, small, zeros", ["0", "0", "1", "2", "3", "-1", "4"], exact=0)
add("V, normal, small, no correction", ["0", "0", "1", "2", "3", "-1", "4"], exact=0, correct=0)


def num(v):
    return "%.17g" % float(v)


def shown(p):
    return mp.nstr(mpf(p.numerator) / p.denominator, 17) if isinstance(p, F) else mp.nstr(mpf(p), 17)


out = """// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Written by data-raw/expected/core_wilcoxon.py: do not edit. Samples (y's
// follow x's), and what Wilcoxon's tests of them give in exact arithmetic:
// the statistic, the p-values (two-sided, less, greater), whether values tie
// (or a difference is 0), and the ties' sum of t^3 - t.

static const struct {
  const char *what;
  int    n, m, paired;     // m: 0, one sample.
  double mu;
  int    exact, correct;
  double statistic, p[3];
  int    tied;
  double ties;
  double v[120];
} WILCOXON_VALUES[] = {
"""
for what, x, y, paired, mu, exact, correct in CASES:
    stat, p, tied, t = (signed_rank if paired or not y else rank_sum)(x, y, mu, exact, correct)
    v = x + (y or [])
    assert len(v) <= 120
    out += '  { "%s", %d, %d, %d, %s, %d, %d, %s, { %s }, %d, %d,\n    { %s } },\n' % (
        what, len(x), len(y or []), paired, num(mu), exact, correct, num(stat), ", ".join(map(shown, p)), tied, t,
        ", ".join(map(num, v)))
with open("src/core/tests/wilcoxon_values.h", "w", encoding="utf8", newline="\n") as f:
    f.write(out + "};\n")
print(len(CASES), "cases")
