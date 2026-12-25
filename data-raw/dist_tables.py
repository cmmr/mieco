#!/usr/bin/env python3
# Writes src/core/dist_tables.c: the constants of the core's distribution
# functions (src/core/dist.h), computed here from their definitions to 50
# digits and rounded to doubles. Nothing in it is copied from another
# library. Needs mpmath.
#
#   python3 data-raw/dist_tables.py > src/core/dist_tables.c

from mpmath import (mp, mpf, cos, digamma, erfc, euler, exp, findroot, legendre, log, pi,
                    polygamma, sqrt, zeta)

mp.dps = 50


def hexf(x):
    return float(x).hex()


def dd(x):
    hi = float(x)
    return hexf(hi) + ", " + hexf(x - mpf(hi))


def table(decl, note, rows, per_line=1):
    out = ["", "// " + note.replace("\n", "\n// "), "const double " + decl + " = {"]
    for i in range(0, len(rows), per_line):
        out.append("  " + ", ".join(rows[i:i + per_line]) + ("," if i + per_line < len(rows) else ""))
    out.append("};")
    print("\n".join(out))


print("""// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Constants of the distribution functions (dist.h, dist_dd.h). Written by
// data-raw/dist_tables.py, which computes each from its definition: edit
// that, not this.

#include "dist_dd.h\"""")

# ln(m) for m in [1, 2): cell i = floor((m - 1) * 128); m is halved from
# cell LOG_HALF on, so that 1 is inside a run of cells with c = 1. c is
# about 1 / m, with 10 bits, so that m * c - 1 is exact in two doubles.
LOG_HALF = 53
rows = []
for i in range(128):
    mid = 1 + (mpf(i) + mpf(1) / 2) / 128
    if i >= LOG_HALF:
        mid /= 2
    c = mpf(1) if i in (0, 127) else mpf(int(1024 / mid + mpf(1) / 2)) / 1024
    lo, hi = 1 + mpf(i) / 128, 1 + mpf(i + 1) / 128
    if i >= LOG_HALF:
        lo, hi = lo / 2, hi / 2
    assert max(abs(lo * c - 1), abs(hi * c - 1)) <= mpf(1) / 128
    rows.append("{ " + hexf(c) + ", " + dd(-log(c)) + " }")
table("MI_LOG_TAB[128][3]",
      "By the first seven bits of m: c, near 1 / m (or 2 / m), and -ln(c) as the\n"
      "sum of two doubles.", rows)

# Gauss-Legendre on [0, 1].
n = 32
rows = []
for k in range(n):
    x = cos(pi * (k + mpf(3) / 4) / (n + mpf(1) / 2))
    for _ in range(9):  # Newton's method
        d = n * (x * legendre(n, x) - legendre(n - 1, x)) / (x * x - 1)
        x -= legendre(n, x) / d
    w = 2 / ((1 - x * x) * d * d)
    rows.append((((1 + x) / 2), w / 2))
rows.sort()
assert abs(sum(w for _, w in rows) - 1) < mpf(10) ** -30
table("MI_GL_NODE[%d][2]" % n, "Gauss-Legendre nodes and weights on [0, 1].",
      ["{ %s, %s }" % (hexf(x), hexf(w)) for x, w in rows])

# (x + 1) exp(x^2 / 2) Q(x), with Q the normal's upper tail, x >= 0, as a
# Chebyshev series in t = (x - 5) / (x + 5).
def mills(x):
    return exp(x * x / 2) * erfc(x / sqrt(mpf(2))) / 2


def f(t):
    x = 5 * (1 + t) / (1 - t)
    if x > 200:  # The asymptotic series.
        s, term = mpf(1), mpf(1)
        for j in range(1, 12):
            term *= -(2 * j - 1) / (x * x)
            s += term
        return (x + 1) / x * s / sqrt(2 * pi)
    return (x + 1) * mills(x)


N, keep = 60, 26
pts = [f(cos(pi * (j + mpf(1) / 2) / N)) for j in range(N)]
co = [2 / mpf(N) * sum(pts[j] * cos(pi * i * (j + mpf(1) / 2) / N) for j in range(N)) for i in range(N - 10)]
assert all(abs(c) < mpf("5e-18") for c in co[keep:])
co[0] /= 2
table("MI_MILLS[%d]" % keep,
      "Chebyshev coefficients of (x + 1) exp(x^2 / 2) Q(x) in t = (x - 5) / (x + 5),\n"
      "x >= 0, Q the normal distribution's upper tail.", [hexf(c) for c in co[:keep]], 3)

# ln Gamma(1 + e) / e and ln Gamma(2 + e) / e, |e| <= 0.07 (A&S 6.1.33).
nt = 14
table("MI_LGAM1[%d]" % nt, "ln(Gamma(1 + e)) / e, in powers of e: -gamma, then (-1)^k zeta(k) / k.",
      [hexf(-euler)] + [hexf((-1) ** k * zeta(k) / k) for k in range(2, nt + 1)], 3)
table("MI_LGAM2[%d]" % nt, "ln(Gamma(2 + e)) / e: 1 - gamma, then (-1)^k (zeta(k) - 1) / k.",
      [hexf(1 - euler)] + [hexf((-1) ** k * (zeta(k) - 1) / k) for k in range(2, nt + 1)], 3)

# digamma about its positive root.
r = findroot(digamma, mpf("1.46163"))
table("MI_PSI_ROOT[2]", "digamma's positive root, as the sum of two doubles.", [dd(r)])
nt = 32
fact, rows = mpf(1), []
for k in range(1, nt + 1):
    fact *= k
    rows.append(hexf(polygamma(k, r) / fact))
table("MI_PSI_TAYLOR[%d]" % nt, "digamma(root + e) / e, in powers of e.", rows, 3)
