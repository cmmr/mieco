#!/usr/bin/env python3
# The core's noncentral t, chi-squared, F and beta (src/core/dist.h) to 17
# digits, from their definitions as Poisson mixtures in ball arithmetic
# (python-flint, on Arb: every value comes with a proven bound on its error,
# here below 1e-20 of it). Neither mieco nor R has a part in it, and the t's
# is another formula than the core's. Writes
# data-raw/expected/core_noncentral/truth.csv; core_noncentral.r then
# compares R's own values and writes the tests' files.
#
#   pip install python-flint          # 0.9.0
#   python3 data-raw/expected/core_noncentral.py            # the tests' file
#   python3 data-raw/expected/core_noncentral.py 800 \
#     data-raw/expected/core_noncentral/random.csv        # random arguments

import math
import os
import random
import sys

from flint import arb, ctx


def ok(v, rel=1e-20):
    return v.is_finite() and v.rad() <= abs(v.mid()) * arb(rel)


def precise(f):
    for prec in (300, 900, 2600, 8000, 30000):
        ctx.prec = prec
        v = f()
        if ok(v):
            return v
    raise ValueError("no precision")


# The lower tails of a gamma(a, 1) at x and of a beta(a, b) at x, y = 1 - x:
# power series with positive terms, each with a bound on what is left out (the
# ratio of terms goes to `limit`, from either side).
def series(ratio, first, limit):
    t = s = arb(1)
    n, eps = 0, arb(2) ** (-ctx.prec)
    while True:
        r = ratio(n)
        t = t * r
        s += t
        n += 1
        r = arb.max(r, limit)
        if r < 0.9999 and t < s * eps:
            return first * (s + (t * r / (1 - r)).union(arb(0)))


def gamma_lower(a, x):
    return series(lambda n: x / (a + 1 + n), (a * x.log() - x - (a + 1).lgamma()).exp(), arb(0))


def beta_lower(a, b, x, y):
    if x * (a + b) > a or x > 0.99:
        return 1 - beta_series(b, a, y, x)
    return beta_series(a, b, x, y)


def beta_series(a, b, x, y):
    f = (a * x.log() + b * y.log() + (a + b).lgamma() - a.lgamma() - b.lgamma()).exp() / a
    return series(lambda n: (a + b + n) / (a + 1 + n) * x, f, x)


# sum_j w_j P(a + j), w_j = exp(-mu) mu^j / Gamma(j + 1 + g): P(A) from the
# largest A down, by P(A) = P(A + 1) + D(A), D(A) = x^A e^-x / Gamma(A + 1),
# or x^A y^b / (A B(A, b)) (b None: a gamma).
def mixture(a, b, x, y, mu, g):
    m = float(mu.mid())
    top = int(m + 30 + 12 * math.sqrt(m + 1) * math.sqrt(ctx.prec / 53) + ctx.prec / 4)
    A = a + top
    if b is None:
        P, D = gamma_lower(A, x), (A * x.log() - x - (A + 1).lgamma()).exp()
    else:
        P = beta_lower(A, b, x, y)
        D = (A * x.log() + b * y.log() + (A + b).lgamma() - (A + 1).lgamma() - b.lgamma()).exp()
    w = (-mu + top * mu.log() - (top + 1 + g).lgamma()).exp()
    r = mu / (top + 1 + g)
    assert r < 0.95
    s = w * P + (w * P * r / (1 - r)).union(arb(0))
    for j in range(top - 1, -1, -1):
        D = D * ((a + j + 1) / x if b is None else (a + j + 1) / (x * (a + j + b)))
        P += D
        w = w * (j + 1 + g) / mu
        s += w * P
    return s


def tail(p, lower):
    return p if lower else 1 - p


def pchisq(q, df, _, ncp, lower):
    return tail(mixture(arb(df) / 2, None, arb(q) / 2, None, arb(ncp) / 2, arb(0)), lower)


def pbeta(q, a, b, ncp, lower):
    q = arb(q)
    return tail(mixture(arb(a), arb(b), q, 1 - q, arb(ncp) / 2, arb(0)), lower)


def pf(q, a, b, ncp, lower):
    a, b, q = arb(a), arb(b), arb(q)
    d = a * q + b
    return tail(mixture(a / 2, b / 2, a * q / d, b / d, arb(ncp) / 2, arb(0)), lower)


# P(T <= t), t >= 0: Phi(-d) + 1/2 sum_j (p_j I_x(j + 1/2, n / 2) + q_j I_x(j +
# 1, n / 2)), x = t^2 / (n + t^2) (Johnson, Kotz and Balakrishnan 1995, 31.16).
def pt(q, n, _, ncp, lower):
    t, n, d = arb(q), arb(n), arb(ncp)
    if q < 0:
        t, d, lower = -t, -d, not lower
    if q == 0:
        return tail((d / arb(2).sqrt()).erfc() / 2, lower)
    z = n + t * t
    mu, x, y, half = d * d / 2, t * t / z, n / z, arb(1) / 2
    s = (mixture(half, n / 2, x, y, mu, arb(0)) + d / arb(2).sqrt() * mixture(arb(1), n / 2, x, y, mu, half)) / 2
    return tail((d / arb(2).sqrt()).erfc() / 2 + s, lower)


FN = {"pt": pt, "pchisq": pchisq, "pf": pf, "pbeta": pbeta}
rows = []


def add(fn, x, a, b, ncp):
    for lower in (True, False):
        p = precise(lambda: FN[fn](x, a, b, ncp, lower))
        o = precise(lambda: FN[fn](x, a, b, ncp, not lower))
        for log, v in ((0, p), (1, p.log() if p < 0.5 else (-o).log1p())):
            v = float(v.mid())
            if v != 0 and abs(v) > 1e-290:
                rows.append([fn] + ["" if u is None else repr(float(u)) for u in (x, a, b, ncp)] +
                            [str(int(lower)), str(log), repr(v)])


if len(sys.argv) > 2:
    random.seed(20261225)

    def lu(a, b):
        return float("%.6g" % 10 ** random.uniform(a, b))

    for _ in range(int(sys.argv[1]) // 4):
        n, d = lu(-1.5, 5), random.choice((-1, 1)) * lu(-3, 2)
        add("pt", float("%.6g" % ((random.gauss(0, 1) * lu(-1, 1) + d) / math.sqrt(random.gammavariate(n / 2, 2 / n) + 1e-9))),
            n, None, d)
        a, l = lu(-1.5, 4), lu(-2, 4)
        add("pchisq", float("%.6g" % ((a + l) * math.exp(random.gauss(0, 4 / math.sqrt(1 + a + l))))), a, None, l)
        a, b, l = lu(-1, 3), lu(-1, 4), lu(-2, 4)
        w = math.exp(random.gauss(0, 4 / math.sqrt(1 + min(a + l, b))))
        add("pf", float("%.6g" % ((a + l) / a * w)), a, b, l)
        w = (a + l / 2) / b * w
        add("pbeta", float("%.6g" % (w / (1 + w))) if w < 1e4 else 0.9999, a, b, l)
    out = sys.argv[2]
else:
    # From the middle to both ends; few, broken and very many degrees of
    # freedom; small and large noncentralities.
    for x, n, d in ((1.0, 5.0, 1.0), (0.3, 5.0, 1.0), (12.0, 5.0, 1.0), (-1.0, 5.0, 1.0), (-6.0, 5.0, 1.0),
                    (-40.0, 5.0, 3.0), (-3.0, 12.5, 2.5), (2.0, 12.5, 2.5), (30.0, 12.5, 2.5), (1e-5, 3.0, 0.5),
                    (2.0, 0.3, 1.5), (-2.0, 0.3, 1.5), (1e8, 0.3, 1.5), (0.5, 1.0, 1e-6), (3.0, 1.0, -0.7),
                    (1.96, 58.0, 2.8), (-2.0017, 58.0, 2.8), (-9.0, 58.0, 2.8), (9.0, 58.0, 2.8), (40.0, 58.0, 2.8),
                    (38.0, 50.0, 38.0), (25.0, 50.0, 38.0), (90.0, 50.0, 38.0), (1.0, 5.0, 40.0), (60.0, 3.3, 60.0),
                    (200.0, 40.0, 150.0), (110.0, 40.0, 150.0), (1.7, 1e4, 1.0), (4.5, 1e6, 2.0), (-5.0, 1e6, 2.0),
                    (2.0, 1e10, 3.5), (7.0, 1e10, -20.0), (0.0, 7.0, 1.3), (35.0, 2e4, 36.0)):
        add("pt", x, n, None, d)
    for x, df, l in ((3.0, 2.0, 1.0), (0.001, 2.0, 1.0), (60.0, 2.0, 1.0), (900.0, 2.0, 1.0), (4.0, 0.7, 5.5),
                     (20.0, 11.5, 9.0), (1.0, 11.5, 9.0), (120.0, 11.5, 9.0), (30.0, 1.0, 1e-5), (150.0, 3.0, 160.0),
                     (60.0, 3.0, 160.0), (420.0, 3.0, 160.0), (1000.0, 40.0, 1000.0), (600.0, 40.0, 1000.0),
                     (1800.0, 40.0, 1000.0), (20500.0, 5.0, 20000.0), (17000.0, 5.0, 20000.0), (1.1e5, 1e5, 3e3),
                     (0.5, 0.0, 2.0), (30.0, 0.0, 2.0)):
        add("pchisq", x, df, None, l)
    for x, a, b, l in ((1.0, 3.0, 5.0, 2.0), (0.01, 3.0, 5.0, 2.0), (80.0, 3.0, 5.0, 2.0), (2.76, 3.0, 56.0, 12.0),
                       (0.05, 3.0, 56.0, 12.0), (40.0, 3.0, 56.0, 12.0), (4.0, 1.0, 58.0, 7.84), (3.1, 2.0, 0.6, 1.0),
                       (1e6, 2.0, 0.6, 1.0), (2.2, 6.7, 33.3, 500.0), (50.0, 6.7, 33.3, 500.0),
                       (300.0, 6.7, 33.3, 500.0), (900.0, 4.0, 2000.0, 4000.0), (700.0, 4.0, 2000.0, 4000.0),
                       (1300.0, 4.0, 2000.0, 4000.0), (5000.0, 4.0, 1e6, 2e4), (2.0, 4.0, 1e9, 6.0),
                       (1.2, 500.0, 700.0, 30.0)):
        add("pf", x, a, b, l)
    for x, a, b, l in ((0.3, 2.0, 5.0, 1.0), (0.001, 2.0, 5.0, 1.0), (0.97, 2.0, 5.0, 1.0), (0.5, 0.4, 0.3, 3.0),
                       (0.8, 0.4, 25.0, 90.0), (0.3, 0.4, 25.0, 90.0), (0.95, 12.0, 25.0, 900.0),
                       (0.85, 12.0, 25.0, 900.0), (0.99, 100.0, 80.0, 8000.0)):
        add("pbeta", x, a, b, l)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "core_noncentral", "truth.csv")

with open(out, "w") as f:
    f.write("fn,x,a,b,ncp,lower,log,value\n")
    for r in rows:
        f.write(",".join(r) + "\n")
print(len(rows), "values in", out)
