#!/usr/bin/env python3
# The core's distribution and special functions (src/core/dist.h) to 17
# digits, from their definitions in ball arithmetic (python-flint, on Arb:
# every value comes with a proven bound on its error, here below 1e-20 of
# it). Neither mieco nor R has a part in it. Writes
# data-raw/expected/core_math/truth.csv; core_math.r then compares R's own
# values and writes the tests' files.
#
#   pip install python-flint          # 0.9.0
#   python3 data-raw/expected/core_math.py

import math
import os
import random

from flint import acb, arb, ctx, fmpq

random.seed(20261225)
rows = []


def ok(v, rel=1e-20):
    return v.is_finite() and v.rad() <= abs(v.mid()) * arb(rel)


def precise(f):
    for prec in (256, 600, 2000, 8000):
        ctx.prec = prec
        v = f()
        if ok(v):
            return v
    raise ValueError("no precision")


# Lower tail of the gamma(a, 1): x^a e^-x / Gamma(a + 1) (1 + x / (a + 1) +
# x^2 / ((a + 1) (a + 2)) + ...).
def gamma_lower(a, x):
    t = s = arb(1)
    n, eps = 1, arb(2) ** (-ctx.prec)
    while True:
        t = t * x / (a + n)
        s += t
        r = x / (a + n + 1)
        if r < 0.9 and t < s * eps:
            return (a * x.log() - x - (a + 1).lgamma()).exp() * (s + (t * r / (1 - r)).union(arb(0)))
        n += 1


# Lower tail of the beta(a, b): x^a y^b / (a B(a, b)) (1 + (a + b) / (a + 1)
# x + (a + b) (a + b + 1) / ((a + 1) (a + 2)) x^2 + ...).
def beta_lower(a, b, x, y):
    t = s = arb(1)
    n, eps, N = 0, arb(2) ** (-ctx.prec), a + b
    while True:
        r = (N + n) / (a + 1 + n) * x
        t = t * r
        s += t
        n += 1
        if r < 0.9999 and t < s * eps:
            r = arb.max(r, x)
            f = (a * x.log() + b * y.log() + N.lgamma() - a.lgamma() - b.lgamma()).exp() / a
            return f * (s + (t * r / (1 - r)).union(arb(0)))


def gamma_tail(a, x, lower):
    p = gamma_lower(a, x)
    return p if lower else 1 - p


# By the tail on the side of the mean where x is, which converges sooner.
def beta_tail(a, b, x, y, lower):
    if x * (a + b) < a:
        p = beta_lower(a, b, x, y)
        return p if lower else 1 - p
    p = beta_lower(b, a, y, x)
    return 1 - p if lower else p


# Tails as functions of ball arguments: tail(args, lower).
def pgamma(q, a, s, lower):
    return gamma_tail(arb(a), arb(q) / arb(s), lower)


def pchisq(q, df, lower):
    return gamma_tail(arb(df) / 2, arb(q) / 2, lower)


def pbeta(q, a, b, lower):
    return beta_tail(arb(a), arb(b), arb(q), 1 - arb(q), lower)


def pt(q, n, lower):
    n, q = arb(n), arb(q)
    if q == 0:
        return arb(1) / 2
    d = n + q * q
    p = beta_tail(n / 2, arb(1) / 2, n / d, q * q / d, True) / 2
    return p if (q < 0) == lower else 1 - p


def pf(q, a, b, lower):
    a, b, q = arb(a), arb(b), arb(q)
    d = a * q + b
    return beta_tail(a / 2, b / 2, a * q / d, b / d, lower)


def pnorm(q, m, s, lower):
    z = (arb(q) - arb(m)) / arb(s) / arb(2).sqrt()
    return (-z if lower else z).erfc() / 2


def plogis(q, m, s, lower):
    z = (arb(q) - arb(m)) / arb(s)
    return 1 / (1 + (-z if lower else z).exp())


def pnbinom_mu(k, size, mu, lower):
    size, mu = arb(size), arb(mu)
    d = size + mu
    return beta_tail(size, arb(math.floor(k)) + 1, size / d, mu / d, lower)


def pnbinom(k, size, prob, lower):
    return beta_tail(arb(size), arb(math.floor(k)) + 1, arb(prob), 1 - arb(prob), lower)


def psignrank(x, n, lower):
    n, x = int(n), int(x)
    w = [1]
    for i in range(1, n + 1):
        w = [(w[j] if j < len(w) else 0) + (w[j - i] if j >= i else 0) for j in range(len(w) + i)]
    k = sum(w[:x + 1]) if lower else sum(w[x + 1:])
    return arb(k) / arb(2) ** n


def add(fn, args, lower, log, value):
    v = float(value.mid())
    if v == 0 or abs(v) < 1e-290 or not math.isfinite(v):
        return
    args = list(args) + [None] * (3 - len(args))
    rows.append([fn] + ["" if a is None else repr(float(a)) for a in args] +
                [str(int(lower)), str(int(log)), repr(v)])


def both(name, f, args):
    for lower in (True, False):
        p = precise(lambda: f(*args, lower))
        add(name, args, lower, False, p)
        # The logarithm from the smaller tail, which keeps its digits.
        o = precise(lambda: f(*args, not lower))
        add(name, args, lower, True, p.log() if p < 0.5 else (-o).log1p())


def lu(a, b):
    return float("%.6g" % 10 ** random.uniform(a, b))


# The root of tail(x) = p for a tail function of x = to_x(u), by bisection
# in u, to 1e-25 or so.
def solve(tail, p, lower, lo, hi):
    ctx.prec = 256 if p > 1e-40 else 1200      # A small tail may be 1 less the other.
    lo, hi, p = arb(lo), arb(hi), arb(p)
    for _ in range(140):
        m = ((lo + hi) / 2).mid()
        up = tail(m) < p
        if up == lower:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


# ------------------------------------------------------------------------
# Tails: the middle, the ends, small and large parameters.
# ------------------------------------------------------------------------
for q in (0.0, 0.3, 0.6, 1.0, 1.96, 3.2, 5.0, 8.5, 12.0, 20.0, 30.0, 37.0):
    both("pnorm", pnorm, (q, 0.0, 1.0))
both("pnorm", pnorm, (1.5, 2.0, 0.25))
for q in (0.0, 0.5, -2.0, 7.0, 30.0, -100.0, 600.0):
    both("plogis", plogis, (q, 0.0, 1.0))

for a, q in ((1e-8, 1e-3), (1e-8, 5.0), (0.01, 1e-20), (0.01, 0.3), (0.01, 40.0), (0.3, 0.2), (0.3, 1.4),
             (0.3, 1.6), (0.3, 300.0), (0.5, 0.5), (1.0, 1.0), (1.0, 100.0), (2.5, 0.01), (2.5, 2.4), (2.5, 2.6),
             (2.5, 60.0), (17.0, 1.0), (17.0, 16.0), (17.0, 19.0), (17.0, 700.0), (59.0, 58.0), (59.0, 61.0),
             (61.0, 60.0), (61.0, 62.0), (61.0, 29.0), (61.0, 130.0), (300.0, 120.0), (300.0, 301.0),
             (300.0, 700.0), (5000.0, 4800.0), (5000.0, 5100.0), (5000.0, 7000.0), (1e5, 99000.0), (1e5, 100200.0)):
    both("pgamma", pgamma, (q, a, 1.0))
both("pgamma", pgamma, (7.0, 3.0, 2.5))
for q, df in ((3.84, 1.0), (0.001, 1.0), (1300.0, 1.0), (4.0, 5.0), (500.0, 5.0), (30.0, 40.0), (900.0, 1000.0)):
    both("pchisq", pchisq, (q, df))

for q, a, b in ((0.3, 1e-6, 2.0), (0.3, 1e-6, 1e-6), (0.9, 0.2, 0.3), (1e-10, 0.2, 0.3), (0.5, 0.5, 0.5),
                (0.6, 1.0, 1.0), (0.01, 0.5, 30.0), (0.05, 0.5, 30.0), (0.4, 0.5, 30.0), (0.999, 200.0, 0.5),
                (0.98, 200.0, 0.5), (0.5, 200.0, 0.5), (0.1, 2.5, 7.5), (0.3, 2.5, 7.5), (0.95, 2.5, 7.5),
                (0.5, 59.0, 61.0), (0.5, 61.0, 61.0), (0.2, 61.0, 90.0), (0.7, 61.0, 90.0), (0.55, 300.0, 250.0),
                (0.1, 300.0, 250.0), (0.05, 100.0, 2000.0), (0.045, 100.0, 2000.0), (0.95, 2000.0, 100.0)):
    both("pbeta", pbeta, (q, a, b))

for q, n in ((0.1, 0.3), (2.0, 0.3), (-1e20, 0.3), (1e-8, 1.0), (1.0, 1.0), (-300.0, 1.0), (0.5, 3.0), (-2.5, 3.0),
             (1e4, 3.0), (-1e30, 3.0), (1.1, 12.5), (-4.0, 12.5), (90.0, 12.5), (2.0, 100.0), (-9.0, 100.0),
             (60.0, 100.0), (1.96, 3000.0), (-15.0, 3000.0), (-30.0, 3000.0)):
    both("pt", pt, (q, n))
for q, a, b in ((1.0, 1.0, 1.0), (4.0, 1.0, 20.0), (300.0, 1.0, 20.0), (1e-6, 1.0, 20.0), (2.5, 4.0, 95.0),
                (90.0, 4.0, 95.0), (0.02, 4.0, 95.0), (1.2, 150.0, 300.0), (3.0, 150.0, 300.0), (0.3, 150.0, 300.0),
                (1.5, 0.4, 0.7), (1e10, 0.4, 0.7), (0.9, 700.0, 6.0)):
    both("pf", pf, (q, a, b))
for q, s, m in ((0.0, 0.1, 3.0), (5.0, 0.1, 3.0), (400.0, 0.1, 3.0), (3.0, 2.0, 4.5), (60.0, 2.0, 4.5),
                (0.0, 30.0, 100.0), (99.0, 30.0, 100.0), (400.0, 30.0, 100.0), (950.0, 500.0, 1000.0),
                (1900.0, 500.0, 1000.0), (12.0, 1e4, 9.5), (70.0, 1e4, 9.5)):
    both("pnbinom_mu", pnbinom_mu, (q, s, m))
for q, s, p in ((0.0, 0.1, 0.3), (4.0, 0.1, 0.3), (8.0, 3.0, 0.25), (90.0, 3.0, 0.25), (100.0, 40.0, 0.3),
                (20.0, 40.0, 0.3), (2.0, 7.0, 0.999), (1500.0, 7.0, 0.004)):
    both("pnbinom", pnbinom, (q, s, p))
for q, n in ((0.0, 1.0), (3.0, 5.0), (7.0, 5.0), (0.0, 30.0), (100.0, 30.0), (232.0, 30.0), (300.0, 30.0),
             (400.0, 60.0), (915.0, 60.0), (1500.0, 60.0)):
    both("psignrank", psignrank, (q, n))


# ------------------------------------------------------------------------
# Densities.
# ------------------------------------------------------------------------
def density(fn, args, logf):
    ctx.prec = 300
    v = logf()
    add(fn, args, True, False, v.exp())
    add(fn, args, True, True, v)


for x in (0.0, 0.7, 2.0, 4.9, 6.0, 20.0, 35.0):
    density("dnorm", (x, 0.0, 1.0), lambda: -arb(x) ** 2 / 2 - (2 * arb.pi()).log() / 2)
density("dnorm", (3.0, 1.0, 0.5), lambda: arb(-8) - (2 * arb.pi()).log() / 2 - arb(0.5).log())
for x, a, b in ((1.0, 1.0, 1.0), (0.2, 3.0, 12.0), (6.0, 3.0, 12.0), (1e-5, 0.5, 40.0), (1.1, 80.0, 300.0),
                (3.0, 80.0, 300.0), (0.9, 5.0, 1e4), (50.0, 2.0, 2.5), (1.0, 2000.0, 3000.0)):
    def lf():
        p, q, X = arb(a) / 2, arb(b) / 2, arb(x)
        d = arb(a) * X + arb(b)
        return (p * (arb(a) * X / d).log() + q * (arb(b) / d).log() + (p + q).lgamma() -
                p.lgamma() - q.lgamma() - X.log())
    density("df", (x, a, b), lf)


# ------------------------------------------------------------------------
# Quantiles: p as given is a double, and the root of the exact tail at it.
# ------------------------------------------------------------------------
def quantiles(name, args, tail, back, lo, hi, ps):
    for p in ps:
        for lower in (True, False):
            u = solve(lambda u: tail(u, lower), p, lower, lo, hi)
            add(name, (p,) + args, lower, False, back(u))


PS = (1e-250, 1e-30, 1e-6, 0.025, 0.3, 0.5, 0.75, 0.99)
quantiles("qnorm", (0.0, 1.0), lambda u, l: pnorm(u, 0.0, 1.0, l), lambda u: u, -40, 40,
          [p for p in PS if p != 0.5] + [0.4999])
for a in (0.05, 0.6, 1.0, 3.7, 25.0, 100.0, 1500.0):
    ps = [p for p in PS if p > 1e-10 or a > 0.5]
    quantiles("qgamma", (a, 1.0), lambda u, l: gamma_tail(arb(a), u.exp(), l), lambda u: u.exp(), -1500, 9, ps)
for df in (1.0, 6.0):
    quantiles("qchisq", (df,), lambda u, l: gamma_tail(arb(df) / 2, u.exp() / 2, l), lambda u: u.exp(), -600, 9,
              (1e-30, 0.05, 0.5, 0.95))
for a, b in ((0.3, 0.4), (0.5, 20.0), (1.0, 3.0), (2.5, 7.5), (45.0, 0.6), (80.0, 120.0)):
    quantiles("qbeta", (a, b), lambda u, l: beta_tail(arb(a), arb(b), 1 / (1 + (-u).exp()), 1 / (1 + u.exp()), l),
              lambda u: 1 / (1 + (-u).exp()), -400, 400, (1e-30, 1e-6, 0.025, 0.3, 0.5, 0.75, 0.99))
for n in (0.4, 1.0, 2.0, 4.5, 30.0, 700.0):
    def tail(u, lower):    # |t| = exp(u), one-sided, for p < 1/2
        d = arb(n) + (2 * u).exp()
        return beta_tail(arb(n) / 2, arb(1) / 2, arb(n) / d, (2 * u).exp() / d, True) / 2
    for p in (1e-30, 1e-6, 0.025, 0.3, 0.4999):
        v = solve(lambda u: tail(u, False), p, False, -30, 400).exp()
        add("qt", (p, n), True, False, -v)
        add("qt", (p, n), False, False, v)
for a, b in ((1.0, 8.0), (3.0, 40.0), (12.0, 5.0), (200.0, 90.0)):
    quantiles("qf", (a, b), lambda u, l: pf(u.exp(), a, b, l), lambda u: u.exp(), -300, 300,
              (1e-30, 0.025, 0.5, 0.75, 0.99))


# ------------------------------------------------------------------------
# Special functions.
# ------------------------------------------------------------------------
def special(fn, args, f):
    add(fn, args, True, False, precise(f))


for x in (1e-10, 0.03, 0.5, 0.95, 0.999, 1.0001, 1.2, 1.9, 2.0005, 2.3, 3.0, 5.5, 7.99, 9.0, 15.5, 17.0, 171.0, 2500.5,
          1e6, 1e15):
    special("lgamma", (x,), lambda: arb(x).lgamma())
for x in (-0.3, -1.7, -5.001, -30.4, -100.5):
    special("lgamma", (x,), lambda: (arb.pi() / abs(arb(x).sin_pi())).log() - (1 - arb(x)).lgamma())
for x in (1e-4, 0.3, 0.86, 0.9, 1.0, 1.3, 1.46, 1.4616, 1.8, 1.95, 2.1, 2.8, 4.0, 11.0, 300.0, -0.5, -3.3, -20.9):
    special("digamma", (x,), lambda: acb(x).digamma().real)
    special("trigamma", (x,), lambda: acb(x).polygamma(1).real)
for n, k in ((5.0, 2.0), (52.0, 5.0), (60.0, 30.0), (300.0, 29.0), (300.0, 31.0), (1000.0, 500.0), (7.5, 3.0),
             (-3.0, 4.0), (0.5, 28.0), (-2.5, 35.0), (100.5, 40.0)):
    special("choose", (n, k), lambda: arb(n).bin(int(k)))
    special("lchoose", (n, k), lambda: abs(arb(n).bin(int(k))).log())
special("lchoose", (1e6, 400.0), lambda: arb(1e6).bin(400).log())
special("lchoose", (20.5, 33.0), lambda: abs(arb(20.5).bin(33)).log())

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "core_math", "truth.csv")
with open(out, "w") as f:
    f.write("fn,x,a,b,lower,log,value\n")
    for r in rows:
        f.write(",".join(r) + "\n")
print(len(rows), "values in", out)
