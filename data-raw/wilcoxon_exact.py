#!/usr/bin/env python3
# Compares what data-raw/wilcoxon_versions.r wrote for several versions of R
# with exact arithmetic, and prints the tables of plans/core_wilcoxon.md.
# Exact p-values are counts of every choice of the ranks (or of their signs),
# in whole numbers; the normal approximation's are computed to 50 digits.
# Written from the tests' definitions (Hollander & Wolfe 1973; Pratt 1959),
# not from R's source. Needs mpmath.
#
#   python3 data-raw/wilcoxon_exact.py <dir>

import csv
import glob
import os
import random
import sys
from fractions import Fraction
from functools import lru_cache
from math import comb, floor, isnan, log10, nan
from statistics import median

from mpmath import mp, mpf, ncdf, sqrt

mp.dps = 50
DIR = sys.argv[1]
ORDER = ["3.6.3", "4.5.3", "4.6.0", "4.6.1", "4.6.2", "4.6.2p", "devel"]


def read(name):
    with open(os.path.join(DIR, name), encoding="utf8") as f:
        return list(csv.DictReader(f))


VERSIONS = [v for v in ORDER if os.path.exists(os.path.join(DIR, f"tests-{v}.csv"))]


# ---------------------------------------------------------------- the tests
def signif(v, digits=7):
    return float(f"{v:.{digits - 1}e}")


def zapped(d, digits=7):
    """?wilcox.test (R-devel), digits.zap: which differences count as zeros."""
    a = sorted(abs(v) for v in d if v != 0)
    if not a:
        return [True for _ in d]
    h = (len(a) - 1) * 0.75
    lo = floor(h)
    q3 = a[lo] + (h - lo) * (a[min(lo + 1, len(a) - 1)] - a[lo])
    places = digits - round(log10(q3))              # (As zapsmall() is seen to do.)
    return [abs(Fraction(v)) * Fraction(10) ** places < Fraction(1, 2) for v in d]


def ranks2(v):
    """Twice the average ranks."""
    s = sorted(v)
    first, last = {}, {}
    for i, a in enumerate(s, 1):
        first.setdefault(a, i)
        last[a] = i
    return [first[a] + last[a] for a in v]


@lru_cache(None)
def subset_counts(scores, m):
    """How many of the subsets (of m members; of any, if None) have each sum."""
    bits = len(scores) + 1
    f = [1] + [0] * (m or 0)
    for c in scores:
        if m is None:
            f[0] += f[0] << (bits * c)
        else:
            for k in range(m, 0, -1):
                f[k] += f[k - 1] << (bits * c)
    raw = f[-1].to_bytes((f[-1].bit_length() + 7) // 8 + 1, "little")
    whole, mask, out = int.from_bytes(raw, "little"), (1 << bits) - 1, []
    text = bin(whole)[2:]
    text = text.zfill(-(-len(text) // bits) * bits)
    for i in range(len(text), 0, -bits):
        out.append(int(text[i - bits:i], 2) & mask)
    return out


def exact_tails(scores, m, s):
    n = subset_counts(tuple(sorted(scores)), m)
    return Fraction(sum(n[:s + 1]), sum(n)), Fraction(sum(n[s:]), sum(n))


def from_tails(le, ge, alt):
    return {"less": le, "greater": ge, "two.sided": min(1, 2 * min(le, ge))}[alt]


def normal(z, var, correct, alt, constant=nan):
    if var == 0 and constant == 1:
        return 1
    if correct:
        z -= Fraction(1, 2) * {"greater": 1, "less": -1, "two.sided": (z > 0) - (z < 0)}[alt]
    if var == 0:
        if z == 0:
            return nan
        z = mpf("inf") if z > 0 else mpf("-inf")
    else:
        z = mpf(z.numerator) / z.denominator / sqrt(mpf(var.numerator) / var.denominator)
    return from_tails(ncdf(z), ncdf(-z), alt)


def tie_sum(r2):
    return sum(t ** 3 - t for t in (r2.count(a) for a in set(r2)))


def test(case, alt, exact, correct, ranking="equal", zeros="drop", ties_exact=True, constant=nan):
    """(statistic, p). `ranking`: 'equal' (equal values tie) or '7 digits';
    `zeros` (of the normal approximation): 'drop' (Wilcoxon) or 'rank' (Pratt);
    `constant`: its p-value where every value ties."""
    x, y, mu, paired = case
    if y and not paired:
        v = [a - mu for a in x] + y
        if ranking != "equal":
            v = [signif(a) for a in v]
        r2, n1, n2 = ranks2(v), len(x), len(y)
        s, base = sum(r2[:n1]), n1 * (n1 + 1)
        w, tie, n = Fraction(s - base, 2), tie_sum(r2), n1 + n2
        small = n1 < 50 and n2 < 50
        if (small if exact == "NULL" else exact == "TRUE") and (ties_exact or not tie):
            return w, from_tails(*exact_tails(r2, n1, s), alt)
        var = Fraction(n1 * n2, 12) * (n + 1 - Fraction(tie, n * (n - 1)))
        return w, normal(w - Fraction(n1 * n2, 2), var, correct, alt, constant)
    d = [a - b - mu for a, b in zip(x, y)] if y else [a - mu for a in x]
    size, zero = [abs(a) for a in d], [a == 0 for a in d]
    if ranking != "equal":
        zero = zapped(d)
        size = [0.0 if z else signif(a) for a, z in zip(size, zero)]
    r2, z = ranks2(size), sum(zero)
    up, up0 = sum(r for r, a, o in zip(r2, d, zero) if a > 0 and not o), sum(1 for a, o in zip(d, zero) if a > 0 and not o)
    left = [r for r, o in zip(r2, zero) if not o]
    tied = tie_sum(left) > 0 or z > 0
    if (len(d) < 50 if exact == "NULL" else exact == "TRUE") and (ties_exact or not tied):
        return Fraction(up, 2), from_tails(*exact_tails(left, None, up), alt)
    if zeros == "drop":
        left, up = [r - 2 * z for r in left], up - 2 * z * up0
    var = Fraction(sum(r * r for r in left), 16)          # The sum of the squared ranks over 4.
    return Fraction(up, 2), normal(Fraction(up, 2) - Fraction(sum(left), 4), var, correct, alt, constant)


def show(v):
    if v is None:
        return ""
    v = float(v)
    return "NaN" if isnan(v) else f"{v:.6g}"


def off(got, want):
    want = float(want) if isinstance(want, float) else want
    if isinstance(want, float) and isnan(want):
        return 0.0 if isnan(got) else float("inf")
    if isnan(got):
        return float("inf")
    if want == 0:
        return abs(got)
    w = mpf(want.numerator) / want.denominator if isinstance(want, (Fraction, int)) else want
    return float(abs(mpf(got) - w) / w)


def row(*cells):
    print("| " + " | ".join(str(c) for c in cells) + " |")


def head(*cells):
    row(*cells)
    print("|" + ":--|" * len(cells))


cases = {}
for r in read("cases.csv"):
    c = cases.setdefault(r["case"], ([], [], float(r["mu"]), r["paired"] == "TRUE"))
    c[0 if r["side"] == "x" else 1].append(float(r["value"]))
got = {v: {(r["case"], r["alternative"], r["exact"], r["correct"]): (float(r["statistic"]), float(r["p"]))
           for r in read(f"tests-{v}.csv")} for v in VERSIONS}

# What each version is taken to do; the table after this one checks it.
RULE = {v: dict(ties_exact=v >= "4.6") for v in VERSIONS}
if "devel" in RULE:
    RULE["devel"].update(ranking="7 digits", zeros="rank", constant=1)

print("\n## The defaults: wilcox.test(x, y)\n")
names = [v for i, v in enumerate(VERSIONS) if i == 0 or got[v] != got[VERSIONS[i - 1]]]
head("case", *[f"R {v}" for v in names], "exact, equal values tie", "exact, 7 digits tie")
for c in (c for c in cases if not c.startswith("random")):
    k = (c, "two.sided", "NULL", "TRUE")
    a, b = (test(cases[c], "two.sided", "TRUE", True, ranking=r) for r in ("equal", "7 digits"))
    row(c, *[f"{show(got[v][k][0])}; {show(got[v][k][1])}" for v in names], f"{show(a[0])}; {show(a[1])}", f"{show(b[0])}; {show(b[1])}")

print("\n## The largest relative error of a p-value, against the rule each version is taken to follow\n")
kinds = {}
for c in cases:
    two = bool(cases[c][1]) and not cases[c][3]
    for alt in ("two.sided", "less", "greater"):
        for ex in ("NULL", "TRUE", "FALSE"):
            for co in ("TRUE", "FALSE"):
                for v in VERSIONS:
                    s, p = test(cases[c], alt, ex, co == "TRUE", **RULE[v])
                    gs, gp = got[v][(c, alt, ex, co)]
                    e = off(gp, p)
                    kind = ("rank sum" if two else "signed rank", "exact" if isinstance(p, (Fraction, int)) else "normal")
                    if abs(gs - float(s)) > 1e-9:
                        e = float("inf")
                    w = kinds.setdefault(kind, {}).setdefault(v, [0, "", 0, 0])
                    w[2] += 1
                    w[3] += e > 1e-10
                    if e > w[0]:
                        w[0], w[1] = e, f"{c}, {alt}: {gp:.10g}, not {show(p)}" + ("" if abs(gs - float(s)) < 1e-9 else f"; statistic {gs:g}, not {show(s)}")
head("test", "p-value", "R", "off by more than 1e-10", "largest", "where")
for kind, by in kinds.items():
    for v in VERSIONS:
        w = by[v]
        row(*kind, v, f"{w[3]} of {w[2]}", f"{w[0]:.1e}", w[1])

print("\n## Terms of the Edgeworth series (exact = FALSE, two-sided)\n")
head("case", "exact", "R", "correct = TRUE", "0", "1", "2", "3")
for c in ("small", "large", "large_reversed", "signed", "signed_large", "signed_large_rev"):
    e = test(cases[c], "two.sided", "TRUE", True)[1]
    for v in names:
        if v >= "4.6":
            row(c, show(e), v, *[show(got[v][(c, "two.sided", "FALSE", k)][1]) for k in ("TRUE", "0", "1", "2", "3")])


# -------------------------------------------------------- the distributions
@lru_cache(None)
def gaussian(m, n):
    """The counts of W: the coefficients of the Gaussian binomial."""
    f = [1] + [0] * (m * n)
    for i in range(1, m + 1):
        for j in range(m * n, n + i - 1, -1):
            f[j] -= f[j - n - i]
        for j in range(i, m * n + 1):
            f[j] += f[j - i]
    assert sum(f) == comb(m + n, m)
    return f


def cdf(fn, q, m, n):
    f = gaussian(m, n) if fn == "pwilcox" else subset_counts(tuple(range(1, m + 1)), None)
    lo = sum(f[:max(0, q + 1)])
    return Fraction(lo, sum(f)), Fraction(sum(f) - lo, sum(f))


print("\n## pwilcox() and psignrank()\n")
head("function", "R", "sizes", "answers", "off by more than 1e-10", "outside [0, 1]", "largest relative error of the others")
for fn in ("pwilcox", "psignrank"):
    for v in VERSIONS:
        for how in ("one", "all"):
            n = bad = out = 0
            worst = 0
            for r in read(f"dist-{v}.csv"):
                if r["fn"] != fn:
                    continue
                want = cdf(fn, int(float(r["q"])), int(r["m"]), int(r["n"]))
                for w, col in zip(want, ("lower", "upper")):
                    g = float(r[f"{how}_{col}"])
                    e, n = abs(g - float(w)), n + 1
                    out += g < 0 or g > 1
                    if e > 1e-10:
                        bad += 1
                    elif w > 0:
                        worst = max(worst, off(g, w))
            row(f"`{fn}()`", v, "one a call" if how == "one" else "all in one call", n, bad, out, f"{worst:.1e}")

print("\n## rank(), kruskal.test(), cor.test()\n")
texts = {open(f, encoding="utf8").read() for f in glob.glob(os.path.join(DIR, "neighbours-*.txt"))}
print("the same in every version, to 17 digits" if len(texts) == 1 else f"{len(texts)} different answers")


# ------------------------------------------- which rule, on simulated samples
def signed_p(size, sign):
    r2 = ranks2(size)
    up, left = sum(r for r, s in zip(r2, sign) if s > 0), [r for r, s in zip(r2, sign) if s]
    return up / 2, float(from_tails(*exact_tails(left, None, up), "two.sided")) if left else 1.0


def near_ties(size, tol):
    """Sizes in order, each no more than `tol` above the one before it, tie."""
    out, before, now = [0.0] * len(size), 0.0, 0.0
    for i in sorted(range(len(size)), key=lambda i: size[i]):
        if size[i] - before > tol:
            now = size[i]
        before, out[i] = size[i], now
    return out


print("\n## Paired tests of whole counts at one depth, taken as shares of it\n")
print("(4,000 tests of 8 to 20 pairs for each depth; the counts' own differences are the truth.)\n")
head("depth", "rule for ties", "V or p not the counts'", "largest change of p", "on the other side of 0.05")
random.seed(1)
for N in (1000, 10000):
    seen = {"equal": [], "7 digits": [], "rounding (8 eps of the largest value)": []}
    for _ in range(4000):
        mu = random.choice([3, 10, 40, 200])
        ab = [[int(random.gammavariate(1.2, m)) for m in (mu, 1.6 * mu)] for _ in range(random.randint(8, 20))]
        d, truth = [a / N - b / N for a, b in ab], [a - b for a, b in ab]
        size, zero = [abs(v) for v in d], zapped(d)
        v0, p0 = signed_p([abs(v) for v in truth], truth)
        near = near_ties(size, 2.0 ** -49 * max(map(max, ab)) / N)
        for rule, s in zip(seen, (size, [0.0 if z else signif(v) for v, z in zip(size, zero)], near)):
            v, p = signed_p(s, [(a > 0) - (a < 0) if b else 0 for a, b in zip(d, s)])
            seen[rule].append((abs(v - v0) > 1e-9 or abs(p - p0) > 1e-9, abs(p - p0), (p <= 0.05) != (p0 <= 0.05)))
    for rule, s in seen.items():
        row(f"{N:,}", rule, f"{sum(a for a, _, _ in s) / 40:.1f}%", f"{max(b for _, b, _ in s):.2g}", sum(c for _, _, c in s))

print("\n## Zeros in the signed rank test's normal approximation (200 samples each)\n")
head("pairs", "zeros", "p dropping them / p ranking them, median and range", "on the other side of 0.05",
     "error of each against its own exact p, median")
random.seed(2)
for n in (60, 100):
    for share in (0.2, 0.5, 0.8):
        ratio, flip, err = [], 0, ([], [])
        for _ in range(200):
            d = [0.0 if random.random() < share else
                 random.choice([1.0, 1.0, 1.0, 2.0, 2.0, 3.0, 4.0, 5.0, 8.0, 13.0]) * (1 if random.random() < 0.7 else -1) for _ in range(n)]
            some = ([v for v in d if v], [], 0.0, False)
            p = [float(test((d, [], 0.0, False), "two.sided", "FALSE", True, zeros=z)[1]) for z in ("drop", "rank")]
            ex = [float(test(c, "two.sided", "TRUE", True)[1]) for c in (some, (d, [], 0.0, False))]
            ratio.append(p[0] / p[1])
            flip += (p[0] <= 0.05) != (p[1] <= 0.05)
            for e, a, b in zip(err, p, ex):
                e.append(abs(a / b - 1))
        row(n, f"{share:.0%}", f"{median(ratio):.2g} ({min(ratio):.2g} to {max(ratio):.2g})", f"{flip} of 200", f"{median(err[0]):.1%}, {median(err[1]):.1%}")

print("\n## Two samples of 4 to 30 values with ties: the normal approximation against the exact p-value\n")
rel, flip = [], 0
random.seed(3)
for i in range(1000):
    shift, digits = random.choice([0, 0.5, 1]), i % 2
    c = ([round(random.gauss(shift, 1), digits) + 0.0 for _ in range(random.randint(4, 30))],
         [round(random.gauss(0, 1), digits) + 0.0 for _ in range(random.randint(4, 30))], 0.0, False)
    a, b = (float(test(c, "two.sided", e, True)[1]) for e in ("FALSE", "TRUE"))
    if not isnan(a):
        rel.append(abs(a / b - 1))
        flip += (a <= 0.05) != (b <= 0.05)
print(f"median error {median(rel):.1%}, largest {max(rel):.0%}; on the other side of 0.05 in {flip} of {len(rel)}")
