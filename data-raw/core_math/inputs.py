# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Arguments for each elementary function, and its correctly rounded values by MPFR (gmpy2).

    python inputs.py <a clone of CORE-MATH, or -> <dir> [<n>]

writes <dir>/in/<fn>.bin (doubles; of a function of two arguments, pairs) and <dir>/ref/<fn>.bin
(the value to nearest, and the value less that, in units of its last place). About <n> (400,000)
random arguments, all the hard cases that CORE-MATH lists for the function (src/binary64/<fn>/<fn>.wc, up to 300,000),
and the edges. plans/core_math.md.
"""

import math
import random
import re
import struct
import sys
from pathlib import Path

import gmpy2
import numpy as np

core, out = sys.argv[1], Path(sys.argv[2])
N = int(sys.argv[3]) if len(sys.argv) > 3 else 400000
rng = np.random.default_rng(20261228)

near = gmpy2.context(precision=53, emin=-1073, emax=1024, subnormalize=True, round=gmpy2.RoundToNearest)
fine = gmpy2.context(precision=160, round=gmpy2.RoundToNearest)

def lg(x):
    return gmpy2.lgamma(x)[0]

ONE = {
    "exp": gmpy2.exp, "expm1": gmpy2.expm1, "exp2": gmpy2.exp2, "log": gmpy2.log, "log1p": gmpy2.log1p, "log2": gmpy2.log2,
    "log10": gmpy2.log10, "sin": gmpy2.sin, "cos": gmpy2.cos, "tan": gmpy2.tan, "asin": gmpy2.asin, "acos": gmpy2.acos,
    "atan": gmpy2.atan, "sinh": gmpy2.sinh, "cosh": gmpy2.cosh, "tanh": gmpy2.tanh, "asinh": gmpy2.asinh, "acosh": gmpy2.acosh,
    "atanh": gmpy2.atanh, "cbrt": gmpy2.cbrt, "lgamma": lg, "tgamma": gmpy2.gamma, "erf": gmpy2.erf, "erfc": gmpy2.erfc,
}
# Of fixed_math.h: of a part of a turn, and of single precision.
TURN = {"sin_turn": lambda u: gmpy2.sin(2 * gmpy2.const_pi() * u), "cos_turn": lambda u: gmpy2.cos(2 * gmpy2.const_pi() * u)}
TWO = {"pow": lambda x, y: x**y, "atan2": gmpy2.atan2, "hypot": gmpy2.hypot}

POWF = lambda x, y: x**y

def bits(n, lo, hi, sign=True):
    """Doubles whose exponents are uniform from 2^lo to 2^hi."""
    m = 1 + rng.random(n)
    x = np.ldexp(m, rng.integers(lo, hi, n))
    return np.where(rng.random(n) < 0.5, -x, x) if sign else x

# The range in which a function is neither 0 nor infinite: random values of it, with even weight on its numbers.
LINE = {"exp": (-746, 710), "expm1": (-40, 710), "exp2": (-1076, 1024), "sinh": (-710.5, 710.5), "cosh": (-710.5, 710.5), "tanh": (-20, 20),
        "asin": (-1, 1), "acos": (-1, 1), "atanh": (-1, 1), "log1p": (-1, 10), "erf": (-6, 6), "erfc": (-6, 27.3), "lgamma": (-20, 200),
        "tgamma": (-20, 171.7), "sin": (-100, 100), "cos": (-100, 100), "tan": (-100, 100), "log": (0, 100), "log2": (0, 100), "log10": (0, 1000)}
POSITIVE = {"log", "log2", "log10", "acosh"}
EDGE = [0.0, -0.0, math.inf, -math.inf, math.nan, 1.0, -1.0, 2.0, -2.0, 0.5, -0.5, 3.0, 10.0, 100.0, 1000.0, 1e22, 1e23, 5e-324, -5e-324, 2.2250738585072014e-308,
        2.225073858507201e-308, 1.7976931348623157e308, -1.7976931348623157e308, 709.782712893384, 709.7827128933841, -745.1332191019411, -745.1332191019412, -708.3964185322641,
        1024.0, 1023.9999999999999, -1074.0, -1075.0, 171.6243769563027, 171.62437695630272, 1 + 2**-52, 1 - 2**-53, 2**-54, 2**-53, -(2**-54), 26.543258454250983, 27.0, 1e300, 1e-300]

def hard(fn):
    if core == "-":
        return []
    f = Path(core) / "src" / "binary64" / fn / f"{fn}.wc"
    got = []
    for line in f.read_text().splitlines():
        line = line.split("#")[0].strip()
        if line:
            try:
                got.append([float.fromhex(w) if "x" in w.lower() else float(w) for w in re.split(r"[ ,\t]+", line)][: 2 if fn in TWO else 1])
            except ValueError:
                pass
    if len(got) > 300000:
        random.seed(1)
        got = random.sample(got, 300000)
    return got

def arguments(fn):
    if fn in TURN:
        return np.concatenate([rng.random(N), np.arange(4096) / 4096])
    if fn == "powf":
        return np.stack([bits(N, -126, 127, False).astype("f4"), rng.random(N).astype("f4") * 3 + 2**-10], 1).astype(float)
    if fn in TWO:
        k = N // 4
        if fn == "pow":
            some = [np.stack([bits(k, -1074, 1024, False), bits(k, -12, 11)], 1), np.stack([rng.random(k) * 4, (rng.random(k) - 0.5) * 200], 1),
                    np.stack([rng.integers(1, 2000, k), rng.integers(-60, 60, k) / 2], 1), np.stack([rng.random(k), rng.random(k) * 2], 1)]
        else:
            some = [np.stack([bits(k, -1074, 1024), bits(k, -1074, 1024)], 1), np.stack([bits(2 * k, -8, 8), bits(2 * k, -8, 8)], 1),
                    np.stack([rng.integers(-500, 500, k), rng.integers(-500, 500, k)], 1)]
        edges = [[a, b] for a in EDGE for b in EDGE]
        wc = hard(fn)
        return np.concatenate([np.asarray(s, float) for s in some] + ([np.array(wc)] if wc else []) + [np.array(edges)])
    k = N // 2
    lo, hi = LINE.get(fn, (-1000, 1000))
    top = {"exp": 10, "expm1": 10, "sinh": 10, "cosh": 10, "tgamma": 8, "asin": 0, "acos": 0, "atanh": 0, "erfc": 5, "erf": 3, "exp2": 10}.get(fn, 1024)
    low = -60 if fn in ("exp", "exp2", "cosh", "acos", "erfc") else -1074
    a = bits(k, low, top, fn not in POSITIVE)
    if fn == "log1p":
        a = np.where(a <= -1, -a, a)
    if fn == "acosh":
        a = 1 + np.abs(bits(k, -52, 60))
    whole = np.arange(-300, 3000) / 2.0
    wc = [w[0] for w in hard(fn)]
    return np.concatenate([a, lo + (hi - lo) * rng.random(k), whole, np.array(wc, float), np.array(EDGE)])

def value(f, args):
    """The value to nearest, and what is left over in units of its last place."""
    if f in TURN.values():   # (To more digits first, as the angle is itself rounded.)
        with gmpy2.context(fine):
            t = f(*args)
        if abs(t) < 1e-40:   # (0, but for the rounding of pi.)
            return 0.0, 0.0
        r = float(t)
        with gmpy2.context(fine):
            return r, float((t - gmpy2.mpfr(r)) / gmpy2.mpfr(math.ulp(r)))
    if f is POWF:
        with gmpy2.context(fine):
            t = args[0] ** args[1]
        with gmpy2.context(precision=24, emin=-148, emax=128, subnormalize=True):
            r = float(+t)
        if not math.isfinite(r):
            return r, 0.0
        with gmpy2.context(fine):
            return r, float((t - gmpy2.mpfr(r)) / gmpy2.mpfr(float(np.spacing(np.float32(r)))))
    with gmpy2.context(near):
        try:
            r = f(*args)
        except Exception:
            return math.nan, 0.0
    r = float(r)
    if not math.isfinite(r):
        return r, 0.0
    with gmpy2.context(fine):
        t = f(*args)
        return r, float((t - gmpy2.mpfr(r)) / gmpy2.mpfr(math.ulp(r)))

if __name__ == "__main__":
    (out / "in").mkdir(exist_ok=True)
    (out / "ref").mkdir(exist_ok=True)
    for fn in sys.argv[4:] or [*ONE, *TWO, *TURN, "powf"]:
        x = arguments(fn).astype("<f8")
        x.tofile(out / "in" / f"{fn}.bin")
        f = {**ONE, **TWO, **TURN, "powf": POWF}[fn]
        rows = x.reshape(len(x), -1).tolist()
        ref = np.array([value(f, [gmpy2.mpfr(v) for v in r]) for r in rows], "<f8")
        ref.tofile(out / "ref" / f"{fn}.bin")
        print(fn, len(x), "arguments", flush=True)
