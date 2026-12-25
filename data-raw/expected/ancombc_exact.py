"""scikit-bio's ANCOM-BC with exact M-steps, for ancombc.py and ancombc_bias.py.

The M-step of scikit-bio 0.7.4's bias EM finds two variances (kappa1 and
kappa2) with scipy.optimize.minimize(method="Nelder-Mead", bounds=[(0, None)],
xatol = fatol = 1e-8). It stops within about 1e-8 of the minimum of its
objective,

    f(x) = 0.5 * sum(resp * (sq / (var + x) + log(var + x))),   x >= 0,

or at 0, wherever the minimum is: once a step is clipped to the bound, both
corners of the one-dimensional simplex can end there, and it can't leave.
mieco goes on to the minimum itself, by Newton's method (src/core/ancombc.c).

install() makes scikit-bio do the same, by another method: from Nelder-Mead's
answer it walks downhill to a change of sign of the derivative (summed
exactly, by math.fsum()), or to 0, and finds the root with
scipy.optimize.brentq(). Everything else is scikit-bio's.

    python data-raw/expected/ancombc.py exact

writes what ancombc.py does, of that scikit-bio, to
data-raw/expected/ancombc_exact/ (without the tables, cases and random draws,
which are the same); likewise ancombc_bias.py.

    python data-raw/expected/ancombc_exact.py

checks that finishing is right: in each M-step of both scripts' cases, f() is
lower at the finished answer than at Nelder-Mead's, or the two are the same.
It computes f() to 40 digits (with mpmath), and writes nothing to the
repository.
"""

import math
import os
import runpy
import sys
import tempfile

import numpy as np
import scipy.optimize
import skbio.stats.composition._ancombc as AB

_minimize = scipy.optimize.minimize


def finish(x, var, sq, resp):
    """From x to the minimum of f() on [0, inf) downhill of it."""

    def grad(x):
        nu = 1 / (var + x)
        return math.fsum(resp * nu * (1 - sq * nu))

    g = grad(x)
    if g == 0 or not math.isfinite(g):
        return x
    step = 1e-7 * (x + var.min())
    a = x
    while True:
        b = a + step if g < 0 else max(0.0, a - step)
        gb = grad(b)
        if gb == 0:
            return b
        if (gb < 0) != (g < 0):
            return scipy.optimize.brentq(grad, min(a, b), max(a, b), xtol=1e-300,
                                         rtol=4 * np.finfo(float).eps, maxiter=1000)
        if b == 0:
            return b
        a = b
        step *= 1.5


def minimize(fun, x0, args=(), **kwargs):
    """scipy.optimize.minimize(), finished when it's an M-step's."""
    res = _minimize(fun, x0, args=args, **kwargs)
    if kwargs.get("method") == "Nelder-Mead":
        var = dict(zip(fun.__code__.co_freevars, fun.__closure__))["var_hat"].cell_contents
        res.x = np.array([finish(float(res.x[0]), var, *args)])
    return res


def install():
    AB.minimize = minimize


def check():
    import mpmath as mp
    mp.mp.dps = 40
    here = os.path.dirname(os.path.abspath(__file__))
    falls = {"the same": [], "stopped at 0": [], "stopped short": []}

    def f(x, var, sq, resp):
        v = [mp.mpf(float(vi)) + mp.mpf(x) for vi in var]
        return mp.fsum(float(r) * (float(s) / vi + mp.log(vi)) for r, s, vi in zip(resp, sq, v)) / 2

    def checking(fun, x0, args=(), **kwargs):
        res = _minimize(fun, x0, args=args, **kwargs)
        done = minimize(fun, x0, args=args, **kwargs)
        if kwargs.get("method") == "Nelder-Mead":
            var = dict(zip(fun.__code__.co_freevars, fun.__closure__))["var_hat"].cell_contents
            a, b = float(res.x[0]), float(done.x[0])
            fall = f(a, var, *args) - f(b, var, *args)
            assert fall > 0 or a == b, (a, b, fall)
            falls["the same" if a == b else "stopped at 0" if a == 0 else "stopped short"].append(
                (float(fall), abs(a - b)))
        return done

    AB.minimize = checking
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        for script in ("ancombc.py", "ancombc_bias.py"):
            sys.argv = [script]
            runpy.run_path(os.path.join(here, script))
        os.chdir(here)
    for what, x in falls.items():
        print(f"{what}: {len(x)} M-steps; f() falls by up to {max(v[0] for v in x):.2g}, "
              f"x moves by up to {max(v[1] for v in x):.2g}")


if __name__ == "__main__":
    check()
