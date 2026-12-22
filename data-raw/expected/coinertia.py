# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for coinertia() from hoggorm and scikit-learn.

Reads the tables that data-raw/expected/coinertia.r writes to
data-raw/expected/coinertia/ and writes, to the same directory:

* hoggorm_rv.csv: hoggorm's RVcoeff() (BSD-2) of the centred tables of
  each pair (varespec with varechem, centred or with varechem scaled to
  unit variance; sim_x with sim_y);
* plssvd_*.csv: scikit-learn's PLSSVD(n_components = 3, scale = False)
  (BSD-3) of sim_x and sim_y: x_weights_, y_weights_ and the transformed
  scores.

data-raw/expected/coinertia.r folds them into
tests/full/expected/coinertia.rds, so that the tests need no Python.
Generated with hoggorm 0.13.3 and scikit-learn 1.10.0:

    Rscript data-raw/expected/coinertia.r
    python data-raw/expected/coinertia.py
    Rscript data-raw/expected/coinertia.r

Every number is written with 17 significant digits.
"""

import os
import sys

import numpy as np
import pandas as pd

import hoggorm as ho
from sklearn.cross_decomposition import PLSSVD


DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join("data-raw", "expected", "coinertia")


def read(name):
    return pd.read_csv(os.path.join(DIR, name + ".csv"), index_col=0).to_numpy(dtype=float)


def centre(a):
    return a - a.mean(axis=0)


def scale(a):
    a = centre(a)
    return a / a.std(axis=0)


def write(a, name):
    pd.DataFrame(a).to_csv(os.path.join(DIR, name), float_format="%.17g",
                           lineterminator="\n", index=False)


def main():
    spec, chem = read("varespec"), read("varechem")
    sx, sy = read("sim_x"), read("sim_y")

    pairs = {
        "vare": (centre(spec), centre(chem)),
        "vare_scaled": (centre(spec), scale(chem)),
        "sim": (centre(sx), centre(sy)),
    }
    rows = [(name, ho.RVcoeff([a, b])[0, 1]) for name, (a, b) in pairs.items()]
    pd.DataFrame(rows, columns=["pair", "rv"]).to_csv(
        os.path.join(DIR, "hoggorm_rv.csv"), float_format="%.17g",
        lineterminator="\n", index=False)

    pls = PLSSVD(n_components=3, scale=False).fit(sx, sy)
    xs, ys = pls.transform(sx, sy)
    write(pls.x_weights_, "plssvd_x_weights.csv")
    write(pls.y_weights_, "plssvd_y_weights.csv")
    write(xs, "plssvd_x_scores.csv")
    write(ys, "plssvd_y_scores.csv")


if __name__ == "__main__":
    main()
