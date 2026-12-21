# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for halla() from HAllA 0.8.40 and SciPy 1.18.1.

Run from the repository root, in three steps:

    Rscript data-raw/expected/halla.r     # writes the R-made inputs
    python data-raw/expected/halla.py     # HAllA's and SciPy's outputs
    Rscript data-raw/expected/halla.r     # folds them into the fixture

Inputs, in data-raw/expected/halla/ (samples in rows, features in columns,
hexadecimal floats, "NA" for missing values):

  syn_x.csv, syn_y.csv    written here: HAllA's own synthetic generator
                          (scripts/synthetic_data.py, run_data_generator();
                          MIT), 50 samples, 30 x 30 features, 3 blocks,
                          'line', numpy seed 1.
  syn2_x.csv, syn2_y.csv  likewise: 60 samples, 40 x 20 features, 4
                          blocks, noise 0.5 within and between, seed 2.
  taxa_x.csv, taxa_y.csv  written by halla.r: relative abundances of 40
                          samples x 30 zero-inflated taxa (one all zero,
                          so constant), and 15 metabolites.
  meta_y.csv              written by halla.r: 6 clinical variables of the
                          same samples, with NAs.

Each run (RUNS below) calls halla.HAllA(...).load(X, Y).run() as HAllA's
users do (the tables are written as HAllA reads them, features in rows,
with repr(); pandas 3 reads them back exactly, which the script checks),
and writes:

  <run>_assoc.csv    for every kept X feature i and Y feature j (1-based, in
                     the order HAllA keeps them): the similarity, p-value
                     and q-value (hexadecimal); only for the first run of
                     each pair of tables, metric and max_freq_thresh, which
                     are all they depend on;
  <run>_reject.csv   the FDR reject flags, x-major, as a string of 0s and 1s;
  <run>_xlink.csv,   the X and Y trees: scipy.cluster.hierarchy.linkage()
  <run>_ylink.csv    matrices (0-based cluster ids, height hexadecimal,
                     size);
  <run>_blocks.csv   the blocks in rank order: the X and Y features (names,
                     separated by '|', in tree order) and the block's best
                     or mean q-value (hexadecimal);
  <run>_kept.csv     the kept feature names of each table.

Also, for the tree code alone, ties.csv and ties_link.csv:
scipy.cluster.hierarchy.linkage() of condensed distance vectors with many
exact ties (small integers), for each method mieco ports.

Prerequisites: a virtualenv with HAllA 0.8.40 (pip install HAllA==0.8.40,
MIT) and its requirements, setuptools < 81 (HAllA imports pkg_resources),
and rpy2, with R's eva and XICOR packages installed where rpy2's R finds
them (R_LIBS): HAllA imports them at load, even for Spearman. Made with
numpy 2.5.5, pandas 3.1.2, SciPy 1.18.1, statsmodels 0.15.0.
"""

import csv
import os
import sys
import tempfile
import warnings

warnings.simplefilter("ignore")

import numpy as np
import pandas as pd
import scipy
import scipy.cluster.hierarchy as sch

assert scipy.__version__ == "1.18.1", scipy.__version__

import halla
import halla.main
from halla import HAllA
from scripts.synthetic_data import run_data_generator   # HAllA's own

DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join("data-raw", "expected", "halla")

def hexf(v):
    v = float(v)
    return "nan" if np.isnan(v) else v.hex()


def write_csv(name, rows):
    with open(os.path.join(DIR, name), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


def read_table(name):
    with open(os.path.join(DIR, name), newline="") as f:
        rows = list(csv.reader(f))
    header, rows = rows[0], rows[1:]
    samples = [r[0] for r in rows]
    vals = [[np.nan if v == "NA" else float.fromhex(v) for v in r[1:]] for r in rows]
    return pd.DataFrame(np.array(vals, dtype=float), index=samples, columns=header[1:])


def write_table(name, df):
    rows = [[""] + list(df.columns)]
    for s, r in zip(df.index, df.to_numpy()):
        rows.append([s] + ["NA" if np.isnan(v) else float(v).hex() for v in r])
    write_csv(name, rows)


def synthetic(prefix, seed, n, p, q, blocks, noise):
    if os.path.exists(os.path.join(DIR, prefix + "_x.csv")):
        return
    np.random.seed(seed)
    X, Y, _ = run_data_generator(
        sample_num=n, features_num=(p, q), block_num=blocks, association="line",
        noise_within=noise, noise_between=noise)
    samples = ["S%02d" % (i + 1) for i in range(n)]
    write_table(prefix + "_x.csv", pd.DataFrame(X.T, index=samples, columns=["X%02d" % (i + 1) for i in range(p)]))
    write_table(prefix + "_y.csv", pd.DataFrame(Y.T, index=samples, columns=["Y%02d" % (i + 1) for i in range(q)]))


# name, x table, y table, HAllA's arguments
RUNS = [
    ("syn",          "syn",  "syn",  {}),
    ("syn_fnr",      "syn",  "syn",  {"fnr_thresh": 0.1}),
    ("syn_avg",      "syn",  "syn",  {"rank_cluster": "average"}),
    ("syn_gini0",    "syn",  "syn",  {"gini_uncertainty_level": 0}),
    ("syn_complete", "syn",  "syn",  {"linkage_method": "complete"}),
    ("syn_single",   "syn",  "syn",  {"linkage_method": "single"}),
    ("syn_weighted", "syn",  "syn",  {"linkage_method": "weighted"}),
    ("syn_alpha",    "syn",  "syn",  {"fdr_alpha": 0.1}),
    ("syn2",         "syn2", "syn2", {"pdist_metric": "pearson"}),
    ("syn2_fnr",     "syn2", "syn2", {"pdist_metric": "pearson", "fnr_thresh": 0.3}),
    ("taxa",         "taxa", "taxa", {}),
    ("taxa_freq",    "taxa", "taxa", {"max_freq_thresh": 0.9}),
    ("taxa_gini0",   "taxa", "taxa", {"gini_uncertainty_level": 0}),
    ("meta",         "taxa", "meta", {}),
    ("meta_pearson", "taxa", "meta", {"pdist_metric": "pearson"}),
]


def run(name, xname, yname, kw, assoc):
    x = read_table(xname + "_x.csv")
    y = read_table(yname + "_y.csv")
    with tempfile.TemporaryDirectory() as tmp:
        xf, yf = os.path.join(tmp, "X.txt"), os.path.join(tmp, "Y.txt")
        # Features in rows, as HAllA reads them; repr() round-trips.
        for df, f in ((x, xf), (y, yf)):
            t = df.T
            with open(f, "w") as h:
                h.write("\t".join(["id"] + list(t.columns)) + "\n")
                for feat, r in zip(t.index, t.to_numpy()):
                    h.write("\t".join([feat] + ["" if np.isnan(v) else repr(float(v)) for v in r]) + "\n")
        h = HAllA(out_dir=os.path.join(tmp, "out"), verbose=False, no_progress=True, num_threads=1, **kw)
        h.load(xf, yf)
        # The loaded values are the inputs, exactly.
        for df, loaded in ((x, h.X), (y, h.Y)):
            a = df.T.loc[loaded.index, loaded.columns].to_numpy(dtype=float)
            b = loaded.to_numpy(dtype=float)
            assert np.array_equal(a, b, equal_nan=True), name
        h.run()

    xk, yk = list(h.X.index), list(h.Y.index)
    if assoc is not None:
        rows = [["i", "j", "similarity", "p_value", "q_value"]]
        for i in range(len(xk)):
            for j in range(len(yk)):
                rows.append([i + 1, j + 1, hexf(h.similarity_table[i, j]), hexf(h.pvalue_table[i, j]),
                             hexf(h.qvalue_table[i, j])])
        write_csv(assoc + "_assoc.csv", rows)
    # The reject flags, x-major, as one string of 0s and 1s.
    write_csv(name + "_reject.csv", [["reject"], ["".join(str(int(v)) for v in h.fdr_reject_table.flatten())]])

    for side, tree in (("x", h.X_hierarchy), ("y", h.Y_hierarchy)):
        Z = tree.linkage
        write_csv("%s_%slink.csv" % (name, side),
                  [["left", "right", "height", "size"]] +
                  [[int(r[0]), int(r[1]), hexf(r[2]), int(r[3])] for r in Z])

    rows = [["x", "y", "q"]]
    for b, q in zip(h.significant_blocks, h.significant_blocks_qvalues):
        rows.append(["|".join(xk[i] for i in b[0]), "|".join(yk[j] for j in b[1]), hexf(q)])
    write_csv(name + "_blocks.csv", rows)

    write_csv(name + "_kept.csv", [["table", "feature"]] + [["x", f] for f in xk] + [["y", f] for f in yk])


def ties():
    rng = np.random.default_rng(20261221)
    rows = [["case", "n", "d"]]
    out = [["case", "method", "left", "right", "height", "size"]]
    for case, n, hi in ((1, 8, 2), (2, 12, 3), (3, 30, 4), (4, 25, 1)):
        d = rng.integers(1, hi + 1, size=n * (n - 1) // 2).astype(float)
        if case == 4:
            d[:] = 1.0                       # every distance tied
        rows.extend([case, n, hexf(v)] for v in d)
        for method in ("average", "complete", "single", "weighted"):
            Z = sch.linkage(d, method=method)
            out.extend([case, method, int(r[0]), int(r[1]), hexf(r[2]), int(r[3])] for r in Z)
    write_csv("ties.csv", rows)
    write_csv("ties_link.csv", out)


def main():
    os.makedirs(DIR, exist_ok=True)
    synthetic("syn", 1, 50, 30, 30, 3, 0.25)
    synthetic("syn2", 2, 60, 40, 20, 4, 0.5)
    done = set()
    for name, xname, yname, kw in RUNS:
        # The pairs' values depend only on the tables, the metric and the
        # features kept: written once for each.
        key = (xname, yname, kw.get("pdist_metric", "spearman"), kw.get("max_freq_thresh", 1))
        run(name, xname, yname, kw, None if key in done else name)
        done.add(key)
    ties()


if __name__ == "__main__":
    main()
