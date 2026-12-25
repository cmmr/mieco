"""Reference fixtures for mieco's ancombc2(bias_counts =).

scikit-bio's ancombc2(aggregator=) estimates the biases and sampling
fractions on the table it is given, then sums its features by the
aggregator and fits the sums: mieco's ancombc2(sums, bias_counts = table).

Writes, under data-raw/expected/ancombc_bias/ (then
data-raw/expected/ancombc_bias.r converts them, with ANCOMBC's results, to
tests/full/expected/ancombc_bias.rds):

  table-<name>.csv  The input tables (samples x features), integer counts.
  genus-<name>.csv  The aggregate ID of each feature (column `genus`).
  meta-<name>.csv   Their metadata (numbers as hex floats).
  cases.csv         case, table, formula, grouping ('' for None),
                    pseudocount (hex).
  results.csv       case, feature (the aggregate ID), covariate (patsy's
                    name), lfc, se, w, p, q (hex), signif (0/1).
  bias.csv          case, covariate (0-based), delta_em, delta_wls,
                    var_delta, n_iter.
  sf.csv            case, sample (0-based), theta.
  dof.csv           case, feature, dof (hex), estimable (0/1).
  ph_global.csv     case, feature, w, p, q, signif: global_test().
  ph_pairs.csv      case, feature, comparison, lfc, se, w, p, q, signif:
                    pairwise_test().
  ph_trend.csv      case, feature, w: trend_test()'s (deterministic)
                    statistic.

Prerequisites: Python 3 with numpy, pandas, scipy, patsy and scikit-bio
0.7.4. Run from the repository root:

    python data-raw/expected/ancombc_bias.py
    Rscript data-raw/expected/ancombc_bias.r

and, for scikit-bio with exact M-steps (see ancombc_exact.py):

    python data-raw/expected/ancombc_bias.py exact
    Rscript data-raw/expected/ancombc_bias.r exact
"""

import csv
import os
import sys
import warnings

import numpy as np
import pandas as pd
import scipy
import skbio
import skbio.stats.composition._ancombc as AB
from skbio.stats.composition import ancombc2

assert skbio.__version__ == "0.7.4", skbio.__version__

warnings.simplefilter("ignore")

EXACT = sys.argv[1:] == ["exact"]
OUT = os.path.join("data-raw", "expected", "ancombc_bias_exact" if EXACT else "ancombc_bias")
os.makedirs(OUT, exist_ok=True)
if EXACT:
    import ancombc_exact
    ancombc_exact.install()

rng = np.random.default_rng(20261215)


def hx(x):
    return float(x).hex()


# ---------------------------------------------------------------------------
# Instrumentation: the EM's results and iterations, the sampling fractions.
# ---------------------------------------------------------------------------
CAPTURE = {}

_orig_em = AB._estimate_bias_em
_orig_sf = AB._sample_fractions


def _em(beta, var_hat, tol=1e-5, max_iter=100):
    calls = [0]
    orig_min = AB.minimize

    def counting(*a, **k):
        calls[0] += 1
        return orig_min(*a, **k)

    AB.minimize = counting
    try:
        out = _orig_em(beta, var_hat, tol=tol, max_iter=max_iter)
    finally:
        AB.minimize = orig_min
    CAPTURE.setdefault("bias", []).append((*out, calls[0] // 2))
    return out


def _sf(*a, **k):
    out = _orig_sf(*a, **k)
    CAPTURE["sf"] = np.array(out)
    return out


AB._estimate_bias_em = _em
AB._sample_fractions = _sf


# ---------------------------------------------------------------------------
# Tables: ASV counts, each ASV in a genus; effects by genus, so that the
# genera's sums differ between groups.
# ---------------------------------------------------------------------------
TABLES = {}


def asv_table(n, sizes, groups, effects, zero_frac, depth):
    genus = np.repeat(np.arange(len(sizes)), sizes)
    D = len(genus)
    base = rng.normal(0, 1.5, D)
    sf = rng.normal(0, 0.6, n)
    mu = np.exp(base[None, :] + sf[:, None] + effects[groups][:, genus])
    mu = mu / mu.sum(axis=1, keepdims=True) * depth[:, None]
    lam = rng.gamma(2.0, mu / 2.0)
    x = rng.poisson(lam)
    drop = rng.random((n, D)) < zero_frac
    x[drop] = 0
    # Every ASV in at least two samples.
    for j in range(D):
        while np.count_nonzero(x[:, j]) < 2:
            x[rng.integers(0, n), j] = rng.integers(1, 20)
    return x, genus


# Three sites and a numeric covariate: 100 ASVs in 20 genera of 1 to 8.
n = 30
sizes = [8, 8, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 4, 4, 3, 3, 3, 3, 2, 1]
grp = np.repeat(np.array(["gut", "oral", "skin"]), 10)
gi = np.repeat(np.arange(3), 10)
eff = np.zeros((3, len(sizes)))
eff[1, 0:2] = 1.6
eff[2, 2:4] = -1.5
eff[2, 4] = 2.0
x, genus = asv_table(n, sizes, gi, eff, 0.2, rng.integers(3000, 30000, n))
ph = np.round(rng.normal(6.5, 0.6, n), 2)
TABLES["agg"] = (x, genus, pd.DataFrame({"site": grp, "ph": ph}),
                 {"site": "str", "ph": "num"})

# Two treatments: 70 ASVs in 16 genera, many zeros, so that some genera are
# missing from some samples.
n = 24
sizes = [8, 8, 6, 6, 6, 5, 5, 5, 4, 4, 4, 3, 3, 2, 2, 1]
trt = np.repeat(np.array(["ctrl", "drug"]), 12)
gi = np.repeat(np.arange(2), 12)
eff = np.zeros((2, len(sizes)))
eff[1, 0] = 1.8
eff[1, 3:5] = -1.4
x, genus = asv_table(n, sizes, gi, eff, 0.45, rng.integers(1000, 8000, n))
age = np.round(rng.uniform(20, 70, n))
TABLES["sparse"] = (x, genus, pd.DataFrame({"trt": trt, "age": age}),
                    {"trt": "str", "age": "num"})


CASES = [
    dict(case="agg", table="agg", formula="site + ph", grouping="site", pseudocount=0.0),
    dict(case="agg_pc", table="agg", formula="site + ph", grouping="site", pseudocount=1.0),
    dict(case="sparse", table="sparse", formula="trt + age", grouping=None, pseudocount=0.0),
]


# ---------------------------------------------------------------------------
# Run and write.
# ---------------------------------------------------------------------------
def gname(g):
    return f"G{g + 1:02d}"


for name, (x, genus, meta, types) in TABLES.items():
    with open(os.path.join(OUT, f"table-{name}.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        for row in x:
            w.writerow([str(int(v)) for v in row])
    with open(os.path.join(OUT, f"genus-{name}.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["genus"])
        for g in genus:
            w.writerow([gname(g)])
    with open(os.path.join(OUT, f"meta-{name}.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(list(meta.columns))
        for i in range(meta.shape[0]):
            w.writerow([hx(meta[c].iloc[i]) if types[c] == "num" else str(meta[c].iloc[i])
                        for c in meta.columns])

names = ["cases", "res", "bias", "sf", "dof", "pg", "pp", "pt"]
files = ["cases", "results", "bias", "sf", "dof", "ph_global", "ph_pairs", "ph_trend"]
FH = {k: open(os.path.join(OUT, f"{f}.csv"), "w", newline="") for k, f in zip(names, files)}
W = {k: csv.writer(v, lineterminator="\n") for k, v in FH.items()}
W["cases"].writerow(["case", "table", "formula", "grouping", "pseudocount"])
W["res"].writerow(["case", "feature", "covariate", "lfc", "se", "w", "p", "q", "signif"])
W["bias"].writerow(["case", "covariate", "delta_em", "delta_wls", "var_delta", "n_iter"])
W["sf"].writerow(["case", "sample", "theta"])
W["dof"].writerow(["case", "feature", "dof", "estimable"])
W["pg"].writerow(["case", "feature", "w", "p", "q", "signif"])
W["pp"].writerow(["case", "feature", "comparison", "lfc", "se", "w", "p", "q", "signif"])
W["pt"].writerow(["case", "feature", "w"])

for c in CASES:
    x, genus, meta, types = TABLES[c["table"]]
    CAPTURE.clear()
    res = ancombc2(x, meta, c["formula"], grouping=c["grouping"],
                   pseudocount=c["pseudocount"], p_adjust="holm",
                   aggregator=[gname(g) for g in genus])
    W["cases"].writerow([c["case"], c["table"], c["formula"], c["grouping"] or "",
                         hx(c["pseudocount"])])

    for (f, cov), row in res.result.iterrows():
        W["res"].writerow([c["case"], f, cov, hx(row["Log(FC)"]), hx(row["SE"]),
                           hx(row["W"]), hx(row["pvalue"]), hx(row["qvalue"]),
                           int(bool(row["Signif"]))])
    for i, b in enumerate(CAPTURE["bias"]):
        W["bias"].writerow([c["case"], i, hx(b[0]), hx(b[1]), hx(b[2]), b[3]])
    for s, t in enumerate(CAPTURE["sf"]):
        W["sf"].writerow([c["case"], s, hx(t)])

    if c["grouping"]:
        feats = list(res._features)
        dof, est = res._dof, res._estimable
        for f in range(len(feats)):
            d = np.nan if dof is None else (dof if np.isscalar(dof) else dof[f])
            e = 1 if est is None else int(np.all(est[f]))
            W["dof"].writerow([c["case"], feats[f], hx(d), e])
        g = res.global_test()
        for f, (_, row) in enumerate(g.iterrows()):
            W["pg"].writerow([c["case"], feats[f], hx(row["W"]), hx(row["pvalue"]),
                              hx(row["qvalue"]), int(bool(row["Signif"]))])
        for (fid, comp), row in res.pairwise_test().iterrows():
            W["pp"].writerow([c["case"], fid, comp, hx(row["Log(FC)"]), hx(row["SE"]),
                              hx(row["W"]), hx(row["pvalue"]), hx(row["qvalue"]),
                              int(bool(row["Signif"]))])
        tr = res.trend_test(bootstraps=20, seed=0)
        for f, (_, row) in enumerate(tr.iterrows()):
            W["pt"].writerow([c["case"], feats[f], hx(row["W"])])

for fh in FH.values():
    fh.close()

# The same as without "exact".
if EXACT:
    for f in os.listdir(OUT):
        if f.startswith(("table-", "genus-", "meta-", "cases")):
            os.remove(os.path.join(OUT, f))

print("scikit-bio", skbio.__version__, "numpy", np.__version__, "scipy",
      scipy.__version__, "pandas", pd.__version__)
print(len(CASES), "cases")
