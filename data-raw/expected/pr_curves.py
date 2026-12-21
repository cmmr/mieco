# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for the precision-recall curves and average precision
of random_forest(), coda_lasso() and elastic_net(), from scikit-learn 1.9.1
(BSD-3): precision_recall_curve() and average_precision_score().

Run from the package root, then data-raw/expected/pr_curves.r:

  python -I data-raw/expected/pr_curves.py

Reads the stored scores of the random_forest() fixtures,
data-raw/expected/random_forest/{roc.txt,q2-cls.txt,three.csv}, and writes
data-raw/expected/pr_curves/sklearn.txt: "key<TAB>values" lines (values
separated by spaces; real numbers as float.hex()). For each binary case
<case>: <case>_truth, <case>_score, <case>_precision, <case>_recall,
<case>_thresholds (as precision_recall_curve() returns them: decreasing
recall, thresholds increasing) and <case>_ap. For the three classes:
three_truth (class labels), three_classes, three_probabilities (samples x
classes, column-major), per class three_<class>_{precision,recall,ap},
the pooled one-vs-rest pairs three_micro_{precision,recall}, and
three_ap_macro and three_ap_micro.
"""

import os
import sys
import warnings

import numpy as np
import pandas as pd
import sklearn
from sklearn.metrics import average_precision_score, precision_recall_curve
from sklearn.preprocessing import label_binarize

assert sklearn.__version__ == "1.9.1", sklearn.__version__

RF = os.path.join("data-raw", "expected", "random_forest")
DIR = os.path.join("data-raw", "expected", "pr_curves")
os.makedirs(DIR, exist_ok=True)


def hexf(v):
    v = float(v)
    if np.isnan(v):
        return "nan"
    if np.isinf(v):
        return "inf" if v > 0 else "-inf"
    return v.hex()


def line(key, values):
    return key + "\t" + " ".join(values) + "\n"


def hexline(key, values):
    return line(key, [hexf(v) for v in np.ravel(values)])


def read_kv(file):
    out = {}
    with open(os.path.join(RF, file)) as f:
        for ln in f:
            k, v = ln.rstrip("\n").split("\t")
            out[k] = v.split(" ")
    return out


def unhex(v):
    return np.array([float.fromhex(x) for x in v])


lines = []


def binary(case, truth, score):
    truth = np.asarray(truth, dtype=float)
    score = np.asarray(score, dtype=float)
    p, r, t = precision_recall_curve(truth, score)
    ap = average_precision_score(truth, score)
    lines.extend([
        hexline(case + "_truth", truth), hexline(case + "_score", score),
        hexline(case + "_precision", p), hexline(case + "_recall", r),
        hexline(case + "_thresholds", t), hexline(case + "_ap", [ap])])


# random_forest()'s ROC fixture: 40 scores in steps of 0.1 (ties).
kv = read_kv("roc.txt")
binary("bin", unhex(kv["bin_truth"]), unhex(kv["bin_score"]))

# Continuous scores (a lasso's linear predictor), no ties.
g = np.random.default_rng(23)
truth = (g.random(30) < 0.3).astype(float)
binary("link", truth, g.normal(size=30) + 1.2 * truth)

# One positive; every score equal; a perfect ranking; all wrong.
binary("single", [0, 0, 1, 0, 0, 0, 0], [0.1, 0.4, 0.35, 0.8, 0.2, 0.2, 0.05])
binary("equal", [0, 1, 0, 1, 0, 0], [0.5] * 6)
binary("perfect", [0, 0, 1, 1, 0], [0.1, 0.2, 0.9, 0.8, 0.3])
binary("reversed", [0, 0, 1, 1, 0], [0.9, 0.8, 0.1, 0.2, 0.7])

# Three classes: q2-sample-classifier's cross-validated probabilities of
# random_forest()'s three-class fixture.
q2 = read_kv("q2-cls.txt")
classes = q2["classes"]
probs = unhex(q2["probabilities"]).reshape(len(classes), -1).T
samples = q2["sample"]
three = pd.read_csv(os.path.join(RF, "three.csv"), dtype=str, keep_default_na=False)
truth = three.set_index("sample").loc[samples, "y"].values
bt = label_binarize(truth, classes=classes)
lines.append(line("three_truth", [str(v) for v in truth]))
lines.append(line("three_classes", classes))
lines.append(hexline("three_probabilities", probs.T.ravel()))
for j, c in enumerate(classes):
    p, r, _ = precision_recall_curve(bt[:, j], probs[:, j])
    lines += [hexline("three_%s_precision" % c, p), hexline("three_%s_recall" % c, r),
              hexline("three_%s_ap" % c, [average_precision_score(bt[:, j], probs[:, j])])]
p, r, _ = precision_recall_curve(bt.ravel(), probs.ravel())
lines += [hexline("three_micro_precision", p), hexline("three_micro_recall", r)]
lines.append(hexline("three_ap_macro", [average_precision_score(truth, probs, average="macro")]))
lines.append(hexline("three_ap_micro", [average_precision_score(bt, probs, average="micro")]))

# No positives: scikit-learn warns and sets recall to 1 (mieco gives NA).
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    lines.append(hexline("none_ap", [average_precision_score([0, 0, 0], [0.1, 0.5, 0.2])]))

with open(os.path.join(DIR, "sklearn.txt"), "w") as f:
    f.writelines(lines)
with open(os.path.join(DIR, "versions.txt"), "w") as f:
    f.write(line("sklearn", [sklearn.__version__]))
    f.write(line("numpy", [np.__version__]))
    f.write(line("python", [sys.version.split()[0]]))
