# Precision and recall for the classifiers

Precision and recall for the classifiers

## Precision and recall

Of the samples a classifier calls cases, how many are? The ROC curve and
its AUC look good whenever negatives are many, even when most of the
positives a classifier finds are false; the **precision-recall curve**
(precision, \\TP/(TP+FP)\\, against recall, \\TP/P\\, at every
threshold) shows it (Davis & Goadrich 2006; Saito & Rehmsmeier 2015),
and SIAMCAT reports its area beside the AUROC (Wirbel et al. 2021). The
curve and its area (`auprc`) are scikit-learn's
`precision_recall_curve()` and `average_precision_score()`, on the same
predictions as the AUC (cross-validated, for the second class with two
classes): the **average precision** \\AP = \sum_n (R_n - R\_{n-1}) P_n\\
over the distinct scores, a step integral with no interpolation (the
trapezoid rule overestimates it). A random classifier's AP is the
prevalence of the positive class (the curve's `prevalence` attribute),
so compare an AUPRC with that, not with 0.5. With more than two classes,
`auprc_macro` is the mean of the classes' APs (each against the rest)
and `auprc_micro` the AP of all the one-vs-rest pairs pooled.

PRROC's `pr.curve()` (which SIAMCAT uses) integrates the curve with
interpolation between the points (Davis & Goadrich's, or Keilwagen et
al.'s for its `auc.integral`), so its areas differ from the AP: by about
0.02 either way on sets of 30 to 40 samples, and by much more with few
positives (one among seven: 0.33 against PRROC's 0.17 and 0.19). Without
positives (a fold with no samples of the second class) the AP is `NA`
and is left out of the folds' mean (scikit-learn gives 0, with a
warning).
