# Precision-recall curves and AUPRC for `random_forest()`, `coda_lasso()` and `elastic_net()`; `plot_pr()`

**Priority:** 101. **Tier:** port (scikit-learn 1.x
`precision_recall_curve()` and `average_precision_score()`, BSD-3, in
`sklearn/metrics/_ranking.py`; `random_forest()` already ports
`roc_curve()` and `auc()` from the same file). PRROC (GPL-3) and SIAMCAT
(GPL-3) are output-only. Read [README.md](README.md) and
[random_forest.md](random_forest.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- No open questions. Built as planned.


## What it is

A classifier's ROC curve and AUROC look good whenever the negatives are
many, even when the positives it finds are mostly false. The
**precision-recall curve** (precision against recall over every threshold)
and its area (**AUPRC**, usually reported as average precision) answer the
question unbalanced microbiome studies ask: of the samples flagged as
cases, how many are? SIAMCAT reports AUROC and AUPRC side by side for
every model (Wirbel et al. 2021), and the workflow review found papers
reporting both; mieco's `plot_roc()` and the `auc` performance values give
only the first.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("precision-recall" OR AUPRC OR "area under
the precision")` 1,670; `(("AUPRC" OR "precision-recall") AND "random
forest")` **931**. **Demand 3.** **Effort 1.** **D - E = 2.**


## Names

- `plot_pr()`: a new plot type `'pr'` (README: a one-line exported
  `plot_pr()` in `R/plot_fns.r`, a row in `?mieco_plots`, an entry in
  `MIECO_PLOTS` for `random_forest`, `coda_lasso` and, when item 100
  lands, `elastic_net`).
- Result fields: `pr` (beside `roc`) and performance values `auprc`,
  `auprc_macro`, `auprc_micro` (beside `auc`, `auc_macro`, `auc_micro`);
  `cv_auprc`, `cv_auprc_se` for the lasso models (beside `cv_auc`).
- No new arguments.


## Design

- **Curve:** scikit-learn's `precision_recall_curve(y_true, y_score,
  drop_intermediate = False)`: thresholds at the distinct scores in
  decreasing order; precision \eqn{TP/(TP+FP)}, recall \eqn{TP/P}; the
  curve ends at (recall 0, precision 1) as scikit-learn's does. One curve
  per class against the rest for more than two classes, as `rf_roc()`
  builds the ROC curves. A data frame `class`, `recall`, `precision`,
  `threshold`.
- **Area:** scikit-learn's `average_precision_score()`: \eqn{AP = \sum_n
  (R_n - R_{n-1}) P_n} (step-wise, no interpolation; scikit-learn's
  docs explain why the trapezoid over-estimates). Multiclass: `'macro'`
  (mean over classes) and `'micro'` (pooled one-vs-rest pairs), as for
  the AUROC. ✱ PRROC's `pr.curve()` integrates differently (Davis &
  Goadrich interpolation); SIAMCAT uses PRROC, so the docs say which
  numbers differ and why, with a fixture showing the size of the gap.
- **Which predictions:** the same as the ROC's: cross-validated
  probabilities for `random_forest()` (OOB when there are no folds,
  as now), and the cross-validated linear predictor `cv_link` for the
  lasso models. `cv_auprc` for the lasso models averages the folds' APs
  as `cv_auc` averages the folds' AUCs.
- **Baseline:** the positive class's prevalence, the AUPRC of a random
  classifier; stored as attribute `prevalence` on `pr` and drawn as a
  dashed line by `plot_pr()`.
- **`plot_pr()`:** one step curve per class (or one for two classes),
  the AP in the legend, the baseline dashed; title from the model's
  title, as `plot_roc()`'s; subtitle the AP values (statistics); caption
  "cross-validated predictions, <k> folds" (method notes), per README's
  title/subtitle/caption rule.


## Reference implementations

- scikit-learn (Python fixture, `data-raw/expected/pr_curves.py`):
  `precision_recall_curve()` and `average_precision_score(average =
  'macro' / 'micro')` on the stored probabilities of the existing
  `random_forest()` fixtures; match at 1e-12 (pure arithmetic on the same
  inputs).
- PRROC 1.4 `pr.curve()` (output-only) for the documented difference.


## Tests

- Fixture matches; ties in scores (one threshold per distinct score); a
  single positive; all scores equal; three classes; a class absent from a
  fold.
- Results identical for any cpus (they are computed after the threaded
  fits); smoke line for `plot_pr()`.


## Effort

Low: about 60 lines of R ported from scikit-learn, two result fields and
one plot.


## References

- Davis, J., & Goadrich, M. (2006). The relationship between
  precision-recall and ROC curves. *Proceedings of the 23rd ICML*,
  233-240.
- Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more
  informative than the ROC plot when evaluating binary classifiers on
  imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
- Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome
  meta-analysis and cross-disease comparison enabled by the SIAMCAT
  machine learning toolbox. *Genome Biology*, 22, 93.


## Decisions made while implementing

- **Order of the curve:** `pr` runs from threshold `Inf` (recall 0,
  precision 1, the point scikit-learn appends at its end) down to the
  lowest score, one row per distinct score: scikit-learn's arrays
  reversed, as `roc` starts at threshold `Inf`.
- **No positives** (a fold with no samples of the second class): recall is
  `NA` and the AP `NA`, left out of the folds' mean as the folds' AUC
  already is. scikit-learn sets recall to 1 and gives AP 0 with a warning,
  which would pull `cv_auprc` down.
- **Averages:** with more than two classes, a `'micro'` curve (the pooled
  one-vs-rest pairs) is in `pr`, and `auprc_macro` is the mean of the
  classes' APs; there is no macro curve (scikit-learn has none).
  `prevalence` is named by curve; the micro curve's is 1/k.
- **Performance names:** `random_forest()` has `auc`, `auprc` (two classes)
  or `auc_macro`, `auc_micro`, `auprc_macro`, `auprc_micro`, then
  `oob_accuracy`. Without cross-validation `auprc` is `NA`, as `auc` is,
  while `pr` holds the out-of-bag curve, as `roc` does. The lasso models
  append `auprc` (apparent, beside the apparent `auc`), `cv_auprc` and
  `cv_auprc_se` after the existing three, so earlier positions are kept.
- **Lasso models:** `pr` is an attribute (they are data frames), present
  for binomial, cross-validated fits, which then list the `'pr'` plot.
  `coda_lasso_pairwise()` gets it too: it shares the code. The curve is of
  the pooled `cv_link`; `cv_auprc` averages the folds' APs as `cv_auc`
  averages their AUCs (weighted by fold size, cv.glmnet's SE).
- **plot_pr():** steps that go up or down first (`type = 'S'`), so the
  area under them is the AP; the legend's AP is computed from the curve
  (so an out-of-bag curve shows one); title "<model> Precision-Recall";
  subtitle the AP (macro and micro for more classes; for the lasso the
  pooled AP and the folds' mean and SE); caption which predictions and the
  dashed prevalence. Shared by both families (`plot_pr_curves()` in
  `R/random_forest.r`).
- **PRROC's gap** (the fixture, `tests/full/expected/pr_curves.rds`):
  Davis-Goadrich minus AP is +0.024 on the 40 tied scores of the ROC
  fixture, -0.021 on 30 continuous scores, -0.17 with one positive among
  seven (0.17 against 0.33); none on equal scores or a perfect ranking.
  The docs (shared section `?pr_section`, inherited by the three help
  pages) say so.
