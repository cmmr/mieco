# Random forests

Grows a random forest (Breiman 2001) of classification or regression
trees on a feature table: to predict each sample's class (disease or
health, body site) or a number (age, a clinical score), to rank the
features by importance, and to estimate how well that works, by
cross-validation and out of bag. The trees are an exact port of
scikit-learn's, and the workflow is q2-sample-classifier's.

## Usage

``` r
random_forest(
  counts,
  y,
  data = NULL,
  margin = 1L,
  norm = "percent",
  pseudocount = "auto",
  n_trees = 500L,
  max_features = "auto",
  min_samples_leaf = 1L,
  min_samples_split = 2L,
  max_depth = NULL,
  criterion = "auto",
  class_weight = NULL,
  max_samples = NULL,
  importance = "impurity",
  n_folds = "auto",
  folds = NULL,
  keep_forest = TRUE,
  seed = 0L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of feature values (samples \\\times\\ features), or
  any of the table types listed under "Input Types" (sparse tables stay
  sparse). Typically counts.

- y:

  What to predict: a vector with one value per sample, or the name of a
  column of `data`. A factor, character or logical `y` makes a
  classification forest (the classes are its values, or a factor's
  levels); a numeric `y`, a regression forest. Samples whose `y` is `NA`
  are left out, with a warning.

- data:

  A data frame of sample metadata, with one row per sample (matched to
  `counts` by row names when both have them), when `y` names one of its
  columns. Default: `NULL` Samples with a missing value (`NA`) in a
  variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How to normalize each sample before growing the trees: `'percent'`
  (relative abundances, the default), `'none'` (the values as given, for
  any numeric table), or one of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)'s
  other choices except `'chisq'` and the size-factor normalizations
  (`'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`), which depend
  on the whole table. Trees don't change under monotone transforms of a
  feature, so only transforms across features (percent, clr, chord, ...)
  matter. Default: `'percent'`

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

- n_trees:

  The number of trees in each forest. Default: `500`

- max_features:

  How many features each split chooses among: a count, a fraction of the
  features (below 1), `'sqrt'`, `'log2'`, or `'all'`. `"auto"` uses
  scikit-learn's defaults (`'sqrt'` for classification, `'all'` for
  regression) and says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. A vector of these makes a grid (see Details).
  Default: `"auto"`

- min_samples_leaf:

  The fewest (distinct) samples a leaf may hold. A vector of values
  makes a grid (see Details). Default: `1`

- min_samples_split:

  The fewest (distinct) samples a node needs to be split; at least twice
  `min_samples_leaf` is used. Default: `2`

- max_depth:

  The deepest a tree may grow, or `NULL` for no limit. Default: `NULL`

- criterion:

  The impurity to split on: `'gini'` or `'entropy'` for classification;
  `'squared_error'` for regression. `"auto"` (the default) chooses by
  `y`, `'gini'` for classes and `'squared_error'` for numbers, and says
  which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same.

- class_weight:

  Weights for the classes (classification only): `NULL` (equal),
  `'balanced'` (\\n / (k n_c)\\ for a class of \\n_c\\ of the \\n\\
  training samples, \\k\\ classes), `'balanced_subsample'` (the same,
  computed on each tree's bootstrap sample), or a named numeric vector
  of weights (classes not named get 1). As in scikit-learn 1.9, weights
  other than `'balanced_subsample'` drive a weighted bootstrap (samples
  are drawn in proportion to their class weight). Default: `NULL`

- max_samples:

  The size of each tree's bootstrap sample: `NULL` (as many draws as
  training samples), a count, or a fraction (below 1) of the training
  samples (of their total class weight, with `class_weight`). Default:
  `NULL`

- importance:

  Which feature importances to compute: `'impurity'` (mean decrease in
  impurity, free), `'permutation'` (out-of-bag permutation importance),
  or `'both'`. Default: `'impurity'`

- n_folds:

  The number of cross-validation folds; `0` or `1` for none (out-of-bag
  estimates only). `"auto"` uses 5, or fewer where the data have fewer:
  as many as the smallest class of `y` has samples (for numbers, as
  there are samples), but at least 2. A message says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. Default: `"auto"`

- folds:

  A fold for each sample instead (any labels; each label is a fold),
  which overrides `n_folds` and `seed` for the folds. Matched to the
  samples like `y`. Default: `NULL`

- keep_forest:

  Keep the full-data forest in the result, for
  [predict()](https://cmmr.github.io/mieco/reference/predict.mieco.md).
  Default: `TRUE`

- seed:

  An integer seed for the bootstraps, the trees' feature draws, the
  folds and the permutations. The same `seed` gives the same forest for
  any `cpus`. Default: `0`

- split:

  To train a forest separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. Each level has a forest of its own, cross-validated
  on its own samples, and
  [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draw a curve for each. To predict from one, take it out with
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md).
  See "Splitting other analyses" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A list, a mieco result of kinds `random_forest` and `model` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md) and
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)):

- `importance`:

  A data frame, one row per feature, sorted by the requested importance
  (largest first): `feature`, `impurity` (the full-data forest's),
  `impurity_cv_mean` and `impurity_cv_sd` (over the cross-validation
  folds' forests; q2 reports the mean), and, with
  `importance = 'permutation'` or `'both'`, `permutation` and
  `permutation_sd`.

- `predictions`:

  A data frame, one row per sample: `sample`, `observed`, `predicted`
  (cross-validated: by the forest of the fold that held the sample out),
  `fold`, `oob_predicted`, and for classification one cross-validated
  probability per class (`prob_<class>`).

- `performance`:

  A named numeric vector. Classification: `accuracy` (cross-validated),
  `accuracy_fold_mean`, `accuracy_fold_sd` (over folds, `sd` with
  divisor n, as q2), `balanced_accuracy`, `baseline_accuracy` (the
  largest class's share), `accuracy_ratio`, `auc` and `auprc` (two
  classes; the second class's) or `auc_macro`, `auc_micro`,
  `auprc_macro` and `auprc_micro`, and `oob_accuracy`. `auprc` is
  scikit-learn's `average_precision_score()`: see "Precision and
  recall". Regression: `mse`, `r_squared`, `mse_fold_mean`,
  `mse_fold_sd`, `slope`, `intercept` and `r` (of the predicted on the
  observed values, as q2), and `oob_r_squared`. Without
  cross-validation, only the OOB values are not `NA`.

- `confusion`:

  Classification: the observed (rows) by predicted (columns) counts,
  cross-validated (out of bag without cross-validation).

- `roc`:

  Classification: a data frame `class`, `fpr`, `tpr`, `threshold`:
  scikit-learn's `roc_curve()` of each class against the rest (only the
  second class with two classes), and for more than two classes q2's
  `'micro'` and `'macro'` averages; from the cross-validated
  probabilities (out of bag without cross-validation).

- `pr`:

  Classification: a data frame `class`, `recall`, `precision`,
  `threshold`: scikit-learn's `precision_recall_curve()` of the same
  classes, from threshold `Inf` (recall 0, precision 1) down to the
  lowest probability, one row per distinct probability, and for more
  than two classes the `'micro'` average; from the same probabilities as
  `roc`. Its attribute `prevalence` is each curve's share of positives,
  a random classifier's precision.

- `tuning`:

  With a grid: a data frame of `training_set` (`'full'` or
  `'fold <k>'`), `max_features`, `min_samples_leaf`, `oob_error` and
  `chosen`.

- `forest`:

  With `keep_forest`: the full-data forest, for
  [predict()](https://cmmr.github.io/mieco/reference/predict.mieco.md).

Attributes: `method` (`'random_forest'`), `type` (`'classification'` or
`'regression'`), `n_trees`, `max_features` and `min_samples_leaf` (of
the full-data forest: as chosen, with a grid), `criterion`,
`class_weight` and `n_folds`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
importances
([`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
[`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) and
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the confusion matrix (classification),
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the predictions (regression) and
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of the tuning (with a grid) are also available: see
[random_forest_plots](https://cmmr.github.io/mieco/reference/random_forest_plots.md).

## Details

### The trees

Each tree is grown on a bootstrap sample of the training samples (drawn
with replacement; the number of draws of each sample is its weight),
splitting each node at the threshold, over a random subset of
`max_features` features, that most reduces the weighted impurity: Gini
or entropy for classes, the squared error for numbers. Trees grow until
their leaves are pure or reach `min_samples_leaf`, `min_samples_split`
or `max_depth`. A tree predicts the (weighted) class fractions or mean
of the leaf a sample falls in, and the forest averages its trees: class
probabilities (soft voting, as scikit-learn), whose largest gives the
predicted class (the first class on ties), or the mean of the trees'
predictions.

This is scikit-learn 1.9.1's `RandomForestClassifier` and
`RandomForestRegressor`, ported to C: given the same random draws, the
trees are identical (the tests check every node against scikit-learn's).
The draws themselves come from mieco's PCG generator, one stream per
tree, so a forest is the same on any number of threads, and differs from
scikit-learn's as a different seed would.

### Out of bag and cross-validated

About a third of the samples are left out of each tree's bootstrap.
Predicting each sample from only the trees that never saw it gives
**out-of-bag** (OOB) predictions and accuracy (or \\R^2\\) for free.
**Cross-validation** grows a separate forest on each fold's training
samples and predicts its held-out samples (q2-sample-classifier's
`classify-samples-ncv` and `regress-samples-ncv`): with `n_folds` folds,
stratified by class for classification (as scikit-learn's
`StratifiedKFold`), or plain (`KFold`) for regression. Both are honest
estimates of how well the forest predicts new samples; cross-validation
also gives ROC and precision-recall curves, a confusion matrix and
fold-to-fold variation. A full-data forest is also grown: it gives the
OOB results, the reported importances and
[predict()](https://cmmr.github.io/mieco/reference/predict.mieco.md).

### Choosing settings

A vector of `max_features` or `min_samples_leaf` values makes a grid
(all their combinations). Within each training set (each fold's, and the
full data), a forest is grown for every grid point and the one with the
lowest out-of-bag error is kept (the first on ties). The held-out
samples never choose a setting, so the cross-validated estimates stay
honest. The `tuning` element lists every grid point's OOB error.

### Importance

`'impurity'` importance (mean decrease in impurity, scikit-learn's
`feature_importances_`) is each feature's share of the trees' total
impurity decrease, averaged over trees and scaled to sum to 1. It is
biased toward features with many distinct values (Strobl et al. 2007).
`'permutation'` importance (Breiman 2001) permutes each feature among
each tree's out-of-bag samples and records how much the tree's
out-of-bag error (misclassification rate, or mean squared error) grows;
it is the mean over all trees (a tree that doesn't split on the feature
adds 0), with its standard deviation over trees. Importances measure
association with the prediction, not effects; correlated features share
it.

Features should not be filtered by their association with `y` before
cross-validation: that leaks the held-out samples into the model and
inflates the estimates. Relative abundances are compositional, so a
feature's importance can reflect changes in others; see "Machine
learning" below on transforms (Yerke et al. 2024 found relative
abundances did best with random forests).

### Recipes

- **q2-sample-classifier's settings:** `n_trees = 100`, `n_folds = 5`,
  `norm = 'none'` (q2 passes the table it's given).

- **randomForest's scaled permutation importance** (its default
  `importance(fit)`): `importance = 'permutation'`, then
  `permutation / (permutation_sd / sqrt(n_trees))`.

- **A microbiota maturity index** (Subramanian et al. 2014): a
  regression forest of age on healthy children's samples, then
  [predict()](https://cmmr.github.io/mieco/reference/predict.mieco.md)
  for the others; their relative maturity is the predicted minus a
  spline of predicted age on age in the healthy children.

## Differences from scikit-learn, q2-sample-classifier, randomForest and ranger

- **Random draws:** PCG streams, not numpy's MT19937, so forests differ
  from scikit-learn's as with a different `random_state`. (A parity mode
  that reproduces scikit-learn's draws is used by the tests.)

- **Defaults:** 500 trees (randomForest's and ranger's; scikit-learn's
  and q2's 100), with scikit-learn's `max_features` (all features for
  regression, where randomForest uses a third) and leaf sizes (1 for
  regression, where randomForest and ranger use 5). Tables are relative
  abundances by default (`norm = 'percent'`).

- **Soft voting:** classes are predicted from the mean of the trees'
  class probabilities, as scikit-learn; randomForest counts votes.

- **Importances:** impurity importances sum to 1, as scikit-learn's;
  randomForest's `MeanDecreaseGini` and ranger's `'impurity'` are not
  scaled. Permutation importance is unscaled (randomForest's
  `scale = FALSE`, ranger's).

- **Never out of bag:** a sample that every bootstrap drew gets `NA` as
  its OOB prediction, with a warning, and is left out of the OOB scores;
  scikit-learn predicts 0 for it.

- **Folds:** as scikit-learn's `StratifiedKFold` (classification) and
  `KFold` (regression), shuffled by PCG instead of numpy. All features
  are kept in every fold (q2's DictVectorizer drops features absent from
  a fold's training samples).

- **Float32:** values are rounded to single precision before growing and
  predicting, as scikit-learn does; values that differ only beyond that
  (a relative 6e-8) are ties.

- **Not ported:** q2's recursive feature elimination (but
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  has it) (`optimize_feature_selection`) and randomized parameter
  search, and scikit-learn's `bootstrap = FALSE`, `max_leaf_nodes`,
  `min_impurity_decrease`, `min_weight_fraction_leaf`, `ccp_alpha`,
  `monotonic_cst` and missing values (`NA` in `counts` is an error).

## Predictions

`predict(object, counts, type = 'class', margin = 1L, cpus = n_cpus())`
predicts the class (or class probabilities), or the value, of new
samples from the full-data forest of a result grown with
`keep_forest = TRUE` (see
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md)):

- `counts`: the new samples' feature table, of any type
  `random_forest()` takes.

- `type`: for classification, `'class'` (the predicted classes, a
  factor) or `'prob'` (a samples x classes matrix of probabilities).
  Ignored for regression, which returns numbers. Default: `'class'`.

- `margin`: as for `random_forest()`: `1` if samples are rows of
  `counts`, `2` if columns. Default: `1`.

- `cpus`: the number of CPU threads. Default:
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md).

It returns a factor of classes, a matrix of class probabilities, or a
numeric vector, named by sample. Features are matched by name. Features
of the forest missing from `counts` are taken as 0, with a warning
saying how many (count tables often lack rare features); features the
forest doesn't know are dropped. The table is then normalized as the
forest's was (same `norm` and `pseudocount`), over the forest's features
only.

## Machine learning

Log-ratio transforms (clr, rclr, alr, ilr, PhILR) serve interpretation
and compositional geometry; don't expect them to improve prediction.
With random forests predicting 65 metadata variables in four datasets,
Yerke et al. (2024) found that alr, clr and ilr (PhILR) "performed
generally slightly worse or only as well as compositionally naïve
transformations", and relative abundances did best, by a small margin.
Compare with `norm = 'percent'` (see
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md))
before choosing a log-ratio predictor table.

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

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## Splitting other analyses

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns.

- **The result** is a table of every level's rows, with the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
  its other tables in the same way
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  lists them), and `part = "levels"` the levels with their numbers of
  samples. A result that is a list or a matrix without `split` is a
  table with it.

- **[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)**
  gives one level's ordinary result: exactly that of the same call on
  its samples. What the function chooses from the data (`"auto"`, the
  depths of a curve, the detection limits) or draws from it (a null
  model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `"auto"` (the default), and zeros are detected, the
function uses half the smallest value above zero, to two significant
digits (`signif(min(x[x > 0]) / 2, 2)`, 0.5 for counts), and says so in
one line, a message of class `mieco_auto` (see
[`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
Without zeros nothing is added, and nothing is said.

To choose it yourself, give a value (e.g., `1`), or replace the zeros
first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/mieco/reference/aitchison.md)
for references.

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5-32.
[doi:10.1023/A:1010933404324](https://doi.org/10.1023/A%3A1010933404324)

Breiman, L., Friedman, J. H., Olshen, R. A., & Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth.

Pedregosa, F., et al. (2011). Scikit-learn: Machine learning in Python.
*Journal of Machine Learning Research*, 12, 2825-2830.
<https://jmlr.org/papers/v12/pedregosa11a.html>

Bokulich, N. A., Dillon, M. R., Bolyen, E., Kaehler, B. D., Huttley, G.
A., & Caporaso, J. G. (2018). q2-sample-classifier: machine-learning
tools for microbiome classification and regression. *Journal of Open
Source Software*, 3, 934.
[doi:10.21105/joss.00934](https://doi.org/10.21105/joss.00934)

Strobl, C., Boulesteix, A.-L., Zeileis, A., & Hothorn, T. (2007). Bias
in random forest variable importance measures. *BMC Bioinformatics*, 8,
25. [doi:10.1186/1471-2105-8-25](https://doi.org/10.1186/1471-2105-8-25)

Subramanian, S., et al. (2014). Persistent gut microbiota immaturity in
malnourished Bangladeshi children. *Nature*, 510, 417-421.
[doi:10.1038/nature13421](https://doi.org/10.1038/nature13421)

Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based
normalizations outperform compositional data transformations in machine
learning applications. *Microbiome*, 12, 45.
[doi:10.1186/s40168-023-01747-z](https://doi.org/10.1186/s40168-023-01747-z)

Fawcett, T. (2006). An introduction to ROC analysis. *Pattern
Recognition Letters*, 27, 861-874.
[doi:10.1016/j.patrec.2005.10.010](https://doi.org/10.1016/j.patrec.2005.10.010)

Davis, J., & Goadrich, M. (2006). The relationship between
precision-recall and ROC curves. *Proceedings of the 23rd International
Conference on Machine Learning*, 233-240.
[doi:10.1145/1143844.1143874](https://doi.org/10.1145/1143844.1143874)

Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more
informative than the ROC plot when evaluating binary classifiers on
imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
[doi:10.1371/journal.pone.0118432](https://doi.org/10.1371/journal.pone.0118432)

Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis
and cross-disease comparison enabled by the SIAMCAT machine learning
toolbox. *Genome Biology*, 22, 93.
[doi:10.1186/s13059-021-02306-1](https://doi.org/10.1186/s13059-021-02306-1)

Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under
precision-recall curves for weighted and unweighted data. *PLoS ONE*,
9(3), e92209.
[doi:10.1371/journal.pone.0092209](https://doi.org/10.1371/journal.pone.0092209)

## See also

[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
[random_forest_plots](https://cmmr.github.io/mieco/reference/random_forest_plots.md),
[`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
[`lda()`](https://cmmr.github.io/mieco/reference/lda.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Which body site? 20 samples from 4 sites, 5-fold cross-validation.
    counts <- ex_counts[rep(1:4, each = 5), ] + outer(1:20, 1:6) %% 7
    site   <- rep(rownames(ex_counts), each = 5)
    fit    <- random_forest(counts, site, n_trees = 50, cpus = 1)
#> max_features = sqrt: classification.
#> criterion = gini: classification.
#> n_folds = 5.
    fit
#> # Random forest classification: 20 samples x 6 features
#> # 50 trees; max_features = 2, min_samples_leaf = 1, criterion = gini
#> # Classes: Gums, Nose, Saliva, Stool
#> # 5-fold CV accuracy: 1.00 (folds 1.00 +/- 0; baseline 0.250, ratio 4.00)
#> # CV AUC: macro 1.00, micro 1.00; AUPRC: macro 1.00, micro 1.00
#> # Out-of-bag accuracy: 0.950
#> # Top 6 features by impurity importance:
#>            feature impurity
#>        Haemophilus    0.253
#>      Streptococcus    0.163
#>    Corynebacterium    0.153
#>     Staphylococcus    0.145
#>  Propionibacterium    0.144
#>        Bacteroides    0.141

    # Predict new samples.
    predict(fit, ex_counts, cpus = 1)
#> Saliva   Gums   Nose  Stool 
#> Saliva   Gums   Nose  Stool 
#> Levels: Gums Nose Saliva Stool
    predict(fit, ex_counts, type = 'prob', cpus = 1)
#>        Gums Nose Saliva Stool
#> Saliva 0.46 0.02   0.52  0.00
#> Gums   0.98 0.02   0.00  0.00
#> Nose   0.02 0.98   0.00  0.00
#> Stool  0.12 0.00   0.00  0.88
```
