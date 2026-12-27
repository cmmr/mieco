# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# random_forest(): random forests for classification and regression. The
# trees, forest, bootstrap, out-of-bag predictions and impurity importances
# are ported from scikit-learn 1.9.1 (BSD-3) in src/core/random_forest.c; the
# workflow (cross-validation, mean importances over folds, the accuracy
# summary and ROC averages) follows q2-sample-classifier 2026.10.0 (BSD-3:
# Copyright (c) 2017-2026, QIIME 2 development team; see inst/COPYRIGHTS),
# and the folds, roc_curve(), precision_recall_curve() and
# average_precision_score() follow scikit-learn's StratifiedKFold, KFold and
# sklearn/metrics/_ranking.py. rf_rfe(), for feature_volatility(),
# ports scikit-learn's RFE and RFECV (sklearn/feature_selection/_rfe.py).


#' Random forests
#'
#' Grows a random forest (Breiman 2001) of classification or regression
#' trees on a feature table: to predict each sample's class (disease or
#' health, body site) or a number (age, a clinical score), to rank the
#' features by importance, and to estimate how well that works, by
#' cross-validation and out of bag. The trees are an exact port of
#' scikit-learn's, and the workflow is q2-sample-classifier's.
#'
#' @inherit pseudocount_section
#' @inheritParams documentation
#' @param split  To train a forest separately within each level of a column of
#'        `data` (each body site, say), on that level's samples alone: its
#'        name, or one value per sample. Each level has a forest of its own,
#'        cross-validated on its own samples, and [plot_roc()] and [plot_pr()]
#'        draw a curve for each. To predict from one, take it out with
#'        [split_level()]. See "Splitting other analyses" below, and
#'        [mieco_split]. `NULL` (the default) for one analysis of all the
#'        samples.
#'
#' @inheritSection ml_section Machine learning
#' @inheritSection pr_section Precision and recall
#' @inheritSection documentation Input Types
#'
#' @param counts  A numeric matrix of feature values (samples \eqn{\times}
#'        features), or any of the table types listed under "Input Types"
#'        (sparse tables stay sparse). Typically counts.
#'
#' @param y   What to predict: a vector with one value per sample, or the
#'   name of a column of `data`. A factor, character or logical `y` makes a
#'   classification forest (the classes are its values, or a factor's
#'   levels); a numeric `y`, a regression forest. Samples whose `y` is `NA`
#'   are left out, with a warning.
#'
#' @param data   A data frame of sample metadata, with one row per sample
#'   (matched to `counts` by row names when both have them), when `y` names
#'   one of its columns. Default: `NULL`
#'   Samples with a missing value (`NA`) in a variable the call uses are left
#'   out, with a warning: see [mieco_missing].
#'
#' @param norm   How to normalize each sample before growing the trees:
#'   `'percent'` (relative abundances, the default), `'none'` (the values
#'   as given, for any numeric table), or one of [normalize()]'s other
#'   choices except `'chisq'` and the size-factor normalizations (`'css'`,
#'   `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`), which depend on the
#'   whole table. Trees
#'   don't change under monotone transforms of a feature, so only
#'   transforms across features (percent, clr, chord, ...) matter.
#'   Default: `'percent'`
#'
#' @param n_trees   The number of trees in each forest. Default: `500`
#'
#' @param max_features   How many features each split chooses among: a
#'   count, a fraction of the features (below 1), `'sqrt'`, `'log2'`, or
#'   `'all'`. `"auto"` uses scikit-learn's defaults (`'sqrt'` for
#'   classification, `'all'` for regression) and says which (see
#'   [mieco_conditions]); `NULL` is the same. A vector of these makes a
#'   grid (see Details). Default: `"auto"`
#'
#' @param min_samples_leaf   The fewest (distinct) samples a leaf may hold.
#'   A vector of values makes a grid (see Details). Default: `1`
#'
#' @param min_samples_split   The fewest (distinct) samples a node needs to
#'   be split; at least twice `min_samples_leaf` is used. Default: `2`
#'
#' @param max_depth   The deepest a tree may grow, or `NULL` for no limit.
#'   Default: `NULL`
#'
#' @param criterion   The impurity to split on: `'gini'` or `'entropy'` for
#'   classification; `'squared_error'` for regression. `"auto"` (the
#'   default) chooses by `y`, `'gini'` for classes and `'squared_error'`
#'   for numbers, and says which (see [mieco_conditions]); `NULL` is the
#'   same.
#'
#' @param class_weight   Weights for the classes (classification only):
#'   `NULL` (equal), `'balanced'` (\eqn{n / (k n_c)} for a class of
#'   \eqn{n_c} of the \eqn{n} training samples, \eqn{k} classes),
#'   `'balanced_subsample'` (the same, computed on each tree's bootstrap
#'   sample), or a named numeric vector of weights (classes not named get
#'   1). As in scikit-learn 1.9, weights other than
#'   `'balanced_subsample'` drive a weighted bootstrap (samples are drawn in
#'   proportion to their class weight). Default: `NULL`
#'
#' @param max_samples   The size of each tree's bootstrap sample: `NULL`
#'   (as many draws as training samples), a count, or a fraction (below 1)
#'   of the training samples (of their total class weight, with
#'   `class_weight`). Default: `NULL`
#'
#' @param importance   Which feature importances to compute: `'impurity'`
#'   (mean decrease in impurity, free), `'permutation'` (out-of-bag
#'   permutation importance), or `'both'`. Default: `'impurity'`
#'
#' @param n_folds   The number of cross-validation folds; `0` or `1` for
#'   none (out-of-bag estimates only). `"auto"` uses 5, or fewer where the
#'   data have fewer: as many as the smallest class of `y` has samples (for
#'   numbers, as there are samples), but at least 2. A message says which
#'   (see [mieco_conditions]); `NULL` is the same. Default: `"auto"`
#'
#' @param folds   A fold for each sample instead (any labels; each label is
#'   a fold), which overrides `n_folds` and `seed` for the folds. Matched to
#'   the samples like `y`. Default: `NULL`
#'
#' @param keep_forest   Keep the full-data forest in the result, for
#'   [predict()][predict.mieco()]. Default: `TRUE`
#'
#' @param seed   An integer seed for the bootstraps, the trees' feature
#'   draws, the folds and the permutations. The same `seed` gives the same
#'   forest for any `cpus`. Default: `0`
#'
#' @details
#'
#' ## The trees
#'
#' Each tree is grown on a bootstrap sample of the training samples
#' (drawn with replacement; the number of draws of each sample is its
#' weight), splitting each node at the threshold, over a random subset of
#' `max_features` features, that most reduces the weighted impurity: Gini
#' or entropy for classes, the squared error for numbers. Trees grow until
#' their leaves are pure or reach `min_samples_leaf`, `min_samples_split`
#' or `max_depth`. A tree predicts the (weighted) class fractions or mean
#' of the leaf a sample falls in, and the forest averages its trees: class
#' probabilities (soft voting, as scikit-learn), whose largest gives the
#' predicted class (the first class on ties), or the mean of the trees'
#' predictions.
#'
#' This is scikit-learn 1.9.1's `RandomForestClassifier` and
#' `RandomForestRegressor`, ported to C: given the same random draws, the
#' trees are identical (the tests check every node against scikit-learn's).
#' The draws themselves come from mieco's PCG generator, one stream per
#' tree, so a forest is the same on any number of threads, and differs
#' from scikit-learn's as a different seed would.
#'
#' ## Out of bag and cross-validated
#'
#' About a third of the samples are left out of each tree's bootstrap.
#' Predicting each sample from only the trees that never saw it gives
#' **out-of-bag** (OOB) predictions and accuracy (or \eqn{R^2}) for free.
#' **Cross-validation** grows a separate forest on each fold's training
#' samples and predicts its held-out samples (q2-sample-classifier's
#' `classify-samples-ncv` and `regress-samples-ncv`): with `n_folds` folds,
#' stratified by class for classification (as scikit-learn's
#' `StratifiedKFold`), or plain (`KFold`) for regression. Both are honest
#' estimates of how well the forest predicts new samples; cross-validation
#' also gives ROC and precision-recall curves, a confusion matrix and
#' fold-to-fold variation. A
#' full-data forest is also grown: it gives the OOB results, the reported
#' importances and [predict()][predict.mieco()].
#'
#' ## Choosing settings
#'
#' A vector of `max_features` or `min_samples_leaf` values makes a grid
#' (all their combinations). Within each training set (each fold's, and
#' the full data), a forest is grown for every grid point and the one with
#' the lowest out-of-bag error is kept (the first on ties). The held-out
#' samples never choose a setting, so the cross-validated estimates stay
#' honest. The `tuning` element lists every grid point's OOB error.
#'
#' ## Importance
#'
#' `'impurity'` importance (mean decrease in impurity, scikit-learn's
#' `feature_importances_`) is each feature's share of the trees' total
#' impurity decrease, averaged over trees and scaled to sum to 1. It is
#' biased toward features with many distinct values (Strobl et al. 2007).
#' `'permutation'` importance (Breiman 2001) permutes each feature among
#' each tree's out-of-bag samples and records how much the tree's
#' out-of-bag error (misclassification rate, or mean squared error) grows;
#' it is the mean over all trees (a tree that doesn't split on the feature
#' adds 0), with its standard deviation over trees. Importances measure
#' association with the prediction, not effects; correlated features share
#' it.
#'
#' Features should not be filtered by their association with `y` before
#' cross-validation: that leaks the held-out samples into the model and
#' inflates the estimates. Relative abundances are compositional, so a
#' feature's importance can reflect changes in others; see "Machine
#' learning" below on transforms (Yerke et al. 2024 found relative
#' abundances did best with random forests).
#'
#' ## Recipes
#'
#' * **q2-sample-classifier's settings:** `n_trees = 100`, `n_folds = 5`,
#'   `norm = 'none'` (q2 passes the table it's given).
#' * **randomForest's scaled permutation importance** (its default
#'   `importance(fit)`): `importance = 'permutation'`, then
#'   `permutation / (permutation_sd / sqrt(n_trees))`.
#' * **A microbiota maturity index** (Subramanian et al. 2014): a
#'   regression forest of age on healthy children's samples, then
#'   [predict()][predict.mieco()] for the others; their
#'   relative maturity is the predicted minus a spline of predicted age on
#'   age in the healthy children.
#'
#' @section Differences from scikit-learn, q2-sample-classifier, randomForest and ranger:
#'
#' * **Random draws:** PCG streams, not numpy's MT19937, so forests differ
#'   from scikit-learn's as with a different `random_state`. (A parity mode
#'   that reproduces scikit-learn's draws is used by the tests.)
#' * **Defaults:** 500 trees (randomForest's and ranger's; scikit-learn's
#'   and q2's 100), with scikit-learn's `max_features` (all features for
#'   regression, where randomForest uses a third) and leaf sizes (1 for
#'   regression, where randomForest and ranger use 5). Tables are relative
#'   abundances by default (`norm = 'percent'`).
#' * **Soft voting:** classes are predicted from the mean of the trees'
#'   class probabilities, as scikit-learn; randomForest counts votes.
#' * **Importances:** impurity importances sum to 1, as scikit-learn's;
#'   randomForest's `MeanDecreaseGini` and ranger's `'impurity'` are not
#'   scaled. Permutation importance is unscaled (randomForest's
#'   `scale = FALSE`, ranger's).
#' * **Never out of bag:** a sample that every bootstrap drew gets `NA` as
#'   its OOB prediction, with a warning, and is left out of the OOB scores;
#'   scikit-learn predicts 0 for it.
#' * **Folds:** as scikit-learn's `StratifiedKFold` (classification) and
#'   `KFold` (regression), shuffled by PCG instead of numpy. All features
#'   are kept in every fold (q2's DictVectorizer drops features absent from
#'   a fold's training samples).
#' * **Float32:** values are rounded to single precision before growing and
#'   predicting, as scikit-learn does; values that differ only beyond that
#'   (a relative 6e-8) are ties.
#' * **Not ported:** q2's recursive feature elimination (but
#'   [feature_volatility()] has it)
#'   (`optimize_feature_selection`) and randomized parameter search, and
#'   scikit-learn's `bootstrap = FALSE`, `max_leaf_nodes`,
#'   `min_impurity_decrease`, `min_weight_fraction_leaf`, `ccp_alpha`,
#'   `monotonic_cst` and missing values (`NA` in `counts` is an error).
#'
#' @section Predictions:
#' `predict(object, counts, type = 'class', margin = 1L, cpus = n_cpus())`
#' predicts the class (or class probabilities), or the value, of new
#' samples from the full-data forest of a result grown with `keep_forest =
#' TRUE` (see [predict.mieco()]):
#'
#' * `counts`: the new samples' feature table, of any type
#'   `random_forest()` takes.
#' * `type`: for classification, `'class'` (the predicted classes, a
#'   factor) or `'prob'` (a samples x classes matrix of probabilities).
#'   Ignored for regression, which returns numbers. Default: `'class'`.
#' * `margin`: as for `random_forest()`: `1` if samples are rows of
#'   `counts`, `2` if columns. Default: `1`.
#' * `cpus`: the number of CPU threads. Default: `n_cpus()`.
#'
#' It returns a factor of classes, a matrix of class probabilities, or a
#' numeric vector, named by sample. Features are matched by name. Features
#' of the forest missing from `counts` are taken as 0, with a warning
#' saying how many (count tables often lack rare features); features the
#' forest doesn't know are dropped. The table is then normalized as the
#' forest's was (same `norm` and `pseudocount`), over the forest's features
#' only.
#'
#' @return A list, a mieco result of kinds `random_forest` and `model` (see
#' [mieco] and [mieco_kinds]):
#'
#' \describe{
#'   \item{`importance`}{A data frame, one row per feature, sorted by the
#'     requested importance (largest first): `feature`, `impurity` (the
#'     full-data forest's), `impurity_cv_mean` and `impurity_cv_sd` (over
#'     the cross-validation folds' forests; q2 reports the mean), and, with
#'     `importance = 'permutation'` or `'both'`, `permutation` and
#'     `permutation_sd`.}
#'   \item{`predictions`}{A data frame, one row per sample: `sample`,
#'     `observed`, `predicted` (cross-validated: by the forest of the fold
#'     that held the sample out), `fold`, `oob_predicted`, and for
#'     classification one cross-validated probability per class
#'     (`prob_<class>`).}
#'   \item{`performance`}{A named numeric vector. Classification:
#'     `accuracy` (cross-validated), `accuracy_fold_mean`,
#'     `accuracy_fold_sd` (over folds, `sd` with divisor n, as q2),
#'     `balanced_accuracy`, `baseline_accuracy` (the largest class's
#'     share), `accuracy_ratio`, `auc` and `auprc` (two classes; the
#'     second class's) or `auc_macro`, `auc_micro`, `auprc_macro` and
#'     `auprc_micro`, and `oob_accuracy`. `auprc` is scikit-learn's
#'     `average_precision_score()`: see "Precision and recall". Regression: `mse`, `r_squared`,
#'     `mse_fold_mean`, `mse_fold_sd`, `slope`, `intercept` and `r` (of the
#'     predicted on the observed values, as q2), and `oob_r_squared`.
#'     Without cross-validation, only the OOB values are not `NA`.}
#'   \item{`confusion`}{Classification: the observed (rows) by predicted
#'     (columns) counts, cross-validated (out of bag without
#'     cross-validation).}
#'   \item{`roc`}{Classification: a data frame `class`, `fpr`, `tpr`,
#'     `threshold`: scikit-learn's `roc_curve()` of each class against the
#'     rest (only the second class with two classes), and for more than two
#'     classes q2's `'micro'` and `'macro'` averages; from the
#'     cross-validated probabilities (out of bag without
#'     cross-validation).}
#'   \item{`pr`}{Classification: a data frame `class`, `recall`,
#'     `precision`, `threshold`: scikit-learn's `precision_recall_curve()`
#'     of the same classes, from threshold `Inf` (recall 0, precision 1)
#'     down to the lowest probability, one row per distinct probability,
#'     and for more than two classes the `'micro'` average; from the same
#'     probabilities as `roc`. Its attribute `prevalence` is each curve's
#'     share of positives, a random classifier's precision.}
#'   \item{`tuning`}{With a grid: a data frame of `training_set` (`'full'`
#'     or `'fold <k>'`), `max_features`, `min_samples_leaf`, `oob_error`
#'     and `chosen`.}
#'   \item{`forest`}{With `keep_forest`: the full-data forest, for
#'     [predict()][predict.mieco()].}
#' }
#'
#' Attributes: `method` (`'random_forest'`), `type` (`'classification'` or
#' `'regression'`), `n_trees`, `max_features` and `min_samples_leaf` (of
#' the full-data forest: as chosen, with a grid), `criterion`,
#' `class_weight` and `n_folds`.
#'
#' `plot()` draws the importances ([plot_bar()]); [plot_roc()], [plot_pr()]
#' and [plot_heatmap()] of the confusion matrix (classification),
#' [plot_scatter()] of the predictions (regression) and [plot_curve()] of
#' the tuning (with a grid) are also available: see [random_forest_plots].
#'
#' @inheritSection mieco_split Splitting other analyses
#'
#' @references
#' `r mieco_refs('breiman2001', 'breiman1984', 'pedregosa2011', 'bokulich2018b', 'strobl2007', 'subramanian2014', 'yerke2024', 'fawcett2006', 'davis2006', 'saito2015', 'wirbel2021', 'keilwagen2014')`
#'
#' @seealso [predict.mieco()], [random_forest_plots], [plsda()], [lda()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Which body site? 20 samples from 4 sites, 5-fold cross-validation.
#'     counts <- ex_counts[rep(1:4, each = 5), ] + outer(1:20, 1:6) %% 7
#'     site   <- rep(rownames(ex_counts), each = 5)
#'     fit    <- random_forest(counts, site, n_trees = 50, cpus = 1)
#'     fit
#'
#'     # Predict new samples.
#'     predict(fit, ex_counts, cpus = 1)
#'     predict(fit, ex_counts, type = 'prob', cpus = 1)
random_forest <- function (
    counts, y, data = NULL, margin = 1L, norm = 'percent',
    pseudocount = 'auto', n_trees = 500L, max_features = 'auto',
    min_samples_leaf = 1L, min_samples_split = 2L, max_depth = NULL,
    criterion = 'auto', class_weight = NULL, max_samples = NULL,
    importance = 'impurity', n_folds = 'auto', folds = NULL,
    keep_forest = TRUE, seed = 0L, split = NULL,
    cpus = n_cpus() ) {
  native_fn('random_forest')
}


# predict() of a random_forest() result (see ?random_forest, "Predictions").
predict_mieco_random_forest <- function (
    object, counts, type = c('class', 'prob'), margin = 1L, cpus = n_cpus(), ... ) {
  native_predict()
}


print_mieco_random_forest <- function (x, n = 10L, ...) {

  type <- attr(x, 'type', exact = TRUE)
  cls  <- type == 'classification'
  pr   <- x$predictions
  perf <- x$performance
  nf   <- attr(x, 'n_folds', exact = TRUE)
  imp  <- x$importance
  fmt  <- function (v) if (is.na(v)) 'NA' else formatC(v, digits = 3, format = 'fg', flag = '#')

  cat(sprintf('# Random forest %s: %d samples x %d features\n',
              type, nrow(pr), nrow(imp)))
  cw <- attr(x, 'class_weight', exact = TRUE)
  cat(sprintf('# %d trees; max_features = %d, min_samples_leaf = %d, criterion = %s%s\n',
              attr(x, 'n_trees', exact = TRUE), attr(x, 'max_features', exact = TRUE),
              attr(x, 'min_samples_leaf', exact = TRUE), attr(x, 'criterion', exact = TRUE),
              if (is.null(cw)) '' else if (is.character(cw)) paste0(', class_weight = ', cw)
              else ', class weights given'))
  if (cls) cat(sprintf('# Classes: %s\n', paste(levels(pr$observed), collapse = ', ')))

  if (cls) {
    if (nf >= 2) {
      cat(sprintf('# %d-fold CV accuracy: %s (folds %s +/- %s; baseline %s, ratio %s)\n',
                  nf, fmt(perf[['accuracy']]), fmt(perf[['accuracy_fold_mean']]),
                  fmt(perf[['accuracy_fold_sd']]), fmt(perf[['baseline_accuracy']]),
                  fmt(perf[['accuracy_ratio']])))
      if ('auc' %in% names(perf))
        cat(sprintf('# CV AUC: %s; AUPRC: %s\n', fmt(perf[['auc']]), fmt(perf[['auprc']])))
      else
        cat(sprintf('# CV AUC: macro %s, micro %s; AUPRC: macro %s, micro %s\n',
                    fmt(perf[['auc_macro']]), fmt(perf[['auc_micro']]),
                    fmt(perf[['auprc_macro']]), fmt(perf[['auprc_micro']])))
    }
    cat(sprintf('# Out-of-bag accuracy: %s\n', fmt(perf[['oob_accuracy']])))
  }
  else {
    if (nf >= 2)
      cat(sprintf('# %d-fold CV R^2: %s, MSE: %s (folds %s +/- %s)\n',
                  nf, fmt(perf[['r_squared']]), fmt(perf[['mse']]),
                  fmt(perf[['mse_fold_mean']]), fmt(perf[['mse_fold_sd']])))
    cat(sprintf('# Out-of-bag R^2: %s\n', fmt(perf[['oob_r_squared']])))
  }

  k <- min(n, nrow(imp))
  if (k > 0) {
    col <- if ('permutation' %in% names(imp) && !identical(imp$permutation, imp$impurity) &&
               is.unsorted(-imp$impurity)) 'permutation' else 'impurity'
    cat(sprintf('# Top %d feature%s by %s importance:\n', k, if (k == 1) '' else 's', col))
    top <- imp[seq_len(k), c('feature', intersect(c('impurity', 'permutation'), names(imp))), drop = FALSE]
    for (j in seq_along(top)[-1]) top[[j]] <- signif(top[[j]], 3)
    print(top, row.names = FALSE)
  }
  invisible(x)
}


#' Plots of a Random Forest
#'
#' `plot()` of a [random_forest()] result draws [plot_bar()] of the
#' importances; the result lists the others it can draw: [plot_roc()],
#' [plot_pr()] and [plot_heatmap()] of the confusion matrix for classification,
#' [plot_scatter()] of the predictions for regression, and [plot_curve()]
#' of the tuning with a grid of settings. All are drawn from the result
#' alone:
#'
#' * [plot_bar()]: horizontal bars of the `n_features` most
#'   important features, largest at the top. With impurity importance, the
#'   full-data forest's values, with whiskers of the cross-validation
#'   folds' standard deviation; with permutation importance, the mean over
#'   trees, with whiskers of its standard error (SD / sqrt(trees)).
#' * [plot_roc()]: the ROC curve of each class against the rest (one curve
#'   for two classes), and for more classes the micro and macro averages,
#'   with AUCs in the legend, as q2-sample-classifier draws them.
#'   Cross-validated (out of bag without cross-validation).
#' * [plot_pr()]: the precision-recall curve of each class against the
#'   rest (one curve for two classes), and for more classes the micro
#'   average, as steps (the average precision is the area under them),
#'   with average precisions in the legend and each class's prevalence (a
#'   random classifier's precision) dashed. From the same predictions as
#'   [plot_roc()].
#' * [plot_heatmap()]: a heatmap of the confusion matrix, each observed
#'   class's row as proportions (shading) and counts (written).
#' * [plot_scatter()]: cross-validated (or out-of-bag) predictions
#'   against the observed values, with the 1:1 line.
#' * [plot_curve()]: each grid point's out-of-bag error, one line per
#'   training set.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `n_features`: for [plot_bar()], how many features to show.
#'   Default: `20`.
#' * `importance`: for [plot_bar()], `'impurity'` or
#'   `'permutation'`; `NULL` for the one the result was sorted by. Default:
#'   `NULL`.
#' * `col`: for [plot_heatmap()], the scale of the confusion matrix's
#'   shares: a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours. Default: white to red.
#' * `...`: passed on to the base plotting function (e.g. `main`, `xlab`,
#'   `col`).
#'
#' @return `x`, invisibly.
#'
#' @seealso [random_forest()], [mieco_plots]
#'
#' @name random_forest_plots
#' @examples
#'     counts <- ex_counts[rep(1:4, each = 5), ] + outer(1:20, 1:6) %% 7
#'     site   <- rep(rownames(ex_counts), each = 5)
#'     fit    <- random_forest(counts, site, n_trees = 50, cpus = 1)
#'     plot(fit)
#'     plot(fit, 'roc')
#'     plot_pr(fit)
#'     plot_heatmap(fit)
NULL


plot_mieco_random_forest <- function (
    x, type = c('bar', 'roc', 'pr', 'heatmap', 'scatter', 'curve'),
    n_features = 20, importance = NULL, col = NULL, ... ) {

  type <- match.arg(type)
  args <- list(...)
  cls  <- attr(x, 'type', exact = TRUE) == 'classification'
  cv   <- attr(x, 'n_folds', exact = TRUE) >= 2
  how  <- if (cv) 'cross-validated' else 'out of bag'

  if (type == 'heatmap' && !cls)
    stop_input('plot_heatmap() is for classification forests.', arg = 'type')

  if (type == 'bar') rf_plot_importance(x, n_features, importance, args)
  else               rf_plot_confusion(x, how, args, col)
  invisible(x)
}


rf_plot_importance <- function (x, n_features, importance, args) {

  n   <- plot_count(n_features, 'n_features')
  if (n < 1) stop_input('`n_features` must be at least 1.', arg = 'n_features')
  imp <- x$importance
  has_perm <- 'permutation' %in% names(imp)
  if (is.null(importance))
    importance <- if (has_perm && !is.unsorted(-imp$permutation)) 'permutation' else 'impurity'
  importance <- match.arg(importance, c('impurity', 'permutation'))
  if (importance == 'permutation' && !has_perm)
    stop_input("The forest has no permutation importances: grow it with `importance = 'permutation'`.")

  if (importance == 'impurity') {
    val <- imp$impurity
    err <- imp$impurity_cv_sd
    lab <- 'Mean decrease in impurity'
    cap <- 'Whiskers: SD over CV folds'
  }
  else {
    val <- imp$permutation
    err <- imp$permutation_sd / sqrt(attr(x, 'n_trees', exact = TRUE))
    lab <- 'Out-of-bag permutation importance'
    cap <- 'Whiskers: SE over trees'
  }
  rows <- utils::head(order(-val, seq_along(val)), n)
  rows <- rev(rows)                 # bottom to top
  kk   <- length(rows)
  v    <- val[rows]
  e    <- err[rows]
  e[!is.finite(e)] <- 0

  opar <- graphics::par('mai')
  on.exit(graphics::par(mai = opar))
  linch <- max(graphics::strwidth(imp$feature[rows], 'inch', cex = 0.8), 0, na.rm = TRUE)
  mai   <- graphics::par('mai')
  mai[2L] <- max(mai[2L], linch + 0.3)
  graphics::par(mai = mai)

  lo <- min(0, v - e, na.rm = TRUE)
  hi <- max(0, v + e, na.rm = TRUE)
  if (!(hi > lo)) hi <- lo + 1
  y  <- seq_len(kk)

  plot_do(
    graphics::plot.default, c(list(0, 0), args),
    list(
      type = 'n', yaxt = 'n', xlim = c(lo, hi), ylim = c(0.5, max(kk, 1) + 0.5),
      main = 'Random Forest Feature Importance', xlab = lab, ylab = '',
      caption = cap ))
  col <- plot_arg(args, 'col', PLOT_HIGHLIGHT)
  graphics::rect(0, y - 0.35, v, y + 0.35, col = col, border = NA)
  ok <- e > 0
  if (any(ok)) graphics::segments(v[ok] - e[ok], y[ok], v[ok] + e[ok], y[ok], col = PLOT_MUTED)
  plot_axis(2, at = y, labels = imp$feature[rows], tick = FALSE, las = 1, cex.axis = 0.8)
  graphics::abline(v = 0, col = PLOT_MUTED)
}


rf_plot_confusion <- function (x, how, args, col = NULL) {
  cm   <- x$confusion
  k    <- nrow(cm)
  rs   <- rowSums(cm)
  prop <- cm / ifelse(rs == 0, 1, rs)
  perf <- x$performance
  acc  <- if (how == 'cross-validated') perf[['accuracy']] else perf[['oob_accuracy']]
  sub  <- sprintf('Accuracy %s; baseline %s; ratio %s', plot_num(acc),
    plot_num(perf[['baseline_accuracy']]), plot_num(acc / perf[['baseline_accuracy']]))

  # White to red by default; a gradient (list_gradients()) as `col`.
  pal <- if (is.null(col)) grDevices::colorRampPalette(c('white', PLOT_HIGHLIGHT))(101)
         else scale_colors(col, 101L)
  # image() draws column 1 at the left and row 1 at the bottom: observed
  # classes from the top.
  z <- t(prop[rev(seq_len(k)), , drop = FALSE])
  # The classes on both axes: the margins are sized to them (plot_frame()),
  # and the axis titles go beyond them, so no name is cut off or covered.
  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  plot_do(
    graphics::image, c(list(x = seq_len(k), y = seq_len(k), z = z), args),
    list(
      col = pal, zlim = c(0, 1), xlim = c(0.5, k + 0.5), ylim = c(0.5, k + 0.5),
      main = 'Random Forest Confusion Matrix', xlab = 'Predicted', ylab = 'Observed',
      sub = sub, caption = plot_capitalise(paste(how, 'predictions')) ),
    xcat = list(at = seq_len(k), labels = colnames(cm), cex = 0.8, tick = FALSE),
    ycat = list(at = seq_len(k), labels = rev(rownames(cm)), cex = 0.8, tick = FALSE),
    frame = TRUE )
  graphics::box()
  cz <- t(cm[rev(seq_len(k)), , drop = FALSE])
  graphics::text(rep(seq_len(k), k), rep(seq_len(k), each = k), labels = as.vector(cz),
                 col = ifelse(as.vector(z) > 0.6, 'white', 'black'),
                 cex = plot_cell_cex(as.character(cz), k, k, 0.9))
}
