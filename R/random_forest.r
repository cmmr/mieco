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
  mieco_begin('random_forest')
  if (!is.null(split)) return (split_run(environment()))

  if (missing(y)) y <- NULL
  rf_run(environment())
}


# The same, with the internals the tests need:
#   numpy_random_state   NULL, or an integer: draw as scikit-learn does with
#                        that random_state (numpy's MT19937 and our_rand_r())
#                        instead of PCG. Every training set uses the same
#                        random_state, as q2-sample-classifier's refits do.
#   sparse               NULL (sparse for sparse tables, unless norm is clr
#                        or log), TRUE or FALSE.
# Returns the result with `forests`: each training set's chosen forest (the
# full data's first), with its inbag counts and node impurities.
random_forest_details <- function (
    counts, y, data = NULL, margin = 1L, norm = 'percent',
    pseudocount = 'auto', n_trees = 500L, max_features = 'auto',
    min_samples_leaf = 1L, min_samples_split = 2L, max_depth = NULL,
    criterion = 'auto', class_weight = NULL, max_samples = NULL,
    importance = 'impurity', n_folds = 'auto', folds = NULL,
    keep_forest = TRUE, seed = 0L, cpus = n_cpus(),
    numpy_random_state = NULL, sparse = NULL ) {

  if (missing(y)) y <- NULL
  rf_run(environment(), numpy_random_state = numpy_random_state,
         sparse = sparse, details = TRUE)
}



# train: NULL, or the 1-based positions of the samples to train on, in that
# order (feature_volatility()'s split); the others' predictions by the
# full-data forest are then returned as `holdout`, list(index, value).
# rfe: NULL, or list(step, n_folds): first select features by scikit-learn's
# RFECV (rf_rfe()), then grow every forest on those features only; the
# selection is returned as `rfe`.
rf_run <- function (env, numpy_random_state = NULL, sparse = NULL, details = FALSE,
                    train = NULL, rfe = NULL) {

  na_rule(env, 'counts', c('y', 'folds'))
  with(env, {
    validate_counts()
    validate_norm()
    validate_pseudocount()
    validate_margin()
    validate_cpus()
    validate_seed()
  })
  if (identical(env$norm, NORM_CHISQ))
    stop_input("`norm = 'chisq'` scales by the whole table's feature totals, so new ",
         "samples could not be scaled as the training ones; choose another `norm`.", arg = 'norm')
  if (env$norm >= NORM_CSS)
    stop_input("`norm = '", NORM_NAMES[[env$norm + 1L]], "'` computes each sample's size ",
         "factor from the whole table, so new samples could not be scaled as the ",
         "training ones; choose another `norm`.", arg = 'norm')
  counts <- env$counts; margin <- env$margin; norm <- env$norm
  pseudocount <- env$pseudocount; cpus <- env$cpus; seed <- env$seed

  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  remove('vals')

  pkg <- get_matrix_package(counts)
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n <- as.integer(dims[[1]])
  p <- as.integer(dims[[2]])
  if (n < 2) stop_input('`counts` must have at least two samples.', arg = 'counts')
  if (p < 1) stop_input('`counts` must have at least one feature.', arg = 'counts') # nocov (validate_counts() requires a column)
  feats <- if (is.null(dn[[2]])) sprintf('F%d', seq_len(p)) else dn[[2]]
  sams  <- dn[[1]]


  # y and folds, matched to the samples.
  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(sams, n, rn, nrow(data), ref = '`counts`')
  }
  if (is.null(env$y))
    stop_input('`y` is required: one value per sample, or a column name of `data`.', arg = 'y')
  yv <- per_sample(env$y, 'y', data, idx, sams, n, ref = '`counts`')
  fv <- per_sample(env$folds, 'folds', data, idx, sams, n, ref = '`counts`')

  # The training samples: those with a `y`, or (feature_volatility()) the
  # given ones, in the given order.
  if (is.null(train)) {
    keep <- !is.na(yv)
    if (!all(keep)) {
      warning(sprintf(  # nocov start: na_rule() has left out the samples whose `y` is NA
        'Left out %d sample%s whose `y` is NA.', sum(!keep), if (sum(!keep) == 1) '' else 's'),
        call. = FALSE )
      if (sum(keep) < 2) stop_input('Fewer than two samples have a `y`.')  # nocov end
    }
    keep <- which(keep)
  }
  else {
    keep <- as.integer(train)
  }
  rows <- keep - 1L
  yv   <- yv[keep]
  if (!is.null(fv)) fv <- fv[keep]
  sam_out <- if (is.null(sams)) as.character(keep) else sams[keep]
  nk <- length(rows)

  if (is.factor(yv) || is.character(yv) || is.logical(yv)) {
    type <- 'classification'
    if (is.factor(yv)) {
      if (anyNA(levels(yv))) yv <- sorted_factor(as.character(yv))
      unused <- setdiff(levels(yv), unique(as.character(yv)))
      if (length(unused))
        warning('Dropped unused `y` level', if (length(unused) > 1) 's', ': ',
                name_list(unused), '.', call. = FALSE)
      yv <- droplevels(yv)
    }
    else if (is.logical(yv)) yv <- factor(yv, levels = c(FALSE, TRUE))[, drop = TRUE]
    else yv <- factor(yv, levels = sort(unique(yv), method = 'radix'))
    classes <- levels(yv)
    k <- length(classes)
    if (k < 2) stop_input('`y` must have at least two classes.', arg = 'y')
    ycode <- as.double(as.integer(yv) - 1L)
  }
  else if (is.numeric(yv)) {
    type <- 'regression'
    if (!all(is.finite(yv))) stop_input('`y` must be finite.', arg = 'y')
    classes <- NULL
    k <- 0L
    ycode <- as.double(yv)
  }
  else {
    stop_input('`y` must be a factor, character, logical or numeric vector.', arg = 'y')
  }
  cls <- type == 'classification'


  # Settings.
  set <- rf_settings(env, p, cls, classes)
  imp_type <- match.arg(env$importance, c('impurity', 'permutation', 'both'))
  keep_forest <- env$keep_forest
  if (!is.logical(keep_forest) || length(keep_forest) != 1 || is.na(keep_forest))
    stop_input('`keep_forest` must be TRUE or FALSE.', arg = 'keep_forest')


  # The folds.
  if (!is.null(fv)) {
    if (anyNA(fv)) stop_input('`folds` must not contain NAs.', arg = 'folds', class = 'mieco_na_error')  # nocov: na_rule() has left out samples with NA in `folds`
    ff <- if (is.factor(fv)) fv else factor(fv, levels = sort(unique(fv), method = 'radix'))
    if (any(tabulate(as.integer(ff), nlevels(ff)) == 0))
      stop_input('Every fold in `folds` must have samples.', arg = 'folds')
    fold <- as.integer(ff)
    n_folds <- nlevels(ff)
    if (n_folds < 2) stop_input('`folds` must have at least two folds.', arg = 'folds')
  }
  else if (is_auto(env$n_folds)) {
    n_folds <- default_folds(5L, yv, cls)
    fold    <- rf_folds(yv, cls, n_folds, seed)
  }
  else {
    n_folds <- env$n_folds
    if (!is.numeric(n_folds) || length(n_folds) != 1 || is.na(n_folds) ||
        n_folds < 0 || n_folds != floor(n_folds))
      stop_input('`n_folds` must be a whole number, at least 0.', arg = 'n_folds')
    n_folds <- as.integer(min(n_folds, .Machine$integer.max))
    if (n_folds == 1L) n_folds <- 0L
    if (n_folds > nk)
      stop_input(sprintf('`n_folds` (%d) must be at most the number of samples (%d).', n_folds, nk), arg = 'n_folds')
    fold <- if (n_folds >= 2) rf_folds(yv, cls, n_folds, seed) else NULL
  }
  if (!is.null(fold)) for (f in seq_len(n_folds)) {
    tr <- fold != f
    if (cls && length(unique(yv[tr])) < 2)
      stop_input(sprintf('The training samples of fold %d have only one class.', f), arg = 'n_folds')
    if (sum(tr) < 2)
      stop_input(sprintf('Fold %d leaves fewer than two training samples.', f), arg = 'n_folds') # nocov
  }


  # The normalized table: dense samples x features, or CSC.
  nm_norm <- names(which(c(none = NORM_NONE, percent = NORM_PERCENT, chord = NORM_CHORD,
    hellinger = NORM_HELLINGER, binary = NORM_BINARY, clr = NORM_CLR, rclr = NORM_RCLR,
    log = NORM_LOG) == norm))
  clr <- identical(norm, NORM_CLR) || identical(norm, NORM_LOG)
  use_sparse <- if (is.null(sparse)) !clr && pkg != 'base' && !inherits(counts, 'dgeMatrix')
                else isTRUE(sparse)
  if (clr && use_sparse) use_sparse <- FALSE
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  x <- rf_table(counts, margin, norm, pseudocount, use_sparse, n, p, cpus)


  # numpy mode's tree seeds.
  np_seeds <- NULL
  if (!is.null(numpy_random_state))
    np_seeds <- as.integer(.Call(C_rf_rng_test, 3L, as.double(numpy_random_state), 0, set$n_trees))


  # Recursive feature elimination: the forests then use features `sel` only.
  sel <- NULL
  rfe_res <- NULL
  if (!is.null(rfe)) {
    if (cls) stop_input('Recursive feature elimination is for regression only.', arg = 'rfe') # nocov
    if (nrow(set$grid) > 1)
      stop_input('With recursive feature elimination, `max_features` and `min_samples_leaf` ',
           'must be single values.', arg = 'rfe')
    rfe_res <- rf_rfe(x, rows, ycode, env, seed, np_seeds, cpus, rfe$step, rfe$n_folds)
    sel <- rfe_res$support
    if (length(sel) < p) set <- rf_settings(env, length(sel), cls, classes)
    else sel <- NULL
  }


  # Grow the forests: the full data (set 0), then each fold's training set.
  grid  <- set$grid
  sets  <- c(list(rows), if (n_folds >= 2) lapply(seq_len(n_folds), function (f) rows[fold != f]))
  pos   <- c(list(seq_len(nk)), if (n_folds >= 2) lapply(seq_len(n_folds), function (f) which(fold != f)))
  tuning  <- NULL
  forests <- vector('list', length(sets))
  chosen  <- integer(length(sets))

  for (s in seq_along(sets)) {
    best <- NULL; best_err <- Inf
    for (g in seq_len(nrow(grid))) {
      fr  <- rf_grow(x, sets[[s]], ycode[pos[[s]]], k, set, grid[g, ], seed,
                     (s - 1) * 2^32, np_seeds, cpus, classes, sel = sel, p = p)
      err <- NA_real_
      if (nrow(grid) > 1 || s == 1) {
        oob <- rf_oob(fr, x, sets[[s]], ycode[pos[[s]]], k, cpus)
        fr$oob <- oob
        err <- oob$error
        if (nrow(grid) > 1)
          tuning <- rbind(tuning, data.frame(
            training_set = if (s == 1) 'full' else paste('fold', s - 1),
            max_features = grid$max_features[[g]], min_samples_leaf = grid$min_samples_leaf[[g]],
            oob_error = err, chosen = FALSE, stringsAsFactors = FALSE ))
      }
      if (is.null(best) || (!is.na(err) && err < best_err)) {
        best <- fr; best_err <- if (is.na(err)) Inf else err; chosen[[s]] <- g
      }
    }
    forests[[s]] <- best
  }
  if (!is.null(tuning))
    tuning$chosen <- unlist(lapply(seq_along(sets), function (s) seq_len(nrow(grid)) == chosen[[s]]))

  full <- forests[[1]]
  oob  <- full$oob
  if (any(oob$n_trees == 0))
    warning(sprintf(
      '%d sample%s never out of bag: %s OOB prediction%s NA. Use more trees.',
      sum(oob$n_trees == 0), if (sum(oob$n_trees == 0) == 1) ' was' else 's were',
      if (sum(oob$n_trees == 0) == 1) 'its' else 'their', if (sum(oob$n_trees == 0) == 1) ' is' else 's are'),
      call. = FALSE )


  # Cross-validated predictions and fold importances.
  kk   <- max(k, 1L)
  cvv  <- matrix(NA_real_, kk, nk)
  imp_cv <- NULL
  if (n_folds >= 2) {
    imp_cv <- matrix(NA_real_, p, n_folds)
    for (f in seq_len(n_folds)) {
      te <- which(fold == f)
      pr <- .Call(C_rf_predict, forests[[f + 1]]$forest, x, rows[te], FALSE, cpus)
      cvv[, te] <- pr$value
      imp_cv[, f] <- rf_importance(forests[[f + 1]], p)
    }
  }


  # Importances.
  imp_full <- rf_importance(full, p)
  imp <- data.frame(
    feature          = feats,
    impurity         = imp_full,
    impurity_cv_mean = if (is.null(imp_cv)) NA_real_ else core_row_means(imp_cv),
    impurity_cv_sd   = if (is.null(imp_cv)) NA_real_ else
                         sqrt(core_row_means((imp_cv - core_row_means(imp_cv))^2)),
    stringsAsFactors = FALSE )
  if (imp_type != 'impurity') {
    pm <- .Call(C_rf_permutation, full$forest, x, rows, ycode, k, seed, cpus)
    imp$permutation    <- pm$mean
    imp$permutation_sd <- pm$sd
  }
  ord <- order(-(if (imp_type == 'impurity') imp$impurity else imp$permutation), seq_len(p))
  imp <- imp[ord, , drop = FALSE]
  rownames(imp) <- NULL


  # Predictions and performance.
  res <- rf_summaries(cls, classes, yv, ycode, cvv, fold, n_folds, oob, sam_out)

  res <- c(list(importance = imp), res)
  if (!is.null(tuning)) res$tuning <- tuning
  if (keep_forest) {
    fo <- full$forest
    fo[c('impurity', 'n_node_samples', 'weighted_n_node_samples', 'inbag')] <- list(NULL)
    res$forest <- list(
      trees = fo, classes = classes, features = feats, norm = nm_norm,
      pseudocount = pseudocount, type = type )
  }
  if (!is.null(train)) {
    te <- setdiff(seq_len(n), keep)
    res$holdout <- list(
      index = te,
      value = if (length(te)) as.vector(.Call(C_rf_predict, full$forest, x, te - 1L, FALSE, cpus)$value)
              else numeric(0) )
  }
  if (!is.null(rfe_res)) {
    rfe_res$support <- NULL
    res$rfe <- rfe_res
  }
  if (details) {
    res$forests <- lapply(forests, function (fr) fr$forest)
    res$folds   <- fold
    res$oob_value <- oob$value
  }

  # The plots this forest can draw.
  plots <- c(
    'bar', if (cls) c('roc', 'pr', 'heatmap') else 'scatter',
    if (!is.null(tuning)) 'curve' )

  g1 <- grid[chosen[[1]], ]
  structure(
    res,
    class            = 'mieco',
    .mieco           = mieco_stamp(c('random_forest', 'model'), plots = plots, norm = norm_arg_id(nm_norm)),
    method           = 'random_forest',
    type             = type,
    n_trees          = set$n_trees,
    max_features     = g1$max_features,
    min_samples_leaf = g1$min_samples_leaf,
    criterion        = set$criterion,
    class_weight     = set$class_weight_label,
    n_folds          = n_folds )
}



# Checks and resolves the forest's settings. Returns list(n_trees, grid
# (data frame of max_features and min_samples_leaf counts), max_features
# (the values as given, per grid row), min_samples_split, max_depth (NA:
# none), criterion, crit_code, class_weight, class_weight_label,
# balanced_sub, max_samples).
rf_settings <- function (env, p, cls, classes) {

  whole <- function (v, arg, lo) {
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < lo || v != floor(v) || !is.finite(v))
      stop_input('`', arg, '` must be a whole number, at least ', lo, '.', arg = arg)
    as.integer(min(v, .Machine$integer.max))
  }

  n_trees <- whole(env$n_trees, 'n_trees', 1)
  min_samples_split <- whole(env$min_samples_split, 'min_samples_split', 2)
  max_depth <- if (is.null(env$max_depth)) NA_integer_ else whole(env$max_depth, 'max_depth', 1)

  # max_features: counts, fractions, or keywords.
  mf <- env$max_features
  if (is_auto(mf)) {
    mf <- if (cls) 'sqrt' else 'all'
    say_auto('max_features', mf, auto_line('max_features', mf, if (cls) 'classification' else 'regression'))
  }
  if (!(is.character(mf) || is.numeric(mf)) || length(mf) == 0 || anyNA(mf))
    stop_input("`max_features` must be counts, fractions, 'sqrt', 'log2' or 'all'.", arg = 'max_features')
  mf_count <- vapply(as.list(mf), function (v) {
    if (is.character(v)) {
      if (v %in% c('sqrt', 'log2', 'all'))
        return (switch(v,
          sqrt = max(1L, as.integer(floor(sqrt(p)))),
          log2 = max(1L, as.integer(floor(log2(p)))),
          all  = p ))
      v <- suppressWarnings(as.numeric(v))
      if (is.na(v))
        stop_input("`max_features` must be counts, fractions, 'sqrt', 'log2' or 'all'.", arg = 'max_features')
    }
    if (!is.finite(v) || v <= 0)
      stop_input('`max_features` must be positive.', arg = 'max_features')
    if (v < 1) return (max(1L, as.integer(floor(v * p))))
    if (v != floor(v))
      stop_input('`max_features` must be a whole number (a count), or a fraction below 1.', arg = 'max_features')
    if (v > p)
      stop_input(sprintf('`max_features` (%d) must be at most the number of features (%d).', as.integer(min(v, .Machine$integer.max)), p), arg = 'max_features')
    as.integer(v)
  }, 1L)

  msl <- env$min_samples_leaf
  if (!is.numeric(msl) || length(msl) == 0 || anyNA(msl) || any(msl < 1) ||
      any(msl != floor(msl)) || any(!is.finite(msl)))
    stop_input('`min_samples_leaf` must be whole numbers, at least 1.', arg = 'min_samples_leaf')
  msl <- as.integer(pmin(msl, .Machine$integer.max))

  grid <- expand.grid(
    max_features = unique(mf_count), min_samples_leaf = unique(msl),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE )

  # criterion
  crit <- env$criterion
  if (is_auto(crit)) {
    crit <- if (cls) 'gini' else 'squared_error'
    say_auto('criterion', crit, auto_line('criterion', crit, if (cls) 'classification' else 'regression'))
  }
  if (!is.character(crit) || length(crit) != 1 || is.na(crit))
    stop_input('`criterion` must be one string.', arg = 'criterion')
  if (cls) {
    if (!crit %in% c('gini', 'entropy'))
      stop_input("`criterion` must be 'gini' or 'entropy' for classification.", arg = 'criterion')
  }
  else {
    if (crit == 'mse') crit <- 'squared_error'
    if (crit != 'squared_error')
      stop_input("`criterion` must be 'squared_error' for regression.", arg = 'criterion')
  }
  crit_code <- switch(crit, gini = 0L, entropy = 1L, squared_error = 2L)

  # class_weight
  cw <- env$class_weight
  cw_label <- NULL
  balanced_sub <- FALSE
  if (!is.null(cw)) {
    if (!cls) stop_input('`class_weight` is for classification only.', arg = 'class_weight')
    if (is.character(cw) && length(cw) == 1 && cw %in% c('balanced', 'balanced_subsample')) {
      cw_label <- cw
      balanced_sub <- cw == 'balanced_subsample'
    }
    else if (is.numeric(cw) && !is.null(names(cw)) && length(cw) > 0 &&
             all(is.finite(cw)) && all(cw > 0)) {
      bad <- setdiff(names(cw), classes)
      if (length(bad))
        stop_input('`class_weight` names classes that `y` lacks: ', name_list(bad), '.', arg = 'class_weight')
      cw_label <- cw
    }
    else stop_input("`class_weight` must be 'balanced', 'balanced_subsample', ",
              'or a named vector of positive weights.', arg = 'class_weight')
  }

  # max_samples
  ms <- env$max_samples
  if (!is.null(ms)) {
    if (!is.numeric(ms) || length(ms) != 1 || is.na(ms) || ms > .Machine$integer.max || ms <= 0 ||
        (ms >= 1 && ms != floor(ms)))
      stop_input('`max_samples` must be a count, or a fraction below 1.', arg = 'max_samples')
    ms <- if (ms >= 1) c(1, ms) else c(2, ms)
  }

  list(
    n_trees = n_trees, grid = grid, min_samples_split = min_samples_split,
    max_depth = max_depth, criterion = crit, crit_code = crit_code,
    class_weight = cw, class_weight_label = cw_label, balanced_sub = balanced_sub,
    max_samples = ms )
}



# The normalized table, as C_rf_grow() reads it: a dense samples x
# features double matrix, or list(i (0-based rows), p (column pointers),
# x, n) for a CSC table.
rf_table <- function (counts, margin, norm, pseudocount, sparse, n, p, cpus) {

  if (!sparse) {
    x <- .Call(C_normalize, counts, margin, norm, as.double(pseudocount), TRUE, cpus)
    if (margin == 2L) x <- t(x)
    storage.mode(x) <- 'double'
    dimnames(x) <- NULL
    if (!all(is.finite(x)))
      stop_mieco('The normalized `counts` contain NA, NaN, or infinite values.') # nocov
    return (x)
  }

  tr <- .Call(C_normalize, counts, margin, norm, as.double(pseudocount), FALSE, cpus)
  if (margin == 2L) {
    o <- order(tr$i, tr$j, method = 'radix')
    ri <- tr$j[o]; rj <- tr$i[o]; rx <- tr$x[o]
  }
  else { ri <- tr$i; rj <- tr$j; rx <- tr$x }
  if (!all(is.finite(rx)))
    stop_mieco('The normalized `counts` contain NA, NaN, or infinite values.') # nocov
  list(i = as.integer(ri), p = c(0L, cumsum(tabulate(rj + 1L, nbins = p))),
       x = as.double(rx), n = as.integer(n))
}



#------------------------------------------------------------------------------
# The number of cross-validation folds for `n_folds = "auto"`: `usual` (5 for
# random_forest(), 10 for coda_lasso()), or fewer where the data can't
# support it: no more than the samples, nor, for folds stratified by class,
# than the smallest class has, so that each fold holds every class; but
# never fewer than 2. Said with say_auto().
#
#   usual  The number of folds when the data allow it.
#   y      The outcome of the samples to fit, without NAs.
#   cls    Whether the folds are stratified by the classes of `y`.
#   what   What a class is called, for the message.
#------------------------------------------------------------------------------
default_folds <- function (usual, y, cls, what = 'class') {

  n   <- length(y)
  k   <- min(usual, n)
  why <- if (n < usual) sprintf('there are %d samples', n)

  if (cls) {
    small <- min(table(as.character(y)))
    if (small < k) {
      k   <- small
      why <- sprintf('the smallest %s has %d sample%s', what, small, if (small == 1) '' else 's')
    }
  }

  k <- as.integer(max(k, 2L))
  say_auto('n_folds', k, auto_line('n_folds', k, why))
}


# StratifiedKFold (classification) or KFold (regression), shuffled with
# PCG streams 2^62 + class (or 2^62). Returns each sample's fold, 1-based.
rf_folds <- function (yv, cls, n_folds, seed) {

  n <- length(yv)
  if (!cls) {
    idx  <- .Call(C_rf_shuffle, seq_len(n), seed, 2^62)
    size <- rep(n %/% n_folds, n_folds)
    size[seq_len(n %% n_folds)] <- size[seq_len(n %% n_folds)] + 1L
    fold <- integer(n)
    fold[idx] <- rep(seq_len(n_folds), size)
    return (fold)
  }

  # Classes encoded in order of first appearance.
  enc <- match(as.character(yv), unique(as.character(yv)))
  kc  <- max(enc)
  cnt <- tabulate(enc, kc)
  if (all(n_folds > cnt))
    stop_input(sprintf('`n_folds` (%d) is larger than every class.', n_folds), arg = 'n_folds')
  if (n_folds > min(cnt))
    warning(sprintf(
      'The smallest class in `y` has only %d sample%s, fewer than `n_folds` (%d).',
      min(cnt), if (min(cnt) == 1) '' else 's', n_folds), call. = FALSE)
  y_order <- sort(enc)
  alloc <- t(vapply(seq_len(n_folds), function (i)
    tabulate(y_order[seq(i, n, by = n_folds)], kc), integer(kc)))
  if (kc == 1) alloc <- matrix(alloc, ncol = 1) # nocov
  fold <- integer(n)
  for (c in seq_len(kc)) {
    ff <- rep(seq_len(n_folds), alloc[, c])
    ff <- .Call(C_rf_shuffle, ff, seed, 2^62 + c - 1)
    fold[enc == c] <- ff
  }
  fold
}



# Grows one forest. Returns list(forest, rows).
rf_grow <- function (x, rows, y, k, set, g, seed, stream_base, np_seeds, cpus, classes,
                     sel = NULL, p = NULL) {

  # On features `sel` (1-based) of the p only: grow on those columns, then
  # renumber the trees' features to the table's, so that predictions read
  # the full table; the impurity importances are the subset forest's
  # (normalized over its features, as scikit-learn's), zero elsewhere.
  if (!is.null(sel)) {
    fr <- rf_grow(rf_cols(x, sel), rows, y, k, set, g, seed, stream_base, np_seeds, cpus, classes)
    fr$imp <- numeric(p)
    fr$imp[sel] <- .Call(C_rf_importance, fr$forest, length(sel))
    f  <- fr$forest$feature
    nl <- f >= 0L
    f[nl] <- as.integer(sel[f[nl] + 1L] - 1L)
    fr$forest$feature <- f
    return (fr)
  }

  cw <- NULL
  if (!is.null(set$class_weight) && !set$balanced_sub) {
    if (is.character(set$class_weight)) {
      # 'balanced': n / (k * n_c) over the classes present.
      cnt <- tabulate(as.integer(y) + 1L, k)
      kp  <- sum(cnt > 0)
      w   <- length(y) / (kp * cnt)
      cw  <- w[as.integer(y) + 1L]
    }
    else {
      w <- rep(1, k)
      w[match(names(set$class_weight), classes)] <- set$class_weight
      cw <- w[as.integer(y) + 1L]
    }
  }

  params <- c(
    set$n_trees, g$max_features, g$min_samples_leaf, set$min_samples_split,
    set$max_depth, set$crit_code, as.integer(set$balanced_sub) )

  forest <- .Call(
    C_rf_grow, x, as.integer(rows), as.double(y), as.integer(k),
    as.integer(params), if (is.null(set$max_samples)) NULL else as.double(set$max_samples),
    if (is.null(cw)) NULL else as.double(cw), seed, as.double(stream_base),
    np_seeds, cpus )

  list(forest = forest, rows = rows)
}



# Out-of-bag predictions of a forest's training rows. Returns list(value (k
# x n), n_trees, pred (class code or value; NA where never OOB), error
# (misclassification rate or MSE over the rows with OOB predictions),
# score (accuracy or R^2)).
# A grown forest's impurity importances over the p features.
rf_importance <- function (fr, p) {
  if (is.null(fr$imp)) .Call(C_rf_importance, fr$forest, p) else fr$imp
}


# Columns `j` (1-based, increasing) of a table as rf_table() gives it.
rf_cols <- function (x, j) {
  if (is.matrix(x)) return (x[, j, drop = FALSE])
  from <- x$p[j]
  len  <- x$p[j + 1L] - from
  idx  <- rep(from, len) + sequence(len)
  list(i = x$i[idx], p = c(0L, cumsum(len)), x = x$x[idx], n = x$n)
}


# The number of features of a table as rf_table() gives it.
rf_ncol <- function (x) if (is.matrix(x)) ncol(x) else length(x$p) - 1L


#------------------------------------------------------------------------------
# Recursive feature elimination with cross-validation: a port of
# scikit-learn 1.9.1's RFECV (sklearn/feature_selection/_rfe.py, BSD-3) as
# q2-sample-classifier's regressors call it (RFECV(estimator, step, cv),
# scoring by the estimator's R^2), for regression forests.
#
#   step     A fraction of the features (below 1) or a count, removed at
#            each round: int(max(1, step * p)) for a fraction.
#   n_folds  KFold(n_folds) over `rows` in their order, without shuffling.
#
# In each fold, RFE on the training rows: grow a forest on the remaining
# features, score it (R^2) on the fold's test rows, then drop the `step`
# features of smallest impurity importance (squared, as scikit-learn's
# _get_feature_importances(transform_func = "square"), in a stable order:
# ties go by feature order), down to one feature, which is also scored. The
# chosen number of features is the one with the largest sum of scores over
# folds (the fewest on ties); RFE on all `rows` down to that number gives
# the features kept.
#
# Every forest is grown as rf_grow() grows it: with numpy's tree seeds in
# numpy mode (the same seeds for each, as scikit-learn's clones), else PCG
# streams from 2^58 + (f 2^20 + r) 2^32 for fold f (0: all rows) and round r.
#
# Returns list(support (the kept features, 1-based), ranking (1 for kept,
# then 2, 3, ... in reverse order of elimination), scores (a data frame of
# n_features, mean and sd (divisor n, numpy's std) of the folds' R^2, and
# one column per fold, by increasing n_features)).
#------------------------------------------------------------------------------
rf_rfe <- function (x, rows, y, env, seed, np_seeds, cpus, step, n_folds) {

  p  <- rf_ncol(x)
  n  <- length(rows)
  st <- if (step < 1) as.integer(max(1, floor(step * p))) else as.integer(step)

  # KFold(n_folds) without shuffling: the first n %% n_folds folds have one more.
  size  <- rep(n %/% n_folds, n_folds)
  size[seq_len(n %% n_folds)] <- size[seq_len(n %% n_folds)] + 1L
  fold  <- rep(seq_len(n_folds), size)
  if (any(size < 2))
    stop_input(sprintf(paste0(
      'Recursive feature elimination needs at least two samples in each of its %d folds, ',
      'but the training set has %d samples.'), n_folds, n), arg = 'rfe_folds')

  np_sum <- function (v) .Call(C_rf_rng_test, 4L, 0, as.double(v), 0L)
  r2 <- function (obs, pred) {     # sklearn's r2_score()
    num <- np_sum((obs - pred)^2)
    den <- np_sum((obs - np_sum(obs) / length(obs))^2)
    if (den != 0) return (1 - num / den)
    if (num == 0) 1 else 0
  }

  grow <- function (feats, tr, f, r) {
    set <- rf_settings(env, length(feats), FALSE, NULL)
    rf_grow(x, rows[tr], y[tr], 0L, set, set$grid[1, ], seed,
            2^58 + (f * 2^20 + r) * 2^32, np_seeds, cpus, NULL, sel = feats, p = p)
  }

  # RFE down to n_select features; with `te`, the score of each round's forest.
  one_rfe <- function (tr, te, n_select, f) {
    support <- rep(TRUE, p)
    ranking <- rep(1L, p)
    n_feat  <- integer(0)
    scores  <- numeric(0)
    r <- 0
    score <- function (fr) {
      pr <- .Call(C_rf_predict, fr$forest, x, as.integer(rows[te]), FALSE, cpus)
      r2(y[te], as.vector(pr$value))
    }
    while (sum(support) > n_select) {
      feats <- which(support)
      fr    <- grow(feats, tr, f, r)
      if (!is.null(te)) { n_feat <- c(n_feat, length(feats)); scores <- c(scores, score(fr)) }
      imp   <- fr$imp[feats]
      drop  <- feats[order(imp * imp, method = 'radix')]
      drop  <- drop[seq_len(min(st, sum(support) - n_select))]
      support[drop] <- FALSE
      ranking[!support] <- ranking[!support] + 1L
      r <- r + 1
    }
    if (!is.null(te)) {
      feats  <- which(support)
      n_feat <- c(n_feat, length(feats))
      scores <- c(scores, score(grow(feats, tr, f, r)))
    }
    list(support = which(support), ranking = ranking, n_features = n_feat, scores = scores)
  }

  cv <- lapply(seq_len(n_folds), function (f)
    one_rfe(which(fold != f), which(fold == f), 1L, f))
  sc <- vapply(cv, function (v) v$scores, numeric(length(cv[[1]]$scores)))
  sc <- matrix(sc, ncol = n_folds)
  nf <- cv[[1]]$n_features

  # np.sum(scores, axis = 0) adds the folds in order; argmax of the reversed
  # sums takes the fewest features among ties.
  tot <- sc[, 1]
  for (f in seq_len(n_folds)[-1]) tot <- tot + sc[, f]
  o  <- rev(seq_along(nf))
  n_select <- nf[o][which.max(tot[o])]

  final <- one_rfe(seq_len(n), NULL, n_select, 0L)

  mu <- rowMeans(sc)
  scores <- data.frame(
    n_features = rev(nf), mean = rev(mu),
    sd = rev(sqrt(rowMeans((sc - mu)^2))) )
  for (f in seq_len(n_folds)) scores[[paste0('fold_', f)]] <- rev(sc[, f])

  list(support = final$support, ranking = final$ranking, scores = scores)
}


rf_oob <- function (fr, x, rows, y, k, cpus) {
  pr <- .Call(C_rf_predict, fr$forest, x, as.integer(rows), TRUE, cpus)
  ok <- pr$n_trees > 0
  v  <- pr$value
  v[, !ok] <- NA_real_
  if (k > 0) {
    pred <- rep(NA_real_, length(ok))
    pred[ok] <- max.col(t(v[, ok, drop = FALSE]), ties.method = 'first') - 1
    err   <- if (any(ok)) mean(pred[ok] != y[ok]) else NA_real_
    score <- 1 - err
  }
  else {
    pred  <- as.vector(v)
    err   <- if (any(ok)) core_mean((pred[ok] - y[ok])^2) else NA_real_
    score <- if (any(ok)) rf_r2(y[ok], pred[ok]) else NA_real_
  }
  list(value = v, n_trees = pr$n_trees, pred = pred, error = err, score = score)
}


# sklearn's r2_score(): 1 - SS_res / SS_tot.
rf_r2 <- function (obs, pred) {
  ss_tot <- core_sum((obs - core_mean(obs))^2)
  ss_res <- core_sum((obs - pred)^2)
  if (ss_tot == 0) return (if (ss_res == 0) 1 else 0)
  1 - ss_res / ss_tot
}



# The predictions data frame, performance, confusion and ROC.
rf_summaries <- function (cls, classes, yv, ycode, cvv, fold, n_folds, oob, sam_out) {

  nk  <- length(yv)
  has_cv <- n_folds >= 2

  if (cls) {
    k <- length(classes)
    cv_code <- if (has_cv) max.col(t(cvv), ties.method = 'first') else rep(NA_integer_, nk)
    pred_cv <- factor(classes[cv_code], levels = classes)
    oob_pred <- factor(classes[oob$pred + 1], levels = classes)
    pr <- data.frame(
      sample = sam_out, observed = yv, predicted = pred_cv,
      fold = if (has_cv) fold else NA_integer_, oob_predicted = oob_pred,
      stringsAsFactors = FALSE )
    probs <- t(cvv)
    colnames(probs) <- paste0('prob_', classes)
    pr <- cbind(pr, as.data.frame(probs, stringsAsFactors = FALSE))

    # What the confusion matrix and ROC use: CV, or else OOB.
    use_p    <- if (has_cv) t(cvv) else t(oob$value)
    use_pred <- if (has_cv) pred_cv else oob_pred
    ok <- !is.na(use_pred)

    # (By number: an ordered factor doesn't compare with a plain one.)
    obs      <- as.integer(yv)
    acc_fold <- if (has_cv) vapply(seq_len(n_folds), function (f)
      mean(cv_code[fold == f] == obs[fold == f]), 0) else NA_real_
    acc  <- if (has_cv) mean(cv_code == obs) else NA_real_
    bacc <- if (has_cv) core_mean(vapply(seq_len(k), function (c) mean(cv_code[obs == c] == c), 0)) else NA_real_
    base <- max(tabulate(as.integer(yv), k)) / nk

    roc  <- rf_roc(ycode[ok], use_p[ok, , drop = FALSE], classes)
    aucs <- attr(roc, 'auc')
    attr(roc, 'auc') <- NULL
    prc  <- rf_pr(ycode[ok], use_p[ok, , drop = FALSE], classes)
    aps  <- attr(prc, 'ap')
    attr(prc, 'ap') <- NULL

    perf <- c(
      accuracy           = acc,
      accuracy_fold_mean = if (has_cv) core_mean(acc_fold) else NA_real_,
      accuracy_fold_sd   = if (has_cv) sqrt(core_mean((acc_fold - core_mean(acc_fold))^2)) else NA_real_,
      balanced_accuracy  = bacc,
      baseline_accuracy  = base,
      accuracy_ratio     = acc / base )
    if (k == 2) perf <- c(perf, auc   = if (has_cv) aucs[[classes[[2]]]] else NA_real_,
                                auprc = if (has_cv) aps[[classes[[2]]]] else NA_real_)
    else perf <- c(perf, auc_macro   = if (has_cv) aucs[['macro']] else NA_real_,
                         auc_micro   = if (has_cv) aucs[['micro']] else NA_real_,
                         auprc_macro = if (has_cv) aps[['macro']] else NA_real_,
                         auprc_micro = if (has_cv) aps[['micro']] else NA_real_)
    perf <- c(perf, oob_accuracy = oob$score)

    conf <- table(
      observed = factor(yv[ok], levels = classes),
      predicted = factor(use_pred[ok], levels = classes) )
    conf <- matrix(as.integer(conf), k, k, dimnames = list(observed = classes, predicted = classes))

    return (list(predictions = pr, performance = perf, confusion = conf, roc = roc, pr = prc))
  }

  pred_cv <- if (has_cv) as.vector(cvv) else rep(NA_real_, nk)
  pr <- data.frame(
    sample = sam_out, observed = yv, predicted = pred_cv,
    fold = if (has_cv) fold else NA_integer_, oob_predicted = oob$pred,
    stringsAsFactors = FALSE )
  mse_fold <- if (has_cv) vapply(seq_len(n_folds), function (f)
    core_mean((pred_cv[fold == f] - yv[fold == f])^2), 0) else NA_real_
  lr <- if (has_cv) rf_linregress(yv, pred_cv) else c(NA_real_, NA_real_, NA_real_)
  perf <- c(
    mse           = if (has_cv) core_mean((pred_cv - yv)^2) else NA_real_,
    r_squared     = if (has_cv) rf_r2(yv, pred_cv) else NA_real_,
    mse_fold_mean = if (has_cv) core_mean(mse_fold) else NA_real_,
    mse_fold_sd   = if (has_cv) sqrt(core_mean((mse_fold - core_mean(mse_fold))^2)) else NA_real_,
    slope         = lr[[1]],
    intercept     = lr[[2]],
    r             = lr[[3]],
    oob_r_squared = oob$score )
  list(predictions = pr, performance = perf)
}


# scipy.stats.linregress(observed, predicted): slope, intercept, r.
rf_linregress <- function (x, y) {
  mx <- core_mean(x); my <- core_mean(y)
  ssxm <- core_mean((x - mx)^2); ssym <- core_mean((y - my)^2); ssxym <- core_mean((x - mx) * (y - my))
  slope <- if (ssxm == 0) NA_real_ else ssxym / ssxm
  r <- if (ssxm == 0 || ssym == 0) 0 else max(-1, min(1, ssxym / sqrt(ssxm * ssym)))
  c(slope, my - slope * mx, r)
}



# scikit-learn's roc_curve(y_true, y_score) (drop_intermediate = TRUE):
# returns list(fpr, tpr, threshold).
rf_roc_curve <- function (truth, score) {
  o  <- order(score, decreasing = TRUE, method = 'radix')
  s  <- score[o]
  t  <- truth[o]
  n  <- length(s)
  ix <- c(which(diff(s) != 0), n)
  tps <- cumsum(t)[ix]
  fps <- ix - tps
  thr <- s[ix]
  if (length(fps) > 2) {
    keep <- c(TRUE, diff(fps, differences = 2) != 0 | diff(tps, differences = 2) != 0, TRUE)
    fps <- fps[keep]; tps <- tps[keep]; thr <- thr[keep]
  }
  tps <- c(0, tps); fps <- c(0, fps); thr <- c(Inf, thr)
  fpr <- if (fps[[length(fps)]] <= 0) rep(NA_real_, length(fps)) else fps / fps[[length(fps)]]
  tpr <- if (tps[[length(tps)]] <= 0) rep(NA_real_, length(tps)) else tps / tps[[length(tps)]]
  list(fpr = fpr, tpr = tpr, threshold = thr)
}


# The trapezoid rule, as sklearn's auc().
rf_auc <- function (x, y) {
  if (length(x) < 2 || anyNA(x) || anyNA(y)) return (NA_real_)
  core_sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
}


# numpy.interp(x, xp, fp) for increasing xp (with ties).
rf_interp <- function (x, xp, fp) {
  n <- length(xp)
  j <- findInterval(x, xp)
  out <- numeric(length(x))
  for (a in seq_along(x)) {
    if (x[[a]] >= xp[[n]]) out[[a]] <- fp[[n]]
    else if (j[[a]] == 0) out[[a]] <- fp[[1]]
    else {
      jj <- j[[a]]
      slope <- (fp[[jj + 1]] - fp[[jj]]) / (xp[[jj + 1]] - xp[[jj]])
      out[[a]] <- slope * (x[[a]] - xp[[jj]]) + fp[[jj]]
    }
  }
  out
}


# ROC curves of class probabilities: each class against the rest (the
# second class only, with two), and with more than two classes q2's micro
# and macro averages. Returns a data frame (class, fpr, tpr, threshold) with
# attribute `auc` (named by class, 'micro', 'macro').
rf_roc <- function (ycode, probs, classes) {
  k <- length(classes)
  if (nrow(probs) == 0) {
    df <- data.frame(class = character(0), fpr = numeric(0), tpr = numeric(0),
                     threshold = numeric(0), stringsAsFactors = FALSE)
    attr(df, 'auc') <- stats::setNames(rep(NA_real_, k), classes)
    return (df)
  }
  bin <- outer(ycode, seq_len(k) - 1, `==`) + 0
  curves <- lapply(seq_len(k), function (c) rf_roc_curve(bin[, c], probs[, c]))
  names(curves) <- classes
  aucs <- vapply(curves, function (r) rf_auc(r$fpr, r$tpr), 0)

  if (k > 2) {
    micro <- rf_roc_curve(as.vector(t(bin)), as.vector(t(probs)))
    all_fpr <- sort(unique(unlist(lapply(curves, `[[`, 'fpr'))))
    mean_tpr <- numeric(length(all_fpr))
    for (c in seq_len(k)) mean_tpr <- mean_tpr + rf_interp(all_fpr, curves[[c]]$fpr, curves[[c]]$tpr)
    mean_tpr <- mean_tpr / k
    macro <- list(fpr = all_fpr, tpr = mean_tpr, threshold = rep(NA_real_, length(all_fpr)))
    curves <- c(curves, list(micro = micro, macro = macro))
    aucs <- c(aucs, micro = rf_auc(micro$fpr, micro$tpr), macro = rf_auc(all_fpr, mean_tpr))
  }
  else curves <- curves[2]

  df <- do.call(rbind, lapply(names(curves), function (nm) data.frame(
    class = nm, fpr = curves[[nm]]$fpr, tpr = curves[[nm]]$tpr,
    threshold = curves[[nm]]$threshold, stringsAsFactors = FALSE )))
  attr(df, 'auc') <- aucs
  df
}



# scikit-learn's precision_recall_curve(truth, score) (drop_intermediate =
# FALSE), in the order of decreasing threshold: list(recall, precision,
# threshold), from (recall 0, precision 1, threshold Inf), the point that
# scikit-learn appends, to the lowest score. One point per distinct score.
# Without positives, recall is NA (scikit-learn sets it to 1 and warns).
rf_pr_curve <- function (truth, score) {
  o   <- order(score, decreasing = TRUE, method = 'radix')
  s   <- score[o]
  ix  <- c(which(diff(s) != 0), length(s))
  tps <- cumsum(truth[o])[ix]
  np  <- tps[[length(tps)]]
  list(
    recall    = c(0, if (np > 0) tps / np else rep(NA_real_, length(tps))),
    precision = c(1, tps / ix),
    threshold = c(Inf, s[ix]) )
}


# scikit-learn's average precision of a curve from rf_pr_curve(): the step
# integral sum((R_n - R_{n-1}) P_n), summed in scikit-learn's order (from
# the lowest threshold). NA without positives.
rf_ap <- function (recall, precision) {
  if (anyNA(recall)) return (NA_real_)
  max(0, core_sum(rev(diff(recall) * precision[-1])))
}


# Precision-recall curves of class probabilities, as rf_roc() builds the
# ROC curves: each class against the rest (the second class only, with
# two), and with more than two classes the micro average (the pooled
# one-vs-rest pairs). Returns a data frame (class, recall, precision,
# threshold) with attributes `prevalence` (each curve's share of positives,
# a random classifier's average precision) and `ap` (named by class,
# 'micro' and 'macro': average_precision_score()'s averages).
rf_pr <- function (ycode, probs, classes) {
  k <- length(classes)
  if (nrow(probs) == 0) {
    df <- data.frame(class = character(0), recall = numeric(0), precision = numeric(0),
                     threshold = numeric(0), stringsAsFactors = FALSE)
    attr(df, 'prevalence') <- stats::setNames(numeric(0), character(0))
    attr(df, 'ap') <- stats::setNames(rep(NA_real_, k), classes)
    return (df)
  }
  bin    <- outer(ycode, seq_len(k) - 1, `==`) + 0
  curves <- lapply(seq_len(k), function (c) rf_pr_curve(bin[, c], probs[, c]))
  names(curves) <- classes
  aps  <- vapply(curves, function (r) rf_ap(r$recall, r$precision), 0)
  prev <- stats::setNames(core_col_means(bin), classes)
  if (k > 2) {
    micro  <- rf_pr_curve(as.vector(t(bin)), as.vector(t(probs)))
    curves <- c(curves, list(micro = micro))
    aps    <- c(aps, micro = rf_ap(micro$recall, micro$precision), macro = core_mean(aps))
    prev   <- c(prev, micro = 1 / k)
  }
  else {
    curves <- curves[2]
    prev   <- prev[2]
  }
  df <- pr_frame(curves, prev)
  attr(df, 'ap') <- aps
  df
}


# The `pr` data frame of named curves from rf_pr_curve(), with attribute
# `prevalence`.
pr_frame <- function (curves, prevalence) {
  df <- do.call(rbind, lapply(names(curves), function (nm) data.frame(
    class = nm, recall = curves[[nm]]$recall, precision = curves[[nm]]$precision,
    threshold = curves[[nm]]$threshold, stringsAsFactors = FALSE )))
  attr(df, 'prevalence') <- prevalence
  df
}



# predict() of a random_forest() result (see ?random_forest, "Predictions").
predict_mieco_random_forest <- function (
    object, counts, type = c('class', 'prob'), margin = 1L, cpus = n_cpus(), ... ) {

  if (is.null(object$forest))
    stop_input('The forest was not kept: grow it with `keep_forest = TRUE`.')
  if (missing(counts)) stop_input('`counts` is required.', arg = 'counts')
  type <- match.arg(type)

  validate_counts()
  validate_margin()
  validate_cpus()

  fo  <- object$forest
  pkg <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n <- as.integer(dims[[1]])
  feats <- fo$features
  p <- length(feats)

  if (is.null(dn[[2]])) {
    if (dims[[2]] != p)
      stop_input(sprintf('`counts` has no feature names, and %d features where the forest has %d.',
                   dims[[2]], p), arg = 'counts')
    col <- seq_len(p)
  }
  else col <- match(dn[[2]], feats)
  n_missing <- p - length(unique(col[!is.na(col)]))
  if (n_missing == p)
    stop_input('`counts` has none of the forest\'s features.', arg = 'counts')
  if (n_missing > 0)
    warning(sprintf('%d of the forest\'s %d features %s not in `counts`; taken as 0.',
                    n_missing, p, if (n_missing == 1) 'is' else 'are'), call. = FALSE)

  # The forest's features only (as triplets), then normalized as before.
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  tr <- .Call(C_normalize, counts, margin, NORM_NONE, NA_real_, FALSE, cpus)
  ri <- if (margin == 2L) tr$j else tr$i
  rj <- if (margin == 2L) tr$i else tr$j
  cj <- col[rj + 1L]
  ok <- !is.na(cj)
  stm <- structure(
    list(i = as.integer(ri[ok] + 1L), j = as.integer(cj[ok]), v = as.double(tr$x[ok]),
         nrow = n, ncol = p, dimnames = list(dn[[1]], feats)),
    class = 'simple_triplet_matrix' )
  norm <- switch(fo$norm,
    none = NORM_NONE, percent = NORM_PERCENT, chord = NORM_CHORD,
    hellinger = NORM_HELLINGER, binary = NORM_BINARY, clr = NORM_CLR,
    rclr = NORM_RCLR, log = NORM_LOG )
  clr <- fo$norm %in% c('clr', 'log')
  x <- rf_table(stm, 1L, norm, fo$pseudocount, !clr, n, p, cpus)

  pr <- .Call(C_rf_predict, fo$trees, x, seq_len(n) - 1L, FALSE, cpus)
  nms <- dn[[1]]

  if (fo$type == 'regression') {
    out <- as.vector(pr$value)
    names(out) <- nms
    return (out)
  }
  probs <- t(pr$value)
  dimnames(probs) <- list(nms, fo$classes)
  if (type == 'prob') return (probs)
  out <- factor(fo$classes[max.col(probs, ties.method = 'first')], levels = fo$classes)
  names(out) <- nms
  out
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


# Draws a random_forest() result (see ?random_forest_plots).
# The ROC or precision-recall curves of a split result, one per level: of the
# second class of two, or else the average of the classes that has a curve
# (the macro-average ROC curve; the micro-average precision-recall curve).
plot_combined_mieco_random_forest <- function (x, type = 'roc', .levels, .of, ...) {

  info <- split_info(x)
  nms  <- split_names(info)[.levels]
  fits <- attr(x, 'fits', exact = TRUE)[nms]
  bad  <- vapply(fits, is.null, logical(1))
  if (all(bad)) stop_input('None of these levels has a result to plot: ', name_list(nms), '.', arg = 'panels')
  fits <- fits[!bad]
  roc  <- type == 'roc'

  # Each level's curve: x, y, and the area under it.
  curves <- lapply(fits, function (f) {
    tb <- unclass(f)[[type]]
    of <- unique(tb$class)
    cl <- if (length(of) == 1L) of else if (roc) 'macro' else 'micro'
    tb <- tb[tb$class == cl, , drop = FALSE]
    if (roc) list(x = tb$fpr, y = tb$tpr, area = rf_auc(tb$fpr, tb$tpr), class = cl)
    else     list(x = tb$recall, y = tb$precision, area = rf_ap(tb$recall, tb$precision), class = cl)
  })
  of   <- unique(vapply(curves, `[[`, '', 'class'))
  k    <- length(curves)
  cols <- plot_palette(length(nms))[!bad]
  labs <- sprintf('%s (%s = %s)', names(curves), if (roc) 'AUC' else 'AP', vapply(curves, function (v) plot_num(v$area), ''))
  what <- if (length(of) > 1L) 'curves of the average of the classes, or of the second of two'
          else if (of %in% c('macro', 'micro')) paste0(of, '-average of the classes') else sprintf("of the class '%s'", of)
  cv   <- all(vapply(fits, function (f) attr(f, 'n_folds', exact = TRUE) >= 2, NA))

  plot_do(
    graphics::plot.default, c(list(c(0, 1), c(0, 1)), list(...)),
    list(
      type = 'n', xlim = c(0, 1), ylim = c(0, 1), xaxs = 'i', yaxs = 'i',
      main = split_title(paste('Random Forest', if (roc) 'ROC' else 'Precision-Recall'), info),
      xlab = if (roc) 'False positive rate' else 'Recall', ylab = if (roc) 'True positive rate' else 'Precision',
      caption = panel_captions(c(
        paste0(if (cv) 'cross-validated' else 'out-of-bag', ' predictions'), what,
        if (roc) 'dashed: chance',
        if (any(bad)) paste0('No result: ', name_list(nms[bad])), panel_left_out(info, length(nms), .of) )) ),
    legend = plot_legend_spec('right', labs, col = cols, lty = 1, lwd = 2, title = info$by), frame = TRUE )
  if (roc) graphics::abline(0, 1, col = PLOT_MUTED, lty = 2)
  for (i in seq_len(k))
    graphics::lines(curves[[i]]$x, curves[[i]]$y, type = if (roc) 'l' else 'S', col = cols[[i]], lwd = 2, xpd = NA)
  invisible(x)
}


plot_mieco_random_forest <- function (
    x, type = c('bar', 'roc', 'pr', 'heatmap', 'scatter', 'curve'),
    n_features = 20, importance = NULL, col = NULL, ... ) {

  type <- match.arg(type)
  args <- list(...)
  cls  <- attr(x, 'type', exact = TRUE) == 'classification'
  cv   <- attr(x, 'n_folds', exact = TRUE) >= 2
  how  <- if (cv) 'cross-validated' else 'out of bag'

  if (type %in% c('roc', 'pr', 'heatmap') && !cls)
    stop_input('plot_', type, '() is for classification forests.', arg = 'type')
  if (type == 'scatter' && cls)
    stop_input('plot_scatter() is for regression forests; use plot_heatmap() or plot_roc().', arg = 'type')
  if (type == 'curve' && is.null(x$tuning))
    stop_input('plot_curve() needs a grid of `max_features` or `min_samples_leaf` values.', arg = 'type')

  switch(type,
    bar     = rf_plot_importance(x, n_features, importance, args),
    roc     = rf_plot_roc(x, how, args),
    pr      = rf_plot_pr(x, how, args),
    heatmap = rf_plot_confusion(x, how, args, col),
    scatter = rf_plot_predictions(x, cv, how, args),
    curve   = rf_plot_tuning(x, args) )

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


rf_plot_roc <- function (x, how, args) {
  roc  <- x$roc
  perf <- x$performance
  cl   <- levels(x$predictions$observed)
  k    <- length(cl)
  curves <- unique(roc$class)
  aucs <- vapply(curves, function (c) {
    r <- roc[roc$class == c, ]
    rf_auc(r$fpr, r$tpr)
  }, 0)

  cols <- if (k == 2) PLOT_HIGHLIGHT else c(plot_palette(k), 'navy', 'lightblue3')
  ltys <- if (k == 2) 1 else c(rep(1, k), 3, 3)
  names(cols) <- names(ltys) <- if (k == 2) curves else c(cl, 'micro', 'macro')
  lab <- sprintf('%s (AUC = %s)',
    ifelse(curves %in% c('micro', 'macro'), paste0(curves, '-average'), curves),
    vapply(aucs, plot_num, ''))

  plot_do(
    graphics::plot.default, c(list(c(0, 1), c(0, 1)), args),
    list(
      type = 'n', xlim = c(0, 1), ylim = c(0, 1), xaxs = 'i', yaxs = 'i',
      main = sprintf('Random Forest ROC (%s)', how),
      xlab = 'False positive rate', ylab = 'True positive rate' ),
    legend = plot_legend_spec('right', lab, col = cols[curves], lty = ltys[curves], lwd = 2) )
  graphics::abline(0, 1, col = PLOT_MUTED, lty = 2)
  for (c in curves) {
    r <- roc[roc$class == c, ]
    graphics::lines(r$fpr, r$tpr, col = cols[[c]], lty = ltys[[c]], lwd = 2)
  }
}


# plot_pr() of a random_forest() result: its `pr` curves, with the average
# precision of each (from the curve, so also out of bag) in the legend.
rf_plot_pr <- function (x, how, args) {
  pr  <- x[['pr']]
  if (!nrow(pr)) stop_input('No sample has an out-of-bag prediction to draw.')
  aps <- pr_curve_aps(pr)
  sub <- if ('micro' %in% names(aps))
    sprintf('AP: macro %s, micro %s', plot_num(mean(aps[names(aps) != 'micro'])),
            plot_num(aps[['micro']]))
  else sprintf('AP = %s', plot_num(aps[[1]]))
  nf  <- attr(x, 'n_folds', exact = TRUE)
  cap <- if (how == 'cross-validated') sprintf('Cross-validated predictions, %d folds', nf)
         else 'Out-of-bag predictions'
  plot_pr_curves(pr, 'Random Forest Precision-Recall', sub, cap, args)
}


# The average precision of each curve of a `pr` data frame.
pr_curve_aps <- function (pr) {
  curves <- unique(pr$class)
  vapply(curves, function (c) {
    r <- pr[pr$class == c, ]
    rf_ap(r$recall, r$precision)
  }, 0)
}


# plot_pr(), for random_forest() and the lasso models: one step curve per
# class (precision is the class's from each recall up to the next, as the
# average precision integrates it), the micro average dotted, and each
# class's prevalence (a random classifier's precision) dashed.
plot_pr_curves <- function (pr, main, sub, caption, args) {
  aps    <- pr_curve_aps(pr)
  curves <- names(aps)
  prev   <- attr(pr, 'prevalence', exact = TRUE)
  cls    <- setdiff(curves, 'micro')
  k      <- length(cls)
  cols   <- stats::setNames(if (k == 1) PLOT_HIGHLIGHT else plot_palette(k), cls)
  ltys   <- stats::setNames(rep(1, k), cls)
  if ('micro' %in% curves) {
    cols[['micro']] <- 'navy'
    ltys[['micro']] <- 3
  }
  lab <- sprintf('%s (AP = %s)', ifelse(curves == 'micro', 'micro-average', curves),
                 vapply(aps, plot_num, ''))
  cap <- paste0(caption, '. Dashed: ',
                if (k == 1) 'the prevalence' else "each class's prevalence",
                " (a random classifier's precision)")

  plot_do(
    graphics::plot.default, c(list(c(0, 1), c(0, 1)), args),
    list(
      type = 'n', xlim = c(0, 1), ylim = c(0, 1), main = main, sub = sub, caption = cap,
      xlab = 'Recall', ylab = 'Precision' ),
    legend = plot_legend_spec('right', lab, col = cols[curves], lty = ltys[curves], lwd = 2) )
  for (c in cls)
    graphics::abline(h = prev[[c]], col = if (k == 1) PLOT_MUTED else cols[[c]], lty = 2)
  for (c in curves) {
    r <- pr[pr$class == c, ]
    graphics::lines(r$recall, r$precision, type = 'S', col = cols[[c]], lty = ltys[[c]], lwd = 2)
  }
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


rf_plot_predictions <- function (x, cv, how, args) {
  pr   <- x$predictions
  pred <- if (cv) pr$predicted else pr$oob_predicted
  perf <- x$performance
  # The title says how the predictions were made.
  sub  <- if (cv) sprintf('R^2 = %s, MSE = %s', plot_num(perf[['r_squared']]),
                          plot_num(perf[['mse']]))
          else sprintf('R^2 = %s', plot_num(perf[['oob_r_squared']]))
  rng  <- range(c(pr$observed, pred), na.rm = TRUE)
  plot_do(
    graphics::plot.default, c(list(pr$observed, pred), args),
    list(
      xlim = rng, ylim = rng, pch = 19, col = PLOT_HIGHLIGHT,
      main = sprintf('Random Forest Predictions (%s)', how),
      xlab = 'Observed', ylab = 'Predicted', sub = sub ))
  graphics::abline(0, 1, col = PLOT_MUTED, lty = 2)
}


rf_plot_tuning <- function (x, args) {
  tu  <- x$tuning
  lab <- sprintf('%d / %d', tu$max_features, tu$min_samples_leaf)
  pts <- unique(lab)
  sets <- unique(tu$training_set)
  cols <- c(PLOT_HIGHLIGHT, rep(PLOT_MUTED, length(sets) - 1))
  xi <- match(lab, pts)
  plot_do(
    graphics::plot.default, c(list(xi, tu$oob_error), args),
    list(
      type = 'n', xaxt = 'n', xlim = c(0.5, length(pts) + 0.5),
      main = 'Random Forest Tuning', xlab = 'max_features / min_samples_leaf',
      ylab = 'Out-of-bag error',
      caption = 'Red: the full data; grey: each CV fold\'s training samples; filled: chosen' ))
  plot_axis(1, at = seq_along(pts), labels = pts, cex.axis = 0.8)
  for (s in rev(seq_along(sets))) {
    r <- tu$training_set == sets[[s]]
    graphics::lines(xi[r], tu$oob_error[r], col = cols[[s]], type = 'b',
                    pch = ifelse(tu$chosen[r], 19, 1))
  }
}
