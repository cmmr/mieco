# feature_volatility(): q2-longitudinal's feature-volatility pipeline.
# Ported from q2-longitudinal 2026.10.0 (feature_volatility(),
# plot_feature_volatility(), _importance_filtering() and
# _summarize_feature_stats()) and q2-sample-classifier 2026.10.0
# (regress_samples(): split_table(), fit_regressor(), the accuracy of the
# held-out samples' predictions), with its recursive feature elimination
# (_rfecv_feature_selection()). The random forest is random_forest()'s
# (src/core/random_forest.c: scikit-learn 1.9.1), the recursive feature
# elimination is scikit-learn's RFECV (rf_rfe() in R/random_forest.r), and
# the train/test split is scikit-learn's train_test_split() (ShuffleSplit)
# with PCG draws (scikit-learn: BSD-3, Copyright (c) 2007-2026 The
# scikit-learn developers; see inst/COPYRIGHTS).
#
# BSD 3-Clause License
#
# Copyright (c) 2017-2026, QIIME 2 development team.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
#
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
#
# * Neither the name of the copyright holder nor the names of its
#   contributors may be used to endorse or promote products derived from
#   this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


#' Feature Volatility
#'
#' Which features change most predictably over time, and how: q2-longitudinal's
#' `feature-volatility` pipeline. A random-forest regression of each sample's
#' state (time point) on its features ranks the features by importance; the
#' most important ones are summarized (their mean change between states,
#' global mean, spread and so on), and `plot()` draws the importances beside
#' the volatility chart of a chosen feature.
#'
#' @inherit pseudocount_section
#' @inheritParams documentation
#' @inheritSection documentation Input Types
#'
#' @param counts  A count table: samples \eqn{\times} features, or any of the
#'        table types listed under **Input Types** (sparse tables stay
#'        sparse).
#'
#' @param subjects  Optional: the subject (individual) of each sample, for
#'        the chart's trajectories (q2's `individual_id_column`): one value
#'        per sample, or a column name of `data`. `NULL` for none.
#'        A moxi object with a `subject_key` needs none (**Keys** in
#'        [read_moxi()]).
#'
#' @param states  The state (time point) of each sample, the forest's
#'        target: numeric, such as days or visit numbers (q2's
#'        `state_column`), one value per sample or a column name of `data`.
#'        At least two distinct values.
#'        A moxi object with a `time_key` needs none (**Keys** in
#'        [read_moxi()]).
#'
#' @param groups  Optional: the group of each sample, a mean line per group
#'        in the chart, given as `states` is. Default: `NULL`, one group of
#'        every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding the columns named in `subjects`, `states` and
#'        `groups`. Rows are matched to the samples in `counts` by row name,
#'        and rows for other samples are ignored; without row names, they
#'        must be in the samples' order. Default: `NULL`.
#'        Samples with a missing value (`NA`) in `subjects`, `states` or
#'        `groups` are left out, with a warning: see [mieco_missing].
#'
#' @param n_features  How many of the most important features to keep
#'        (q2's `feature_count`), of those recursive feature elimination
#'        selected: a whole number, or `Inf` for all of them. Default: `100`,
#'        as q2.
#'
#' @param test_size  The fraction of the samples held out of the forest, to
#'        measure its accuracy on (q2's `test_size`): \eqn{\lceil}
#'        `test_size` \eqn{\times n \rceil} samples, drawn at random. `0`
#'        trains on every sample (accuracy then only out of bag). Default:
#'        `0.2`, as q2.
#'
#' @param rfe  Whether to select features first by recursive feature
#'        elimination with cross-validation (scikit-learn's `RFECV`), as q2's
#'        pipeline always does (its `optimize_feature_selection`). Default:
#'        `FALSE`: one forest on every feature ranks them all. `TRUE` is
#'        q2's pipeline, at the cost of about \eqn{(}`rfe_folds`
#'        \eqn{+ 1) / } `rfe_step` forests instead of one.
#'
#' @param rfe_step  How many features recursive feature elimination drops at
#'        each round: a fraction of the features (below 1) or a count.
#'        Default: `0.05`, as q2 (5%, at least 1).
#'
#' @param rfe_folds  The number of cross-validation folds that choose how
#'        many features to keep. `"auto"` uses 5, as q2, or fewer when the
#'        training set is too small for each fold to keep two samples (but
#'        at least 2). A message says which (see [mieco_conditions]);
#'        `NULL` is the same. Default: `"auto"`.
#'
#' @param importance  What ranks the features: `'impurity'` (the forest's
#'        mean decrease in impurity, scikit-learn's `feature_importances_`,
#'        as q2; the default) or `'permutation'` (out-of-bag permutation
#'        importance, slower). See [random_forest()].
#'
#' @param norm  How the forest's table is normalized: `'percent'` (relative
#'        abundances, the default), `'none'` (the values as given, as q2
#'        does), or any other `norm` of [normalize()] except `'chisq'` and
#'        the size-factor ones (see [random_forest()]). The statistics and
#'        the chart always use relative abundances, as q2's do.
#'
#' @param n_trees  The number of trees. Default: `100`, as q2.
#'
#' @param conf_level  The confidence level of the chart's intervals: a
#'        number strictly between 0 and 1. Default: `0.95`, as q2's chart.
#'
#' @param n_bootstraps  The number of bootstrap resamples for each interval.
#'        Default: `1000`, as q2's chart.
#'
#' @param seed  An integer seed for the split, the forest and the bootstrap
#'        intervals. Default: `0`.
#'
#' @param ...  More settings of the forest, passed to [random_forest()]:
#'        `max_features`, `min_samples_leaf`, `min_samples_split`,
#'        `max_depth`, `criterion`, `max_samples`, `n_folds` (default `0`:
#'        no cross-validation, as q2's fit; the held-out samples measure the
#'        accuracy) and `keep_forest`.
#'
#' @return A list, a mieco result of kind `feature_volatility` (see
#' [mieco]):
#'
#' \describe{
#'   \item{`features`}{A data frame of the `n_features` most important
#'     features, most important first (q2's `feature_metadata.tsv`):
#'     `feature`, `importance`, `cumulative_avg_decrease` and
#'     `cumulative_avg_increase` (the sums of the negative and of the
#'     positive differences between the mean relative abundances at
#'     consecutive states), `net_avg_change` (their sum: the last state's
#'     mean minus the first's), and over all the samples `global_variance`,
#'     `global_mean`, `global_median`, `global_sd` and `global_cv` (SD /
#'     mean).}
#'   \item{`means`}{A data frame, one row per feature, group and state:
#'     `feature`, `group`, `state`, `mean` (of the relative abundances),
#'     `lower` and `upper` (the bootstrap interval of the mean, as
#'     [volatility()]'s) and `n`.}
#'   \item{`abundances`}{The relative abundances of those features: a
#'     samples \eqn{\times} features matrix.}
#'   \item{`samples`}{A data frame, one row per sample, in the input order:
#'     `sample`, `subject` (with `subjects`), `group`, `state` and `set`
#'     (`"train"` or `"test"`).}
#'   \item{`predictions`}{A data frame of the held-out samples (in the
#'     input order): `sample`, `observed` (the state) and `predicted` (by
#'     the forest). `NULL` with `test_size = 0`.}
#'   \item{`performance`}{A named numeric vector: of the held-out samples'
#'     predictions, `mse`, `r_squared` (\eqn{1 - SS_{res}/SS_{tot}}),
#'     `slope`, `intercept` and `r` (of the predicted on the observed
#'     states, as q2's scatter plot); and `oob_r_squared`, the forest's out
#'     of bag. The held-out values are `NA` with `test_size = 0`.}
#'   \item{`rfe`}{With `rfe = TRUE`, recursive feature elimination's
#'     results: `ranking`, a named integer vector over every feature (1 for
#'     the selected ones, then 2, 3, ... for those dropped later to earlier),
#'     and `scores`, a data frame of each number of features tried
#'     (`n_features`), the mean and SD (divisor n, as scikit-learn's) of the
#'     folds' \eqn{R^2}, and each fold's (`fold_1`, ...). `NULL` with
#'     `rfe = FALSE` (the default).}
#'   \item{`forest`}{The [random_forest()] result, trained on the training
#'     samples (with `rfe`, on the selected features only): every feature's
#'     importances (0 for the features not selected), out-of-bag
#'     predictions, and (with `keep_forest`, the default) the forest for
#'     `predict()`.}
#' }
#'
#' Attributes `conf_level` and `n_bootstraps` describe the intervals, and
#' `test_size` the held-out samples. Its title (see [mieco]) is "Feature
#' Volatility". `plot()` draws the volatility chart of a feature
#' ([plot_volatility()]; see [feature_volatility_plots]).
#'
#' @details
#' **The pipeline**, as q2's:
#' 1. Hold out a random `test_size` of the samples (scikit-learn's
#'    `train_test_split()`, not stratified).
#' 2. With `rfe`, select features by recursive feature elimination on the
#'    training samples (see below).
#' 3. Grow a random forest of `n_trees` regression trees of the state on
#'    the (selected) features of the training samples, and predict the
#'    held-out samples' states, to see how well the features track time.
#' 4. Rank the features by the forest's importance and keep the
#'    `n_features` most important.
#' 5. Summarize those features' relative abundances (of the whole table,
#'    every sample): q2's `_summarize_feature_stats()`. The mean at each
#'    state is over every sample at that state, whatever its group.
#' 6. For the chart, each feature's mean and bootstrap interval for each
#'    group at each state, as [volatility()] computes them.
#'
#' **Recursive feature elimination** is scikit-learn's `RFECV` as q2 runs
#' it. The training samples are split, in order and without shuffling (they
#' are already in random order), into `rfe_folds` folds. In each, a forest
#' is grown on the other folds' samples and scored (\eqn{R^2}) on the fold;
#' the `rfe_step` least important features (impurity importance; ties in
#' the table's feature order) are dropped, and so on down to one feature.
#' The number of features with the largest total score over the folds (the
#' fewest, on ties) is kept: the same elimination on all the training
#' samples, stopped there, selects them. Every forest has the settings of
#' the final one. This grows about \eqn{(}`rfe_folds` \eqn{+ 1) / }
#' `rfe_step` forests (126 by default), so it takes about that many times
#' as long as `rfe = FALSE`.
#'
#' **Differences from q2-longitudinal**:
#' * **Random draws** (the split, the forest and the intervals) are
#'   mieco's own seeded PCG streams, not numpy's or JavaScript's, so they
#'   differ from q2's as one `random_state` does from another. Given q2's
#'   split and `random_state`, the selected features, the forest and its
#'   importances are the same as q2's (see [random_forest()]).
#' * **The forest's table** is relative abundances by default; q2 grows it
#'   on the table it is given (usually counts): use `norm = 'none'` for that.
#' * **Features absent from every training sample** are kept, with
#'   importance 0 (so recursive feature elimination drops them first, but
#'   they count towards the fraction `rfe_step`); q2 drops them. Ties in
#'   importance are ranked in the table's feature order.
#' * **`global_cv`** is the standard deviation over the mean, as q2's
#'   "Global CV (%)" column, which despite its name is not multiplied by
#'   100.
#' * q2's chart lets the viewer pick the feature and the grouping
#'   interactively; here `plot()` draws one feature per call, and the
#'   grouping is set by `groups`.
#'
#' @references
#' `r mieco_refs('bokulich2018a', 'bokulich2018b', 'breiman2001')`
#'
#' @seealso [feature_volatility_plots], [random_forest()],
#'   [volatility()]
#'
#' @family longitudinal
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 8 subjects sampled on days 0, 7, 14 and 21; feature 1 rises.
#'     meta <- data.frame(
#'       subject = rep(sprintf('s%d', 1:8), each = 4),
#'       day     = rep(c(0, 7, 14, 21), 8),
#'       diet    = rep(c('x', 'y'), each = 16) )
#'     counts <- outer(seq_len(32), 1:6, function (i, j) (i * j) %% 11 + 5)
#'     counts[, 1] <- counts[, 1] + 3 * meta$day
#'     colnames(counts) <- sprintf('F%d', 1:6)
#'
#'     fv <- feature_volatility(counts, 'subject', 'day', 'diet', data = meta,
#'                              n_trees = 20, cpus = 1)
#'     fv
#'     plot(fv)
feature_volatility <- function (
    counts, subjects, states, groups = NULL, data = NULL,
    n_features = 100L, test_size = 0.2, rfe = FALSE, rfe_step = 0.05,
    rfe_folds = 'auto', importance = 'impurity',
    margin = 1L, norm = 'percent', pseudocount = 'auto', n_trees = 100L,
    conf_level = 0.95, n_bootstraps = 1000L, seed = 0L, cpus = n_cpus(),
    ... ) {
  native_fn('feature_volatility')
}


#' Plots of a Feature Volatility Result
#'
#' `plot()` of a [feature_volatility()] result draws [plot_volatility()]:
#' the importances of the most important features as bars, beside the
#' volatility chart of one of them (as for a [volatility()] result; see
#' [longitudinal_plots]): its relative abundance over time, each group's
#' mean with a bootstrap interval, each subject's trajectory, and the
#' global mean and control limits.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_volatility()], after `x`:
#'
#' * `feature`: the feature to chart: its name, or its rank (`1`, the
#'   default, is the most important).
#' * `n_bars`: how many of the most important features to draw as bars.
#'   Default: `20`.
#' * `spaghetti`: draw each subject's trajectory. Default: `TRUE`.
#' * `limits`: draw the global mean and control limits. Default: `TRUE`.
#' * `legend`: where to put the legend of groups, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#'   Only drawn for two or more groups.
#' * `col`: the groups' colours. Default: the Okabe-Ito palette
#'   (see [mieco_plots]).
#' * `...`: passed to [graphics::plot.default()] for the chart, such as
#'   `main`, `xlab`, `ylab` or `ylim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [feature_volatility()], [mieco_plots]
#'
#' @name feature_volatility_plots
#' @examples
#'     meta <- data.frame(
#'       subject = rep(sprintf('s%d', 1:8), each = 4),
#'       day     = rep(c(0, 7, 14, 21), 8) )
#'     counts <- outer(seq_len(32), 1:6, function (i, j) (i * j) %% 11 + 5)
#'     counts[, 1] <- counts[, 1] + 3 * meta$day
#'     colnames(counts) <- sprintf('F%d', 1:6)
#'     fv <- feature_volatility(counts, 'subject', 'day', data = meta,
#'                              n_trees = 20, cpus = 1)
#'
#'     plot(fv)
#'     plot(fv, feature = fv$features$feature[[1]], spaghetti = FALSE, limits = FALSE)
NULL


# Draws a feature_volatility() result (see ?feature_volatility_plots).
plot_mieco_feature_volatility <- function (
    x, feature = 1L, n_bars = 20L, spaghetti = TRUE, limits = TRUE,
    legend = 'right', col = NULL, ... ) drawn_by_core()


print_mieco_feature_volatility <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  fo   <- x$forest
  pf   <- x$performance
  smp  <- x$samples
  n_te <- sum(smp$set == 'test')
  cat(plot_title(x, 'Feature Volatility'), '\n', sep = '')
  cat(sprintf(
    'Random forest of %d trees, trained on %d of %d samples',
    as.integer(attr(fo, 'n_trees', exact = TRUE)), nrow(smp) - n_te, nrow(smp) ))
  if (n_te > 0) {
    cat(sprintf(
      '; on the %d held out: MSE %s, R^2 %s, r %s',
      n_te, plot_num(pf[['mse']], digits),
      plot_num(pf[['r_squared']], digits), plot_num(pf[['r']], digits) ))
  }
  cat(sprintf('; OOB R^2 %s\n', plot_num(pf[['oob_r_squared']], digits)))
  ft  <- x$features
  nf  <- nrow(fo$importance)
  rf  <- x$rfe
  if (!is.null(rf)) {
    ns <- sum(rf$ranking == 1L)
    sc <- rf$scores
    cat(sprintf(
      'Recursive feature elimination kept %d of %d features (CV R^2 %s)\n',
      ns, nf, plot_num(sc$mean[match(ns, sc$n_features)], digits) ))
    nf <- ns
  }
  cat(sprintf(
    'The %d most important of %d %sfeatures, with relative abundances over time:\n',
    nrow(ft), nf, if (!is.null(rf)) 'selected ' else '' ))
  head <- sprintf('A data.frame: %d %s %d', nrow(ft), print_sym()$times, length(ft))
  cat(print_table_lines(ft, head, n = n, width = width, digits = digits), sep = '\n')
  cat(sprintf(
    'Means by state with %s%% bootstrap intervals in $means; trajectories in $abundances\n',
    format(100 * attr(x, 'conf_level', exact = TRUE)) ))
  invisible(x)
}
