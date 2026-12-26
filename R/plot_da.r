# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of Per-feature Test Results
#'
#' `plot()` of a [da_ttest()] or [da_lm()] result draws [plot_volcano()] by
#' default; [plot_effect()], [plot_ma()], [plot_forest()] and [plot_rank()]
#' are also available. A [da_wilcoxon()] result has [plot_volcano()],
#' [plot_ma()] and [plot_rank()]. Each feature is a point (or a row), with
#' the features declared differentially abundant (`reject = TRUE`)
#' highlighted and the most significant of them named:
#'
#' * [plot_volcano()]: the effect against the adjusted p-value.
#' * [plot_effect()] ([da_ttest()], [da_lm()]): the effect against the
#'   within-group standard deviation (Gloor et al. 2016; ALDEx2's `"MW"`
#'   plot).
#' * [plot_ma()]: the effect against the mean abundance (ALDEx2's `"MA"`
#'   plot).
#' * [plot_forest()] ([da_ttest()], [da_lm()]): the effects and their
#'   confidence intervals of the `n_features` most significant features,
#'   largest at the top.
#' * [plot_rank()]: every feature's effect, sorted (see **Rank plots**).
#'
#' These are the plots of every differential abundance result (see
#' [da_test()]); each method's page (such as [linda_plots] or
#' [deseq2_plots]) says which of them it has, and what its effect is. A
#' data frame with a row per feature and the columns `feature`, `effect`
#' and `p_value`, such as [da_table()] returns, can be drawn with
#' [plot_volcano()] and [plot_rank()] too (titled "Differential
#' abundance"): `p_adjusted` is then the Benjamini-Hochberg adjustment of
#' `p_value` and `reject` is `p_adjusted <= 0.05`, unless the data frame has
#' those columns.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: For [da_lm()]: which covariate's coefficients to plot,
#'   as named in the result's `covariate` column (such as
#'   `"statusmoderate"` or `"age"`). Defaults to the first column of the
#'   term of interest (the `term` attribute), or else to the first covariate that isn't
#'   the intercept. For its F-tests (`by` other than `"onedf"`), the term,
#'   as named in the `term` column; defaults to the term of interest, or
#'   else to the first term. For a data frame from [da_table()] with more
#'   than one covariate: one of them (default: the first).
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10` (`3` in each panel of a result made with `split`,
#'   see [mieco_split]); `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values (ties in the table's order).
#'   Default `30`; `Inf` for all.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio,
#'   such as those that [log_ratio_features()] picks: their names, their
#'   indices among the result's features, or a logical vector with one value
#'   per feature, as for [log_ratio()]. They must not overlap.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim` or `cex`.
#'
#' @section Rank plots:
#' A rank plot ([plot_rank()]) draws every feature as a bar from 0 to its
#' effect, sorted from the smallest at the left to the largest at the right
#' (ties in the result's order), as Qurro's rank plot does (Fedarko et al.
#' 2020, \doi{10.1093/nargab/lqaa023}). With relative abundances, every
#' feature's effect is known only up to a shift shared by all of them, the
#' unknown change in the total (Morton et al. 2019,
#' \doi{10.1038/s41467-019-10656-5}): the ranking is what the data show, and
#' the log ratio of features from its two ends can be read without knowing
#' the total. Pick them with [log_ratio_features()], show where they sit
#' with `numerator` and `denominator`, and plot their log ratio sample by
#' sample with [plot_log_ratio()].
#'
#' Without `numerator` or `denominator`, the differentially abundant
#' features (`reject = TRUE`) are drawn dark and the others light; with
#' them, the numerator's bars are red and the denominator's blue, with a
#' legend. The `labels` highlighted features with the largest effects are
#' named. Features with no estimate (`NaN`) are left out and counted in
#' the caption; for a model result, the bars are `covariate`'s effects.
#'
#' @details
#' The effect is the difference in medians ([da_wilcoxon()]), in means
#' ([da_ttest()]), or the coefficient ([da_lm()]), in the units of the
#' result's `norm`: a log fold change for `'clr'`, `'rclr'` and `'log'`
#' (natural logs, from the `log_base` attribute), a difference in
#' proportions for `'percent'`.
#'
#' * **Volcano plot.** The y axis is \eqn{-\log_{10}} of `p_adjusted` (an
#'   adjusted p-value of 0 is drawn at the smallest positive double), with
#'   a dashed line at `alpha`.
#' * **Effect plot.** The x axis is the within-group dispersion:
#'   [da_ttest()]'s `pooled_sd`, or [da_lm()]'s `resid_sd` attribute (the
#'   residual standard deviation, which for a model of one two-level factor
#'   is the pooled within-group standard deviation). The dashed lines are
#'   \eqn{y = \pm x}: features beyond them differ between the groups by
#'   more than they vary within them. For [da_lm()], only a covariate whose
#'   design column is 0 or 1 (a factor's level against its reference) has
#'   one; use [plot_ma()] or [plot_forest()] for others.
#' * **MA plot.** The x axis is the feature's mean transformed abundance:
#'   the `mean` column ([da_wilcoxon()], [da_ttest()]) or attribute
#'   ([da_lm()]).
#' * **Forest plot.** Points at the effects, bars over their confidence
#'   intervals (`ci_lower`, `ci_upper`, at the result's `conf_level`, not
#'   adjusted for testing many features). An interval more than 20 times as
#'   wide as the median one shown, from a fit that says next to nothing of
#'   its feature, would squash the rest: the axis is fitted to the others,
#'   the interval is cut off at its ends with arrows, and the caption names
#'   the feature. `xlim` sets the axis by hand.
#'
#' The F-tests of [da_lm()] (`by` other than `"onedf"`) have no coefficient,
#' direction or interval: they have the volcano and MA plots only, with the
#' F statistic as the effect (it is never negative); its likelihood-ratio
#' tests of the random effects (`by = "random"`), with the likelihood ratio.
#' The plots draw a [da_lm()] result's main table; its model means and
#' pairs (`pairwise = TRUE`, attributes `means` and `pairwise`) are not
#' drawn ([pairwise_letters()] summarizes the pairs per feature).
#'
#' Features whose values are `NaN` are left out. The subtitle names the
#' comparison and counts the features rejected; the forest plot's caption
#' says what its bars are, and how many features it shows.
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('gloor2016')`
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name da_ttest_plots
#' @aliases da_plots
#' @examples
#'     x   <- ex_counts + 1
#'     grp <- c('oral', 'oral', 'other', 'other')
#'     res <- da_ttest(x, grp)
#'     plot(res)
#'     plot(res, 'effect')
#'     plot_forest(res, n_features = 10)
#'     plot(da_lm(x, groups = grp), type = 'ma')
#'     plot_rank(res, numerator = 'Staphylococcus', denominator = 'Bacteroides')
#'
#'     # Any table with a row per feature.
#'     plot_volcano(da_table(res))
NULL


# The plots of da_ttest() results (?da_ttest_plots).
plot_mieco_da_ttest <- function (
    x, type = c('volcano', 'effect', 'ma', 'forest', 'rank'), labels = 10,
    n_features = 30, numerator = NULL, denominator = NULL, ... ) {


  da_plot(
    x, labels, n_features, list(...),
    est = x$diff, p = x$p_adjusted, reject = x$reject, feature = x$feature,
    lo = x$ci_lower, hi = x$ci_upper,
    what     = da_plot_contrast(x),
    est_lab  = da_effect_label(x, 'Difference in means'),
    interval = sprintf('%s confidence intervals', plot_pct(attr(x, 'conf_level', exact = TRUE))),
    num = numerator, den = denominator )

  invisible(x)
}


# The plots of da_wilcoxon() results (?da_ttest_plots).
plot_mieco_da_wilcoxon <- function (
    x, type = c('volcano', 'ma', 'rank'), labels = 10, numerator = NULL,
    denominator = NULL, ... ) drawn_by_core()


# The plots of da_lm() results (?da_ttest_plots).
plot_mieco_da_lm <- function (
    x, covariate = NULL, type = c('volcano', 'effect', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  if (da_ftests(x)) da_need_coef(x, '`type = "forest"`')

  covariate <- da_rank_covariate(x, covariate)

  r     <- x[x$covariate == covariate, , drop = FALSE]
  da_plot(
    x, labels, n_features, list(...),
    est = r$estimate, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    lo = r$ci_lower, hi = r$ci_upper,
    what     = covariate,
    est_lab  = da_effect_label(x, 'Coefficient'),
    interval = sprintf('%s confidence intervals', plot_pct(attr(x, 'conf_level', exact = TRUE))),
    num = numerator, den = denominator )

  invisible(x)
}


# The volcano and rank plots of a data frame with a row per feature and the
# columns `feature`, `effect` and `p_value`, such as da_table() returns,
# which plot_input() makes a result of kind 'da_table' (?da_ttest_plots).
# With several covariates (da_table() of a model result), those of one:
# `covariate`, else the first.
plot_mieco_da_table <- function (
    x, type = c('volcano', 'rank'), labels = 10, covariate = NULL,
    numerator = NULL, denominator = NULL, ... ) drawn_by_core()


# The forest plot of a differential abundance test: `est` with its interval from
# `lo` to `hi`, by feature. (The core draws the volcano, effect, MA and rank plots.)
da_plot <- function (
    x, labels, n_features, args, est, p, reject, feature, lo = NULL, hi = NULL,
    robust = NULL, what = NULL, est_lab = 'Log fold change', interval = NULL,
    num = NULL, den = NULL, extra = NULL, tested = NULL ) {

  plot_count(labels, 'labels')
  rank_only('forest', num, den)
  draw_forest(
    est, lo, hi, p, reject, feature, n_features, args, main = da_plot_title(x, 'forest'),
    xlab = est_lab, sub = da_plot_sub(what, reject, robust, x, tested), robust = robust, bars = interval,
    caption = c(if (!is.null(robust)) 'filled: robust to the pseudocount', extra) )
  invisible()
}


# "Volcano plot of Welch t-test", from the plot's type and the result's
# `method`; the result's own title (?mieco) when it has one. A table of
# kind 'da_table' (plot_input()) from no known method: "Differential
# abundance".
da_plot_title <- function (x, type = 'volcano') {
  title <- mieco_title(x)
  if (!is.null(title)) return (title)
  id <- attr(x, 'method', exact = TRUE)
  if (is_mieco(x, 'da_table') && !isTRUE(paste0('', id) %in% DA_TESTS$id))
    return ('Differential abundance')
  lab <- c(
    volcano = 'Volcano plot', effect = 'Effect plot', ma = 'MA plot',
    forest = 'Forest plot', rank = 'Rank plot', dispersion = 'Dispersion plot' )
  paste(lab[[type]], 'of', da_method_name(id))
}


# "treatment (n = 3) vs all others (n = 4)", from the result's `contrast`
# and `n`.
da_plot_contrast <- function (x) {
  ct  <- attr(x, 'contrast', exact = TRUE)
  n   <- attr(x, 'n', exact = TRUE)
  ref <- if (is.na(ct[[2]])) 'all others' else ct[[2]]
  sprintf('%s (n = %d) vs %s (n = %d)', ct[[1]], n[[1]], ref, n[[2]])
}


# The effect's axis label for a da_*() result: "Log fold change (difference
# in means, clr)" for a log norm, else "Difference in means (percent)".
da_effect_label <- function (x, what) {
  norm <- attr(x, 'norm', exact = TRUE)
  if (!is.character(norm) || length(norm) != 1L) norm <- 'none'
  b <- attr(x, 'log_base', exact = TRUE)
  if (is.numeric(b) && length(b) == 1L && is.finite(b))
    sprintf('%s (%s, %s)', lfc_label(x), tolower(what), norm)
  else if (norm == 'none') what
  else sprintf('%s (%s)', what, norm)
}
