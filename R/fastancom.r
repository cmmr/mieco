# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# fastANCOM, written from Zhou et al. (2022)'s abstract, the documentation
# of fastANCOM 0.0.4 (its Rd page, README and manual) and its outputs
# (fastANCOM is GPL-3; its code was not read). How each step was settled
# from outputs is recorded in plans/fastancom.md.


#' ANCOM from Marginal Models (fastANCOM)
#'
#' Tests each feature for differential abundance as ANCOM does, by testing
#' its log ratio with every other feature, but from one linear model per
#' feature instead of one per pair (Zhou et al. 2022). Each feature also
#' gets a log2 fold change against a reference set of features that seem
#' not to change, with a standard error and a p-value. Covariates are
#' allowed.
#'
#' @inheritParams linda
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. Counts, proportions, and the output of [replace_zeros()]
#'        are all accepted: each sample's scale cancels out of the log
#'        ratios.
#'
#' @param formula  The model, a one-sided formula over the columns of `data`, such as
#'        `~ status + age`, or the same as a string. Every factor (and
#'        character or logical column) is coded with treatment contrasts, its
#'        first level (in sorted order, or a factor's own order) the
#'        reference. The model must have an intercept. See [mieco_formula] for
#'        what a formula may hold. `NULL` (the default) is `~ groups`.
#'
#' @param groups  One variable, as the whole model `~ groups`: the name of a
#'        column of `data`, or a vector with one value per sample. Not used
#'        with `formula`.
#'
#' @param term  With `formula`, the name of its term of interest, whose
#'        effect is tested (required when `formula` has more than one
#'        term). fastANCOM's `x`; the other terms are its covariates `Z`.
#'
#' @param pseudocount  The value added to every abundance before taking
#'        logs. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. fastANCOM adds 0.5 always.
#'        `0` is allowed for a table without zeros.
#'
#' @param alpha  The significance level of each log ratio's test, for
#'        counting \eqn{W}. fastANCOM's `sig`. Default `0.05`.
#'
#' @param detect_rate  A feature with \eqn{W} at least `detect_rate`
#'        \eqn{\times D} is declared differentially abundant (and more may
#'        be, by ANCOM's own cutoff; see **Details**). Strictly between 0
#'        and 1. fastANCOM's `detect.rate`. Default `0.7`.
#'
#' @param ref_rate  The proportion of the features, those with the smallest
#'        \eqn{W}, that make the reference set for the log2 fold changes.
#'        Above 0 and at most 0.5. fastANCOM's `ref.rate`. Default `0.05`.
#'
#' @param p_adjust  How to adjust the log2 fold changes' p-values for
#'        testing every feature, separately for each comparison: any method
#'        of [stats::p.adjust()] (`'BH'`, the default, as mieco's other
#'        DA methods and fastANCOM's `log2FC.qval`; `'holm'`, `'hochberg'`,
#'        `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`, `'none'`). `NaN`
#'        p-values are left out of the family. The decisions (`reject`)
#'        don't use them.
#'
#' @param split  To run the method separately within each level of a column
#'        of `data` (each body site, say): its name, or one value per sample,
#'        as `groups`. The result then has the rows of every level, with
#'        p-values adjusted over all of them, and volcano and MA plots with a
#'        panel per level: see "Splitting" below, and [mieco_split], also for
#'        what it takes to run and for the features that a level lacks.
#'        `NULL` (the default) for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over the features of all the levels
#'        together, `'level'` within each level alone.
#'        `reject` comes from \eqn{W}, not from `p_adjusted`: it is each
#'        level's own, either way.
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `c("fastancom", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [fastancom_plots]) with
#'   a row per feature and comparison, in the order of `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the comparison. For a numeric term or a factor of two
#'     levels, its design column, as [stats::model.matrix()] names it
#'     (`'groupb'`, `'age'`). For a factor of more levels, first the global
#'     test of all its levels (the term's name, `'status'`), then each level
#'     against the reference level (`'statusb'`, `'statusc'`), then each
#'     other pair of levels (`'statusc - statusb'`).
#'   * `log2_fc`: the log2 fold change against the reference set (`NaN`
#'     for a global test).
#'   * `se`: its standard error (`NaN` for a global test).
#'   * `statistic`: `log2_fc / se`, a t statistic; for a global test, the F
#'     statistic of the feature's coefficients against the reference set's.
#'   * `w`: the number of other features whose log ratio with this one
#'     differs significantly (integer, `0` to \eqn{D - 1}).
#'   * `p_value`: the t-test of `log2_fc`, or the global F-test, on \eqn{n
#'     - p} degrees of freedom.
#'   * `p_adjusted`: adjusted with `p_adjust`, per comparison.
#'   * `reject`: `TRUE` for the features declared differentially abundant,
#'     from \eqn{W} (fastANCOM's `REJECT`; see **Details**), not from
#'     `p_adjusted`. For decisions from the p-values instead, use
#'     `p_adjusted <= alpha`.
#'
#'   Attributes: `method` (`'fastancom'`), `formula`, `term` (the term of
#'   interest), `design` (the model matrix), `alpha`, `detect_rate`,
#'   `ref_rate`, `p_adjust`, `pseudocount` (the value added; `0` for none),
#'   `log_base` (`2`), `dof` (\eqn{n - p}), `cutoff` (per comparison, the
#'   smallest \eqn{W} that is rejected), `reference` (per comparison, the
#'   features of the reference set), `coef` (features \eqn{\times} design
#'   columns: each feature's own log2 coefficients, fastANCOM's marginal
#'   `beta`) and `mean` (each feature's mean log2 abundance). [plot()] draws
#'   the \eqn{W} of the features, a volcano plot, an MA plot, a forest plot
#'   or a rank plot ([fastancom_plots]).
#'
#' @details
#' **Log ratios from marginal models.** With \eqn{L_k = \log_2(x_k + c)}
#' the logs of feature \eqn{k}'s abundances (\eqn{c} the pseudocount) and
#' \eqn{X} the design (\eqn{n} samples, \eqn{p} columns), each feature gets
#' its own least squares fit, \eqn{L_k = X b_k + e_k}. Because every
#' feature has the same design, the fit of the log ratio \eqn{L_k - L_j} is
#' the difference of the two fits: coefficients \eqn{b_k - b_j}, residuals
#' \eqn{e_k - e_j}. So the test of the term of interest on any log ratio,
#' which ANCOM would fit separately for each of the \eqn{D(D - 1)/2} pairs,
#' follows from the \eqn{D} fits: a t-test on \eqn{n - p} degrees of
#' freedom, with variance \eqn{c_{xx} \lVert e_k - e_j \rVert^2 / (n - p)}
#' (\eqn{c_{xx}} the term's entry of \eqn{(X^\top X)^{-1}}), or for a
#' factor of more than two levels the F-test of all its coefficients.
#' \eqn{W_k} is the number of features \eqn{j} with \eqn{p_{kj} <}
#' `alpha`, with no adjustment. These are exactly ANCOM's tests: without
#' covariates and for a categorical term, \eqn{W} is [ancom()]'s with
#' `sig_test = 'anova'` and `p_adjust = 'none'`.
#'
#' **Decisions.** A feature is rejected when \eqn{W_k \ge} `detect_rate`
#' \eqn{\times D}, or when ANCOM's own empirical cutoff (Mandal et al.
#' 2015) detects it and \eqn{W_k \ge D/2}. That cutoff takes \eqn{c_0 =
#' \max(W)/D} and the five cutoffs \eqn{c_0 - 0.05, \ldots, c_0 - 0.25};
#' with \eqn{\pi_i} the proportion of features with \eqn{W \ge D c_i} and
#' \eqn{\delta_i = |\pi_i - \pi_{i+1}|}, it chooses \eqn{c_1} if
#' \eqn{\delta_1, \delta_2, \delta_3 < 0.02}, else \eqn{c_2} if only
#' \eqn{\delta_1 \ge 0.02} of them, else \eqn{c_3} if \eqn{\delta_2 \ge
#' 0.02} and \eqn{\delta_3, \delta_4 < 0.02}, else \eqn{c_4}; and detects
#' the features with \eqn{W} at least the smallest \eqn{W \ge D \nu}. It
#' detects nothing for fewer than 10 features or when \eqn{c_0 < 0.26}. The
#' result's `cutoff` attribute gives the resulting smallest rejected
#' \eqn{W}.
#'
#' **Log fold changes.** The reference set \eqn{R} is the `ref_rate`
#' \eqn{\times D} features (rounded down, at least one) with the smallest
#' \eqn{W}, ties in the order of `counts`: those whose abundance most likely
#' didn't change. Each feature's log2 fold change is its
#' coefficient less the reference set's mean, \eqn{b_k - \bar b_R}: the
#' coefficient of the log ratio of the feature to the geometric mean of the
#' reference set. Its standard error comes from the residuals \eqn{e_k -
#' \bar e_R} in the same way, and its p-value from the t distribution on
#' \eqn{n - p} degrees of freedom. A feature alone in the reference set has
#' a log2 fold change of 0 and no p-value (`NaN`).
#'
#' **Differences from fastANCOM.** The results are those of fastANCOM
#' 0.0.4's `fastANCOM()` (to about \eqn{10^{-12}}; \eqn{W} and `reject`
#' identical) with `zero_cut = 1` and `pseudo = 0.5` given, and `p_adjust =
#' 'BH'`, for a numeric term or a factor of two levels, except that:
#'
#' * fastANCOM's standard errors take the reference set's mean residuals
#'   as their sum divided by `ref_rate` \eqn{\times D}, not by the size of
#'   the set, while its log2 fold changes divide by the size; they agree
#'   when `ref_rate` \eqn{\times D} is a whole number (or below 1).
#'   `fastancom()` divides by the size for both, so that `se` is the
#'   standard error of `log2_fc`.
#' * With covariates, fastANCOM tests on \eqn{n - 2} degrees of freedom
#'   (as if there were none) while estimating the variances on \eqn{n - p};
#'   `fastancom()` uses \eqn{n - p} for both, as a linear model does. The
#'   log fold changes and standard errors are the same; the p-values,
#'   \eqn{W} and decisions can differ.
#' * fastANCOM's filters (`zero_cut`, `lib_cut`), structural zeros
#'   (`struc_zero`), outlier removal (`outlier`) and random effects
#'   (`rand`) are not carried over: filter `counts` first.
#' * `pseudocount = "auto"` adds nothing to a table without zeros (fastANCOM
#'   adds `pseudo = 0.5` always).
#' * Covariates may be any columns of `data` (fastANCOM: a numeric matrix
#'   `Z`), coded as in [linda()].
#' * For a factor of more than two levels, fastANCOM 0.0.4's `global` and
#'   pairwise comparisons fail with an error on every input tried, so these
#'   are mieco's own: the F-test of all the term's coefficients for the
#'   global test (\eqn{W} as [ancom()]'s with `sig_test = 'anova'` without
#'   covariates), and each pair of levels as a contrast of the same fits
#'   (the variance from all the samples, as in a linear model).
#'
#' **Computation.** The \eqn{D} fits use one QR decomposition of the
#' design; the \eqn{D(D - 1)/2} tests then take \eqn{O(n)} each, in
#' parallel C, without forming any log ratio or the \eqn{D \times D}
#' covariance matrix. Results are identical for any number of `cpus`.
#'
#' In benchmarks on real data, fastANCOM was the only microbiome-specific
#' method that controlled false discoveries at a relatively high
#' sensitivity (Wirbel et al. 2024), though with a lower sensitivity than
#' others in Pelto et al. (2025).
#'
#' @section Same names in other packages:
#'   fastANCOM (an R package on GitHub) has `fastANCOM()`, the original.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('zhou2022a', 'mandal2015', 'wirbel2024', 'pelto2025')`
#'
#' @seealso [da_test()], [ancom()], [ancombc()], [linda()],
#'   [replace_zeros()].
#'
#' @export
#' @examples
#'     # fastANCOM's example: 60 samples, 100 features; the first 10
#'     # are more abundant in group 1.
#'     set.seed(123)
#'     x <- matrix(rpois(100 * 60, 10), 60)
#'     b <- rnorm(10, 4)
#'     x[31:60, 1:10] <- t(t(x[31:60, 1:10]) * 2^b)
#'     colnames(x) <- paste0('f', 1:100)
#'     grp <- rep(c(0, 1), each = 30)
#'
#'     res <- fastancom(x, groups = grp, pseudocount = 0.5)
#'     res
#'     plot(res)
#'     plot(res, type = 'volcano')
#'
#'     # A covariate, and three groups.
#'     meta <- data.frame(
#'       grp = rep(c('a', 'b', 'c'), each = 20),
#'       age = round(runif(60, 20, 60)) )
#'     fastancom(x, ~ grp + age, meta, term = 'grp', pseudocount = 0.5)
#'
fastancom <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, margin = 1L,
    pseudocount = 'auto', zeros = NULL, alpha = 0.05, detect_rate = 0.7, ref_rate = 0.05,
    p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('fastancom')
}


#' Plots of fastANCOM Results
#'
#' `plot()` of a [fastancom()] result calls [plot_dotchart()] by default;
#' [plot_volcano()], [plot_ma()], [plot_forest()] and [plot_rank()] are also
#' available (see [da_plots] for what they share).
#'
#' Views of a [fastancom()] result for one comparison, with the features
#' declared differentially abundant (`reject = TRUE`) highlighted:
#'
#' * [plot_dotchart()]: a dot chart of the features' \eqn{W}, those with
#'   the largest at the top, with a dashed line at the smallest \eqn{W}
#'   that is rejected (the `cutoff` attribute).
#' * [plot_volcano()]: the log2 fold change against the adjusted p-value.
#' * [plot_ma()]: the log2 fold change against the mean log2 abundance.
#' * [plot_forest()]: the log2 fold changes and their confidence intervals
#'   of the `n_features` most significant features.
#' * [plot_rank()]: every feature's log2 fold change, sorted.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which comparison to plot, as named in the result's
#'   `covariate` column. Defaults to the global test of the term of
#'   interest when there is one, else to its first column.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `n_features`: For [plot_dotchart()]: how many features to show, those with the
#'   largest \eqn{W}; for [plot_forest()], those with the smallest adjusted
#'   p-values. Default `30`; `Inf` for all.
#' * `conf_level`: For [plot_forest()]: the confidence level of the
#'   intervals. Default `0.95`.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `...`: Passed on to [graphics::dotchart()] ([plot_dotchart()]) or
#'   [graphics::plot.default()], such as `main`, `sub`, `xlab` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @details
#' Log fold changes are in log2, against the reference set (see
#' [fastancom()]). In the volcano plot, the y axis is \eqn{-\log_{10}} of
#' `p_adjusted`, with a dashed line at `alpha`; fastANCOM's decisions come
#' from \eqn{W}, so the highlighted features needn't be those above the
#' line. The forest plot's bars are \eqn{\mathrm{log2\_fc} \pm
#' q\,\mathrm{se}}, with \eqn{q} the \eqn{(1 + }`conf_level`\eqn{)/2}
#' quantile of the t distribution with the result's `dof`, not adjusted for
#' testing many features.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name fastancom_plots
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(20 * 40, 40), 20, 40)
#'     x[11:20, 1:4] <- x[11:20, 1:4] * 5
#'     res <- fastancom(x, groups = rep(c('a', 'b'), each = 10))
#'     plot(res)
#'     plot(res, type = 'volcano')
#'     plot(res, type = 'forest', n_features = 10)
NULL


# The plots of fastancom() results (?fastancom_plots).
plot_mieco_fastancom <- function (
    x, covariate = NULL, type = c('dotchart', 'volcano', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, conf_level = 0.95, numerator = NULL,
    denominator = NULL, ... ) {


  type <- test_plot_type(type, c('dotchart', 'volcano', 'ma', 'forest', 'rank'))
  if (is.null(covariate)) {
    g <- attr(x, 'term', exact = TRUE)
    covariate <- if (is.character(g) && length(g) == 1L && g %in% x$covariate) g
                 else da_rank_covariate(x, NULL)
  }
  covariate <- da_rank_covariate(x, covariate)

  r <- x[x$covariate == covariate, , drop = FALSE]
  D <- nrow(r)

  if (type == 'dotchart') {
    rank_only(type, numerator, denominator)
    cut <- attr(x, 'cutoff', exact = TRUE)
    cut <- if (covariate %in% names(cut)) cut[[covariate]]
    plot_ranked(
      r$w, r$feature, r$reject, n_features, list(...),
      main = plot_title(x, paste('W of', da_method_name(attr(x, 'method', exact = TRUE)))),
      xlab = sprintf('W (of %d log ratios): %s', D - 1, covariate),
      xlim = c(0, max(D - 1, 1)),
      line = cut )
    return (invisible(x))
  }

  if (!any(is.finite(r$log2_fc)))
    stop_input(
      '`covariate = "', covariate, '"` is a global test, with no log2 fold ',
      'changes: use plot_dotchart(), or a pairwise comparison.', arg = 'covariate' )

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')

  q <- core_qt((1 + conf_level) / 2, attr(x, 'dof', exact = TRUE))

  da_plot(
    x, labels, n_features, list(...),
    est = r$log2_fc, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    lo = r$log2_fc - q * r$se, hi = r$log2_fc + q * r$se,
    what     = covariate,
    est_lab  = lfc_label(x),
    interval = sprintf('unadjusted %s confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )

  invisible(x)
}
