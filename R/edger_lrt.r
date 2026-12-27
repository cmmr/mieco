# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' edgeR: Likelihood-Ratio and Exact Tests per Feature
#'
#' edgeR's classic tests with per-feature negative binomial dispersions,
#' estimated by weighted likelihood empirical Bayes (`estimateDisp()`;
#' McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()` runs
#' `glmFit()` and `glmLRT()` (likelihood-ratio tests of negative binomial
#' GLMs, any design); `edger_exact()` runs the classic `exactTest()` of two
#' groups (Robinson & Smyth 2008), the test of most microbiome benchmarks.
#' edgeR recommends its quasi-likelihood tests, [edger()], over both.
#'
#' @inheritParams edger
#'
#' @param groups  For `edger_lrt()`: as [edger()]. For `edger_exact()`:
#'        the grouping to compare, the name of a column of `data` or one
#'        value per sample; two groups, or pick two with `contrast`.
#'
#' @param term  For `edger_lrt()`, with `formula`: the name of its term of
#'        interest, as [edger()].
#'
#' @param contrast  For `edger_lrt()`: as [edger()]. For `edger_exact()`:
#'        `NULL` (the default) when `groups` has exactly two groups (the
#'        first, sorted or the first factor level, is the reference), or two
#'        groups `c(treatment, reference)`. Every group's samples enter the
#'        dispersions, as edgeR's `exactTest(pair = )`.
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
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `c("edger_lrt", "da", "features")` or `c("edger_exact", "da",
#'   "features")` (see [mieco_kinds]; its plots are described in
#'   [edger_lrt_plots]) with a row per feature and tested covariate
#'   (`edger_lrt()`: each design column but the intercept, or the
#'   contrast; `edger_exact()`: the two groups):
#'
#'   * `feature`, `covariate`: as [edger()]; for `edger_exact()`, such as
#'     `"group: case vs control"`.
#'   * `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).
#'   * `log_cpm`: the feature's average log2 counts per million, edgeR's
#'     `logCPM`.
#'   * `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1
#'     degree of freedom.
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'
#'   Attributes: `method`, `formula`, `term` (the term of interest, or
#'   `NULL`) and `design` (`edger_lrt()`), `groups` (`edger_exact()`: each
#'   sample's group), `contrast`, `norm`, `filtered` (per feature), `lib_size`
#'   (the effective library sizes), `norm_factors`; the dispersions:
#'   `dispersion` (the common dispersion), and per feature `trended`,
#'   `tagwise` (the dispersions used in the tests) and `mean` (the average
#'   log2 CPM, at the common dispersion); `prior_df` and `prior_n` (the
#'   empirical Bayes weight: `prior_df` over the residual degrees of
#'   freedom), `span` (the trend's); for `edger_lrt()`, `lr_test`: the
#'   likelihood-ratio test of all the columns of the term of interest at
#'   once (as [edger()]'s `f_test`, with columns `feature`, `lr`, `df`,
#'   `p_value`, `p_adjusted`, `reject`); `alpha`, `p_adjust` and
#'   `log_base` (2).
#'
#' @details
#' **Dispersions** (`estimateDisp()`). Each feature's log-likelihood is
#' computed on a grid of 21 dispersions, \eqn{0.1 \times 2^k} for \eqn{k =
#' -10, \ldots, 10}: the Cox-Reid adjusted profile likelihood of its GLM
#' (`edger_lrt()`), or the conditional likelihood of its quantile-adjusted
#' pseudo-counts within each group (`edger_exact()`; Robinson & Smyth
#' 2008), using the features with at least 5 counts in total. The common
#' dispersion maximizes the summed likelihood; the *trended* dispersions
#' maximize the likelihoods smoothed over the average log CPM (a local
#' average, edgeR's default `"locfit"` trend); and each feature's *tagwise*
#' dispersion maximizes its own log-likelihood plus \eqn{n_0} times the
#' smoothed one, \eqn{n_0} = `prior_n` set by limma's `squeezeVar()` from
#' the deviances at the trended dispersions. Maxima are found on cubic
#' splines through the grid. Features with fewer than 5 counts get the
#' trend's value at the least abundant feature used.
#'
#' **Tests.** `edger_lrt()` refits each feature's GLM without the
#' coefficient (or contrast) at its tagwise dispersion and compares the
#' deviances with a \eqn{\chi^2_1} distribution. `edger_exact()` rescales
#' the counts to equal library sizes (pseudo-counts) and computes the
#' probability of a split of the feature's total at least as uneven as the
#' observed one, given the total (two-sided: twice the smaller tail), with
#' a beta approximation when both groups' totals exceed 900.
#'
#' **Filtering and normalization** as [edger()] (`filterByExpr()` and
#' TMM by default).
#'
#' **Benchmarks.** As [edger()]: edgeR's false discovery rate is inflated
#' on microbiome data (Nearing et al. 2022, who ran `exactTest()`;
#' Hawinkel et al. 2019; Weiss et al. 2017). The likelihood-ratio and exact
#' tests treat the dispersions as known; edgeR's quasi-likelihood tests
#' ([edger()]) account for their uncertainty and are edgeR's recommendation.
#'
#' **Differences from edgeR.** Every covariate is tested at once; every
#' feature is reported, filtered ones flagged; `filter = TRUE` by default.
#' GLMs other than one-way layouts are fitted to convergence (edgeR stops
#' its iterations at a tolerance of \eqn{10^{-6}}), so for such designs
#' the dispersions and statistics can differ from edgeR's by about
#' \eqn{10^{-4}} relative (for one-way layouts and `edger_exact()`, they
#' agree to about \eqn{10^{-6}}: edgeR's searches for `edger_exact()`'s
#' common dispersion and the prior's degrees of freedom stop near the maxima,
#' and mieco's are at them). Not offered: `robust = TRUE` for the
#' dispersions, other trend methods, prior or observation weights,
#' `glmTreat()`, and the TMMwsp normalization.
#'
#' **Computation.** Each feature's fits run in parallel; the sums, the
#' trend and the empirical Bayes step run in a fixed order, so results are
#' identical for any number of `cpus`.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('mccarthy2012', 'chen2014', 'robinson2008', 'robinson2007', 'robinson2010a', 'nearing2022', 'hawinkel2019', 'weiss2017')`
#'
#' @seealso [edger()], [da_test()], [limma_voom()], [deseq2()],
#'   [edger_lrt_plots].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(80, 1, 6))
#'     x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
#'     x[7:12, 1:6] <- x[7:12, 1:6] * 4
#'     colnames(x) <- paste0('f', 1:80)
#'     grp <- rep(c('control', 'case'), each = 6)
#'
#'     res <- edger_lrt(x, groups = grp, cpus = 1)
#'     res
#'     plot_dispersion(res)
#'
#'     ex <- edger_exact(x, groups = grp, cpus = 1)
#'     head(ex)
#'
edger_lrt <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, contrast = NULL,
    margin = 1L, norm = 'tmm', filter = TRUE, alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('edger_lrt')
}


#' @rdname edger_lrt
#' @export
edger_exact <- function (
    counts, groups, data = NULL, contrast = NULL, margin = 1L, norm = 'tmm',
    filter = TRUE, alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('edger_exact')
}


#' Plots of edgeR Likelihood-Ratio and Exact Test Results
#'
#' `plot()` of an [edger_lrt()] or [edger_exact()] result draws
#' [plot_volcano()] by default; [plot_ma()], [plot_rank()] and
#' [plot_dispersion()] are also available (see [da_plots] for what they
#' share):
#'
#' * [plot_volcano()]: the log2 fold change against the adjusted p-value.
#' * [plot_ma()]: the log2 fold change against the feature's average log2
#'   counts per million (edgeR's `plotMD()`).
#' * [plot_rank()]: every feature's log2 fold change, sorted.
#' * [plot_dispersion()]: edgeR's `plotBCV()`: the biological coefficient
#'   of variation (the square root of the dispersion) of each feature
#'   (tagwise), the trend and the common value, against the average log
#'   CPM.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's log fold changes to plot, as named in
#'   the result's `covariate` column. Defaults to the first column of the
#'   term of interest (the `term` attribute), or else to the first covariate.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name edger_lrt_plots
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(80, 1, 6))
#'     x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
#'     x[7:12, 1:6] <- x[7:12, 1:6] * 4
#'     res <- edger_exact(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot_dispersion(res)
NULL


# The plots of edger_lrt() and edger_exact() results (?edger_lrt_plots).
plot_mieco_edger_lrt <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'rank', 'dispersion'),
    labels = 10, numerator = NULL, denominator = NULL, ... ) drawn_by_core()


plot_mieco_edger_exact <- plot_mieco_edger_lrt


# edgeR's plotBCV(): the square roots of the tagwise, trended and common
# dispersions against the average log CPM.
edger_plot_bcv <- function (x, args) {
  a  <- attr(x, 'mean', exact = TRUE)
  tg <- attr(x, 'tagwise', exact = TRUE)
  tr <- attr(x, 'trended', exact = TRUE)
  cm <- attr(x, 'dispersion', exact = TRUE)
  if (is.null(a) || is.null(tg) || is.null(tr))  # nocov start
    stop_input('This result has no dispersions: fit it again with this version of mieco.')  # nocov end
  i <- which(is.finite(a) & is.finite(tg) & is.finite(tr))
  plot_do(
    graphics::plot.default, c(list(a[i], sqrt(tg[i])), args),
    list(
      pch = 16, cex = 0.45, col = 'black', las = 1,
      ylim = range(c(0, sqrt(c(tg[i], tr[i], cm))), na.rm = TRUE),
      main = plot_title(x, paste('Dispersions of', da_method_name(attr(x, 'method', exact = TRUE)))),
      xlab = 'Average log2 counts per million',
      ylab = 'Biological coefficient of variation',
      sub  = sprintf(
        'Common dispersion %s; prior df %s',
        format(cm, digits = 3), format(attr(x, 'prior_df', exact = TRUE), digits = 3) ) ),
    legend = plot_legend_spec(
      'right', c('Tagwise', 'Trend', 'Common'), col = c('black', 'blue', 'red'),
      pch = c(16, NA, NA), lty = c(NA, 1, 1), lwd = c(NA, 2, 2) ))
  o <- order(a[i])
  graphics::lines(a[i][o], sqrt(tr[i][o]), col = 'blue', lwd = 2)
  graphics::abline(h = sqrt(cm), col = 'red', lwd = 2)
  invisible()
}
