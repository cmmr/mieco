# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' limma and limma-voom: Moderated t-tests per Feature
#'
#' Linear models per feature with limma's empirical Bayes moderation of
#' the residual variances (Smyth 2004): `limma()` on a normalized table,
#' and `limma_voom()` on counts, with voom's precision weights (Law et al.
#' 2014).
#'
#' @inheritParams da_lm
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. For `limma_voom()`, counts (whole numbers are not
#'        required, but the column totals must be library sizes: not
#'        proportions, CPM or rarefied values).
#'
#' @param zeros  `limma()` only: a zero replacement to use instead of a
#'        pseudocount, the name of a method of [replace_zeros()] (`"mult"`,
#'        `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). The model
#'        is then fitted to `replace_zeros(counts, zeros, margin = margin)`,
#'        proportions without zeros, which need no pseudocount; so `zeros`
#'        can't be given with `pseudocount`. [da_sensitivity()] varies it.
#'        Default: `NULL` (no replacement).
#'
#' @param contrast  `NULL` (the default) to test every coefficient of the
#'        design except the intercept, each against zero; or two levels of
#'        a categorical variable, `c(treatment, reference)` (of `groups`, or
#'        else the first factor of `formula` that has both), to test their
#'        difference (limma's `contrasts.fit()`).
#'
#' @param norm  For `limma_voom()`: the library-size normalization, by
#'        name: `'tmm'` (the default: edgeR's TMM factors, Robinson &
#'        Oshlack 2010, as `normLibSizes()`), `'none'` (the column totals),
#'        or another size-factor norm of [size_factors()] (`'rle'`,
#'        `'rle_poscounts'`, `'css'`, `'gmpr'`), whose factors \eqn{s_i}
#'        become edgeR-style normalization factors \eqn{s_i / N_i}, scaled
#'        to a geometric mean of 1. (`'rle'` takes DESeq2's median of log
#'        ratios, edgeR's `"RLE"` the median of ratios: they differ slightly
#'        when an even number of features is positive in every sample.) For `limma()`: any `norm` of
#'        [normalize()] (default `'log'`: log relative abundances with the
#'        pseudocount rule below; see **Normalization**).
#'
#' @param filter  `TRUE` (the default) to keep only the features with
#'        enough counts first, as edgeR's `filterByExpr()` with its
#'        defaults (see **Filtering**); filtered features are reported with
#'        `NaN` statistics, never rejected, and flagged in the `filtered`
#'        attribute. `FALSE` keeps every feature.
#'
#' @param span  The span of voom's lowess curve (a proportion of the
#'        features). `"auto"` (the default) chooses it from the number of
#'        features \eqn{G} kept, as limma 4: \eqn{0.3 + 0.7 (50 / G)^{1/3}},
#'        or 1 for \eqn{G \le 50}, and says which, to 3 digits (see
#'        [mieco_conditions]); `NULL` is the same. limma before version 3.61 (and Nearing et
#'        al. 2022) used `0.5`.
#'
#' @param trend  For `limma()`: `TRUE` to let the prior variance depend on
#'        each feature's mean value (*limma-trend*: limma's `eBayes(trend =
#'        TRUE)`), `FALSE` (the default) for one prior variance.
#'
#' @param conf_level  The confidence level of the intervals `ci_lower`,
#'        `ci_upper` (moderated \eqn{t}, as limma's `topTable(confint =
#'        TRUE)`). Default `0.95`.
#'
#' @param p_adjust  How to adjust the p-values for testing many features,
#'        within each covariate: any method of [stats::p.adjust()]. Default
#'        `'BH'`, as limma's `topTable()` (mieco's other DA methods
#'        default to `'holm'`).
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
#'   `c("limma_voom", "da", "features")` or `c("limma", "da", "features")`
#'   (see [mieco_kinds]; its plots are described in [limma_voom_plots])
#'   with a row per feature and tested covariate (each design column but
#'   the intercept; or one row per feature for a `contrast`):
#'
#'   * `feature`, `covariate`: as the design's column names
#'     ([stats::model.matrix()]), or the contrast, such as `"status: case
#'     vs control"`.
#'   * `log2_fc` (`limma_voom()`) or `estimate` (`limma()`): the
#'     coefficient, limma's `logFC`; in log2 counts per million for
#'     `limma_voom()`, in `norm` units for `limma()`.
#'   * `ci_lower`, `ci_upper`: its confidence interval.
#'   * `t`, `df_total`: the moderated t-statistic and its degrees of
#'     freedom.
#'   * `ave_expr`: the feature's mean log2 CPM (`limma_voom()`) or mean
#'     normalized value (`limma()`), limma's `AveExpr`.
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'
#'   Attributes: `method`, `formula`, `term` (the term of interest, or
#'   `NULL`), `contrast`, `design`,
#'   `norm`; `df_prior` and `s2_prior` (limma's `df.prior` and `s2.prior`:
#'   one prior variance, or one per feature with `trend = TRUE`); per
#'   feature `s2_post` (the moderated variances), `df_residual` and `mean`
#'   (= `ave_expr`); `f_test`, a data frame of the moderated F-test of all
#'   the columns of the term of interest at once (`term`, else the first
#'   term; limma's `topTable(coef = )` F, with columns `feature`, `f`,
#'   `df1`, `df2` (\eqn{d_0 + d_g}, which unlike `df_total` limma doesn't
#'   cap), `p_value`, `p_adjusted`, `reject`; `NULL` with a `contrast`); `conf_level`, `alpha`, `p_adjust` and `log_base` (2 for
#'   `limma_voom()`; for `limma()`, `exp(1)` with a log norm, else `NA`).
#'   `limma_voom()` adds `filtered` (per feature), `lib_size` (the
#'   effective library sizes) and `norm_factors`, `span`, and voom's
#'   mean-variance points and curve, `voom_xy` and `voom_line` (data
#'   frames of `x`, `y`; limma's `voom.xy`, `voom.line`). `limma()` adds
#'   `pseudocount` and `trend`.
#'
#' @details
#' **The model.** For each feature \eqn{g}, the values \eqn{y_g} (one per
#' sample) are fitted by least squares to the design \eqn{X} of `formula`
#' (treatment contrasts, as [da_lm()]), giving coefficients \eqn{\hat
#' \beta_g}, their unscaled standard deviations \eqn{u_{gj}} (the square
#' roots of the diagonal of \eqn{(X^\top W_g X)^{-1}}) and a residual
#' variance \eqn{s_g^2} on \eqn{d_g} degrees of freedom. The variances are
#' then moderated (Smyth 2004): they are taken to be scaled \eqn{\chi^2}
#' draws around true variances that follow a scaled inverse \eqn{\chi^2}
#' prior with \eqn{d_0} degrees of freedom and scale \eqn{s_0^2}, estimated
#' from all features' \eqn{s_g^2} by the moments of \eqn{\log s_g^2}
#' (limma's `fitFDist()`). Each feature's posterior variance \eqn{\tilde
#' s_g^2 = (d_0 s_0^2 + d_g s_g^2) / (d_0 + d_g)} replaces \eqn{s_g^2} in
#' the t-statistic, \eqn{t_{gj} = \hat\beta_{gj} / (u_{gj} \tilde s_g)},
#' on \eqn{d_0 + d_g} degrees of freedom (at most the features' total).
#' Features with few samples borrow strength from the others, so the test
#' is more powerful than [da_lm()]'s ordinary t-test when samples are few.
#' The moderated F-test (`f_test`) tests several coefficients at once
#' from their t-statistics and the correlation of the coefficients.
#'
#' **limma-voom.** Counts are turned into log2 counts per million, \eqn{y
#' = \log_2\{(x + 0.5) / (L + 1) \times 10^6\}} with the effective library
#' sizes \eqn{L} (TMM by default). A first least-squares fit per feature
#' gives the square root of its residual standard deviation, and a
#' [stats::lowess()] curve of those against each feature's average log
#' count (its mean \eqn{y} plus the mean \eqn{\log_2(L + 1)}, minus
#' \eqn{\log_2 10^6}; features with no counts left out) captures how
#' variability falls with abundance. Each observation's fitted log count
#' is read off the curve (interpolated linearly, constant beyond its ends)
#' to predict its standard deviation \eqn{\sigma}, and its weight is
#' \eqn{1/\sigma^4}: the features are then fitted again by weighted least
#' squares, and moderated as above. `plot(x, type = 'voom')` shows the
#' curve.
#'
#' **Filtering.** `filter = TRUE` keeps the features that have at least
#' 10 counts, in counts per million of the samples' totals \eqn{N}, in at
#' least \eqn{k} samples (\eqn{x_i 10^6 / N_i \ge 10 \cdot 10^6 /
#' \mathrm{median}(N)}), and a total of at least 15: \eqn{k} is the
#' smallest group size, or more generally the smallest inverse leverage of
#' the design, and for \eqn{k > 10}, \eqn{10 + 0.7 (k - 10)}, at most 40
#' (edgeR 5's `filterByExpr()`). It uses the design only for \eqn{k}, so
#' it doesn't favour any comparison. Library sizes and normalization are
#' then computed over the kept features, as the edgeR User's Guide does
#' (`keep.lib.sizes = FALSE`).
#'
#' **Normalization (`limma()`).** `limma()` fits the `norm`-transformed
#' table as it is. Wirbel et al. (2024) ran limma on log relative
#' abundances (`norm = 'log'`, the default) and found it among the few
#' methods that controlled false discoveries. With `norm = 'rclr'`, zeros
#' are missing, so features have their own residual degrees of freedom,
#' and the prior is then estimated as limma 4's `eBayes()` does by default
#' for unequal df, by `fitFDistUnequalDF1()` (weighted moments for the
#' scale, profile maximum likelihood for \eqn{d_0}, a weighted lowess trend
#' with `trend = TRUE`; see [edger()]); with equal df, by the original
#' moment estimator (`fitFDist()`).
#'
#' **Benchmarks.** On microbiome data, limma-voom called the most
#' significant features of all methods on unfiltered tables and had high
#' false discovery rates under random labels in 5 of 8 unfiltered
#' datasets, but behaved after a 10% prevalence filter, and was the second
#' most consistent method across studies (Nearing et al. 2022, with TMM);
#' Hawinkel et al. (2019) found it controlled the FDR in non-parametric
#' simulations but not in all parametric ones. Keep `filter = TRUE`, or
#' filter by prevalence first, and compare with [da_sensitivity()],
#' [da_lm()] and `limma()`, which Wirbel et al. (2024) found well behaved.
#' Like the other DA methods here, these compare abundances relative to
#' each sample's (normalized) total, not absolute abundances.
#'
#' **Differences from limma.** Every covariate is tested at once (limma's
#' `topTable()` reports one `coef` per call); every feature is reported,
#' filtered ones flagged; `filter = TRUE` by default (limma leaves
#' filtering to the user); `p_adjust` within each covariate over the
#' unfiltered features, as `topTable()`. Not offered: limma's B-statistic
#' (`lods`), `robust = TRUE` (Phipson et al. 2016), `voomLmFit()` (limma
#' 4's recommended voom, with sample weights), blocking, array or sample
#' weights, `treat()`, and the TMMwsp normalization.
#'
#' **Agreement with limma.** Matched to limma 4.0.0 (and its `voom()`
#' with limma 3.58's `span = 0.5`) on designed and simulated tables: voom's
#' weights, curve and span, the coefficients, standard errors, prior
#' degrees of freedom and variance (with and without `trend`), moderated t
#' and F, and the p-values agree to about \eqn{10^{-10}} (where features
#' have different residual degrees of freedom, the prior's are the maximum
#' of their likelihood here, and limma's within its search's tolerance of
#' it: a few percent when they are in the thousands). The details the
#' documentation leaves open were settled from limma's and edgeR's
#' outputs: features with a residual variance of 0 or below
#' \eqn{10^{-5}} times the median are raised to it for the prior only;
#' features without residual degrees of freedom get the prior variance;
#' `trend = TRUE` fits a natural cubic spline with 1, 2 or 3 degrees of
#' freedom for 3-5, 6-29 or 30 and more features (at most the number of
#' distinct means minus one).
#'
#' **Computation.** The per-feature fits run in parallel, each feature on
#' its own (one QR decomposition of the design for `limma()`, a weighted
#' one per feature for `limma_voom()`, whose weights are never stored);
#' voom's curve and the empirical Bayes step run once, in a fixed order.
#' Results are identical for any number of `cpus`.
#'
#' @inheritSection pseudocount_section Pseudocount
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('smyth2004', 'law2014', 'ritchie2015', 'phipson2016', 'chen2016a', 'robinson2010b', 'nearing2022', 'hawinkel2019', 'wirbel2024')`
#'
#' @seealso [da_test()], [da_lm()], [deseq2()], [da_sensitivity()],
#'   [size_factors()], [limma_voom_plots].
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
#'     res <- limma_voom(x, groups = grp, cpus = 1)
#'     res
#'     plot(res)
#'     plot(res, type = 'voom')
#'
#'     # limma-trend on log relative abundances.
#'     limma(x, groups = grp, trend = TRUE, cpus = 1)
#'
limma_voom <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, contrast = NULL,
    margin = 1L, norm = 'tmm', filter = TRUE, span = 'auto', conf_level = 0.95,
    alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('limma_voom')
}


#' @rdname limma_voom
#' @export
limma <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, contrast = NULL,
    margin = 1L, norm = 'log', pseudocount = 'auto', zeros = NULL,
    trend = FALSE,
    conf_level = 0.95, alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('limma')
}


#' Plots of limma and limma-voom Results
#'
#' `plot()` of a [limma_voom()] result draws [plot_volcano()] by default;
#' [plot_ma()], [plot_forest()], [plot_rank()] and [plot_voom()] are also
#' available; a [limma()] result has all but [plot_voom()] (see [da_plots]
#' for what they share):
#'
#' * [plot_volcano()]: the coefficient against the adjusted p-value.
#' * [plot_ma()]: the coefficient against the feature's mean (`ave_expr`:
#'   log2 counts per million for [limma_voom()]).
#' * [plot_forest()]: the coefficients and their confidence intervals (the
#'   result's `conf_level`) of the `n_features` most significant features.
#' * [plot_rank()]: every feature's coefficient, sorted.
#' * [plot_voom()] ([limma_voom()] only): limma's `voom(plot = TRUE)`: each
#'   feature's \eqn{\sqrt{\sigma}} (the square root of its residual
#'   standard deviation before weighting) against its average log2 count,
#'   with the lowess curve that gives the weights.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's coefficients to plot, as named in the
#'   result's `covariate` column. Defaults to the first column of the term
#'   of interest (the `term` attribute), or else to the first covariate.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values (ties in the table's order).
#'   Default `30`; `Inf` for all.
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
#' @name limma_voom_plots
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(80, 1, 6))
#'     x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
#'     x[7:12, 1:6] <- x[7:12, 1:6] * 4
#'     res <- limma_voom(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(res, type = 'voom')
NULL


# The plots of limma_voom() and limma() results (?limma_voom_plots).
plot_mieco_limma_voom <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank', 'voom'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank', 'voom'))
  limma_plot(x, covariate, labels, n_features, numerator, denominator, list(...))
  invisible(x)
}


plot_mieco_limma <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  limma_plot(x, covariate, labels, n_features, numerator, denominator, list(...))
  invisible(x)
}


# The shared DA plots of a limma result.
limma_plot <- function (x, covariate, labels, n_features, num, den, args) {
  voom      <- is_mieco(x, 'limma_voom')
  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  est <- if (voom) r$log2_fc else r$estimate
  da_plot(
    x, labels, n_features, args,
    est = est, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    lo = r$ci_lower, hi = r$ci_upper,
    what     = covariate,
    est_lab  = if (voom) lfc_label(x) else da_effect_label(x, 'Coefficient'),
    interval = sprintf('%s confidence intervals', plot_pct(attr(x, 'conf_level', exact = TRUE))),
    num = num, den = den )
}
