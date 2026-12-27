# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# DESeq2, written clean room from Love, Huber & Anders (2014), the
# documentation of DESeq2 1.42.1 and PyDESeq2 0.6.0, and both packages'
# outputs; neither's code (LGPL, MIT) was read. How each rule was settled
# from outputs is recorded in plans/deseq2.md. The per-feature work is in
# src/core/deseq2.c.


#' Negative Binomial Models for Differential Abundance (DESeq2)
#'
#' Tests each feature for differential abundance with DESeq2 (Love, Huber &
#' Anders 2014): a negative binomial generalized linear model per feature,
#' with sample size factors and a dispersion shrunk towards a trend shared
#' by all features; Wald or likelihood ratio tests, outlier handling by
#' Cook's distances, and independent filtering. Optionally, log fold
#' changes shrunk with a heavy-tailed prior (apeglm's, Zhu et al. 2019).
#'
#' @inheritParams linda
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Whole numbers only: DESeq2 models counts, not proportions or
#'        normalized values. Features that are zero in every sample get
#'        `NA` results.
#'
#' @param formula  The model, a one-sided formula over the columns of `data`, such as
#'        `~ status + age`, or the same as a string. Every factor (and
#'        character or logical column) is coded with treatment contrasts, its
#'        first level (in sorted order, or a factor's own order) the
#'        reference, as DESeq2 does. Fixed effects only. See [mieco_formula]
#'        for what a formula may hold. `NULL` (the default) is `~ groups`.
#'
#' @param contrast  `NULL` (the default) for a row per feature and design
#'        column (every one but the intercept), or `c(treatment,
#'        reference)`: two levels of a factor of `formula` (`groups`, if it
#'        is one), for a row per feature with the log2 fold change of
#'        `treatment` over `reference` (DESeq2's `results(contrast = c(var,
#'        treatment, reference))`).
#'
#' @param norm  The size factors: `'rle_poscounts'` (the default; DESeq2's
#'        `type = "poscounts"`, which works when every feature has zeros, as
#'        in most microbiome tables), `'rle'` (DESeq2's default median of
#'        ratios, `type = "ratio"`, which needs a feature that is non-zero
#'        in every sample), `'iterate'` (DESeq2's `type = "iterate"`), any
#'        other size factor of [size_factors()] (`'css'`, `'tmm'`,
#'        `'gmpr'`), or a vector of positive size factors, one per sample.
#'
#' @param fit_type  The trend of the dispersions on the mean:
#'        `'parametric'` (the default; \eqn{a_0 + a_1 / \mu}) or `'mean'`
#'        (a constant). See **Dispersions**.
#'
#' @param cooks  `TRUE` (the default) to give a feature with an outlying
#'        count (by Cook's distance; see **Outliers**) the p-value `NA`.
#'
#' @param refit_outliers  `TRUE` (the default) to replace the outlying
#'        counts of samples in cells (design rows) with at least
#'        `min_replicates` samples and refit those features.
#'
#' @param min_replicates  The smallest cell in which outliers are replaced
#'        (DESeq2's `minReplicatesForReplace`). Default `7`; `Inf` for none.
#'
#' @param independent_filter  `TRUE` (the default) to filter the features
#'        by their mean normalized count before adjusting the p-values (see
#'        **Independent filtering**).
#'
#' @param alpha  The significance level behind `reject`, which also sets the
#'        target of the independent filtering (so it changes `p_adjusted`
#'        too). Default `0.05`, as mieco's other methods (DESeq2's
#'        `results()` uses `0.1`).
#'
#' @param p_adjust  How to adjust the p-values over features, per
#'        covariate: `'BH'` (the default, as DESeq2) or any other method of
#'        [stats::p.adjust()]. `NA` p-values are left out of the family.
#'
#' @param reduced  `deseq2_lrt()`: the reduced model, a formula nested in
#'        `formula`, such as `~ 1` or `~ age`. The likelihood ratio test
#'        compares `formula` against it.
#'
#' @param lfc_threshold  A log2 fold change threshold for the Wald tests
#'        (DESeq2's `lfcThreshold`): see `alternative`. Default `0`.
#'
#' @param alternative  The alternative hypothesis of the Wald tests, for a
#'        log2 fold change \eqn{\beta} and `lfc_threshold` \eqn{t}:
#'        `'two.sided'` (the default; \eqn{|\beta| > t}, DESeq2's
#'        `"greaterAbs"`), `'equivalence'` (\eqn{|\beta| < t},
#'        `"lessAbs"`), `'greater'` (\eqn{\beta > t}) or `'less'`
#'        (\eqn{\beta < -t}).
#'
#' @param shrink  `'none'` (the default) or `'apeglm'`, to add log fold
#'        changes shrunk with apeglm's adaptive Cauchy prior (see
#'        **Shrinkage**). The tests are unchanged.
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
#'   `c("deseq2", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [deseq2_plots]) with a
#'   row per feature and covariate (every design column but the intercept;
#'   one per feature with `contrast` or from `deseq2_lrt()`), in the order of
#'   `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the design column, as [stats::model.matrix()] names it
#'     (`'statussick'`, `'age'`); with `contrast`, such as `'status: sick
#'     vs healthy'`; from `deseq2_lrt()`, the terms of `formula` that
#'     `reduced` drops (such as `'status'`).
#'   * `base_mean`: the mean of the feature's normalized counts.
#'   * `log2_fc`: the log2 fold change (the maximum likelihood estimate of
#'     the coefficient, or of the contrast). From `deseq2_lrt()`, of the
#'     last design column that `reduced` drops (or of `contrast`).
#'   * `lfc_se`: its standard error.
#'   * `stat`: the Wald statistic, or the likelihood ratio statistic.
#'   * `p_value`: its p-value; `NA` for features flagged by Cook's
#'     distance and those zero everywhere.
#'   * `p_adjusted`: adjusted with `p_adjust`, per covariate; `NA` also
#'     for the features below the independent filter's threshold.
#'   * `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).
#'   * With `shrink = 'apeglm'`: `log2_fc_shrunk` and `lfc_se_shrunk`, the
#'     posterior mode and standard deviation (log2).
#'
#'   Attributes: `method` (`'deseq2'`), `formula`, `term` (the term of
#'   interest, or `NULL`), `contrast`, `design` (the model matrix), `norm`,
#'   `size_factors` (named by sample), `fit_type` (the trend used: it may
#'   have fallen back to `'mean'`), `trend` (its coefficients `c(a0, a1)`,
#'   or `c(mean = )`), `prior_var` (the prior variance of the log
#'   dispersions), `test`, `alpha`, `p_adjust`, `filter_threshold` (per
#'   covariate, the base mean below which features were filtered; `NA`
#'   without filtering), `log_base` (`2`), with `shrink`, `shrink_scale`
#'   (the Cauchy prior's scale, natural log, per covariate), and per
#'   feature (named by feature): `dispersion` (the final dispersion),
#'   `disp_gene` (gene-wise), `disp_trend`, `disp_map`, `disp_outlier`
#'   (kept its gene-wise dispersion), `cooks_outlier` (p-value set to `NA`),
#'   `refitted` (outliers replaced), `converged` and `mean` (the log2 base
#'   mean). [plot()] draws volcano, MA, forest, rank and dispersion plots of
#'   them ([deseq2_plots]).
#'
#' @details
#' **The model.** The counts \eqn{K_{ij}} of feature \eqn{i} in sample
#' \eqn{j} are negative binomial with mean \eqn{\mu_{ij} = s_j q_{ij}} and
#' variance \eqn{\mu_{ij} + \alpha_i \mu_{ij}^2}, with \eqn{\log q_{ij} =
#' x_j^\top \beta_i}: \eqn{s_j} is the sample's size factor (`norm`),
#' \eqn{\alpha_i} the feature's dispersion, and the coefficients
#' \eqn{\beta_i} (reported in log2) are log fold changes. Size factors
#' make this a relative (compositional) analysis, like mieco's other DA
#' methods, with no further compositional correction. The default
#' `'rle_poscounts'` is the median ratio of each sample's positive counts
#' to the features' geometric means over their positive counts (the
#' DESeq2 vignette's advice for microbiome data, from phyloseq's).
#'
#' **Dispersions.** Each feature's gene-wise dispersion maximizes the
#' Cox-Reid adjusted profile likelihood (McCarthy et al. 2012). A trend on
#' the mean normalized count \eqn{\bar\mu} is fitted to them, either
#' \eqn{a_0 + a_1 / \bar\mu} by a gamma GLM with identity link, refitted
#' without the features whose ratio to the fit is below \eqn{10^{-4}} or at
#' least 15 (`'parametric'`; if that fails, `'mean'` is used, with a
#' warning), or their 0.1%-trimmed mean (`'mean'`). The final (MAP)
#' dispersion adds a normal prior on \eqn{\log \alpha} around the trend,
#' whose variance is the squared MAD of the log residuals less their
#' expected sampling variance \eqn{\psi_1((n - p)/2)} (at least 0.25).
#' Features more than two residual SDs above the trend keep their
#' gene-wise dispersion.
#'
#' **Tests.** The coefficients are fitted by iteratively reweighted least
#' squares, with a tiny ridge penalty (\eqn{10^{-6}} per log2 coefficient)
#' as DESeq2's. The Wald test divides each log2 fold change by its
#' standard error; with `lfc_threshold`, it tests against that threshold.
#' The likelihood ratio test compares the deviances of `formula` and
#' `reduced`, fitted with the same dispersions, to a \eqn{\chi^2}
#' distribution with the difference in their number of columns as degrees
#' of freedom.
#'
#' **Outliers.** Cook's distances measure each count's influence on its
#' feature's fit, against a robust dispersion. A feature whose largest
#' distance (over samples in cells, distinct rows of the design, with at
#' least 3 samples) exceeds the 0.99 quantile of \eqn{F(p, n - p)} gets
#' the p-value `NA`, unless at least 3 samples count more than the sample
#' with that distance. With `refit_outliers`, outlying counts of samples
#' in cells with at least `min_replicates` samples are first replaced by
#' the feature's 20%-trimmed mean of normalized counts times the size
#' factor, and the feature is refitted (with the trend and prior already
#' fitted); only the other cells' samples then count for `NA`.
#'
#' **Independent filtering.** Features with a low mean normalized count
#' rarely reach significance. At 50 quantiles of the base means, the
#' number of rejections at `alpha` is counted after adjusting the p-values
#' of the features above the quantile; the threshold is the lowest whose
#' count is within one residual standard deviation of the maximum of a
#' [stats::lowess()] fit to those counts (Bourgon et al. 2010). Features
#' below it get `p_adjusted = NA`. mieco also filters this way with a
#' `p_adjust` other than BH.
#'
#' **Shrinkage.** With `shrink = 'apeglm'`, each covariate's coefficient
#' (or the contrast's, as the coefficient of the design releveled to its
#' reference) gets a Cauchy prior with scale \eqn{\min(\sqrt{A}, 1)},
#' \eqn{A} the maximum likelihood variance of the true effects given the
#' MLEs and their standard errors; the other coefficients get
#' \eqn{N(0, 15^2)}. The shrunk log2 fold change is the posterior mode, its
#' standard error the posterior SD from the observed information. These
#' are better estimates of effect sizes for ranking and plotting; the
#' tests stay on the MLEs, as DESeq2 recommends.
#'
#' **Benchmarks.** DESeq2 is the most used count model for microbiome
#' data, but in benchmarks on real data it was among the most sensitive
#' and least consistent methods (Pelto et al. 2025, where 10.5% of its
#' unadjusted p-values fell below 0.05 with permuted labels), did not
#' control false discoveries (Wirbel et al. 2024; also Weiss et al. 2017,
#' Hawinkel et al. 2019), and was intermediate in Nearing et al. (2022).
#' Check its findings with [da_sensitivity()] and with the plain tests
#' ([da_wilcoxon()], [da_lm()]).
#'
#' **Differences from DESeq2 and PyDESeq2.** Written from DESeq2 1.42.1's
#' documentation and the outputs of DESeq2 and PyDESeq2 0.6.0 (their code
#' was not read). Given the same dispersions, coefficients, standard
#' errors, statistics, p-values, Cook's distances and the independent
#' filter equal DESeq2's to rounding. Otherwise:
#'
#' * Dispersions are solved to full precision. DESeq2's line search and
#'   PyDESeq2's optimizer stop short (DESeq2's gene-wise estimates are
#'   often 1e-4 to 10% from the optimum), so mieco's dispersions, and
#'   all that follows, differ slightly; their likelihood is never lower.
#' * When the parametric trend fails, mieco uses `'mean'`; DESeq2 a
#'   local regression (locfit), which mieco doesn't offer.
#' * With 3 or fewer residual degrees of freedom, DESeq2 estimates the
#'   prior variance by simulation; mieco by maximum likelihood under the
#'   same model (with a warning). The two differ slightly.
#' * Where IRLS fails (DESeq2 then uses `optim()`), mieco maximizes the
#'   penalized likelihood by Newton steps, to full precision; DESeq2's
#'   leverages for those features (and so their Cook's distances) are
#'   not those of its final fit, mieco's are.
#' * From `deseq2_lrt()`, `log2_fc` is that of the last design column
#'   that `reduced` drops; DESeq2 reports the design's last coefficient
#'   (the same when the tested term comes last in `formula`).
#' * Shrinkage: the prior scale is solved exactly (apeglm finds it to
#'   about 1e-4), and the posterior mode to full precision; refitted
#'   features use their replaced counts (DESeq2's `lfcShrink()` uses the
#'   original counts); a contrast may be shrunk. Not offered: DESeq2's
#'   `type = "normal"` and `"ashr"` shrinkage.
#' * `norm = 'iterate'` follows DESeq2's description (alternating
#'   intercept-only dispersions and a likelihood of the best-fitting 95%
#'   of features), solved to full precision; DESeq2's factors differ by
#'   about 1e-3.
#' * Every covariate is reported at once; `alpha` defaults to 0.05; the
#'   default `norm` is `'rle_poscounts'`. Not offered: `fitType =
#'   "local"` or `"glmGamPoi"`, the VST and rlog transforms, observation
#'   weights, and per-sample normalization factors.
#'
#' **Computation.** The table is read by feature from its sparse form, and
#' every feature's fits run in C, threaded over features (`cpus`); results
#' are identical for any number of threads.
#'
#' @section Same names in other packages:
#' None known: DESeq2's own entry point is `DESeq()`, PyDESeq2's
#' `DeseqDataSet.deseq2()`.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('love2014', 'muzellec2023', 'mccarthy2012', 'zhu2019', 'bourgon2010', 'cleveland1979', 'mcmurdie2014', 'weiss2017', 'hawinkel2019', 'nearing2022', 'wirbel2024', 'pelto2025')`
#'
#' @seealso [da_test()], [size_factors()], [linda()], [da_sensitivity()],
#'   [deseq2_plots].
#'
#' @export
#' @examples
#'     # Counts with a dispersion trend, 5 features 4x higher in 'case'.
#'     set.seed(1)
#'     mu  <- exp(runif(60, 2, 7))
#'     x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
#'                           size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
#'     x[7:12, 1:5] <- x[7:12, 1:5] * 4
#'     meta <- data.frame(trt = rep(c('ctrl', 'case'), each = 6))
#'
#'     deseq2(x, groups = 'trt', data = meta, cpus = 1)
#'
#'     # The same with shrunk log fold changes, and a likelihood ratio test.
#'     res <- deseq2(x, groups = 'trt', data = meta, shrink = 'apeglm', cpus = 1)
#'     head(res$log2_fc_shrunk)
#'     deseq2_lrt(x, ~ trt, meta, reduced = ~ 1, cpus = 1)
deseq2 <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, contrast = NULL,
    margin = 1L, norm = 'rle_poscounts', fit_type = 'parametric',
    cooks = TRUE, refit_outliers = TRUE, min_replicates = 7L,
    independent_filter = TRUE, alpha = 0.05, p_adjust = 'BH',
    lfc_threshold = 0, alternative = 'two.sided',
    shrink = 'none',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('deseq2')
}


#' @rdname deseq2
#' @export
deseq2_lrt <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, reduced = ~ 1,
    contrast = NULL, margin = 1L, norm = 'rle_poscounts',
    fit_type = 'parametric', cooks = TRUE, refit_outliers = TRUE,
    min_replicates = 7L, independent_filter = TRUE, alpha = 0.05,
    p_adjust = 'BH', shrink = 'none',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('deseq2_lrt')
}


#' Plots of DESeq2 Results
#'
#' `plot()` of a [deseq2()] or [deseq2_lrt()] result draws [plot_volcano()]
#' by default; [plot_ma()], [plot_forest()], [plot_rank()] and
#' [plot_dispersion()] are also available (see [da_plots] for what they
#' share):
#'
#' * [plot_volcano()]: the log2 fold change against \eqn{-\log_{10}} of
#'   the adjusted p-value.
#' * [plot_ma()]: the log2 fold change against the log2 mean normalized
#'   count (DESeq2's `plotMA()`).
#' * [plot_forest()]: the log2 fold changes and their Wald confidence
#'   intervals of the `n_features` most significant features.
#' * [plot_rank()]: every feature's log2 fold change, sorted (see **Rank
#'   plots**).
#' * [plot_dispersion()]: the gene-wise dispersions (black), their trend
#'   (red line) and the final dispersions (blue) against the mean normalized
#'   count, both on log scales, with the dispersion outliers (which kept
#'   their gene-wise value) circled (DESeq2's `plotDispEsts()`).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's log2 fold changes to plot, as named in
#'   the result's `covariate` column. Defaults to the first column of the
#'   term of interest (the `term` attribute), or else to the first covariate.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values (ties in the table's order).
#'   Default `30`; `Inf` for all.
#' * `shrunk`: For a result with shrunk log fold changes (`shrink =
#'   'apeglm'`): `TRUE` (the default) to plot those (and, in the forest
#'   plot, their posterior standard deviations) instead of the maximum
#'   likelihood estimates.
#' * `conf_level`: For [plot_forest()]: the confidence level of the
#'   intervals, \eqn{\mathrm{log2\_fc} \pm z\,\mathrm{lfc\_se}} with
#'   \eqn{z} the \eqn{(1 + }`conf_level`\eqn{)/2} normal quantile.
#'   Default `0.95`.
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
#' @name deseq2_plots
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(60, 2, 7))
#'     x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
#'                           size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
#'     x[7:12, 1:5] <- x[7:12, 1:5] * 4
#'     res <- deseq2(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot_dispersion(res)
NULL


# The plots of deseq2() results (?deseq2_plots).
plot_mieco_deseq2 <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank', 'dispersion'),
    labels = 10, n_features = 30, shrunk = TRUE, conf_level = 0.95,
    numerator = NULL, denominator = NULL, ... ) {

  if (!isTRUE(shrunk) && !isFALSE(shrunk))
    stop_input('`shrunk` must be TRUE or FALSE.', arg = 'shrunk')
  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')

  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  shr <- shrunk && 'log2_fc_shrunk' %in% names(r)
  est <- if (shr) r$log2_fc_shrunk else r$log2_fc
  se  <- if (shr) r$lfc_se_shrunk  else r$lfc_se
  q   <- core_qnorm((1 + conf_level) / 2)

  da_plot(
    x, labels, n_features, list(...),
    est = est, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    lo = est - q * se, hi = est + q * se,
    what     = covariate,
    est_lab  = if (shr) 'Log2 fold change (shrunk)' else lfc_label(x),
    interval = sprintf('%s %s', plot_pct(conf_level),
                       if (shr) 'posterior intervals' else 'Wald confidence intervals'),
    num = numerator, den = denominator )

  invisible(x)
}
