# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Microbiome Regression-based Kernel Association Test (MiRKAT)
#'
#' Tests whether overall community composition is associated with an
#' outcome, continuous or binary, adjusting for covariates (Zhao et al.
#' 2015). Each distance matrix becomes a kernel, and the test asks whether
#' samples with similar communities have similar outcomes beyond what the
#' covariates explain. Several distance matrices (UniFrac variants and
#' Bray-Curtis, say) can be tested at once, with an omnibus p-value.
#' Gives the same p-values as `MiRKAT::MiRKAT()`.
#'
#' @inheritParams documentation
#'
#' @param dm  The distances: a `dist` object, such as from [beta_div()] or
#'        [bray()], or a symmetric numeric matrix of distances. Or, for the
#'        omnibus test, a list of them, named for the metrics (as
#'        `list(bray = ..., unifrac = ...)`), all of the same samples.
#'        Distances in a list are matched to the first one's samples by
#'        name when they all have names.
#'
#' @param groups  The outcome: with `data`, the name of one of its columns,
#'        or a vector with one value per row of `data`; without `data`, a
#'        vector with one value per sample, matched to the samples by name
#'        when it has names, otherwise in the same order. Numbers are a
#'        continuous outcome; a factor, character, or logical vector with
#'        two categories is a binary outcome. A numeric 0/1 vector is
#'        continuous: give a binary outcome as a factor, character, or
#'        logical vector.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `groups`, `formula`, and `strata` can name.
#'        Rows are matched to the samples in `dm` by row name, and rows for
#'        other samples are ignored; without row names, they must be in the
#'        same order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param formula  Covariates to adjust for: a one-sided formula of columns of `data`,
#'        such as `~ age + sex`. See [mieco_formula] for what a formula may
#'        hold. Default: `NULL` (no covariates; the null model has only an
#'        intercept).
#'
#' @param p_method  How each kernel's p-value is computed: `'davies'` (the
#'        exact small-sample test, MiRKAT's default), `'liu'` (Liu, Tang &
#'        Zhang's (2009) approximation to the asymptotic test), `'moment'`
#'        (MiRKAT's moment-matching approximation), or `'permutation'`.
#'        Default: `'davies'`.
#'
#' @param omnibus  With several distance matrices, how their p-values are
#'        combined: `'permutation'` (the minimum p-value, calibrated by
#'        permuting the residuals) or `'cauchy'` (the Cauchy combination
#'        test, which needs no permutations). Default: `'permutation'`.
#'
#' @param permutations  The number of permutations, for
#'        `p_method = 'permutation'` and for the permutation omnibus test.
#'        Default: `999`. Alternatively, a matrix with one permutation of
#'        `1:n` per row, to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @param p_adjust  With `split`, how to adjust the levels' p-values: any
#'        method of [stats::p.adjust()]. Giving it without `split` is an
#'        error. Default: `'holm'`.
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say), on the distances between that level's
#'        samples: its name, or one value per sample, as `groups`. The result
#'        then has a row per level, with p-values adjusted over all of them,
#'        and a chart of them: see "Splitting" below, and [mieco_split] (which says how it differs from `strata`).
#'        `NULL` (the default) for one test of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over all the levels together, `'level'`
#'        within each level alone.
#'
#' @return A mieco result (see [mieco]) of kind `c("mirkat", "test")`: a
#'   list with:
#'
#'   * `statistic`: For one distance matrix, the kernel score statistic
#'     `c(Q = ...)`: \eqn{Q = r^\top K r / \hat\sigma^2} for a continuous
#'     outcome and \eqn{Q = r^\top K r} for a binary one. For several, the
#'     omnibus statistic: `c(min_p = ...)`, the smallest of the kernels'
#'     permutation p-values (`omnibus = 'permutation'`), or
#'     `c(cauchy = ...)`, the Cauchy combination statistic.
#'   * `p_value`: The p-value; for several distance matrices, the omnibus
#'     p-value.
#'   * `z`: For `p_method = 'permutation'` and one distance matrix, the
#'     standardized effect size `(Q - mean(q_perm)) / sd(q_perm)`; else
#'     `NA`.
#'   * `n_perm`: The number of permutations (0 if none were needed).
#'   * `outcome`: `'continuous'` or `'binary'`, as inferred from `groups`.
#'   * `p_method`: How each kernel's p-value was computed.
#'   * `omnibus`: For several distance matrices, `'permutation'` or
#'     `'cauchy'`; else `NA`.
#'   * `kernels`: A data frame with one row per distance matrix: `metric`
#'     (its name in the `dm` list, else its `method`), `Q`, and `p_value`.
#'   * `n`: The number of samples.
#'   * `n_covariates`: The number of covariate columns in the null model,
#'     besides the intercept, after any that are redundant are dropped.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`; `NULL` when there were no permutations.
#'
#'   Attribute `q_perm` (one distance matrix) or `min_p_perm` (several)
#'   holds the statistics of the permutations. `as.data.frame()` gives the
#'   main results as one row, and `plot()` draws [plot_bar()] or
#'   [plot_null()] (see [test_plots]).
#'
#' @details
#'
#' **Method**
#'
#' Each distance matrix \eqn{D} becomes a kernel, a matrix of similarities
#' between samples: Gower's centred matrix \eqn{K = -\frac{1}{2} J D^{(2)} J},
#' with \eqn{D^{(2)}} the squared distances and \eqn{J = I - 11^\top/n}, made
#' positive semi-definite by setting its negative eigenvalues to zero (as
#' `MiRKAT::D2K()`). The null model regresses the outcome on the covariates
#' (and an intercept): by least squares for a continuous outcome, and by
#' logistic regression for a binary one. With \eqn{r} its residuals, the
#' variance-component score statistic is \eqn{Q = r^\top K r}, large when
#' samples with similar communities have similar residuals.
#'
#'
#' **P-values**
#'
#' Under the null hypothesis, \eqn{Q} is distributed as a weighted sum of
#' \eqn{\chi^2_1} variables. Its p-value comes from:
#'
#' * `'davies'`: the exact small-sample test that `MiRKAT::MiRKAT()`
#'   computes by default (Chen et al. 2016). For a continuous outcome, with
#'   \eqn{P} the projection off the covariates and \eqn{c = r^\top K r /
#'   r^\top r}, the p-value is \eqn{P(\sum_j (\lambda_j - c)\chi^2_1 > 0)},
#'   with \eqn{\lambda_j} the \eqn{n - d} eigenvalues of \eqn{P K P} on the
#'   residual space (\eqn{d} columns in the null model). This is exact for
#'   normal errors at any sample size. For a binary outcome, MiRKAT applies
#'   the same form with \eqn{c = r^\top K r / n} and the eigenvalues of
#'   \eqn{P_w V^{1/2} K V^{1/2} P_w}, where \eqn{V} holds the logistic
#'   variances \eqn{\mu_i(1-\mu_i)} and \eqn{P_w} is the projection off
#'   \eqn{V^{1/2}} times the covariates.
#' * `'liu'`: Liu, Tang & Zhang's (2009) four-moment approximation to the
#'   asymptotic distribution of the score statistic, a mixture of
#'   \eqn{\chi^2_1} with the eigenvalues of \eqn{P K P} (continuous; the
#'   statistic is scaled by the residual variance \eqn{\hat\sigma^2}) or of
#'   \eqn{P_w V^{1/2} K V^{1/2} P_w} (binary). Not in MiRKAT; the same as
#'   `CompQuadForm::liu()` on those eigenvalues.
#' * `'moment'`: MiRKAT's moment matching to a scaled \eqn{\chi^2}: for a
#'   continuous outcome, Satterthwaite's approximation with the efficient
#'   information that allows for estimating \eqn{\sigma^2}; for a binary
#'   one, the small-sample adjustment of Lee et al. (2012), which matches
#'   the mean and the exact variance of \eqn{Q} under the Bernoulli model
#'   and takes the degrees of freedom from the kurtosis.
#' * `'permutation'`: the residuals are permuted (the rows and columns of
#'   \eqn{K} are shuffled together, with \eqn{r} held fixed), and the
#'   p-value is the proportion of the permutations, with the observed one,
#'   whose \eqn{Q} is larger, counting ties (within \eqn{10^{-10}} relative)
#'   as half, as MiRKAT does.
#'
#' For `'davies'`, mieco computes \eqn{P(\sum_j w_j \chi^2_{h_j} > 0)}
#' exactly, to about 12 significant digits even far in the tail, by
#' numerical inversion of the moment generating function along a line
#' through its saddle point (see "Differences from MiRKAT").
#'
#'
#' **Several distance matrices**
#'
#' With a list of distance matrices, each is tested as above, and the
#' omnibus test asks whether any of them is associated with the outcome
#' (Zhao et al. 2015's optimal MiRKAT).
#'
#' * `omnibus = 'permutation'`: each permutation of the residuals gives
#'   every kernel a permutation p-value (its rank among all the
#'   permutations, ties counting half), and the smallest over the kernels.
#'   The omnibus p-value is the rank of the observed smallest p-value among
#'   the permuted ones. As in MiRKAT, this uses the permutation p-values
#'   whatever `p_method` is.
#' * `omnibus = 'cauchy'`: the Cauchy combination test (Liu & Xie 2020) of
#'   the kernels' p-values, with equal weights:
#'   \eqn{t = \frac{1}{m}\sum_k \tan((0.5 - p_k)\pi)}, and \eqn{p = 1 -
#'   F_{Cauchy}(t)}. It needs no permutations.
#'
#'
#' **Speed and memory**
#'
#' Each kernel takes an \eqn{n \times n} eigendecomposition (by R's
#' LAPACK), as in MiRKAT. Permuted statistics are computed in parallel C,
#' one pass over each kernel's lower triangle per block of 16
#' permutations, with no permuted matrix copied.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect. P-values are identical from run to run and
#' for any number of `cpus`. The random permutations differ from MiRKAT's,
#' so permutation p-values agree with it only up to sampling error, unless
#' the same `permutations` matrix is used: MiRKAT's permutations with
#' `set.seed(s)` are `t(replicate(nperm, sample(n)))` after `set.seed(s)`.
#'
#'
#' **Differences from MiRKAT::MiRKAT()**
#'
#' * `mirkat()` takes distance matrices (and builds the kernels as
#'   `MiRKAT::D2K()` does), not kernels.
#' * The outcome type is inferred from `groups`, not given as `out_type`.
#' * Covariates are a `formula` over `data`; samples are matched by name.
#' * `'davies'` p-values are exact to about 12 digits. MiRKAT calls
#'   `CompQuadForm::davies()` with `acc = 1e-6`, so its p-values agree with
#'   mieco's to about \eqn{10^{-6}}, and when that algorithm fails (as it
#'   can for low-rank kernels) MiRKAT reports p = 2.
#' * `'liu'` is added, and `strata` and a supplied `permutations` matrix.
#' * P-values are upper-tail probabilities, not one minus the distribution
#'   function, so small p-values aren't rounded to 0.
#' * Eigenvalues are compared with zero relative to the largest one
#'   (\eqn{10^{-10}} of it), where MiRKAT uses an absolute \eqn{10^{-10}}, so
#'   that rescaling the distances doesn't change the p-values.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('chen2016b', 'davies1980', 'lee2012', 'liu2009', 'liu2020', 'zhao2015')`
#'
#' @seealso [dist_test()], [permanova()], [beta_div()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 40 samples; the first five genera rise with a continuous outcome.
#'     set.seed(1)
#'     counts <- matrix(rpois(40 * 20, 5), 40, 20)
#'     rownames(counts) <- paste0('S', 1:40)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       bmi       = round(rnorm(40, 25, 3), 1),
#'       age       = round(runif(40, 20, 60)),
#'       sick      = rep(c('no', 'yes'), each = 20) )
#'     counts[, 1:5] <- counts[, 1:5] + round((meta$bmi - 20) / 2)
#'
#'     dm <- bray(counts)
#'
#'     # A continuous outcome, adjusting for age.
#'     mirkat(dm, 'bmi', meta, formula = ~ age)
#'
#'     # A binary outcome.
#'     mirkat(dm, 'sick', meta)
#'
#'     # Several distance matrices, with an omnibus p-value.
#'     dms <- list(bray = dm, jaccard = jaccard(counts), euclid = euclidean(counts))
#'     res <- mirkat(dms, 'bmi', meta, cpus = 1)
#'     res
#'     res$kernels
#'     plot(res)
#'
mirkat <- function (
    dm, groups, data = NULL, formula = NULL, p_method = 'davies',
    omnibus = 'permutation', permutations = 999L, strata = NULL,
    seed = 0L,
    p_adjust = 'holm', split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('mirkat')
}



#------------------------------------------------------------------------------
# Printing and plots.
#------------------------------------------------------------------------------
test_details_mieco_mirkat <- function (x, digits) {

  how <- switch(x$p_method,
    davies      = 'exact small-sample test',
    liu         = "Liu's approximation",
    moment      = 'moment matching',
    permutation = 'permutations' )

  out <- c(
    paste0('Outcome: ', x$outcome, if (x$outcome == 'binary') ' (logistic model)' else ' (linear model)'),
    paste0('Covariates: ', x$n_covariates),
    paste0('Samples: ', x$n),
    paste0('Kernel p-values: ', how) )

  if (nrow(x$kernels) > 1) {
    out <- c(
      out,
      paste0('Omnibus: ', if (x$omnibus == 'cauchy') 'Cauchy combination' else 'minimum p-value, by permutation'),
      '',
      utils::capture.output(print(
        data.frame(
          metric  = x$kernels$metric,
          Q       = signif(x$kernels$Q, digits),
          p_value = signif(x$kernels$p_value, digits) ),
        row.names = FALSE )) )
  }

  out
}


# Draws a mirkat() result: plot_bar() or plot_null() (?test_plots).
plot_mieco_mirkat <- function (x, type = c('bar', 'null'), ...) {

  type <- test_plot_type(type, c('bar', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  # (Of a level of a split, the p-values adjusted over the levels.)
  adj <- !is.null(x$p_adjusted)
  p   <- if (adj) x$kernels$p_adjusted else x$kernels$p_value
  all <- if (adj) x$p_adjusted else x$p_value
  lp  <- -log10(pmax(p, 1e-300))
  top <- max(c(lp, -log10(0.05), if (!is.na(all)) -log10(max(all, 1e-300))), na.rm = TRUE)

  b <- panel_bars(stats::setNames(lp, x$kernels$metric))
  plot_do(
    graphics::barplot, c(list(b$values), list(...)), xcat = b$xcat,
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = if (adj) '-log10(adjusted p-value)' else '-log10(p-value)', col = 'grey85',
      xlim = b$xlim, ylim = c(0, 1.15 * top), las = 1 ),
    legend = if (nrow(x$kernels) > 1 && !is.na(all)) plot_legend_spec(
      'right', c('Omnibus p-value', 'p = 0.05'), col = c(PLOT_HIGHLIGHT, 'black'),
      lty = c(1, 2), lwd = c(2, 1) ))

  graphics::abline(h = -log10(0.05), lty = 2)
  if (nrow(x$kernels) > 1 && !is.na(all)) {
    graphics::abline(h = -log10(max(all, 1e-300)), col = PLOT_HIGHLIGHT, lwd = 2)
  }

  invisible(x)
}
