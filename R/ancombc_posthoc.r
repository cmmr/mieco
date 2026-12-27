# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# ancombc_global(), ancombc_pairwise(), ancombc_dunnett(), ancombc_trend()
# and structural_zeros() are an R/C port of ANCOMBCResult.global_test(),
# .pairwise_test(), .dunnett_test() and .trend_test() (_global_test(),
# _global_stats(), _pairwise_test(), _mdfdr_pairwise(), _dunnett_test(),
# _mdfdr_dunnett(), _dunn_global(), _trend_test(), _constrain_est(),
# _constrain_est_identity(), _safe_inverse_spd(), _l_infty()) and
# struc_zero() from scikit-bio 0.7.4 (skbio/stats/composition/
# _ancombc.py), Copyright (c) 2013--, scikit-bio development team, under the
# BSD-3 license given in src/core/ancombc.c and inst/COPYRIGHTS. scikit-bio's
# code is itself derived from the R package ANCOMBC, Copyright (c) Huang
# Lin, under the Artistic License 2.0 (full text in inst/COPYRIGHTS). This
# file is a modified version of that code (Artistic License 2.0, section
# 4): the bootstraps draw from mieco's PCG samplers (src/core/random.c), not
# NumPy's or R's; the trend test's constrained estimates come from a QP
# solver written for mieco (src/core/ancombc.c) in place of SLSQP or
# quadprog; comparisons are labelled with level names; a fit's grouping can
# be replaced; and the results are mieco's per-feature tables. The
# user-visible differences are listed under "Differences from scikit-bio
# and ANCOMBC" in the documentation below, and the rest in
# plans/ancombc.md.



#' Post-hoc tests for ANCOM-BC and ANCOM-BC2
#'
#' Multigroup tests on a fit from [ancombc()] or [ancombc2()], for a
#' categorical variable with three or more levels (Lin & Peddada 2024), as
#' scikit-bio's `ANCOMBCResult` methods:
#'
#' * `ancombc_global()`: does the feature differ between any of the
#'   levels? A Wald-type test of all the variable's coefficients at once.
#' * `ancombc_pairwise()`: every level against the reference, and every
#'   pair of the other levels, with the mixed directional false discovery
#'   rate (mdFDR) screened by the global test.
#' * `ancombc_dunnett()`: every level against the reference only, with
#'   mdFDR screened by a bootstrapped global test (Dunnett's type).
#' * `ancombc_trend()`: does the feature follow an ordered pattern across
#'   the levels (by default increasing or decreasing)? Constrained
#'   estimates, with a bootstrapped p-value.
#'
#' @param fit  A result of [ancombc()] or [ancombc2()].
#'
#' @param groups  The categorical variable to compare: the name of a
#'        main-effect term of the fit's formula with at least three
#'        levels. Default: the fit's term of interest (its `term`
#'        attribute). (Any such term can be
#'        given, since the fit keeps every coefficient's covariances.)
#'
#' @param alpha  The significance level of the adjusted p-values. Default:
#'        the fit's.
#'
#' @param p_adjust  The adjustment of the p-values (any method of
#'        [stats::p.adjust()]): across the features for `ancombc_global()`
#'        and `ancombc_trend()`; within each feature, as the family-wise
#'        error control of mdFDR, for `ancombc_pairwise()` and
#'        `ancombc_dunnett()`. Default: the fit's.
#'
#' @param n_bootstraps  The number of bootstrap draws of the null
#'        statistics, per feature. Default: `100`, as scikit-bio and
#'        ANCOMBC. Each p-value of the trend test is a proportion of these
#'        draws, so it needs many more (about 10,000) to be stable.
#'
#' @param patterns  `ancombc_trend()`: the ordered patterns to test, as a
#'        named list of constraint matrices, each with one column per
#'        coefficient of `groups` (in the design's order) and one row per
#'        constraint `C %*% beta >= 0`. Default: `increasing` and
#'        `decreasing`, the coefficients (against the reference level, 0)
#'        rising, or falling, from level to level.
#'
#' @param nodes  `ancombc_trend()`: for each pattern, the coefficient (an
#'        index into the `groups` coefficients) whose contrast with the
#'        reference and with the last level gives the test statistic.
#'        Default: the last, for every pattern.
#'
#' @inheritParams dirmult_ttest
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `"ancombc_global"`, `"ancombc_pairwise"`, `"ancombc_dunnett"` or
#'   `"ancombc_trend"` (see [mieco_kinds]), whose plots are described in
#'   [ancombc_plots].
#'
#'   `ancombc_global()` and `ancombc_trend()`: one row per feature, with
#'   `feature`, (`ancombc_trend()`: `pattern`, the pattern with the largest
#'   statistic,) `w` (the statistic), `p_value`, `p_adjusted` and `reject`.
#'
#'   `ancombc_pairwise()` and `ancombc_dunnett()`: one row per feature and
#'   comparison, with `feature`, `comparison` (`'b - a'`: level b against
#'   level a; with no intercept, a level alone is its own coefficient),
#'   `log_fc`, `se`, `w`, `p_value`, `p_adjusted` and `reject`. As in
#'   scikit-bio and ANCOMBC, `p_value` is set to 1 for the features that
#'   the screening global test didn't find (and wherever it would be 0 or
#'   `NaN`), and `p_adjusted` is the mdFDR-adjusted value.
#'
#'   When the fit was made with `sensitivity` (see [ancombc()]), each test
#'   is repeated on the fit at every pseudocount, and the table gains
#'   `passed_ss` (the decision is the same in every fit; for the trend test,
#'   the global test's decision, as in ANCOMBC) and `reject_robust`
#'   (`reject & passed_ss`), the decisions to use.
#'
#'   Attributes: `method` (the fit's), `term` (`groups`, the term
#'   compared), `alpha`, `p_adjust`, for
#'   `ancombc_pairwise()` and `ancombc_dunnett()` `log_base` (`exp(1)`:
#'   `log_fc` is a natural log), for the bootstrapped tests `n_bootstraps`
#'   and `seed`, for `ancombc_trend()` `p_value_bound` (1 / `n_bootstraps`),
#'   and with the sensitivity analysis `sensitivity` (its pseudocounts).
#'
#' @details
#' With \eqn{\hat\beta_f} the feature's \eqn{k} coefficients of `groups`
#' and \eqn{V_f} their covariance matrix (from the fit):
#'
#' * **Global test:** \eqn{W = \hat\beta' V^+ \hat\beta}, referred to
#'   \eqn{\chi^2_k} (`ancombc()`) or \eqn{F_{k, \nu}} (`ancombc2()`, with
#'   the feature's residual degrees of freedom), with the two-sided p-value
#'   \eqn{2 \min(P, 1 - P)}, as in ANCOMBC and scikit-bio.
#' * **Pairwise and Dunnett's tests:** each comparison's \eqn{W =
#'   \hat\delta / \mathrm{se}}, against the normal or t distribution as in
#'   the fit. mdFDR (Guo, Sarkar & Peddada 2010): a global screen at
#'   `alpha`, with Benjamini-Hochberg across features (the global test for
#'   pairwise; for Dunnett's, the largest \eqn{|W|} against `n_bootstraps`
#'   draws of the largest of \eqn{k} null t or normal values); then each
#'   screened feature's comparisons are adjusted with `p_adjust` for a
#'   family of \eqn{m D / R} tests (\eqn{m} comparisons, \eqn{D} features,
#'   \eqn{R} passing the screen).
#' * **Trend test:** for each pattern, the estimate closest to
#'   \eqn{\hat\beta} in the metric \eqn{V^{-1}} that satisfies its
#'   constraints (a small quadratic programme); its statistic is
#'   \eqn{\max(|\beta_{node}|, |\beta_{node} - \beta_k|)}, and \eqn{W} the
#'   largest over the patterns. The p-value is the proportion of
#'   `n_bootstraps` null draws (standard normal coefficients, projected the
#'   same way and scaled by the standard errors) whose statistic exceeds
#'   \eqn{W}; then `p_adjust` across features.
#'
#' Features whose coefficients can't be estimated get `NaN` statistics and a
#' p-value of 1.
#'
#' **P-values of 0.** A trend test's p-value of 0 says that none of the
#' `n_bootstraps` draws exceeded \eqn{W}, not that the probability is 0:
#' report it as below 1 / `n_bootstraps` (p < 0.01 with 100 draws), or draw
#' more. The number is kept as scikit-bio and ANCOMBC give it, and so are
#' `p_adjusted` and `reject`, which take it for 0. [print()] shows the bound
#' (`<0.01`), and beside it that of the adjusted p-value: what it would be at
#' 1 / `n_bootstraps`. Where that is above `alpha`, the draws were too few to
#' decide, and the feature's dot in the plot is hollow. `as.data.frame()` has
#' both bounds as columns, `p_value_bound` and `p_adjusted_bound`.
#'
#' **Random numbers.** The bootstraps use mieco's own generator (PCG),
#' with `seed`: one stream per feature, so results are identical for any
#' `cpus` and a feature's results don't depend on the others.
#' `ancombc_global()` and `ancombc_pairwise()` draw nothing.
#'
#' @section Differences from scikit-bio and ANCOMBC:
#'   The statistics and deterministic p-values are scikit-bio's (0.7.4), to
#'   about `1e-10` given the same fit; the bootstrapped p-values agree with
#'   scikit-bio's in distribution (they agree exactly given the same null
#'   draws), not draw for draw, since the random numbers differ. The trend
#'   test's constrained estimates are the exact solutions of its quadratic
#'   programmes, which scikit-bio's SLSQP and ANCOMBC's `quadprog`
#'   approximate. Comparisons are labelled with level names (scikit-bio:
#'   `status[T.severe]_status[T.moderate]`), and `groups` can differ from
#'   the fit's.
#'
#' @references
#' `r mieco_refs('lin2024', 'guo2010')`
#'
#' @seealso [ancombc()], [structural_zeros()].
#'
#' @export
#' @examples
#'     x <- rbind(
#'       c(1, 10, 16, 0, 0, 12, 0, 7), c(0, 10, 45, 2, 1, 25, 1, 9),
#'       c(4,  8, 22, 1, 5, 14, 1, 5), c(1, 11, 22, 1, 4, 14, 1, 3),
#'       c(4,  7, 36, 0, 0, 19, 0, 9), c(2, 30, 26, 0, 0, 12, 1, 0),
#'       c(1, 36, 10, 1, 5, 15, 2, 9), c(1, 25, 11, 2, 2,  8, 0, 5),
#'       c(1, 36, 23, 0, 2, 11, 1, 2), c(3, 60, 33, 3, 4, 14, 1, 6),
#'       c(3, 57, 30, 3, 1,  3, 0, 4), c(0, 65, 23, 0, 2,  2, 0, 8),
#'       c(2, 46, 19, 0, 1,  2, 0, 1), c(0, 41, 26, 0, 2,  0, 0, 3),
#'       c(3, 46, 20, 0, 0,  3, 0, 0) )
#'     dimnames(x) <- list(paste0('S', 1:15), paste0('F', 1:8))
#'     meta <- data.frame(
#'       status = rep(c('mild', 'moderate', 'severe'), each = 5),
#'       age    = c(25, 48, 23, 35, 52, 51, 18, 29, 40, 29, 44, 39, 26, 37, 46),
#'       row.names = rownames(x) )
#'     fit <- ancombc2(x, ~ status + age, meta, term = 'status')
#'
#'     res <- ancombc_global(fit)
#'     res
#'     plot(res)
#'
#'     res <- ancombc_pairwise(fit)
#'     res[res$reject, ]
#'     plot(res)
#'
#'     ancombc_dunnett(fit)
#'     ancombc_trend(fit, n_bootstraps = 1000)
#'
ancombc_global <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), cpus = n_cpus() ) {
  native_fn('ancombc_global')
}



#' @rdname ancombc_global
#' @export
ancombc_pairwise <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), cpus = n_cpus() ) {
  native_fn('ancombc_pairwise')
}



#' @rdname ancombc_global
#' @export
ancombc_dunnett <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), n_bootstraps = 100L, seed = 0L,
    cpus = n_cpus() ) {
  native_fn('ancombc_dunnett')
}



#' @rdname ancombc_global
#' @export
ancombc_trend <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), patterns = NULL, nodes = NULL,
    n_bootstraps = 100L, seed = 0L, cpus = n_cpus() ) {
  native_fn('ancombc_trend')
}



# What the p-values of an ancombc_trend() table are below, when they are 0
# (as alpha_clme()'s, clme_p_bounds()): list(p_value, p_adjusted), a value
# per row, the adjusted ones what `p_adjust` makes of p-values of
# 1 / n_bootstraps in place of 0. NULL for some rows of a result (whose family
# isn't known), and for one that lost its attributes.
trend_p_bounds <- function (x) {
  b <- attr(x, 'p_value_bound', exact = TRUE)
  if (is.null(b) || nrow(x) != NROW(attr(x, 'coef', exact = TRUE))) return (NULL)
  list(p_value    = rep(b, nrow(x)),
       p_adjusted = posthoc_adjust_global(pmax(x$p_value, b), attr(x, 'p_adjust', exact = TRUE), attr(x, 'alpha', exact = TRUE))$q)
}

as_data_frame_mieco_ancombc_trend <- function (x, ...) {
  df     <- as.data.frame(mieco_plain(x))
  bounds <- trend_p_bounds(x)
  for (nm in names(bounds)) df[[paste0(nm, '_bound')]] <- bounds[[nm]]
  df
}


#------------------------------------------------------------------------------
# Shared pieces.
#------------------------------------------------------------------------------


# Adjustment across features (p.adjust() over the p-values that aren't NaN),
# NaN as 1, and the decisions.
posthoc_adjust_global <- function (p, p_adjust, alpha) {
  ok <- !is.na(p)
  q  <- p
  q[ok] <- core_p_adjust(p[ok], p_adjust)
  q[!ok] <- 1
  list(q = q, reject = q <= alpha)
}



#' Structural zeros
#'
#' Finds the features that are absent, or nearly absent, from a group of
#' samples (Kaul et al. 2017), as scikit-bio's `struc_zero()` and ANCOMBC's
#' `struc_zero` option. A feature that is a structural zero in a group is
#' differentially (less) abundant there, whatever a test of its abundance
#' says, and should be left out of analyses of that group; one that is a
#' structural zero in every group should be removed.
#'
#' @inheritParams ancom
#'
#' @param counts  A numeric matrix of abundances (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**:
#'        the table **before** any pseudocount or zero replacement.
#'
#' @param neg_lb  `FALSE` (the default): a feature is a structural zero in
#'        a group when it is zero in every sample of that group. `TRUE`:
#'        when the lower bound of the 95% interval of its proportion of
#'        non-zero samples, \eqn{\hat p - 1.96 \sqrt{\hat p (1 - \hat p) /
#'        n}}, is at most 0; recommended for large groups.
#'
#' @return A logical matrix, features \eqn{\times} groups, `TRUE` where the
#'   feature is a structural zero in the group. Groups are in sorted order
#'   (`sort(method = 'radix')`, as scikit-bio's), or in a factor's level
#'   order.
#'
#' @references
#' `r mieco_refs('kaul2017')`
#'
#' @inheritSection documentation Input Types
#'
#' @seealso [ancombc()], [ancombc_global()].
#'
#' @export
#' @examples
#'     x <- rbind(
#'       c( 7, 1,  0, 11,  3,  1), c( 1, 1, 0, 13, 13,  0),
#'       c(11, 5,  0,  1,  4,  1), c( 2, 2, 0, 16,  4,  0),
#'       c( 0, 1,  0,  0,  6,  0), c(14, 8, 7,  9,  0,  5),
#'       c( 0, 7,  4,  1,  0, 26), c( 8, 1, 4, 28,  0, 10),
#'       c( 2, 2,  2,  4,  0,  5), c( 6, 4, 10,  1,  0,  9) )
#'     colnames(x) <- paste0('f', 0:5)
#'     grp <- rep(c('treatment', 'placebo'), each = 5)
#'     structural_zeros(x, grp)
#'     structural_zeros(x, grp, neg_lb = TRUE)
#'
structural_zeros <- function (counts, groups, data = NULL, margin = 1L, neg_lb = FALSE) {
  native_fn('structural_zeros')
}
