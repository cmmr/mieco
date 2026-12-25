# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The algorithms are ported from radEmu 2.3.2.0 (CRAN, MIT; Copyright (c)
# 2023 radEmu authors): see src/core/rademu.c, which has its license, and
# plans/rademu.md. The rule for zero comparisons below follows its
# zero_comparison_check().



#' Fold Differences Relative to the Typical Feature, with Robust Score Tests (radEmu)
#'
#' Estimates how many times more abundant each feature is with one unit
#' more of a covariate, or in one group than another, relative to how much
#' the typical feature changes (Clausen, Teichman & Willis 2026). It needs
#' no pseudocount and no reference feature, allows each sample and each
#' feature its own detection efficiency, and tests each difference with a
#' robust score test, which keeps its error rate with few samples and
#' overdispersed counts.
#'
#' @inheritParams deseq2
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**. Any
#'        non-negative values are accepted, such as coverages, but not
#'        relative abundances: the penalty assumes that a value of 1 is
#'        about one observation. Every sample needs counts. Features that
#'        are zero in every sample are left out of the fit and get `NA`
#'        results (radEmu stops).
#'
#' @param formula  The model, a one-sided formula over the columns of `data`, such as
#'        `~ status + age`, or the same as a string. Factors (and character or
#'        logical columns) are coded with treatment contrasts, the first level
#'        (in sorted order, or a factor's own order) the reference. Fixed
#'        effects only, with an intercept. See [mieco_formula] for what a
#'        formula may hold. `NULL` (the default) is `~ groups`.
#'
#' @param subjects  For repeated measures: which samples are of the same
#'        subject (or cage, site, ...), as the name of a column of `data` or
#'        a vector with one value per sample (radEmu's `cluster`). The
#'        standard errors and tests then allow for correlation within
#'        subjects; the estimates do not change. `NULL` (the default):
#'        independent samples.
#'
#' @param penalize  `TRUE` (the default) for estimates with Firth's bias
#'        reduction, which are finite even for a feature that is absent
#'        from a group; `FALSE` for maximum likelihood, where such a
#'        feature has no finite estimate (the one given is where the fit
#'        stopped) and no standard error or test, and the tests of the
#'        others can take long.
#'
#' @param score_tests  Which coefficients get a robust score test, the
#'        slow part: each test fits the whole model again without the
#'        difference it tests (see **Run time**).
#'
#'        * `TRUE` (the default): every covariate of every feature.
#'        * `FALSE`: none. The p-values are then of robust Wald tests,
#'          which take no more time, but reject true null hypotheses too
#'          often in small samples.
#'        * Names of covariates (design columns, such as `"statussick"`)
#'          or of terms of the model (`"status"`): only those, for every
#'          feature.
#'        * A data frame with the columns `covariate` (either kind of
#'          name) and `feature`: only those pairs (radEmu's `test_kj`).
#'
#'        The coefficients left untested have `NA` p-values, and do not
#'        count in the adjustment of the others'.
#'
#' @param constraint_param  What "the typical feature" is: the smoothing of
#'        the median (a pseudo-Huber median) of a covariate's coefficients
#'        over the features, which is set to 0. Differences from the median
#'        much larger than `constraint_param` count about as in a median,
#'        smaller ones as in a mean. Default `0.1`, as in radEmu; from
#'        `0.001` (nearly the median) to `1000` (the mean).
#'
#' @param tol  The estimates are final when no coefficient moves by `tol`
#'        or more in a round of the penalized fit. Default `1e-4`; at least
#'        `1e-8`.
#'
#' @param max_iters  The most rounds of the penalized fit (cycles of the likelihood
#'        fit when `penalize = FALSE`). Default `1000`. The null fits of the
#'        score tests keep radEmu's own limits and tolerances.
#'
#' @param max_abs_coef  The largest coefficient allowed, in absolute value,
#'        relative to the reference that the fit uses internally. Default
#'        `250`. A warning says when an estimate comes near it.
#'
#' @param conf_level  The confidence level of `ci_lower` and `ci_upper`.
#'        Default `0.95`.
#'
#' @param alpha  The significance level behind `reject`. Default `0.05`.
#'
#' @param p_adjust  How to adjust the p-values over features, per
#'        covariate: `'BH'` (the default) or any other method of
#'        [stats::p.adjust()]. `NA` p-values are left out of the family.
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
#'   `c("rademu", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [rademu_plots]) with a row per feature and covariate
#'   (every design column but the intercept), in the order of `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the design column, as [stats::model.matrix()] names it
#'     (`'statussick'`, `'age'`).
#'   * `estimate`: the log fold difference (natural log), relative to the
#'     typical feature: 1 means that the feature is \eqn{e = 2.72} times
#'     more abundant, compared with the typical fold difference of the
#'     features in the table.
#'   * `se`, `ci_lower`, `ci_upper`: its robust standard error and Wald
#'     confidence interval at `conf_level`.
#'   * `statistic`: the robust score statistic (with `score_tests = FALSE`,
#'     the squared Wald statistic), \eqn{\chi^2_1} without a difference.
#'   * `p_value`: its p-value (`NA`: not tested, or a zero comparison).
#'   * `p_adjusted`: adjusted with `p_adjust`, per covariate.
#'   * `reject`: `p_adjusted <= alpha` (`FALSE` where `NA`).
#'   * `zero_comparison`: whether the coefficient compares two groups where
#'     the feature has no counts in either (a factor with three levels or
#'     more). Their p-values can be misleadingly small, so those of 0.01 or
#'     less are `NA`, as in radEmu.
#'
#'   Attributes: `method` (`'rademu'`), `formula`, `term` (the term of
#'   interest, or `NULL`), `design` (the model matrix), `test` (`'score'` or
#'   `'wald'`), `penalize`, `constraint_param`, `conf_level`, `subjects`
#'   (each sample's, or `NULL`), `alpha`, `p_adjust`, `log_base`
#'   (\eqn{e}), `coef` (the coefficients, a design column \eqn{\times}
#'   feature matrix, intercept included), `sample_effects` (\eqn{z_i}, named
#'   by sample), `fit_converged` (whether the estimates did), `converged`
#'   (whether each score test's null fit did, a feature \eqn{\times}
#'   covariate matrix, `NA` where untested) and `mean` (the log10 mean
#'   relative abundance, per feature).
#'
#' @details
#' **The model.** The mean count of feature \eqn{j} in sample \eqn{i} is
#' \eqn{E(Y_{ij}) = \exp(z_i + x_i^\top \beta_j)}. Each sample has its own
#' effect \eqn{z_i}, for its sequencing depth and everything else that
#' multiplies all of its counts, and each feature's detection efficiency is
#' in its intercept, so both cancel out of the differences. Only the mean is
#' modelled: the fit uses the Poisson likelihood, but the standard errors
#' and tests come from how much the samples' scores vary, so the counts may
#' be overdispersed.
#'
#' **What the estimates are relative to.** Counts can't tell a change in all
#' the features from a change in the depth: adding a constant to a
#' covariate's coefficients in every feature changes nothing. So the
#' estimates of each covariate are shifted to put their smoothed median at 0
#' (`constraint_param`), and each says how much more a feature changes than
#' the typical one. When most features do not change, that is the change in
#' absolute abundance; when more than half change the same way, it is less.
#' There is no reference feature, and no choice of one: radEmu's option of
#' another constraint (one feature, or a set of them) is not offered.
#'
#' **The tests.** The score test of a coefficient fits the model with that
#' feature's difference held to the typical one, and asks how strongly the
#' samples pull away from it (Guo et al. 2005, with their small-sample
#' factor \eqn{n / (n - 1)}, or that of the number of subjects). The
#' manuscript recommends it over the Wald test, whose intervals are
#' reported because they come at no cost: the two can disagree, so an
#' interval that leaves out 0 is not always a rejection. In simulations
#' without differences (40 overdispersed features in two groups), the score
#' test rejected at 0.05 in 6.7%, 4.4% and 4.2% of tests with 10, 20 and 50
#' samples, the Wald test in 18.7%, 11.6% and 7.8%.
#'
#' The null fits stop at radEmu's tolerances, and some have more than one
#' solution, so a score p-value is less exact than its digits: fitting the
#' same null models by radEmu's different algorithms (which one runs depends
#' on the design and the number of features) moved most p-values by less than
#' 0.01 but some by up to 0.14. Do not read much into 0.04 against 0.06. A
#' null fit that doesn't settle at all gives a cruder p-value still: a warning
#' says how many of the tests those are, and names some; the attribute
#' `converged` marks them.
#'
#' **Run time.** One test is one fit of the whole model, so `score_tests =
#' TRUE` fits it once per feature and covariate. What matters most is the
#' design. With groups only, every sample of a group has the same expected
#' composition and the time hardly depends on the number of samples; a
#' numeric covariate makes every sample its own case. On one core, testing
#' one covariate of every feature took, on simulated counts:
#'
#' | Features | Two groups (50 to 1,000 samples) | Two groups and a number |
#' | -------: | :------------------------------- | :---------------------- |
#' | 100      | 0.1 s                            | 1 s (50 samples)        |
#' | 200      | 1 to 3 s                         | 7 s (100 samples), 16 s (1,000) |
#' | 300      | 8 s                              | 30 s (200 samples)      |
#' | 1,000    | 2 minutes                        | 12 minutes (100 samples) |
#'
#' Four cores take about a third of that. A few null fits do not settle and
#' take much longer, mostly when there are hardly more samples than
#' coefficients, or without the penalty. To save time, name what you want to test in `score_tests` (the covariates
#' you adjust for need no tests), drop rare features first
#' ([filter_features()]), or look at the estimates with `score_tests =
#' FALSE`. With a numeric covariate, memory grows with the square of the
#' number of samples (8 bytes per pair) and, per thread, with samples
#' \eqn{\times} features.
#'
#' **Differences from radEmu.** A port of radEmu 2.3.2.0's `emuFit()`: the
#' same starts, steps and stopping rules, so the results agree although the
#' null fits stop early: estimates to about \eqn{10^{-8}}, score statistics
#' to about \eqn{10^{-6}}. With a numeric covariate, or 150 features or
#' more, a few statistics differ by up to 1%, as radEmu's own do when the
#' samples are given in another order. The linear algebra is mieco's own,
#' and hundreds of times as fast. Beyond that:
#'
#' * Adjusted p-values and `reject` are added; radEmu reports raw p-values.
#' * `constraint_param` applies to every fit. radEmu's null fits for designs
#'   of groups with 20 to 149 features always use 0.1, whatever is asked
#'   for.
#' * `max_abs_coef` applies with `penalize = FALSE` too, where radEmu always
#'   uses 50: features absent from a group have other (equally arbitrary)
#'   estimates.
#' * Features without counts are left out, not an error, and features
#'   without names are numbered.
#' * Factors are coded with treatment contrasts whatever `options()` say.
#'
#' **Computation.** Samples with the same design row are fitted as one, and
#' the information matrix is solved by its structure (a small block per
#' feature), in C, threaded over the tests (`cpus`); results are identical
#' for any number of threads.
#'
#' @section Same names in other packages:
#' None known: radEmu's own function is `emuFit()`.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('clausen2026', 'kosmidis2011', 'guo2005')`
#'
#' @seealso [da_test()], [corncob()], [linda()], [filter_features()],
#'   [da_sensitivity()], [rademu_plots].
#'
#' @export
#' @examples
#'     # Counts of 30 features in 20 samples; features 1 to 3 four times as
#'     # abundant in 'case'.
#'     set.seed(1)
#'     n  <- 20
#'     g  <- rep(c('control', 'case'), each = n / 2)
#'     mu <- matrix(rep(exp(rnorm(30, 2)), each = n), n, 30)
#'     mu[g == 'case', 1:3] <- mu[g == 'case', 1:3] * 4
#'     x  <- matrix(rnbinom(n * 30, mu = mu, size = 2), n, 30)
#'     colnames(x) <- paste0('f', 1:30)
#'     meta <- data.frame(status = factor(g, c('control', 'case')), age = round(runif(n, 20, 70)))
#'
#'     res <- rademu(x, groups = 'status', data = meta, cpus = 1)
#'     head(res)
#'     res$feature[res$reject]
#'
#'     # Adjusted for age, testing status alone.
#'     rademu(x, ~ status + age, meta, score_tests = 'status', cpus = 1)
#'
#'     # Estimates and intervals only.
#'     rademu(x, ~ status + age, meta, score_tests = FALSE, cpus = 1)
rademu <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL,
    subjects = NULL, penalize = TRUE, score_tests = TRUE,
    constraint_param = 0.1, margin = 1L, alpha = 0.05, p_adjust = 'BH',
    conf_level = 0.95, max_iters = 1000L, tol = 1e-4, max_abs_coef = 250,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('rademu')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)
  rademu_fit(environment())
}



# The pipeline.
rademu_fit <- function (env) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula', 'subjects'))
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]) else as.character(seq_len(D))
  samples  <- if (length(dn[[margin]])) as.character(dn[[margin]])

  penalize <- env$penalize
  if (!isTRUE(penalize) && !isFALSE(penalize))
    stop_input('`penalize` must be TRUE or FALSE.', arg = 'penalize')
  alpha      <- check_limits(env$alpha,      'alpha',      'rademu')
  conf_level <- check_limits(env$conf_level, 'conf_level', 'rademu')
  max_iters  <- check_limits(env$max_iters,  'max_iters',  'rademu')
  tol        <- check_limits(env$tol,        'tol',        'rademu')
  max_abs    <- check_limits(env$max_abs_coef,     'max_abs_coef',     'rademu')
  param      <- check_limits(env$constraint_param, 'constraint_param', 'rademu')
  p_adjust   <- pairwise_method(TRUE, env$p_adjust, TRUE)

  depth <- .Call(C_deseq2_sample_totals, counts, margin)
  if (any(depth == 0)) {
    s <- if (is.null(samples)) which(depth == 0) else samples[depth == 0]
    stop_input(
      'Every sample needs counts: ', name_list(as.character(s)), ' ',
      if (length(s) == 1L) 'has' else 'have', ' none.', arg = 'counts' )
  }
  feats <- which(.Call(C_deseq2_sample_totals, counts, 3L - margin) > 0)
  J     <- length(feats)
  if (J < 2L)
    stop_input(
      'rademu() compares each feature with the others: `counts` needs at ',
      'least two features with counts.', arg = 'counts' )


  #--------------------------------------------------------
  # The design, its distinct rows, and the subjects.
  #--------------------------------------------------------
  if (!is.null(formula_random(env$formula)$random))
    stop_input(
      'rademu() fits fixed effects only: `formula` must not have `(1 | ...)`. ',
      'For repeated measures, name the subjects in `subjects`.', arg = 'formula' )

  des <- withCallingHandlers(
    da_design(env$formula, env$data, env$groups, samples, n, 'rademu'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w))) invokeRestart('muffleWarning') )
  X     <- corncob_matrix(des$X, 'formula')
  xcols <- colnames(des$X)
  p     <- ncol(X)
  if (des$intercept != 0L)
    stop_input('`formula` must keep its intercept: remove `0` or `- 1`.', arg = 'formula')
  if (p < 2L)
    stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
  if (p > 64L)
    stop_input('rademu() fits designs of at most 64 columns; this one has ', p, '.', arg = 'formula')

  # A covariate far from 0 (a year) would need intercepts beyond
  # `max_abs_coef`: such columns are centred, which leaves their own
  # coefficients and tests as they are, and the intercept is put back below.
  shift <- colMeans(X)
  shift[1L] <- 0
  shift[abs(shift) <= 100 * apply(X, 2L, stats::sd)] <- 0
  X   <- sweep(X, 2L, shift)
  key <- do.call(paste, lapply(seq_len(p), function (k) sprintf('%.17g', X[, k] + 0)))
  grp <- match(key, unique(key))
  Xg  <- t(X[!duplicated(key), , drop = FALSE])

  subjects <- clust <- NULL
  if (!is.null(env$subjects)) {
    subjects <- sample_values(env$subjects, 'subjects', env$data, n, samples, '`counts`')
    subjects <- stats::setNames(as.character(subjects), samples)
    clust    <- match(subjects, unique(subjects)) - 1L
    if (max(clust) < 1L)
      stop_input('`subjects` must have at least two different values.', arg = 'subjects')
  }


  #--------------------------------------------------------
  # The fit and the score tests.
  #--------------------------------------------------------
  covs   <- xcols[-1L]
  tested <- rademu_tests(env$score_tests, covs, des$X, features)
  score  <- !isFALSE(env$score_tests)
  tests  <- which(tested[feats, , drop = FALSE], arr.ind = TRUE, useNames = FALSE)
  tests  <- cbind(tests[, 2L], tests[, 1L] - 1L)   # the design column and the feature, 0-based
  storage.mode(tests) <- 'integer'

  fit <- .Call(
    C_rademu, counts, margin, feats, Xg, grp - 1L, clust,
    c(param, tol, max_abs, max_iters, penalize), tests, env$cpus )

  if (!fit$converged)
    warning(
      'The estimates did not converge in ', max_iters, ' iterations: raise ',
      '`max_iters`.', call. = FALSE )
  open <- features[feats][rowSums(!is.finite(fit$se)) > 0]
  if (length(open))
    warning(
      'No finite estimate for ', name_list(open), ', and so no standard error ',
      'or test. Without the penalty, that is so for any feature absent from ',
      'a group.', call. = FALSE )
  else if (max(abs(fit$B)) >= 0.9 * max_abs)
    warning(
      'Some coefficients are within 10% of `max_abs_coef`, the largest ',
      'allowed: raise it.', call. = FALSE )
  lost <- which(!fit$null_converged)
  if (length(lost))
    warning(rademu_lost_text(
      paste0(features[feats][tests[lost, 2L] + 1L], if (p > 2L) paste0(' (', covs[tests[lost, 1L]], ')')),
      nrow(tests), alpha ), call. = FALSE )


  #--------------------------------------------------------
  # Matrices, a row per feature and a column per covariate.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(if (is.logical(m)) NA else NA_real_, D, p - 1L)
    out[feats, ] <- m
    out
  }
  est  <- full(t(fit$B)[, -1L, drop = FALSE])
  se   <- fit$se
  se[!is.finite(se)] <- NA_real_
  se   <- full(se)
  zc   <- rademu_zero_comparisons(counts, margin, des$X, D)
  conv <- matrix(NA, D, p - 1L, dimnames = list(features, covs))

  if (score) {
    stat <- matrix(NA_real_, D, p - 1L)
    at   <- cbind(feats[tests[, 2L] + 1L], tests[, 1L])
    stat[at] <- ifelse(is.finite(fit$stat), fit$stat, NA_real_)
    conv[at] <- fit$null_converged
  }
  else stat <- (est / se)^2
  pval <- stats::pchisq(stat, 1, lower.tail = FALSE)
  pval[zc & !is.na(pval) & pval <= 0.01] <- NA_real_
  padj <- pval
  for (k in seq_len(p - 1L)) padj[, k] <- da_adjust(pval[, k], p_adjust, alpha)$p_adjusted


  #--------------------------------------------------------
  # The table: a row per feature and covariate.
  #--------------------------------------------------------
  cell <- function (m) as.vector(t(m))
  q    <- stats::qnorm((1 + conf_level) / 2)
  out  <- data.frame(
    feature    = rep(features, each = p - 1L),
    covariate  = rep(covs, times = D),
    estimate   = cell(est),
    se         = cell(se),
    ci_lower   = cell(est - q * se),
    ci_upper   = cell(est + q * se),
    statistic  = cell(stat),
    p_value    = cell(pval),
    p_adjusted = cell(padj),
    stringsAsFactors = FALSE )
  out$reject          <- !is.na(out$p_adjusted) & out$p_adjusted <= alpha
  out$zero_comparison <- cell(zc)

  coef <- matrix(NA_real_, p, D, dimnames = list(xcols, features))
  coef[, feats] <- fit$B
  z <- fit$z
  if (any(shift != 0)) {
    b0 <- fit$B[1L, ] - drop(shift %*% fit$B)
    g0 <- .Call(C_rademu_center, b0, param)
    coef[1L, feats] <- b0 - g0
    z <- z + g0
  }
  mean <- .Call(C_corncob_summary, counts, margin, depth)$mean

  attr(out, 'method')           <- 'rademu'
  attr(out, 'formula')          <- des$formula
  attr(out, 'term')             <- des$groups
  attr(out, 'design')           <- des$X
  attr(out, 'test')             <- if (score) 'score' else 'wald'
  attr(out, 'penalize')         <- penalize
  attr(out, 'constraint_param') <- param
  attr(out, 'conf_level')       <- conf_level
  attr(out, 'subjects')         <- subjects
  attr(out, 'alpha')            <- alpha
  attr(out, 'p_adjust')         <- p_adjust
  attr(out, 'log_base')         <- exp(1)
  attr(out, 'coef')             <- coef
  attr(out, 'sample_effects')   <- stats::setNames(z, samples)
  attr(out, 'fit_converged')    <- fit$converged
  attr(out, 'converged')        <- conv
  attr(out, 'mean')             <- stats::setNames(ifelse(mean > 0, log10(mean), NaN), features)
  attr(out, 'n_samples')        <- env_n_samples(env)
  new_mieco(out, c('rademu', 'da', 'features'), base = 'data.frame')
}



# What the warning says of the score tests (named `which`, of `n`) whose null
# fits did not converge.
rademu_lost_text <- function (which, n, alpha) {
  one <- length(which) == 1L
  paste0(
    length(which), ' of the ', n, ' score tests ', if (one) 'is' else 'are',
    ' approximate, as the fit of the model without the difference tested did not settle. Don\'t rely on ',
    if (one) 'its p-value' else 'their p-values', ' where close to `alpha` (', alpha, '): ', name_list(which),
    '. In R, the attribute `converged` of the result marks them all.' )
}


# `score_tests` as a logical matrix, features x covariates.
rademu_tests <- function (tests, covs, X, features) {

  out <- matrix(FALSE, length(features), length(covs))
  if (isTRUE(tests) || isFALSE(tests)) {
    out[] <- tests
    return (out)
  }

  # The design columns that each name stands for: a column's own name, or
  # a term's columns.
  term <- label_name(attr(X, 'term.labels'))[attr(X, 'assign')[-1L]]
  cols <- function (nm) {
    hit <- lapply(nm, function (v) if (v %in% covs) which(covs == v) else which(term == label_name(v)))
    bad <- unique(nm[lengths(hit) == 0L])
    if (length(bad))
      stop_input(
        '`score_tests` must name covariates of the model (', name_list(covs),
        ') or its terms (', name_list(unique(term)), '), not ', name_list(bad), '.',
        arg = 'score_tests' )
    hit
  }

  if (is.character(tests) && length(tests) && !anyNA(tests)) {
    out[, unlist(cols(tests))] <- TRUE
    return (out)
  }

  if (is.data.frame(tests) && all(c('covariate', 'feature') %in% names(tests)) && nrow(tests)) {
    k   <- cols(as.character(tests$covariate))
    f   <- match(as.character(tests$feature), features)
    if (anyNA(f))
      stop_input(
        '`score_tests` has features that are not in `counts`: ',
        name_list(unique(as.character(tests$feature)[is.na(f)])), '.', arg = 'score_tests' )
    for (i in seq_along(f)) out[f[[i]], k[[i]]] <- TRUE
    return (out)
  }

  stop_input(
    '`score_tests` must be TRUE, FALSE, the names of covariates to test, or ',
    'a data frame with the columns `covariate` and `feature`.', arg = 'score_tests' )
}



# Whether each coefficient (features x covariates) compares two groups
# without counts of the feature: for a term with several columns that code
# groups (0 or 1, at most one 1 in a row), the group of each column and the
# one where they are all 0.
rademu_zero_comparisons <- function (counts, margin, X, D) {
  asg <- attr(X, 'assign')
  out <- matrix(FALSE, D, ncol(X) - 1L)
  for (a in unique(asg[duplicated(asg)])) {
    cols <- which(asg == a)
    G    <- X[, cols, drop = FALSE]
    if (!all(G == 0 | G == 1) || any(rowSums(G) > 1)) next
    sums <- .Call(C_rademu_group_sums, counts, margin, cbind(rowSums(G) == 0, G) + 0)
    for (k in seq_along(cols))
      out[, cols[[k]] - 1L] <- sums[, 1L] == 0 & sums[, k + 1L] == 0
  }
  out
}



#' Plots of radEmu Results
#'
#' `plot()` of a [rademu()] result draws [plot_forest()] by default;
#' [plot_volcano()], [plot_ma()] and [plot_rank()] are also available (see
#' [da_plots] for what each shows):
#'
#' * [plot_forest()]: the log fold differences and their robust Wald
#'   confidence intervals (at the result's `conf_level`) of the `n_features`
#'   features with the smallest adjusted p-values.
#' * [plot_volcano()]: each feature's log fold difference against its
#'   adjusted p-value.
#' * [plot_ma()]: the log fold difference against the feature's mean
#'   relative abundance (log10).
#' * [plot_rank()]: every feature's log fold difference, sorted.
#'
#' The differences are natural logs, relative to the typical feature (0:
#' the smoothed median of the covariate's coefficients). The decisions are
#' the score tests', so an interval can leave out 0 without a rejection,
#' and the other way round.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's coefficients to plot, as named in the
#'   result's `covariate` column. Defaults to the first column of the term
#'   of interest (the `term` attribute), or else to the first covariate; the
#'   first that was tested, if `score_tests` left that one out. A covariate
#'   that wasn't tested has no volcano plot (an error says so): the others
#'   show its estimates.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano and MA plots), those with the smallest adjusted p-values.
#'   In the rank plot, the highlighted features with the largest effects.
#'   Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values, or for a covariate that wasn't
#'   tested, the largest estimates for their standard errors. Default `30`;
#'   `Inf` for all.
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
#' @name rademu_plots
#' @examples
#'     set.seed(1)
#'     n  <- 20
#'     mu <- matrix(rep(exp(rnorm(25, 2)), each = n), n, 25)
#'     mu[11:20, 1:3] <- mu[11:20, 1:3] * 5
#'     x   <- matrix(rnbinom(n * 25, mu = mu, size = 2), n, 25)
#'     res <- rademu(x, groups = rep(c('a', 'b'), each = 10), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'volcano')
NULL



# The plots of rademu() results (?rademu_plots).
plot_mieco_rademu <- function (
    x, covariate = NULL, type = c('forest', 'volcano', 'ma', 'rank'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type      <- test_plot_type(type, c('forest', 'volcano', 'ma', 'rank'))
  tested    <- rademu_tested(x)
  # By default the term of interest's, or if only others were tested, those.
  if (is.null(covariate) && length(tested) && !da_rank_covariate(x, NULL) %in% tested) covariate <- tested[[1L]]
  covariate <- da_rank_covariate(x, covariate)
  r <- x[x$covariate == covariate, , drop = FALSE]

  if (type == 'volcano' && !covariate %in% tested)
    stop_input(
      '`covariate` "', covariate, '" was not tested, so it has no p-values to plot',
      if (length(tested)) paste0('; `score_tests` asked for ', name_list(tested), ' only'), '. To test it, run ',
      '`rademu()` with "', covariate, '" in `score_tests`, or with `score_tests = TRUE` for every covariate. ',
      'Its estimates alone are in the forest, MA and rank plots.', arg = 'covariate' )

  # Untested, the features with the clearest estimates come first in the
  # forest plot.
  p     <- r$p_adjusted
  extra <- NULL
  if (type == 'forest' && !covariate %in% tested) {
    p     <- -abs(r$estimate / r$se)
    extra <- 'features with the largest estimates for their standard errors'
  }

  da_plot(
    x, type, labels, n_features, list(...),
    est = r$estimate, p = p, reject = r$reject, feature = r$feature,
    mean = attr(x, 'mean', exact = TRUE), lo = r$ci_lower, hi = r$ci_upper,
    what     = covariate,
    est_lab  = 'Log fold difference (natural log), relative to the typical feature',
    mean_lab = 'Mean relative abundance (log10)',
    interval = sprintf('robust Wald %s confidence intervals', plot_pct(attr(x, 'conf_level', exact = TRUE))),
    num = numerator, den = denominator, extra = extra,
    tested = rademu_was_tested(r, attr(x, 'converged', exact = TRUE)) )

  invisible(x)
}


# Which rows of a rademu() table had a test: a score test (`converged`, its
# attribute, is NA without one), or with `score_tests = FALSE` a Wald test.
rademu_was_tested <- function (r, converged) {
  k <- cbind(match(r$feature, rownames(converged)), match(r$covariate, colnames(converged)))
  !is.na(r$statistic) | !is.na(converged[k])
}

# The covariates that were tested, of any feature.
rademu_tested <- function (x) {
  covs <- unique(as.character(x$covariate))
  covs[covs %in% x$covariate[rademu_was_tested(x, attr(x, 'converged', exact = TRUE))]]
}
