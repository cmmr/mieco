# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# corncob, written clean room from Martin, Witten & Willis (2020), the
# documentation of corncob 0.4.2 and its outputs; corncob's code (GPL) was
# not read. How each rule was settled from outputs is recorded in
# plans/corncob.md. The per-feature fits are in src/core/corncob.c.



#' Beta-binomial Regression of Abundance and Variability (corncob)
#'
#' Tests each feature for differential abundance, and optionally for
#' differential variability, with corncob's beta-binomial regression
#' (Martin, Witten & Willis 2020): each feature's count out of its sample's
#' total is beta-binomial, with its mean relative abundance and its
#' over-dispersion each a logistic-linear model of the covariates. A
#' feature's abundance is then tested while its variability is modelled,
#' and the other way round.
#'
#' @inheritParams deseq2
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Whole numbers only: corncob models each count out of its sample's
#'        total, the sum of the sample's counts over every feature of the
#'        table (corncob's `M`). Features that are zero in every sample get
#'        `NA` results.
#'
#' @param formula  The abundance model, a one-sided formula over the columns of `data`,
#'        such as `~ status + age`, or the same as a string (corncob's
#'        `formula`). Factors (and character or logical columns) are coded
#'        with treatment contrasts, the first level (in sorted order, or a
#'        factor's own order) the reference. Fixed effects only. See
#'        [mieco_formula] for what a formula may hold. `NULL` (the default) is
#'        `~ groups`.
#'
#' @param phi_formula  The variability (over-dispersion) model, a
#'        one-sided formula over the columns of `data` (corncob's
#'        `phi.formula`). `NULL` (the default) is the abundance model, as in
#'        corncob's examples, so that a feature's abundance is tested while
#'        its variability may differ with the same covariates. `~ 1` gives
#'        every sample the same over-dispersion.
#'
#' @param lrt  `FALSE` (the default) for Wald tests of the coefficients
#'        (from the observed information), `TRUE` for likelihood ratio
#'        tests, each refitting the model without the coefficient (corncob's
#'        `test = "Wald"` and `"LRT"`).
#'
#' @param variability  `TRUE` to also test the coefficients of
#'        `phi_formula` (differential variability), reported in the columns
#'        `phi_*`. Default `FALSE`.
#'
#' @param n_draws  `0` (the default) for the tests' asymptotic p-values,
#'        or the number of parametric bootstrap draws (corncob's `boot =
#'        TRUE` with `B`): each test's statistic is recomputed on data drawn
#'        from the model fitted without the coefficient, and the p-value is
#'        \eqn{(b + 1) / (B + 1)}, \eqn{b} the draws at least as extreme as
#'        the data. Each test of each feature takes \eqn{B} more fits (two
#'        with `lrt = TRUE`).
#'
#' @param alpha  The significance level behind `reject` (and `phi_reject`).
#'        Default `0.05`, as corncob's `fdr_cutoff`.
#'
#' @param p_adjust  How to adjust the p-values over features, per covariate
#'        (and separately for the variability tests): `'BH'` (the default;
#'        corncob's `fdr = "fdr"`) or any other method of
#'        [stats::p.adjust()]. `NA` p-values are left out of the family.
#'
#' @param max_iters  The most Newton iterations of each fit. Default
#'        `100`.
#'
#' @param tol  The fits stop when a Newton step would raise the
#'        log-likelihood by less than `tol` (and take that step). Default
#'        `1e-10`.
#'
#' @param seed  An integer seed for the bootstrap draws. The same `seed`
#'        gives the same results, for any number of `cpus`.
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
#'   `c("corncob", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [corncob_plots]) with a row per feature and covariate (every
#'   column of the abundance design but the intercept; with `variability =
#'   TRUE`, also those of the variability design that the abundance design
#'   lacks), in the order of `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the design column, as [stats::model.matrix()] names it
#'     (`'statussick'`, `'age'`).
#'   * `estimate`: the abundance coefficient, a log odds ratio (logit
#'     scale): for a rare feature, close to the natural log fold change of
#'     its relative abundance.
#'   * `se`: its standard error.
#'   * `statistic`: the Wald statistic \eqn{z}, or with `lrt = TRUE` the
#'     likelihood ratio \eqn{2 (\ell_1 - \ell_0)}.
#'   * `p_value`: its p-value (normal, \eqn{\chi^2_1}, or the bootstrap's).
#'   * `p_adjusted`: adjusted with `p_adjust`, per covariate.
#'   * `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).
#'   * With `variability = TRUE`: `phi_estimate`, `phi_se`,
#'     `phi_statistic`, `phi_p_value`, `phi_p_adjusted` and `phi_reject`,
#'     the same for the coefficient of the variability model (logit of the
#'     over-dispersion \eqn{\phi}).
#'   * `reason`: why a feature has no tests (`NA` when it has them):
#'     `"zero"` (zero in every sample), `"separated"` (its presence is
#'     perfectly predicted by a design, so its estimates are infinite;
#'     corncob's discriminant taxa) or `"not converged"`.
#'
#'   Attributes: `method` (`'corncob'`), `formula`, `phi_formula`, `term`
#'   (the term of interest, or `NULL`), `design` and `phi_design` (the model
#'   matrices), `test` (`'wald'` or `'lrt'`), `variability`, `n_draws`,
#'   `seed`, `alpha`, `p_adjust`, `log_base` (`NA`: the effects are on the
#'   logit scale), `depth` (each sample's total, named by sample), and per
#'   feature (named by feature): `loglik` (the log-likelihood, with the
#'   binomial coefficients), `converged`, `coef_phi` (the variability
#'   model's coefficients, a feature \eqn{\times} column matrix, with
#'   `se_phi`) and `mean` (the log10 mean relative abundance). With
#'   `n_draws`, `n_draws_used` (feature \eqn{\times} test: the draws whose
#'   fits could be used; draws whose presence pattern makes a design
#'   separable are left out).
#'
#' @details
#' **The model.** The count \eqn{W_i} of a feature in sample \eqn{i}, out of
#' the sample's total \eqn{M_i}, is beta-binomial: binomial with a
#' probability drawn from a beta distribution of mean \eqn{\mu_i} and
#' over-dispersion \eqn{\phi_i}, so that \eqn{E(W_i) = M_i \mu_i} and
#' \eqn{\mathrm{Var}(W_i) = M_i \mu_i (1 - \mu_i) (1 + (M_i - 1) \phi_i)},
#' with \eqn{\mathrm{logit}(\mu_i) = x_i^\top \beta} (`formula`) and
#' \eqn{\mathrm{logit}(\phi_i) = z_i^\top \beta^*} (`phi_formula`). The
#' coefficients \eqn{\beta} describe differences in relative abundance;
#' \eqn{\beta^*} differences in how much it varies between samples beyond
#' sampling (the "Anna Karenina" pattern, where dysbiotic communities vary
#' more). Each is estimated while the other is modelled, so a change in
#' variability is not mistaken for one in abundance. Like the other DA
#' methods here, it compares abundances relative to each sample's total.
#'
#' **Fitting.** The parameters maximize the likelihood, by Newton steps on
#' the observed information (damped where a step would lower the
#' likelihood), from a binomial GLM's coefficients and a moment estimate of
#' \eqn{\phi}. The standard errors come from the inverse of the observed
#' information (corncob's model-based standard errors), and the Wald test
#' compares \eqn{\hat\beta_j / \mathrm{se}_j} with the normal
#' distribution, as corncob's `differentialTest()` and `waldchisq()` do.
#' The likelihood ratio test refits the model without the coefficient.
#'
#' **Separation.** When a feature is absent from every sample of a group,
#' or more generally when a direction of the design keeps the fit of the
#' samples where the feature is present and only lowers (raises) the mean
#' (variability) where it is absent, the likelihood has no maximum and the
#' estimates diverge. Such features are found exactly beforehand (by a
#' linear feasibility problem on the null space of the design over the
#' samples where the feature is present), and reported with `reason =
#' "separated"` and `NA` tests, as corncob filters its discriminant taxa.
#'
#' **Benchmarks.** corncob is one of the few methods that model
#' variability. In Nearing et al. (2022) its results resembled the other
#' count models', with many significant features and inflated false
#' discoveries on some data; Yang & Chen (2022) found it did not control
#' the FDR in some settings. Check its findings with [da_sensitivity()]
#' (which reruns it with `phi_formula = "~1"`) and with the plain tests
#' ([da_wilcoxon()], [da_lm()]).
#'
#' **Differences from corncob.** Written from corncob 0.4.2's
#' documentation and outputs (its code was not read). The fits are solved
#' to full precision (corncob's trust-region optimizer stops at its own
#' tolerance), so estimates and standard errors agree with corncob's to
#' about \eqn{10^{-6}}, not to rounding. Every coefficient is tested on its
#' own, with one row per feature and covariate (corncob's
#' `differentialTest()` tests the difference between two models, one
#' p-value per feature; for a term of one column, a two-level factor or a
#' number, the two agree). The Wald p-values are normal, as
#' `differentialTest()`'s; corncob's `summary()` of one fit uses a
#' t-distribution on \eqn{n - p - q} degrees of freedom. A bootstrap draw
#' that would be separated is left out (its count is in `n_draws_used`).
#' Not offered: robust (sandwich) standard errors, Rao score tests,
#' contrasts (`contrastsTest()`), links other than the logit, and
#' non-integer counts.
#'
#' **Computation.** The table is read by feature from its sparse form, and
#' every feature's fits run in C, threaded over features (`cpus`); results
#' are identical for any number of threads. The bootstrap draws of each
#' feature and test come from their own random number stream.
#'
#' @section Same names in other packages:
#' None known: corncob's own functions are `bbdml()` and
#' `differentialTest()`.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('martin2020', 'nearing2022', 'yang2022', 'pelto2025')`
#'
#' @seealso [da_test()], [deseq2()], [da_sensitivity()], [corncob_plots].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Counts of 40 features in 24 samples; features 1 to 4 more abundant
#'     # in 'case', features 5 and 6 more variable there.
#'     set.seed(1)
#'     n  <- 24
#'     g  <- rep(c('control', 'case'), each = n / 2)
#'     mu <- rep(exp(seq(-6, -3, length.out = 40)), each = n)
#'     mu <- matrix(mu, n, 40)
#'     mu[g == 'case', 1:4] <- mu[g == 'case', 1:4] * 3
#'     phi <- matrix(0.01, n, 40)
#'     phi[g == 'case', 5:6] <- 0.2
#'     p <- matrix(rbeta(n * 40, mu * (1 - phi) / phi, (1 - mu) * (1 - phi) / phi), n, 40)
#'     x <- matrix(rbinom(n * 40, 5000, p), n, 40, dimnames = list(NULL, paste0('f', 1:40)))
#'     meta <- data.frame(status = g)
#'
#'     res <- corncob(x, groups = 'status', data = meta, variability = TRUE, cpus = 1)
#'     head(res)
#'     res$feature[res$reject]
#'     res$feature[res$phi_reject]
#'
#'     # Likelihood ratio tests, the variability the same in every sample.
#'     corncob(x, ~ status, meta, phi_formula = ~ 1, lrt = TRUE, cpus = 1)
corncob <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL,
    phi_formula = NULL, lrt = FALSE, variability = FALSE, n_draws = 0L,
    margin = 1L, alpha = 0.05, p_adjust = 'BH', max_iters = 100L,
    tol = 1e-10, seed = 0L,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('corncob')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)
  corncob_fit(environment())
}



# The pipeline.
corncob_fit <- function (env) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula', 'phi_formula'))
  validate_cpus(env)
  validate_seed(env)

  counts <- env$counts
  margin <- env$margin
  cpus   <- env$cpus
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (any(vals != round(vals)))
    stop_input(
      'corncob models counts: `counts` must be whole numbers (not ',
      'proportions or normalized values).', arg = 'counts' )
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

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    v
  }
  lrt         <- flag('lrt')
  variability <- flag('variability')

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')
  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  whole <- function (arg, lo) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < lo || v != round(v) ||
        v > .Machine$integer.max)
      stop_input('`', arg, '` must be a single whole number of at least ', lo, '.', arg = arg)
    as.integer(v)
  }
  n_draws   <- whole('n_draws', 0)
  max_iters <- whole('max_iters', 1)
  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop_input('`tol` must be a single positive number.', arg = 'tol')

  depth <- .Call(C_deseq2_sample_totals, counts, margin)
  if (any(depth == 0)) {
    s <- if (is.null(samples)) which(depth == 0) else samples[depth == 0]
    stop_input(
      'Every sample needs counts, its total being what each count is out of: ',
      name_list(as.character(s)), ' ', if (length(s) == 1L) 'has' else 'have', ' none.',
      arg = 'counts' )
  }


  #--------------------------------------------------------
  # The designs.
  #--------------------------------------------------------
  for (f in list(env$formula, env$phi_formula))
    if (!is.null(formula_random(f)$random))
      stop_input('corncob() fits fixed effects only: its formulas must not have `(1 | ...)`.', arg = 'formula')

  des <- withCallingHandlers(
    da_design(env$formula, env$data, env$groups, samples, n, 'corncob'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w))) invokeRestart('muffleWarning') )
  X <- corncob_matrix(des$X, 'formula')

  if (is.null(env$phi_formula)) {
    pdes <- des
    Z    <- X
  }
  else {
    d2 <- des$data
    rownames(d2) <- NULL
    pdes <- withCallingHandlers(
      da_design(env$phi_formula, d2, NULL, NULL, n, 'corncob'),
      warning = function (w)
        if (grepl('rank deficient', conditionMessage(w))) invokeRestart('muffleWarning') )
    Z <- corncob_matrix(pdes$X, 'phi_formula')
  }
  if (n <= ncol(X) + ncol(Z))
    stop_input(
      'corncob needs more samples than the two designs have columns: ', n,
      ' samples, ', ncol(X) + ncol(Z), ' columns.', arg = 'formula' )

  xcols <- colnames(des$X)
  zcols <- colnames(pdes$X)
  xi    <- which(xcols != '(Intercept)')
  zi    <- which(zcols != '(Intercept)')
  if (!length(xi) && !(variability && length(zi)))
    stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
  if (variability && !length(zi))
    stop_input(
      'There is nothing to test in the model of variability: it has no term ',
      'besides the intercept. Give `phi_formula` a term, leave it out to use ',
      'the abundance model, or turn off `variability`.', arg = 'phi_formula' )

  # The tests: each abundance coefficient, then each variability one.
  tests <- cbind(model = rep(0L, length(xi)), col = xi - 1L)
  if (variability) tests <- rbind(tests, cbind(model = 1L, col = zi - 1L))
  storage.mode(tests) <- 'integer'


  #--------------------------------------------------------
  # Features zero everywhere, or separated.
  #--------------------------------------------------------
  scan  <- .Call(C_corncob_scan, counts, margin, depth, X, Z, cpus)
  zero  <- scan < 0L
  sep   <- rep(FALSE, D)
  check <- which(scan > 0L)
  if (length(check)) {
    K <- .Call(C_deseq2_columns, counts, margin, check)
    for (k in seq_along(check)) {
      w <- K[, k]
      sep[check[[k]]] <-
        (bitwAnd(scan[check[[k]]], 1L) > 0L && corncob_separated(w, depth, X, FALSE)) ||
        (bitwAnd(scan[check[[k]]], 2L) > 0L && corncob_separated(w, depth, Z, TRUE))
    }
  }


  #--------------------------------------------------------
  # The fits and tests.
  #--------------------------------------------------------
  fit <- .Call(
    C_corncob, counts, margin, depth, X, Z, as.integer(zero | sep), tests, lrt,
    c(max_iters, tol), n_draws, env$seed, cpus )

  p  <- ncol(X)
  T  <- nrow(tests)
  j  <- ifelse(tests[, 'model'] == 0L, tests[, 'col'] + 1L, p + tests[, 'col'] + 1L)
  est  <- fit$coef[, j, drop = FALSE]
  se   <- fit$se[, j, drop = FALSE]
  stat <- fit$stat
  conv <- fit$converged & (if (lrt || n_draws > 0L) fit$converged0 else TRUE)
  conv[is.na(conv)] <- FALSE
  pval <- if (n_draws > 0L) (fit$n_ge + 1) / (fit$n_ok + 1)
          else if (lrt) core_pchisq(stat, 1, lower.tail = FALSE)
          else 2 * core_pnorm(-abs(stat))
  bad  <- !conv | is.na(stat) | (n_draws > 0L & !(fit$n_ok > 0))
  pval[bad] <- NA_real_

  reason <- rep(NA_character_, D)
  reason[!fit$converged %in% TRUE] <- 'not converged'
  reason[zero] <- 'zero'
  reason[sep]  <- 'separated'
  feat_na <- !is.na(reason)
  est[feat_na, ] <- NA_real_
  se[feat_na, ]  <- NA_real_
  stat[feat_na, ] <- NA_real_
  pval[feat_na, ] <- NA_real_
  # Tests whose null fit failed: the feature has estimates, but no test.
  part <- !feat_na & apply(is.na(pval), 1L, any)
  reason[part] <- 'not converged'

  padj <- pval
  for (t in seq_len(T)) padj[, t] <- da_adjust(pval[, t], p_adjust, alpha)$p_adjusted


  #--------------------------------------------------------
  # The table: a row per feature and covariate.
  #--------------------------------------------------------
  rows <- xcols[xi]
  if (variability) rows <- c(rows, setdiff(zcols[zi], rows))
  R    <- length(rows)
  ab   <- which(tests[, 'model'] == 0L)
  ph   <- which(tests[, 'model'] == 1L)
  cell <- function (m, which_t, names_t) {
    out <- matrix(NA_real_, D, R)
    hit <- match(names_t, rows)
    out[, hit] <- m[, which_t, drop = FALSE]
    as.vector(t(out))
  }
  xn <- xcols[tests[ab, 'col'] + 1L]

  out <- data.frame(
    feature    = rep(features, each = R),
    covariate  = rep(rows, times = D),
    estimate   = cell(est,  ab, xn),
    se         = cell(se,   ab, xn),
    statistic  = cell(stat, ab, xn),
    p_value    = cell(pval, ab, xn),
    p_adjusted = cell(padj, ab, xn),
    stringsAsFactors = FALSE )
  out$reject <- !is.na(out$p_adjusted) & out$p_adjusted < alpha
  if (variability) {
    zn <- zcols[tests[ph, 'col'] + 1L]
    out$phi_estimate   <- cell(est,  ph, zn)
    out$phi_se         <- cell(se,   ph, zn)
    out$phi_statistic  <- cell(stat, ph, zn)
    out$phi_p_value    <- cell(pval, ph, zn)
    out$phi_p_adjusted <- cell(padj, ph, zn)
    out$phi_reject     <- !is.na(out$phi_p_adjusted) & out$phi_p_adjusted < alpha
  }
  out$reason <- rep(reason, each = R)

  by_feat <- function (x) stats::setNames(x, features)
  cphi <- fit$coef[, p + seq_len(ncol(Z)), drop = FALSE]
  sphi <- fit$se[, p + seq_len(ncol(Z)), drop = FALSE]
  cphi[feat_na, ] <- NA_real_
  sphi[feat_na, ] <- NA_real_
  dimnames(cphi) <- dimnames(sphi) <- list(features, zcols)
  smry <- .Call(C_corncob_summary, counts, margin, depth)
  lch  <- smry$lchoose
  mean <- smry$mean

  attr(out, 'method')      <- 'corncob'
  attr(out, 'formula')     <- des$formula
  attr(out, 'phi_formula') <- pdes$formula
  attr(out, 'term')        <- des$groups
  attr(out, 'design')      <- des$X
  attr(out, 'phi_design')  <- pdes$X
  attr(out, 'test')        <- if (lrt) 'lrt' else 'wald'
  attr(out, 'variability') <- variability
  attr(out, 'n_draws')     <- n_draws
  attr(out, 'seed')        <- env$seed
  attr(out, 'alpha')       <- alpha
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'log_base')    <- NA_real_
  attr(out, 'depth')       <- stats::setNames(depth, samples)
  attr(out, 'loglik')      <- by_feat(ifelse(feat_na & !reason %in% 'not converged', NA_real_, fit$loglik + lch))
  attr(out, 'converged')   <- by_feat(fit$converged %in% TRUE)
  attr(out, 'coef_phi')    <- cphi
  attr(out, 'se_phi')      <- sphi
  attr(out, 'mean')        <- by_feat(ifelse(mean > 0, log10(mean), NaN))
  if (n_draws > 0L) {
    used <- fit$n_ok
    dimnames(used) <- list(features, ifelse(tests[, 'model'] == 0L, xcols[tests[, 'col'] + 1L],
                                            paste0('phi:', zcols[tests[, 'col'] + 1L])))
    attr(out, 'n_draws_used') <- used
  }
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('corncob', 'da', 'features'), base = 'data.frame')

  out
}



# A design as a plain double matrix, of full rank.
corncob_matrix <- function (X, arg) {
  Xd <- X
  attributes(Xd) <- list(dim = dim(X))
  storage.mode(Xd) <- 'double'
  if (la_rank(Xd) < ncol(Xd))
    stop_input(
      'The design of `', arg, '` is rank deficient: some of its columns are ',
      'combinations of others. Remove the redundant terms.', arg = arg )
  Xd
}



# Whether a feature (counts w, totals M) is separated in design X: whether
# some direction d of the coefficients leaves the fit of the samples with
# 0 < w < M unchanged (X_int d = 0) and moves the others one way, without
# bound: the mean down where w = 0 and up where w = M (variability =
# FALSE), or the over-dispersion up at both (TRUE), each of which raises
# their likelihood. With N a basis of X_int's null space and V the other
# samples' rows of X N (signs as above), that is d = N e with V e <= 0, not
# all 0, which exists unless some y > 0 has V'y = 0 (Stiemke's lemma):
# whether min over z >= 0 of |V'(1 + z)| is positive.
corncob_separated <- function (w, M, X, variability) {

  int <- w > 0 & w < M
  Xi  <- X[int, , drop = FALSE]
  P   <- ncol(X)
  if (any(int)) {
    # (With rows of 0, so that there are P vectors.)
    sv <- la_svd(rbind(Xi, matrix(0, max(0L, P - nrow(Xi)), P)))
    r  <- sum(sv$d > max(dim(Xi)) * max(sv$d) * 1e-10)
    if (r == P) return (FALSE)  # (from corncob_fit(), never: the scan found a lower rank)
    N <- sv$v[, seq.int(r + 1L, P), drop = FALSE]
  }
  else N <- diag(P)

  V <- X[!int, , drop = FALSE] %*% N
  if (!variability) V[w[!int] > 0, ] <- -V[w[!int] > 0, ]
  scale <- max(1, abs(V))
  V <- V[rowSums(abs(V)) > 1e-9 * scale, , drop = FALSE]
  if (!nrow(V)) return (FALSE)  # nocov: then X N = 0, and X has full rank

  A <- t(V)
  b <- -rowSums(A)
  corncob_nnls(A, b) > 1e-8 * scale * nrow(V)
}



# The residual norm |A z - b| of the non-negative least squares fit z >= 0
# (Lawson & Hanson 1974, chapter 23).
corncob_nnls <- function (A, b, tol = 1e-12) {

  m <- ncol(A)
  z <- numeric(m)
  P <- logical(m)
  w <- drop(crossprod(A, b))
  for (it in seq_len(3L * m)) {
    if (all(P) || max(w[!P]) <= tol * max(1, abs(w))) break
    j <- which(!P)[which.max(w[!P])]
    P[j] <- TRUE
    repeat {
      s <- numeric(m)
      s[P] <- la_qr_coef(la_qr(A[, P, drop = FALSE]), b)
      s[is.na(s)] <- 0
      if (all(s[P] > 0)) break
      q <- P & s <= 0
      a <- min(z[q] / (z[q] - s[q]))
      z <- z + a * (s - z)
      P <- P & z > tol
      z[!P] <- 0
    }
    z <- s
    w <- drop(crossprod(A, b - A %*% z))
  }
  sqrt(sum((b - A %*% z)^2))
}



#' Plots of corncob Results
#'
#' `plot()` of a [corncob()] result draws [plot_volcano()] by default;
#' [plot_ma()], [plot_forest()] and [plot_rank()] are also available (see
#' [da_plots] for what each shows):
#'
#' * [plot_volcano()]: each feature's coefficient against its adjusted
#'   p-value.
#' * [plot_ma()]: the coefficient against the feature's mean relative
#'   abundance (log10).
#' * [plot_forest()]: the coefficients and their Wald confidence intervals
#'   of the `n_features` most significant features.
#' * [plot_rank()]: every feature's coefficient, sorted.
#'
#' The coefficients are on the logit scale: log odds ratios of the relative
#' abundance (`model = "abundance"`), or of the over-dispersion
#' (`"variability"`, for a result fitted with `variability = TRUE`).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's coefficients to plot, as named in the
#'   result's `covariate` column. Defaults to the first column of the term
#'   of interest (the `term` attribute), or else to the first covariate.
#' * `model`: `"abundance"` (the default) or `"variability"`: which model's
#'   coefficients and tests to plot.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano and MA plots), those with the smallest adjusted p-values.
#'   In the rank plot, the highlighted features with the largest effects.
#'   Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values. Default `30`; `Inf` for all.
#' * `conf_level`: The confidence level of the forest plot's intervals.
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
#' @name corncob_plots
#' @examples
#'     set.seed(1)
#'     n <- 20
#'     p <- matrix(rbeta(n * 30, 2, 200), n, 30)
#'     p[11:20, 1:3] <- p[11:20, 1:3] * 4
#'     x <- matrix(rbinom(n * 30, 3000, p), n, 30)
#'     res <- corncob(x, groups = rep(c('a', 'b'), each = 10), variability = TRUE, cpus = 1)
#'     plot(res)
#'     plot(res, type = 'forest')
#'     plot(res, model = 'variability')
NULL



# The plots of corncob() results (?corncob_plots).
plot_mieco_corncob <- function (
    x, covariate = NULL, model = c('abundance', 'variability'),
    type = c('volcano', 'ma', 'forest', 'rank'), labels = 10, n_features = 30,
    conf_level = 0.95, numerator = NULL, denominator = NULL, ... ) {

  type  <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  model <- test_plot_type(model, c('abundance', 'variability'))
  ab    <- model == 'abundance'
  if (!ab && !isTRUE(attr(x, 'variability', exact = TRUE)))
    stop_input(
      'This result has no tests of variability to plot, only of abundance: ',
      'run corncob again with `variability` turned on.', arg = 'model' )

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')

  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  pre <- if (ab) '' else 'phi_'
  est <- r[[paste0(pre, 'estimate')]]
  se  <- r[[paste0(pre, 'se')]]
  q   <- core_qnorm((1 + conf_level) / 2)

  da_plot(
    x, type, labels, n_features, list(...),
    est = est, p = r[[paste0(pre, 'p_adjusted')]], reject = r[[paste0(pre, 'reject')]],
    feature = r$feature, mean = attr(x, 'mean', exact = TRUE),
    lo = est - q * se, hi = est + q * se,
    what     = if (ab) covariate else paste0(covariate, ', variability'),
    est_lab  = if (ab) 'Log odds ratio (abundance)' else 'Log odds ratio (over-dispersion)',
    mean_lab = 'Mean relative abundance (log10)',
    interval = sprintf('Wald %s confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )

  invisible(x)
}
