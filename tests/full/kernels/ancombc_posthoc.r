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
#
# From R/ancombc_posthoc.r, for the tests alone: README.md, here.

# The bootstrapped tests with given null draws (tests): `null_draws` is a
# features x k x n_bootstraps array (Dunnett: t or normal values; trend:
# standard normal coefficients), used in place of the sampler.
ancombc_dunnett_details <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), n_bootstraps = 100L, seed = 0L,
    cpus = n_cpus(), null_draws = NULL ) {

  ancombc_dunnett_fit(environment(), null_draws)
}

ancombc_trend_details <- function (
    fit, groups = attr(fit, 'term'), alpha = attr(fit, 'alpha'),
    p_adjust = attr(fit, 'p_adjust'), patterns = NULL, nodes = NULL,
    n_bootstraps = 100L, seed = 0L, cpus = n_cpus(), null_draws = NULL ) {

  ancombc_trend_fit(environment(), null_draws)
}

ancombc_dunnett_fit <- function (env, null_draws) {

  ph <- posthoc_setup(env, boot = TRUE)
  D  <- ph$D
  k  <- ph$k

  beta <- ph$beta
  var  <- ph$var
  if (!is.null(ph$valid)) {
    beta[!ph$valid, ] <- NaN
    var[!ph$valid, ]  <- NaN
  }
  W <- beta / sqrt(pmax(var, 0))

  draws <- posthoc_draws(null_draws, D, k, ph$n_bootstraps)
  exceed <- .Call(
    C_ancombc_dunnett, W, if (!is.null(ph$dof)) as.double(ph$dof),
    ph$n_bootstraps, ph$seed, draws, ph$cpus )

  # The screen (_dunn_global()).
  p_global <- exceed / ph$n_bootstraps
  if (!is.null(ph$valid)) p_global[!ph$valid] <- 1
  screen <- posthoc_adjust_global(p_global, 'BH', ph$alpha)$reject

  out <- posthoc_mdfdr(ph, beta, var, ph$labels, screen, 'dunnett')
  posthoc_sensitivity(out, ph, function (f)
    ancombc_dunnett(f, ph$groups, ph$alpha, ph$p_adjust, ph$n_bootstraps, ph$seed, ph$cpus) )
}

ancombc_trend_fit <- function (env, null_draws) {

  ph <- posthoc_setup(env, boot = TRUE)
  D  <- ph$D
  k  <- ph$k


  #--------------------------------------------------------
  # Patterns and nodes.
  #--------------------------------------------------------
  patterns <- env$patterns
  nodes    <- env$nodes

  if (is.null(patterns)) {
    inc <- diag(k)
    if (k > 1L) inc[cbind(2:k, 1:(k - 1L))] <- -1
    patterns <- list(increasing = inc, decreasing = -inc)
  }
  if (is.matrix(patterns)) patterns <- list(patterns)
  if (!is.list(patterns) || length(patterns) == 0L)
    stop_input('`patterns` must be a list of constraint matrices.', arg = 'patterns')
  for (i in seq_along(patterns)) {
    p <- patterns[[i]]
    if (!is.numeric(p) || !is.matrix(p) || ncol(p) != k || nrow(p) < 1L || !all(is.finite(p)))
      stop_input(
        'Each of `patterns` must be a numeric matrix with one column per ',
        'coefficient of `groups` (', k, ').' )
    storage.mode(p) <- 'double'
    patterns[[i]] <- unname(p)
  }
  nms <- names(patterns)
  if (is.null(nms)) nms <- rep('', length(patterns))
  nms[!nzchar(nms)] <- paste0('pattern', which(!nzchar(nms)))
  names(patterns) <- nms

  if (is.null(nodes)) nodes <- rep(k, length(patterns))
  if (!is.null(names(nodes)) && all(names(nodes) %in% nms)) nodes <- nodes[nms]
  if (!is.numeric(nodes) || length(nodes) != length(patterns) || anyNA(nodes) ||
      any(nodes %% 1 != 0) || any(nodes < 1 | nodes > k))
    stop_input('`nodes` must give each pattern a coefficient between 1 and ', k, '.', arg = 'nodes')


  #--------------------------------------------------------
  # Statistics and bootstrap (C).
  #--------------------------------------------------------
  draws <- posthoc_draws(null_draws, D, k, ph$n_bootstraps)
  res   <- .Call(
    C_ancombc_trend, ph$beta, ph$var, ph$vcov,
    if (!is.null(ph$valid)) ph$valid, patterns, as.integer(nodes) - 1L,
    ph$n_bootstraps, ph$seed, draws, ph$cpus )

  pval <- res$counts[seq_len(D)] / ph$n_bootstraps
  if (!is.null(ph$valid)) pval[!ph$valid] <- 1
  adj  <- posthoc_adjust_global(pval, ph$p_adjust, ph$alpha)

  out <- data.frame(
    feature    = ph$features,
    pattern    = nms[res$counts[D + seq_len(D)]],
    w          = res$W,
    p_value    = pval,
    p_adjusted = adj$q,
    reject     = adj$reject,
    stringsAsFactors = FALSE )

  out <- posthoc_result(out, ph, 'trend')

  # The sensitivity analysis uses the global test's decisions, as ANCOMBC's
  # (its trend test is random).
  glob <- function (f) ancombc_global(f, ph$groups, ph$alpha, ph$p_adjust, ph$cpus)
  if (!is.null(ph$sensitivity))
    out <- posthoc_sensitivity(out, ph, glob, main_reject = glob(ph$fit)$reject)
  attr(out, 'p_value_bound') <- 1 / ph$n_bootstraps
  attr(out, 'patterns') <- patterns
  attr(out, 'nodes')    <- stats::setNames(as.integer(nodes), nms)
  beta <- res$beta
  dimnames(beta) <- list(ph$features, ph$labels)
  attr(out, 'coef') <- beta
  out
}

# Checks the arguments of a post-hoc test (in env) and extracts the fit's
# grouping coefficients. Returns a list: D, k, features, beta (D x k), var
# (D x k), vcov (D x k x k), dof (NULL or D), valid (NULL or logical D),
# levels (the non-reference levels, or every level without an intercept),
# labels (each coefficient's comparison), groups, alpha, p_adjust, method,
# cpus, and with boot = TRUE n_bootstraps and seed.
posthoc_setup <- function (env, boot = FALSE) {

  fit <- env$fit
  if (!is_mieco(fit, 'ancombc') || is.null(attr(fit, 'coef')) ||
      is.null(attr(attr(fit, 'design'), 'xlevels')))
    stop_input('`fit` must be a result of ancombc() or ancombc2().', arg = 'fit')

  validate_cpus(env)

  groups <- env$groups
  design <- attr(fit, 'design')
  xlev   <- attr(design, 'xlevels')
  terms  <- attr(design, 'term.labels')

  if (is.null(groups))
    stop_input(
      '`groups` is required: the fit was made without one, so name a ',
      'categorical variable of its formula.', arg = 'groups' )
  if (!is.character(groups) || length(groups) != 1L || is.na(groups))
    stop_input('`groups` must be the name of a variable in the fit\'s formula.', arg = 'groups')
  term <- match(groups, label_name(terms))
  if (is.na(term))
    stop_input('`groups` must be a term in the fit\'s formula: ', name_list(groups), ' is not.', arg = 'groups')
  if (!groups %in% names(xlev))
    stop_input('`groups` (', name_list(groups), ') must be categorical.', arg = 'groups')
  lev <- xlev[[groups]]
  if (length(lev) < 3L)
    stop_input('`groups` must have at least three observed levels.', arg = 'groups')
  gi <- which(attr(design, 'assign') == term)
  if (length(gi) < 2L)
    # nocov start (the fits' designs code a factor of three or more levels
    # in two or more columns, by treatment or full coding)
    stop_input(
      '`groups` (', name_list(groups), ') gives fewer than two design columns: ',
      'it must be categorical.', arg = 'groups' )
    # nocov end

  # Treatment coding (with an intercept): the levels after the first, each
  # against the first. Full coding: every level, as itself.
  if (length(gi) == length(lev) - 1L) {
    levels <- lev[-1L]
    labels <- paste(levels, '-', lev[[1L]])
  }
  else {
    levels <- lev
    labels <- lev
  }

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')

  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  coef <- attr(fit, 'coef')
  est  <- attr(fit, 'estimable')
  # Features whose coefficients are not estimable, or not finite (as from
  # a fit of zero variance), are left out as non-estimable.
  valid <- apply(is.finite(coef[, gi, drop = FALSE]), 1L, all)
  if (!is.null(est)) valid <- valid & apply(est[, gi, drop = FALSE], 1L, all)
  if (all(valid)) valid <- NULL

  out <- list(
    D        = nrow(coef),
    k        = length(gi),
    features = rownames(coef),
    beta     = unname(coef[, gi, drop = FALSE]),
    var      = unname(attr(fit, 'var')[, gi, drop = FALSE]),
    vcov     = unname(attr(fit, 'vcov')[, gi, gi, drop = FALSE]),
    dof      = if (!is.null(attr(fit, 'dof'))) unname(attr(fit, 'dof')),
    valid    = unname(valid),
    levels   = levels,
    labels   = labels,
    groups   = groups,
    alpha    = as.double(alpha),
    p_adjust = p_adjust,
    method   = attr(fit, 'method'),
    cpus     = env$cpus,
    fit      = fit,
    sensitivity = attr(fit, 'sensitivity') )

  if (boot) {
    n_bootstraps <- env$n_bootstraps
    if (!is.numeric(n_bootstraps) || length(n_bootstraps) != 1L || !is.finite(n_bootstraps) ||
        n_bootstraps < 1 || n_bootstraps %% 1 != 0 || n_bootstraps > .Machine$integer.max)
      stop_input('`n_bootstraps` must be a single positive integer.', arg = 'n_bootstraps')
    validate_seed(env)
    out$n_bootstraps <- as.integer(n_bootstraps)
    out$seed         <- env$seed
  }

  out
}

# The mdFDR step shared by the pairwise and Dunnett's tests
# (_mdfdr_pairwise(), _mdfdr_dunnett()), and their table.
posthoc_mdfdr <- function (ph, beta, var, labels, screen, test) {

  D  <- ph$D
  m  <- ncol(beta)
  se <- sqrt(pmax(var, 0))
  W  <- beta / se

  p <- if (is.null(ph$dof)) 2 * core_pnorm(abs(W), lower.tail = FALSE)
       else suppressWarnings(2 * core_pt(abs(W), ph$dof, lower.tail = FALSE))
  p <- p * screen
  p[!is.na(p) & p == 0] <- 1
  p[is.na(p)] <- 1

  R <- sum(screen)
  q <- matrix(1, D, m)
  if (R > 0) {
    n <- m * D / R
    for (f in seq_len(D)) q[f, ] <- core_p_adjust(p[f, ], ph$p_adjust, n = n)
  }

  byrow <- function (x) as.vector(t(x))
  out <- data.frame(
    feature    = rep(ph$features, each = m),
    comparison = rep(labels, times = D),
    log_fc     = byrow(beta),
    se         = byrow(se),
    w          = byrow(W),
    p_value    = byrow(p),
    p_adjusted = byrow(q),
    reject     = byrow(q <= ph$alpha),
    stringsAsFactors = FALSE )

  posthoc_result(out, ph, test)
}

# The sensitivity analysis of a post-hoc result, when the fit has one: the
# same test (`rerun`, a function of a fit) on the fit at each pseudocount;
# `passed_ss` is TRUE where its decision (or, for the trend test, the global
# test's, `main_reject`) is the same in every fit, and `reject_robust` is
# reject & passed_ss.
posthoc_sensitivity <- function (out, ph, rerun, main_reject = out$reject) {
  sens <- ph$sensitivity
  if (is.null(sens)) return (out)
  passed <- rep(TRUE, nrow(out))
  for (f in sens$fits) passed <- passed & (rerun(f)$reject == main_reject)
  out$passed_ss     <- passed
  out$reject_robust <- out$reject & passed
  attr(out, 'sensitivity') <- sens$pseudocounts
  out
}

posthoc_result <- function (out, ph, test) {
  attr(out, 'method')   <- ph$method
  attr(out, 'term')     <- ph$groups
  attr(out, 'alpha')    <- ph$alpha
  attr(out, 'p_adjust') <- ph$p_adjust
  if ('log_fc' %in% names(out)) attr(out, 'log_base') <- exp(1)
  if (!is.null(ph$n_bootstraps)) {
    attr(out, 'n_bootstraps') <- ph$n_bootstraps
    attr(out, 'seed')         <- ph$seed
  }
  out <- new_mieco(out, paste0('ancombc_', test), base = 'data.frame')
  out
}

posthoc_draws <- function (draws, D, k, B) {
  if (is.null(draws)) return (NULL)
  stopifnot(is.numeric(draws), identical(as.integer(dim(draws)), as.integer(c(D, k, B))))
  storage.mode(draws) <- 'double'
  draws
}
