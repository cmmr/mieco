# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SPIEC-EASI (Kurtz et al. 2015): the pipeline and StARS written from the
# papers alone; the solvers are ported from scikit-learn (src/core/spiec_easi.c).
# See plans/spiec_easi.md.
#
# From R/spiec_easi.r, for the tests alone: README.md, here.

# spiec_easi_*() with the details the tests need. `estimator`: 'mb' or
# 'glasso'. `subsamples`: an m x B matrix of 1-based sample indices to use
# in place of the PCG draws. `pen_diag`: penalize the glasso's diagonal.
# With `details`, StARS and the full data's fit run along the whole path
# (not only down to the first lambda above the cap), and a list is
# returned: result, lambda, n_fit, frequencies (npairs x L),
# instability_raw, instability, selected, path (D x D x L: precision, or
# coefficients with column i = node i), cov (glasso), subsamples
# (1-based). `state_bytes`: the most memory for running StARS by rounds
# (0 runs each subsample's whole path; see src/core/spiec_easi.c).
spiec_easi_details <- function (
    counts, estimator = 'mb', margin = 1L, pseudocount = 1, rule = 'or',
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    seed = 0L, cpus = n_cpus(), subsamples = NULL, pen_diag = TRUE,
    details = TRUE, state_bytes = 2^31 ) {

  clust <- NULL
  if (estimator != 'mb') rule <- 'or'
  spiec_easi_run(
    environment(), paste0('spiec_easi_', estimator),
    subsamples = subsamples, pen_diag = pen_diag, details = details,
    state_bytes = state_bytes )
}

# The StARS selection: the index of the smallest lambda (largest index) whose
# monotonized instability is at most `cap`; 1 when none is. `instability` is
# already monotonized.
stars_select <- function (instability, cap) {
  ok <- which(instability <= cap)
  if (length(ok) == 0L) return (1L)
  max(ok)
}

# Instability per lambda from edge counts (npairs x L) over B subsamples, on
# SpiecEasi's scale (both triangles over choose(D, 2): 4 mean theta (1 -
# theta) over the pairs), then monotonized. Computed as C's se_instability()
# does, from the exact sum of c (B - c), so that both get the same doubles.
stars_instability <- function (counts, B, D) {
  raw <- 4 * colSums(counts * (B - as.double(counts))) / (B * B * choose(D, 2))
  list(raw = raw, monotone = cummax(raw))
}

spiec_easi_run <- function (
    env, method, subsamples = NULL, pen_diag = TRUE, details = FALSE,
    state_bytes = 2^31 ) {

  mb <- method == 'spiec_easi_mb'
  if (mb) env$rule <- match.arg(env$rule, c('or', 'and'))
  rule_and <- mb && env$rule == 'and'

  validate_clust(env)
  validate_seed(env)
  info <- log_ratio_input('SPIEC-EASI', env = env, dense_out = FALSE)
  D    <- info$D
  n    <- info$n
  cpus <- env$cpus

  if (D < 3L)
    stop_input('`counts` must have at least 3 features for SPIEC-EASI.', arg = 'counts')
  if (n < 4L)
    stop_input('`counts` must have at least 4 samples for SPIEC-EASI.', arg = 'counts')

  count_arg <- function (arg, min) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < min ||
        v %% 1 != 0 || v > .Machine$integer.max)
      stop_input('`', arg, '` must be a single integer of at least ', min, '.', arg = arg)
    as.integer(v)
  }
  num_arg <- function (arg, lo, hi, what) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || !(v > lo) || !(v < hi))
      stop_input('`', arg, '` must be ', what, '.', arg = arg)
    as.double(v)
  }

  max_iters <- count_arg('max_iters', 1)
  tol       <- num_arg('tol', 0, Inf, 'a single positive number')
  cap       <- env$max_instability
  if (!is.numeric(cap) || length(cap) != 1L || !is.finite(cap) || cap <= 0 || cap > 1)
    stop_input('`max_instability` must be a single number above 0 and at most 1.', arg = 'max_instability')
  cap <- as.double(cap)

  lambda <- env$lambda
  if (is.null(lambda)) {
    n_lambdas <- count_arg('n_lambdas', 1)
    ratio     <- num_arg('lambda_min_ratio', 0, 1, 'a single number between 0 and 1')
  }
  else {
    if (!is.numeric(lambda) || length(lambda) < 1L || !all(is.finite(lambda)) ||
        any(lambda < 0) || any(diff(lambda) >= 0))
      stop_input('`lambda` must be NULL or a decreasing vector of non-negative numbers.', arg = 'lambda')
    lambda    <- as.double(lambda)
    n_lambdas <- length(lambda)
    ratio     <- 0
  }

  if (is.null(subsamples)) {
    B <- count_arg('n_subsamples', 2)
    m <- env$subsample_size
    if (is.null(m)) {
      sr <- if (n > 144) 10 * sqrt(n) / n else 0.8
      m  <- floor(n * sr)
    }
    else {
      if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m %% 1 != 0 || m < 2)
        stop_input('`subsample_size` must be NULL or a single integer of at least 2.', arg = 'subsample_size')
      if (m >= n)
        stop_input(
          '`subsample_size` must be smaller than the number of samples (', n, ').', arg = 'subsample_size' )
    }
    m <- as.integer(m)
    subs <- NULL
  }
  else {
    subs <- subsamples
    stopifnot(is.matrix(subs), nrow(subs) >= 2L, ncol(subs) >= 2L,
              all(subs >= 1 & subs <= n), all(subs %% 1 == 0))
    B    <- ncol(subs)
    m    <- nrow(subs)
    subs <- matrix(as.integer(subs) - 1L, m, B)
  }

  # Memory: each task keeps about 4 D^2 doubles and an m x D copy of the
  # data; at most 2 GB across the threads.
  per_task <- (4 * as.double(D)^2 + as.double(m) * D) * 8
  nt <- max(1L, min(as.integer(cpus), as.integer(floor(2^31 / per_task))))

  estimator <- if (mb) 1L else 0L

  Z <- .Call(C_spiec_easi_clr, env$counts, env$margin, env$pseudocount, cpus)

  st <- .Call(
    C_spiec_easi_stars, Z, lambda, n_lambdas, ratio, subs, B, m, env$seed,
    estimator, as.integer(rule_and), as.integer(pen_diag), max_iters, tol,
    cap, isTRUE(details), as.double(state_bytes), nt )

  if (st$fail == 1L) stop_mieco('Memory allocation failed.')      # nocov

  # StARS stops at the first lambda whose instability is above the cap
  # (no smaller one can be selected), or before the first lambda whose fit
  # failed on a subsample (the graphical lasso, near the unpenalized end:
  # see spiec_easi_fail()); `n_fit` lambdas were fitted on every subsample.
  lambda <- st$lambda
  L      <- length(lambda)
  n_fit  <- st$n_fit
  if (n_fit == 0L) spiec_easi_fail(lambda[1])
  inst   <- stars_instability(st$counts, B, D)
  if (n_fit < L) {
    inst$raw[-seq_len(n_fit)]      <- NA_real_
    inst$monotone[-seq_len(n_fit)] <- NA_real_
  }
  k <- stars_select(inst$monotone[seq_len(n_fit)], cap)

  fit <- .Call(
    C_spiec_easi_fit, Z, if (details) lambda else lambda[seq_len(k)],
    estimator, as.integer(rule_and), as.integer(pen_diag), max_iters, tol,
    isTRUE(details) )

  if (details) {
    # The weights at the selected lambda: refit down to it.
    fit_k <- .Call(
      C_spiec_easi_fit, Z, lambda[seq_len(k)], estimator, as.integer(rule_and),
      as.integer(pen_diag), max_iters, tol, FALSE )
    if (fit_k$n_fit < k) spiec_easi_fail(lambda[fit_k$n_fit + 1L])  # nocov: defensive, all subsamples fit
    weights <- fit_k$weights
  }
  else {
    if (fit$n_fit < k) spiec_easi_fail(lambda[fit$n_fit + 1L])  # nocov: defensive, all subsamples fit
    weights <- fit$weights
  }

  r <- weights
  attributes(r) <- list(
    Size   = D,
    Labels = info$features,
    Diag   = FALSE,
    Upper  = FALSE,
    class  = c('mieco', 'dist'), .mieco = mieco_stamp('dist', plots = c('heatmap', 'curve')) )
  attr(r, 'method')          <- method
  attr(r, 'n_samples')       <- n
  attr(r, 'lambda_selected') <- lambda[k]
  attr(r, 'max_instability') <- cap
  attr(r, 'lambda')          <- lambda
  attr(r, 'instability')     <- inst$monotone
  attr(r, 'stability')       <- st$counts[, k] / B
  r <- set_mieco(r, title = FEATURE_ASSOCS$name[match(method, FEATURE_ASSOCS$id)])


  #--------------------------------------------------------
  # Warnings.
  #--------------------------------------------------------
  if (any(fit$constant)) {
    nm <- if (is.null(info$features)) which(fit$constant) else info$features[fit$constant]
    warning(sprintf(
      '%d feature%s with zero variance after the clr (%s) %s no edges.',
      sum(fit$constant), if (sum(fit$constant) > 1) 's' else '',
      paste(utils::head(nm, 5), collapse = ', '),
      if (sum(fit$constant) > 1) 'have' else 'has' ), call. = FALSE )
  }

  if (inst$monotone[1] > cap)
    warning(sprintf(
      paste0(
        'The instability is above `max_instability` (%g) at every lambda; ',
        'the largest lambda (%g) was selected.' ), cap, lambda[1]), call. = FALSE )
  else if (st$stop == 2L && k == n_fit)
    warning(sprintf(
      paste0(
        'The graphical lasso failed at lambda = %g and below (the correlation ',
        'matrix is too ill-conditioned there), so StARS selected the last ',
        'lambda before it; a smaller one might have been stable. Try ',
        'spiec_easi_mb().' ), lambda[n_fit + 1L]), call. = FALSE )
  else if (st$stop == 0L && k == L && L > 1L)
    warning(
      'StARS selected the smallest lambda of the path: the path may be too ',
      'short (lower `lambda_min_ratio`).', call. = FALSE )

  # Fits below the selected lambda don't change the result: the clr's
  # collinearity makes the near-unpenalized end of the path slow to converge.
  n_nc <- sum(st$nonconv[seq_len(k)]) + sum(fit$nonconv[seq_len(k)])
  if (n_nc > 0L)
    warning(sprintf(
      paste0(
        'The solver did not converge within `max_iters` (%d) in %d of the ',
        'fits at or above the selected lambda; raise `max_iters` or `tol`.' ),
      max_iters, n_nc), call. = FALSE )

  n_big <- sum(abs(r) > 1)
  if (n_big > 0L)
    warning(sprintf(
      '%d of the %d edge weights are beyond -1 or 1 (%s).', n_big, sum(r != 0),
      if (mb) 'regression coefficients of strongly collinear features'
      else 'the graphical lasso did not reach a positive definite estimate' ), # nocov (glasso_fit() in src/core/spiec_easi.c stops on a non-PD estimate)
      call. = FALSE )

  r <- dist_clust(r, env$clust, cpus)

  if (!isTRUE(details)) return (r)

  path <- fit$path
  dn   <- list(info$features, info$features, NULL)
  if (!is.null(info$features)) dimnames(path) <- dn
  cov  <- if (!mb) fit$cov
  if (!is.null(cov) && !is.null(info$features)) dimnames(cov) <- dn

  list(
    result          = r,
    lambda          = lambda,
    n_fit           = n_fit,
    frequencies     = st$counts / B,
    instability_raw = inst$raw,
    instability     = inst$monotone,
    selected        = k,
    path            = path,
    cov             = cov,
    subsamples      = st$subsamples + 1L )
}

# The graphical lasso fails when its working covariance stops being positive
# definite: near lambda = 0 when the correlation matrix is singular (more
# features than samples), or at lambda = 0 itself.
spiec_easi_fail <- function (lambda) {
  stop_mieco(sprintf(
    paste0(
      'The graphical lasso failed at lambda = %g: the correlation matrix is ',
      'too ill-conditioned there. Use a larger `lambda_min_ratio` or `lambda`, ',
      'or spiec_easi_mb().' ), lambda) )
}
