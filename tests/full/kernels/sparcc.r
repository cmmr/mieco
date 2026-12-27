# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SparCC (Friedman & Alm 2012), written from the paper alone; see
# src/core/sparcc.c and plans/sparcc.md.
#
# From R/sparcc.r, for the tests alone: README.md, here.

# sparcc() with the details the tests need. `log_fractions`: a list of
# n x D matrices (samples x features), one per draw, of log abundances to
# use in place of the Dirichlet draws. `block_pairs`: pairs per stored
# block (0: the default for the memory). `details = FALSE` returns what
# sparcc() would.
sparcc_details <- function (
    counts, margin = 1L, n_draws = 100L, max_exclusions = 20L,
    exclusion_threshold = 0.1, permutations = 0L, seed = 0L,
    cpus = n_cpus(), log_fractions = NULL, block_pairs = 0, details = TRUE ) {

  clust <- NULL
  sparcc_fit(environment(), details, log_fractions, block_pairs)
}

sparcc_fit <- function (env, details = FALSE, log_fractions = NULL, block_pairs = 0) {

  validate_clust(env)
  info   <- sparcc_input(env)
  counts <- env$counts
  margin <- env$margin
  cpus   <- env$cpus
  validate_seed(env)
  seed   <- env$seed
  n      <- info$n
  D      <- info$D

  count_arg <- function (arg, min) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < min ||
        v %% 1 != 0 || v > .Machine$integer.max)
      stop_input(
        '`', arg, '` must be a single ',
        if (min > 0) 'positive' else 'non-negative', ' integer.', arg = arg )
    as.integer(v)
  }
  n_draws        <- count_arg('n_draws', 1)
  max_exclusions <- count_arg('max_exclusions', 0)
  permutations   <- count_arg('permutations', 0)

  thr <- env$exclusion_threshold
  if (!is.numeric(thr) || length(thr) != 1L || is.na(thr) || thr < 0)
    stop_input('`exclusion_threshold` must be a single non-negative number.', arg = 'exclusion_threshold')
  thr <- as.double(thr)

  given <- NULL
  if (!is.null(log_fractions)) {
    stopifnot(
      is.list(log_fractions), length(log_fractions) >= 1L,
      all(vapply(log_fractions, function (m) identical(as.integer(dim(m)), c(n, D)), logical(1))) )
    given   <- array(as.double(unlist(log_fractions)), c(n, D, length(log_fractions)))
    stopifnot(all(is.finite(given)))
    n_draws <- length(log_fractions)
  }

  res <- .Call(
    C_sparcc, counts, margin, n_draws, max_exclusions, thr, permutations,
    seed, given, as.double(block_pairs), isTRUE(details), cpus )

  r <- res$rho
  attributes(r) <- list(
    Size   = D,
    Labels = info$features,
    Diag   = FALSE,
    Upper  = FALSE,
    class  = c('mieco', 'dist'), .mieco = mieco_stamp('dist') )
  attr(r, 'method')    <- 'sparcc'
  attr(r, 'n_samples') <- n
  attr(r, 'variances') <- stats::setNames(res$variances, info$features)
  if (permutations > 0L) attr(r, 'p_value') <- res$p_value
  r <- set_mieco(r, title = FEATURE_ASSOCS$name[match('sparcc', FEATURE_ASSOCS$id)])


  #--------------------------------------------------------
  # Warnings.
  #--------------------------------------------------------
  if (res$n_nonpos > 0L)
    warning(sprintf(
      paste0(
        'In %d of the %d draws, some features had an estimated variance ',
        'that was not positive (%d in all); their correlations in those ',
        'draws were left out of the medians.' ),
      res$n_draws_nonpos, n_draws, res$n_nonpos), call. = FALSE )

  n_na <- sum(is.na(r))
  if (n_na > 0L)
    warning(sprintf(
      '%d of the %d pairs have no correlation in any draw, and are NA.',
      n_na, length(r) ), call. = FALSE )

  n_big <- sum(abs(r) > 1, na.rm = TRUE)
  if (n_big > 0L)
    warning(sprintf(
      paste0(
        '%d of the %d correlations are beyond -1 or 1: the variances are ',
        'poorly estimated (too few features, or too many strongly ',
        'correlated pairs excluded).' ),
      n_big, length(r) ), call. = FALSE )

  r <- dist_clust(r, env$clust, cpus)
  ord <- attr(r, 'order', exact = TRUE)
  if (!is.null(ord)) {
    v <- attr(r, 'variances')[ord]
    names(v) <- attr(r, 'Labels')     # positions, for unnamed features
    attr(r, 'variances') <- v
  }

  if (!isTRUE(details)) return (r)

  list(
    rho            = r,
    draw_rho       = res$draw_rho,
    draw_variances = t(res$draw_variances),
    n_exclusions   = res$n_exclusions,
    exclusions     = res$exclusions,
    stop           = c('max_exclusions', 'threshold', 'three', 'singular')[res$stop],
    null_rho       = res$null_rho )
}

# Checks the count table of sparcc() in `env`: numeric, finite,
# non-negative, at least 3 samples and 4 features; warns for values that
# are not whole numbers.
sparcc_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  counts <- env$counts

  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (any(vals %% 1 != 0))
    warning(
      '`counts` are not all whole numbers. SparCC expects raw counts: the ',
      'spread of its Dirichlet draws, and so its results, depend on their ',
      'size.', call. = FALSE )
  remove('vals')

  margin <- env$margin
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  if (D < 4L)
    stop_input('`counts` must have at least 4 features for SparCC.', arg = 'counts')
  if (n < 3L)
    stop_input('`counts` must have at least 3 samples for SparCC.', arg = 'counts')

  list(
    D        = D,
    n        = n,
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]) )
}
