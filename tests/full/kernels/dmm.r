# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written from Holmes, Harris & Quince (2012) (clean room). Bioconductor's
# DirichletMultinomial (LGPL) and mothur (GPL) were only run, to compare
# outputs; their source was not read. See src/core/dmm.c.
#
# From R/dmm.r, for the tests alone: README.md, here.

# dmm(), with an internal hook: `init`, an n x K matrix of starting weights
# (one number of types), replacing the k-means starts (for comparisons with
# other software from shared starting values).
dmm_core <- function (
    counts, n_types = 'auto', criterion = c('laplace', 'aic', 'bic'),
    n_starts = 1L, max_iters = 1000L, tol = 1e-10, eta = 0.1, nu = 0.1,
    seed = 0L, margin = 1L, cpus = n_cpus(), default_k = FALSE, init = NULL ) {

  criterion <- match.arg(criterion)
  validate_counts()
  validate_margin()
  validate_cpus()

  if (is.logical(counts) && is.matrix(counts))
    storage.mode(counts) <- 'double'

  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (any(vals %% 1 != 0))
    warning(
      '`counts` has values that are not whole numbers. dmm() models raw ',
      'counts: proportions or scaled values give a meaningless fit.', call. = FALSE )
  remove('vals')

  smp     <- count_samples(counts, margin)
  n       <- smp$n
  samples <- if (is.null(smp$labels)) as.character(seq_len(n)) else smp$labels
  features <- count_samples(counts, 3L - margin)$labels
  S       <- count_samples(counts, 3L - margin)$n
  if (is.null(features)) features <- as.character(seq_len(S))

  if (n < 2)
    stop_input('dmm() needs at least 2 samples.')
  if (S < 2)
    stop_input('dmm() needs at least 2 features.')

  tot <- sample_totals(counts, margin)
  if (any(tot <= 0))
    stop_input(
      'Every sample needs a positive total; these have none: ',
      name_list(samples[tot <= 0]), '.' )

  n_types   <- dmm_n_types(n_types, n, default_k)
  n_starts  <- at_most(dmm_count(n_starts, 'n_starts'), 'n_starts')
  max_iters <- dmm_count(max_iters, 'max_iters')
  validate_seed()
  if (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol < 0)
    stop_input('`tol` must be a single non-negative number.', arg = 'tol')
  for (nm in c('eta', 'nu')) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0)
      stop_input('`', nm, '` must be a single positive number.', arg = nm)
  }

  if (!is.null(init)) {
    stopifnot(length(n_types) == 1, is.matrix(init), nrow(init) == n, ncol(init) == n_types)
    storage.mode(init) <- 'double'
  }


  #--------------------------------------------------
  # EM for each number of types (src/core/dmm.c).
  #--------------------------------------------------
  fits <- .Call(
    C_dmm, counts, margin, n_types, n_starts, max_iters, as.double(tol),
    seed, as.double(eta), as.double(nu), init, cpus )

  bad <- vapply(fits, function (f) f[[1]] == 0L, TRUE)
  if (any(bad))
    stop_input(
      'Could not start ', paste(n_types[bad], collapse = ', '),
      ' types: there are fewer distinct samples. Try smaller `n_types`.', arg = 'n_types' )

  M    <- n_types * S + n_types - 1
  nle  <- vapply(fits, `[[`, 0, 2)
  ldet <- vapply(fits, `[[`, 0, 3)

  selection <- data.frame(
    n_types   = n_types,
    laplace   = nle + ldet / 2 - M / 2 * log(2 * pi),
    aic       = nle + M,
    bic       = nle + M / 2 * log(n),
    nle       = nle,
    n_iters   = vapply(fits, `[[`, 0L, 4),
    converged = vapply(fits, `[[`, NA, 5) )

  crit <- selection[[criterion]]
  best <- which.min(replace(crit, is.nan(crit), Inf))
  if (length(best) == 0) best <- 1L # nocov
  selection$selected <- seq_along(n_types) == best

  if (!all(selection$converged))
    warning(
      'EM did not converge within ', max_iters, ' iterations for ',
      paste(n_types[!selection$converged], collapse = ', '), ' types.', call. = FALSE )
  if (anyNA(selection$laplace))
    # nocov start (a numerical failure: at EM's optimum the Hessian is
    # positive definite; no input found makes it otherwise)
    warning(
      'The Laplace approximation is undefined (the Hessian is not positive ',
      'definite) for ', paste(n_types[is.na(selection$laplace)], collapse = ', '),
      ' types.', call. = FALSE )
    # nocov end


  #--------------------------------------------------
  # The result.
  #--------------------------------------------------
  fit   <- fits[[best]]
  K     <- n_types[[best]]
  labs  <- as.character(seq_len(K))
  alpha <- fit[[7]]
  post  <- fit[[9]]
  dimnames(alpha) <- list(labs, features)
  dimnames(post)  <- list(samples, labs)

  A        <- core_row_sums(alpha)
  profiles <- alpha / A
  assign   <- max.col(post, ties.method = 'first')
  type     <- factor(assign, levels = seq_len(K), labels = labs)

  types <- data.frame(
    stringsAsFactors = FALSE,
    type        = factor(labs, levels = labs),
    n_samples   = tabulate(assign, K),
    top_feature = types_top_feature(profiles, K),
    weight      = fit[[8]],
    precision   = unname(A) )

  df <- data.frame(
    stringsAsFactors = FALSE,
    sample      = samples,
    type        = type,
    probability = post[cbind(seq_len(n), assign)] )

  new_mieco_types(
    df, 'dmm', types, profiles, selection,
    posterior = post,
    alpha     = alpha,
    criterion = criterion )
}

# Checks `n_types` against `n` samples. The default 1:7 is cut to 1:n.
dmm_n_types <- function (n_types, n, default = FALSE) {
  if (default || is_auto(n_types)) {
    k <- min(7L, n)
    return (say_auto('n_types', seq_len(k), sprintf(
      'n_types = 1 to %d%s.', k, if (k < 7L) sprintf(': there are %d samples', n) else '' )))
  }
  n_types <- types_numbers(n_types)
  if (any(n_types < 1) || any(n_types > n))
    stop_input('`n_types` must be between 1 and ', n, ' (the number of samples).', arg = 'n_types')
  n_types
}

dmm_count <- function (x, what) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < 1 || x %% 1 != 0 ||
      x > .Machine$integer.max)
    stop_input('`', what, '` must be a single positive whole number.', arg = what)
  as.integer(x)
}
