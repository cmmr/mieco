# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SECOM (Lin, Eggesbo & Peddada 2022): an R and C port (src/core/secom.c) of
# .s_diff_est(), .abn_est(), .sparse_linear(), .sparse_dist(),
# secom_linear() and secom_dist() from the R package ANCOMBC 2.4.0. ANCOMBC's
# notice:
#
#   ANCOMBC: Copyright (c) Huang Lin.
#   Licensed under the Artistic License 2.0. The full text of the license
#   is in inst/COPYRIGHTS, and at
#   https://opensource.org/license/artistic-2-0.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4): restructured for mieco (threaded C, PCG splits and
#   permutations, Huo & Szekely's fast distance covariance, clean-room
#   replacements for Hmisc's rcorr(), DescTools's
#   Winsorize() and energy's dcor() and dcor.test()), distributed as part of
#   the package mieco, which is not ANCOMBC and doesn't prevent ANCOMBC
#   from being installed. See plans/secom.md, and the "Differences from
#   ANCOMBC" section below.
#
# From R/secom.r, for the tests alone: README.md, here.

# secom_*() with the details the tests need. `id` names the function;
# `splits`: an n1 x n_splits matrix of 1-based training samples to use in
# place of random splits (n1 = n - floor(n / log(n))). Returns list(result,
# bias, y (n x D, bias-corrected), w (winsorised), corr_s (each feature's
# correlation with the biases), r_raw (before the false-positive filter),
# loss (n_splits x n_thresholds), splits, n_bias).
secom_details <- function (
    counts, id = 'secom_pearson', margin = 1L, pseudocount = 0,
    bias_counts = NULL, winsorize = c(0.05, 0.95), max_bias_corr = 0.5,
    n_thresholds = 100L, n_splits = 10L, permutations = 999L, seed = 0L,
    cpus = n_cpus(), splits = NULL ) {

  clust <- NULL
  secom_fit(environment(), id, details = TRUE, splits = splits)
}

# The permutations secom_dcor() uses for packed pair `pair` (1-based)
# with `m` samples in common: an m x n_perm matrix of 1-based indices.
secom_perms <- function (m, n_perm, seed, pair) {
  .Call(C_secom_perms, as.integer(m), as.integer(n_perm), as.integer(seed), as.integer(pair))
}

secom_fit <- function (env, id, details = FALSE, splits = NULL) {

  validate_clust(env)
  info  <- secom_input(env)
  validate_seed(env)
  n     <- info$n
  D     <- info$D
  cpus  <- env$cpus
  seed  <- env$seed

  count_arg <- function (arg, min) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < min ||
        v %% 1 != 0 || v > .Machine$integer.max)
      stop_input(
        '`', arg, '` must be a single ',
        if (min > 0) 'positive' else 'non-negative', ' integer.', arg = arg )
    as.integer(v)
  }

  wins <- env$winsorize
  if (!is.numeric(wins) || length(wins) != 2L || anyNA(wins) ||
      wins[[1]] < 0 || wins[[2]] > 1 || wins[[1]] > wins[[2]])
    stop_input(
      '`winsorize` must be two probabilities, the lower one first, ',
      'such as c(0.05, 0.95).', arg = 'winsorize' )

  # `Inf` turns the filter off.
  mbc <- check_limits(env$max_bias_corr, 'max_bias_corr', 'secom_pearson')

  kind <- switch(id, secom_pearson = 0L, secom_spearman = 1L, secom_dcor = 2L)
  linear <- kind < 2L
  if (linear) {
    n_thresholds <- count_arg('n_thresholds', 1)
    n_splits     <- count_arg('n_splits', 1)
    n1           <- as.integer(n - floor(n / log(n)))
    if (!is.null(splits)) {
      splits <- as.matrix(splits)
      stopifnot(
        is.numeric(splits), nrow(splits) == n1, all(splits >= 1 & splits <= n),
        all(splits %% 1 == 0), all(apply(splits, 2, anyDuplicated) == 0) )
      storage.mode(splits) <- 'integer'
      n_splits <- ncol(splits)
    }
  }
  else {
    permutations <- count_arg('permutations', 0)
  }


  #--------------------------------------------------------
  # The biases, the bias-corrected abundances, winsorised.
  #--------------------------------------------------------
  prep <- .Call(
    C_secom_prep, env$counts, env$margin, as.double(env$pseudocount),
    info$bias, info$bias_margin, as.double(wins) )

  if (prep$n_bias == 0L)
    stop_input(
      'No feature can be used to estimate the sample biases: each needs ',
      'non-zero counts in at least 2 samples, not all equal.' )

  if (info$D_bias < 50L)
    warning(sprintf(
      paste0(
        'The sample biases were estimated from %d features. SECOM needs ',
        'many (more than 50) for its estimate to be consistent: give a ',
        'finer table as `bias_counts`.' ), info$D_bias), call. = FALSE )

  bias <- prep$bias
  n_nan <- sum(is.na(bias))
  if (n_nan > 0L)
    warning(sprintf(
      paste0(
        '%d of the %d samples have no counts in the features used for the ',
        'sample biases, so their biases, and all their values, are ',
        'missing.' ), n_nan, n), call. = FALSE )
  bias[is.na(bias)] <- NA_real_
  names(bias) <- info$samples


  #--------------------------------------------------------
  # The correlations.
  #--------------------------------------------------------
  res <- .Call(C_secom_assoc, prep$w, kind, if (linear) 0L else permutations, seed, cpus)
  r   <- res$r
  np  <- res$n_pairs

  nobs <- colSums(!is.na(prep$w))
  if (any(np < 10L) || any(nobs < 10L))
    warning(
      'Some pairs of features have fewer than 10 samples in common (or ',
      'some features fewer than 10 non-zero samples): their correlations ',
      'are unstable. Pairs with fewer than 2 have correlation 0 and ',
      'p-value 1. See `attr(x, "n_pairs")`.', call. = FALSE )

  if (linear) {
    df <- np - 2
    tt <- r * sqrt(df / (1 - r^2))
    p  <- 2 * core_pt(-abs(tt), df)
    p[!is.na(r) & abs(r) == 1] <- 0     # also with 2 samples, as Hmisc
    p[np < 2L | is.na(p)] <- 1
  }
  else if (permutations > 0L) {
    p <- (res$hits + 1) / (permutations + 1)
  }
  else p <- NULL


  #--------------------------------------------------------
  # The cross-validated threshold.
  #--------------------------------------------------------
  if (linear) {
    v    <- abs(r[!is.na(r) & r <= 1 - 1e-12])   # (ANCOMBC: r != 1. Here not 1 but for rounding, either.)
    top  <- if (length(v)) max(v) else 0
    grid <- seq(0, top, length.out = n_thresholds)
    cv   <- .Call(
      C_secom_cv, prep$w, kind, as.double(grid), splits, n_splits, n1, seed, cpus )
    cv_error  <- core_col_means(cv$loss)
    threshold <- grid[[which.min(cv_error)]]
  }


  #--------------------------------------------------------
  # The false-positive filter.
  #--------------------------------------------------------
  r_raw <- r
  flag  <- which(!is.na(prep$corr_s) & prep$corr_s > mbc)
  if (length(flag) >= 2L) {
    ii  <- rep(flag, times = length(flag))
    jj  <- rep(flag, each  = length(flag))
    k   <- ii < jj
    ii  <- ii[k]
    jj  <- jj[k]
    pos <- (ii - 1) * D - (ii - 1) * ii / 2 + (jj - ii)
    r[pos] <- 0
    if (!is.null(p)) p[pos] <- 1
  }

  n_na <- sum(is.na(r))
  if (n_na > 0L)
    warning(sprintf(
      paste0(
        '%d of the %d pairs have no correlation (a feature is constant on ',
        'their samples in common), and are NA.' ), n_na, length(r)), call. = FALSE )


  #--------------------------------------------------------
  # The result.
  #--------------------------------------------------------
  attributes(r) <- list(
    Size   = D,
    Labels = info$features,
    Diag   = FALSE,
    Upper  = FALSE,
    class  = c('mieco', 'dist'), .mieco = mieco_stamp('dist') )
  attr(r, 'method')    <- id
  attr(r, 'n_samples') <- n
  attr(r, 'bias')      <- bias
  if (linear) {
    attr(r, 'threshold')  <- threshold
    attr(r, 'thresholds') <- grid
    attr(r, 'cv_error')   <- cv_error
  }
  if (!is.null(p)) attr(r, 'p_value') <- p
  attr(r, 'n_pairs') <- np
  r <- set_mieco(r, title = FEATURE_ASSOCS$name[match(id, FEATURE_ASSOCS$id)])
  r <- dist_clust(r, env$clust, cpus)

  if (!isTRUE(details)) return (r)

  dn <- list(info$samples, info$features)
  y  <- prep$y; dimnames(y) <- dn
  w  <- prep$w; dimnames(w) <- dn
  list(
    result = r,
    bias   = bias,
    y      = y,
    w      = w,
    corr_s = stats::setNames(prep$corr_s, info$features),
    r_raw  = r_raw,
    loss   = if (linear) cv$loss,
    splits = if (linear) cv$splits,
    n_bias = prep$n_bias )
}

# Checks the tables of secom_*() in `env`: `counts` (numeric, finite,
# non-negative; at least 3 samples and 2 features), `pseudocount`, and
# `bias_counts` (the same samples, by name when both are named). Returns
# the sizes, names, and the bias table (NULL for `counts`) with its margin.
secom_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  tab <- secom_table(env$counts, '`counts`', env)
  env$counts <- tab$counts
  margin <- env$margin

  if (tab$D < 2L)
    stop_input('`counts` must have at least 2 features for SECOM.', arg = 'counts')
  if (tab$n < 3L)
    stop_input('`counts` must have at least 3 samples for SECOM.', arg = 'counts')

  pc <- env$pseudocount
  if (!is.numeric(pc) || length(pc) != 1L || !is.finite(pc) || pc < 0)
    stop_input('`pseudocount` must be a single non-negative number.', arg = 'pseudocount')

  bias <- NULL
  bmargin <- margin
  D_bias  <- tab$D
  if (!is.null(env$bias_counts)) {

    be <- new.env(parent = environment(secom_input))
    be$counts <- env$bias_counts
    be$margin <- margin
    validate_counts(be)
    validate_margin(be)
    bt <- secom_table(be$counts, '`bias_counts`', be)
    bmargin <- be$margin

    if (bt$n != tab$n)
      stop_input(
        '`bias_counts` must have the same samples as `counts`: it has ',
        bt$n, ', and `counts` has ', tab$n, '.', arg = 'bias_counts' )
    if (!is.null(tab$samples) && !is.null(bt$samples) &&
        !identical(bt$samples, tab$samples)) {
      if (!setequal(bt$samples, tab$samples) || anyDuplicated(bt$samples))
        stop_input('`bias_counts` must have the same samples as `counts`.', arg = 'bias_counts')
      i <- match(tab$samples, bt$samples)
      bt$counts <- if (bmargin == 1L) bt$counts[i, , drop = FALSE]
                   else               bt$counts[, i, drop = FALSE]
    }
    bias   <- bt$counts
    D_bias <- bt$D
  }

  list(
    n           = tab$n,
    D           = tab$D,
    D_bias      = D_bias,
    features    = tab$features,
    samples     = tab$samples,
    bias        = bias,
    bias_margin = bmargin )
}

# One table of secom_input(), already through validate_counts(): its
# values checked, and its sizes and names (by env$margin).
secom_table <- function (counts, what, env) {

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input(what, ' must be numeric.')
  if (!all(is.finite(vals)))
    stop_input(what, ' must not contain NA, NaN, or infinite values.')
  if (any(vals < 0))
    stop_input(what, ' must not contain negative values.')
  remove('vals')

  margin <- env$margin
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  list(
    counts   = counts,
    D        = as.integer(dims[[3L - margin]]),
    n        = as.integer(dims[[margin]]),
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]),
    samples  = if (length(dn[[margin]])) as.character(dn[[margin]]) )
}


# For an argument with no validator of its own: a single number within the
# limits that the schema gives argument `name` of function `fn`
# (schema_spec()), a whole number
# when the schema's type is "integer". `null_ok`: NULL passes too;
# `auto_ok`: "auto" (or NULL) passes too. Returns the value, an integer for
# a whole number.
check_limits <- function (value, name, fn, null_ok = FALSE, auto_ok = FALSE) {

  if (null_ok && is.null(value)) return (NULL)
  if (auto_ok && is_auto(value)) return (value)
  spec  <- schema_spec(fn, name)
  whole <- identical(spec$type, 'integer')
  lo    <- spec[['min']]
  hi    <- if (is.null(count_limit(fn, name))) spec[['max']]   # (check_count() says the others.)
  lo_x  <- isTRUE(spec[['exclusive_min']])
  hi_x  <- isTRUE(spec[['exclusive_max']])

  ok <- is.numeric(value) && length(value) == 1L && !is.na(value) &&
    (!whole || (is.finite(value) && value %% 1 == 0)) &&
    (is.null(lo) || (if (lo_x) value > lo else value >= lo)) &&
    (is.null(hi) || (if (hi_x) value < hi else value <= hi))

  if (!ok) {
    range <- if (!is.null(lo) && !is.null(hi) && !lo_x && !hi_x) paste('from', lo, 'to', hi)
             else paste(c(
               if (!is.null(lo)) paste(if (lo_x) 'greater than' else 'at least', lo),
               if (!is.null(hi)) paste(if (hi_x) 'less than' else 'at most', hi) ), collapse = ' and ')
    stop_input(
      '`', name, '` must be ', if (null_ok) 'NULL or ', 'a single ',
      if (whole) 'whole number' else 'number', if (nzchar(range)) ' ', range, '.', arg = name )
  }

  if (whole && abs(value) <= .Machine$integer.max) as.integer(value) else value
}
