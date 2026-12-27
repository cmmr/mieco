# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/batch_correct.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# Checks the caller's `counts`, `margin` and `cpus` (as validate_*() do, in
# the caller's environment), and that the steps `steps` may follow what
# `counts` recorded (?mieco_norm; 'batch' may follow anything, but combat()'s
# `norm` may not). `nonneg`: refuse negative values. Returns
# list(counts, margin, n, D, labels (samples' names or NULL), features
# (names or NULL), dn (counts' dimnames), vals (the stored values)).
#------------------------------------------------------------------------------
batch_input <- function (env = parent.frame(), nonneg = TRUE, steps = 'batch') {

  validate_counts(env)
  norm_gate(norm_record(env$counts), steps)
  validate_margin(env)
  validate_cpus(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (nonneg && any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')

  margin <- env$margin
  pkg    <- get_matrix_package(counts)
  dims   <- switch(pkg, base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim)
  dn     <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)
  if (is.null(dn)) dn <- list(NULL, NULL)

  list(
    counts   = counts,
    margin   = margin,
    n        = as.integer(dims[[margin]]),
    D        = as.integer(dims[[3L - margin]]),
    labels   = if (length(dn[[margin]])) as.character(dn[[margin]]),
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]),
    dn       = dn,
    vals     = vals,
    sparse   = pkg != 'base' && length(vals) < prod(as.double(dims)) )
}

#------------------------------------------------------------------------------
# `batch`, `formula` and `data`, by mieco's per-sample rules.
#
#   batch     One value per sample, or the name of a column of `data`.
#   formula   NULL, or a one-sided formula over `data` naming the covariates
#             whose effects are kept.
#   data      NULL, or a data.frame of sample metadata (rows matched to the
#             samples by name, else by position).
#   info      batch_input()'s result.
#   min_size  The fewest samples a batch may have.
#   min_batches  The fewest batches (percentile_norm() takes one).
#
# Returns list(batch (a factor, one value per sample), levels, codes
# (0-based), sizes, mod (n x q covariates, no intercept), X (n x (B + q):
# the batch indicators, then mod)).
#------------------------------------------------------------------------------
batch_design <- function (batch, formula, data, info, min_size = 2L, min_batches = 2L) {

  n      <- info$n
  labels <- info$labels

  if (is.null(batch))
    stop_input('`batch` is required: the batch of each sample, or the name of a column of `data`.', arg = 'batch')

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame of sample metadata.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(labels, n, rn, nrow(data), ref = '`counts`')
  }


  #--------------------------------------------------------
  # The batches: a factor's levels in order, other values
  # sorted.
  #--------------------------------------------------------
  b <- per_sample(batch, 'batch', data, idx, labels, n, ref = '`counts`')
  # An exception to ?mieco_missing: a correction returns every sample.
  if (anyNA(b)) {
    bad <- if (is.null(labels)) which(is.na(b)) else labels[is.na(b)]
    stop_input(
      '`batch` has missing values (NA) for ', length(bad), ' sample',
      if (length(bad) > 1) 's', ': ', name_list(bad), '. A batch correction ',
      'returns every sample of `counts`, so it doesn\'t leave samples out: ',
      'give each sample a batch, or remove those samples first.',
      arg = 'batch', samples = bad, columns = if (is.character(batch) && length(batch) == 1L) batch,
      class = 'mieco_na_error' )
  }
  fac <- if (is.factor(b)) droplevels(b)
         else factor(as.character(b), levels = as.character(sort(unique(b), method = 'radix')))

  lev <- levels(fac)
  B   <- length(lev)
  if (B < min_batches)
    stop_input('`batch` must have at least two batches; it has one: ', name_list(lev), '.', arg = 'batch')

  sizes <- tabulate(fac, B)
  small <- lev[sizes < min_size]
  if (length(small))
    stop_input(
      'Each batch needs at least ', min_size, ' samples; ',
      if (length(small) == 1) 'this one has' else 'these have', ' fewer: ',
      name_list(small), '.', arg = 'batch' )

  codes <- as.integer(fac) - 1L
  bmod  <- matrix(0, n, B, dimnames = list(NULL, lev))
  bmod[cbind(seq_len(n), codes + 1L)] <- 1


  #--------------------------------------------------------
  # The covariates, and confounding.
  #--------------------------------------------------------
  mod <- batch_covariates(formula, data, idx, n)

  if (ncol(mod) && la_rank(mod) < ncol(mod))
    stop_input(
      'The covariates in `formula` are confounded: some of their columns are ',
      'combinations of the others. Remove one or more of them.', arg = 'formula' )

  if (ncol(mod) && la_rank(cbind(bmod, mod)) < B + ncol(mod))
    stop_input(
      'Covariates and batch are confounded: a covariate in `formula` is a ',
      'combination of the batch indicators (for example, constant within each ',
      'batch), so its effect can\'t be told apart from the batches\'. Remove it.', arg = 'formula' )

  list(
    batch  = fac,
    levels = lev,
    codes  = codes,
    sizes  = sizes,
    mod    = mod,
    X      = cbind(bmod, mod) )
}

# TRUE or FALSE, for `arg`.
batch_flag <- function (v, arg) {
  if (!is.logical(v) || length(v) != 1 || is.na(v))
    stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  v[[1L]]
}
