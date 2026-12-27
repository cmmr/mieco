# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# nodf(), weighted_nodf() and nodf_test(): nestedness of a table by NODF
# (Almeida-Neto et al. 2008) and WNODF (Almeida-Neto & Ulrich 2011), against
# null models, with src/core/nestedness.c and the binary null models of
# src/null_models.c. The formulas follow FALCON (MIT) and
# nestedness_calculator (MIT), whose notices are in src/core/nestedness.c; vegan's
# conventions and null models were written from its documentation, its
# outputs and the papers (vegan is GPL; its code was not read).
#
# From R/nestedness.r, for the tests alone: README.md, here.

# Null models (src/null_models.c's BNULL_* codes), how weighted_nodf()'s
# values are dealt onto a null table's presences (0 freely, 1 within rows,
# 2 within columns), and accepted spellings (vegan's names).
NODF_NULL_MODELS <- c(
  r00 = 0L, r0 = 1L, r1 = 2L, r2 = 3L, c0 = 4L, curveball = 5L,
  quasiswap = 6L, independent_swap = 7L, trial_swap = 8L )

NODF_SHUFFLE <- c(
  r00 = 0L, r0 = 1L, r1 = 1L, r2 = 1L, c0 = 2L, curveball = 0L,
  quasiswap = 0L, independent_swap = 0L, trial_swap = 0L )

NODF_NULL_ALIASES <- c(
  swap = 'independent_swap', tswap = 'trial_swap',
  r00samp = 'r00', r0samp = 'r0', c0samp = 'c0', swshsamp = 'quasiswap' )

#------------------------------------------------------------------------------
# The checked table and settings, for the functions above.
#------------------------------------------------------------------------------
nodf_input <- function (env = parent.frame()) {

  validate_counts(env)
  validate_margin(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')

  flag <- function (x, nm) {
    if (!is.logical(x) || length(x) != 1L || is.na(x))
      stop_input('`', nm, '` must be TRUE or FALSE.', arg = nm)
    x
  }
  order   <- flag(env$order, 'order')
  wbinary <- flag(env$wbinary, 'wbinary')

  margin <- env$margin
  smp <- count_samples(counts, margin)
  fts <- count_samples(counts, 3L - margin)
  list(
    counts   = counts,
    margin   = margin,
    order    = order,
    wbinary  = wbinary,
    samples  = if (is.null(smp$labels)) as.character(seq_len(smp$n)) else smp$labels,
    features = if (is.null(fts$labels)) as.character(seq_len(fts$n)) else fts$labels )
}

#------------------------------------------------------------------------------
# The test.
#   null_tables  Internal hook, for exact comparisons with other software: a
#                list of numeric tables (samples x features, as `counts` with
#                margin = 1) used as the null tables instead of drawing them.
#------------------------------------------------------------------------------
nodf_test_core <- function (
    counts, weighted = FALSE, order = TRUE, null_model = 'curveball',
    n_draws = 999L, n_swaps = 'auto', alternative = 'greater', wbinary = FALSE,
    margin = 1L, seed = 0L, cpus = n_cpus(), null_tables = NULL ) {

  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted))
    stop_input('`weighted` must be TRUE or FALSE.', arg = 'weighted')
  null_model <- niche_match(
    null_model, names(NODF_NULL_MODELS), '`null_model`', aliases = NODF_NULL_ALIASES )
  alternative <- niche_match(alternative, c('greater', 'less', 'two.sided'), '`alternative`')

  if (!is.null(null_tables)) n_draws <- length(null_tables)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) ||
      n_draws < 1 || n_draws > .Machine$integer.max || n_draws %% 1 != 0)
    stop_input('`n_draws` must be a whole number of at least 1.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)

  seq_model <- null_model %in% c('curveball', 'independent_swap', 'trial_swap')
  swaps_auto <- is_auto(n_swaps)
  if (swaps_auto) n_swaps <- -1L
  else {
    if (!is.numeric(n_swaps) || length(n_swaps) != 1L || is.na(n_swaps) ||
        n_swaps < 0 || n_swaps > .Machine$integer.max || n_swaps %% 1 != 0)
      stop_input('`n_swaps` must be "auto" or a whole number of at least 0.', arg = 'n_swaps')
    n_swaps <- as.integer(n_swaps)
  }
  validate_seed()
  validate_cpus()

  info <- nodf_input()
  n <- length(info$samples)
  D <- length(info$features)

  if (!is.null(null_tables)) {
    null_tables <- lapply(null_tables, function (m) {
      m <- as.matrix(m)
      if (!identical(as.integer(dim(m)), c(n, D)) || !is.numeric(m))
        stop_input('Each null table must be a numeric ', n, ' x ', D, ' matrix.')
      storage.mode(m) <- 'double'
      m
    })
  }

  st <- .Call(
    C_nodf_test, info$counts, info$margin, weighted, info$order, info$wbinary,
    NODF_NULL_MODELS[[null_model]], NODF_SHUFFLE[[null_model]], n_draws,
    n_swaps, seed, cpus, null_tables )

  # "auto": the steps the C code chose for a sequential model.
  if (swaps_auto && seq_model && is.null(null_tables))
    say_auto('n_swaps', st$n_swaps, auto_line('n_swaps', st$n_swaps, paste0(switch(
      null_model,
      curveball        = '20 times the samples',
      independent_swap = '10 times the presences',
      trial_swap       = '1,000 times the presences' ), ', and at least 1,000')))

  if (is.null(null_tables) && st$nested)
    warning(
      'No other table has the observed margins (every pair of samples is ',
      'nested), so every "', null_model, '" null table is the observed one.',
      call. = FALSE )
  if (st$n_failed > 0)  # nocov start: no such table is known
    warning(
      st$n_failed, ' of ', n_draws, ' quasiswap null tables still had counts ',
      'above 1 after a long run without progress; they are left out.', call. = FALSE )  # nocov end

  obs  <- st$obs
  null <- st$null
  summ <- lapply(1:3, function (k) nodf_summary(obs[[k]], null[, k], alternative))

  fill <- nodf_fill(info)
  part <- function (s) list(
    statistic = s$statistic, null_mean = s$null_mean, null_sd = s$null_sd,
    z = s$z, p_value = s$p_value )

  parts <- null[, 2:3, drop = FALSE]
  colnames(parts) <- c('nodf_samples', 'nodf_features')

  res <- new_mieco_test(
    kind          = 'nodf_test',
    title         = NODF_TITLES[[if (weighted) 'weighted_nodf' else 'nodf']],
    statistic     = c(nodf = obs[[1]]),
    p_value       = summ[[1]]$p_value,
    z             = summ[[1]]$z,
    n_perm        = n_draws,
    n_samples     = n,
    null_mean     = summ[[1]]$null_mean,
    null_sd       = summ[[1]]$null_sd,
    nodf_samples  = part(summ[[2]]),
    nodf_features = part(summ[[3]]),
    null_model    = if (is.null(null_tables)) null_model else 'supplied',
    n_swaps       = if (seq_model && is.null(null_tables)) st$n_swaps,
    n_greedy      = if (null_model == 'quasiswap' && is.null(null_tables)) st$n_greedy,
    weighted      = weighted,
    order         = info$order,
    alternative   = alternative,
    fill          = fill,
    perm          = null[, 1],
    permutation   = paste(if (is.null(null_tables)) null_model else 'supplied', 'null tables') )
  attr(res, 'parts_perm') <- parts
  set_mieco(res)  # `.mieco` last
}

# The share of non-zero cells.
nodf_fill <- function (info) {
  nz <- switch(
    get_matrix_package(info$counts),
    base   = sum(info$counts > 0, na.rm = TRUE),
    slam   = sum(info$counts$v > 0),
    Matrix = sum(info$counts@x > 0) )
  nz / (as.double(length(info$samples)) * length(info$features))
}

# z and p of one statistic against its null values, as vegan's oecosimu()
# (two-sided: min(1, (2 min(n_ge, n_le) + 1) / (n + 1))), with null values
# within a relative 1e-12 of the observed counted as equal.
nodf_summary <- function (obs, null, alternative) {
  null <- null[!is.na(null)]
  n    <- length(null)
  if (is.na(obs) || n == 0)
    return (list(statistic = obs, null_mean = NA_real_, null_sd = NA_real_,
                 z = NA_real_, p_value = NA_real_))
  mu  <- core_mean(null)
  sdv <- if (n > 1) core_sd(null) else NA_real_
  z   <- if (!is.na(sdv) && sdv > 1e-12 * max(abs(null))) (obs - mu) / sdv else NA_real_
  tol <- 1e-12 * pmax(abs(obs), abs(null))
  ge  <- sum(null >= obs - tol)
  le  <- sum(null <= obs + tol)
  p   <- switch(
    alternative,
    greater   = (ge + 1) / (n + 1),
    less      = (le + 1) / (n + 1),
    two.sided = min(1, (2 * min(ge, le) + 1) / (n + 1)) )
  list(statistic = obs, null_mean = mu, null_sd = sdv, z = z, p_value = p)
}

#------------------------------------------------------------------------------
# Null tables, for the tests: a list of n_draws dense samples x features
# matrices (0/1, or the observed values dealt onto the presences when
# `weighted`), with attribute `greedy` (how many quasiswap tables took greedy
# steps; `stall` sets the proposals without progress before they start).
#------------------------------------------------------------------------------
nodf_null_tables <- function (
    counts, null_model = 'curveball', n_draws = 1L, n_swaps = NULL,
    weighted = FALSE, seed = 0L, margin = 1L, stall = NULL ) {
  null_model <- niche_match(
    null_model, names(NODF_NULL_MODELS), '`null_model`', aliases = NODF_NULL_ALIASES )
  .Call(
    C_nodf_null_tables, counts, as.integer(margin), weighted,
    NODF_NULL_MODELS[[null_model]], NODF_SHUFFLE[[null_model]], as.integer(n_draws),
    if (is.null(n_swaps)) -1L else as.integer(n_swaps), as.integer(seed),
    if (is.null(stall)) -1 else as.double(stall) )
}
