# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# conqur() and conqur_tune(): ConQuR's conditional quantile
# regression batch correction (Ling et al. 2022), with src/core/batch_conqur.c,
# src/core/rq_simplex.c and src/core/cqr_simplex.c. Clean room (ConQuR is GPL-3):
# written from the paper, its supplement and ConQuR's documentation, with
# what they leave open settled from ConQuR 2.0's outputs and traced calls
# (plans/batch_correction.md, item 99).
#
# From R/batch_conqur.r, for the tests alone: README.md, here.

# Checks and settles the options.
conqur_options <- function (
    design, ref_batch, logistic_lasso, quantile_type, simple_match,
    lambda_quantile, interpolate, delta, taus, libsize, n_folds ) {

  lev <- design$levels
  ref <- 1L
  if (!is.null(ref_batch)) {
    if (!is.atomic(ref_batch) || length(ref_batch) != 1 || is.na(ref_batch) ||
        !as.character(ref_batch) %in% lev)
      stop_input('`ref_batch` must be one of the batches: ', name_list(lev), '.', arg = 'ref_batch')
    ref <- match(as.character(ref_batch), lev)
  }

  logistic_lasso <- batch_flag(logistic_lasso, 'logistic_lasso')
  simple_match   <- batch_flag(simple_match, 'simple_match')
  interpolate    <- batch_flag(interpolate, 'interpolate')
  libsize        <- batch_flag(libsize, 'libsize')

  if (!is.character(quantile_type) || length(quantile_type) != 1 || is.na(quantile_type) ||
      !quantile_type %in% c('standard', 'lasso', 'composite'))
    stop_input('`quantile_type` must be "standard", "lasso" or "composite".', arg = 'quantile_type')
  if (!is.character(lambda_quantile) || length(lambda_quantile) != 1 || is.na(lambda_quantile) ||
      !lambda_quantile %in% c('2p/n', '2p/logn'))
    stop_input('`lambda_quantile` must be "2p/n" or "2p/logn".', arg = 'lambda_quantile')
  if (!is.numeric(delta) || length(delta) != 1 || is.na(delta) || !(delta > 0 && delta < 0.5))
    stop_input('`delta` must be a single number in (0, 0.5).', arg = 'delta')
  if (!is.numeric(taus) || !length(taus) || anyNA(taus) || any(taus <= 0 | taus >= 1))
    stop_input('`taus` must be quantile levels in (0, 1).', arg = 'taus')
  taus <- sort(unique(as.double(taus)))
  if (!is.numeric(n_folds) || length(n_folds) != 1 || is.na(n_folds) ||
      n_folds < 3 || n_folds %% 1 != 0)
    stop_input('`n_folds` must be a whole number, 3 or more.', arg = 'n_folds')

  list(
    ref = ref, ref_batch = lev[[ref]], logistic_lasso = logistic_lasso,
    quantile_type = quantile_type, simple_match = simple_match,
    lambda_kind = as.integer(lambda_quantile == '2p/logn'),
    interpolate = interpolate, delta = as.double(delta), taus = taus,
    libsize = libsize, n_folds = as.integer(n_folds) )
}

# The design for the regressions: intercept, covariates, batch indicators
# (the reference the baseline).
conqur_design <- function (design, ref) {
  n   <- length(design$codes)
  B   <- length(design$levels)
  oth <- setdiff(seq_len(B), ref)
  bm  <- matrix(0, n, length(oth))
  for (k in seq_along(oth)) bm[design$codes == oth[[k]] - 1L, k] <- 1
  X <- cbind(1, design$mod, bm)
  storage.mode(X) <- 'double'
  list(X = unname(X), bcol = ncol(X) - length(oth) + seq_along(oth))
}

#------------------------------------------------------------------------------
# The correction (tests pass ConQuR's own draws as `draws`: list(U = per
# taxon jitter, folds = per taxon logistic lasso folds)).
#------------------------------------------------------------------------------
conqur_core <- function (info, design, opts, seed, cpus, draws = NULL) {

  ds <- conqur_design(design, opts$ref)
  qt <- if (opts$simple_match) -1L else match(opts$quantile_type, c('standard', 'lasso', 'composite')) - 1L

  hookU <- hookF <- NULL
  if (!is.null(draws)) {
    hookU <- lapply(draws$U, as.double)
    hookF <- lapply(draws$folds, as.integer)
  }

  opt_vec <- c(qt, opts$interpolate, opts$libsize, opts$lambda_kind, seed, opts$n_folds)
  res <- .Call(
    C_batch_conqur, info$counts, info$margin, ds$X, as.integer(ds$bcol),
    opts$taus, opts$logistic_lasso, as.double(opt_vec), opts$delta, hookU, hookF, cpus )
  if (res$status > 0L)  # nocov start
    warning(
      res$status, ' taxa left unchanged: their quantile regressions could not be solved.',
      call. = FALSE )  # nocov end
  res
}
