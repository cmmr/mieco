# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# dirmult_lm() is a port of the linear-model path of aldex() from ALDEx3
# 1.4.0 (aldex(), aldex.sampler(), aldex.pvals(), fflm(), clr.sm(),
# tss.sm(), sample.sm(), rLogDirichlet() and summary.aldex()), Copyright (c)
# 2026 ALDEx3 authors, under the MIT license given in src/core/dirmult_lm.c and
# inst/COPYRIGHTS; restructured for mieco (see plans/dirmult_lm.md).
#
# From R/dirmult_lm.r, for the tests alone: README.md, here.

# dirmult_lm() for the tests: the same arguments, plus `gamma_draws` (an
# n x D x n_draws array of Gamma draws to use instead of sampling, samples
# and features as in `counts`' default orientation) and `scale_draws` (an
# n x n_draws matrix of log2 scales to add to the log2 compositions instead
# of a scale model, as aldex(scale = <matrix>)). Returns list(result,
# draws): `draws` holds each draw's estimate, se, df, p_lower and p_upper
# (P x D x n_draws arrays, ALDEx3's p.lower and p.upper), scale (n x n_draws,
# log2: the scale added to each sample's log2 composition) and shift (the
# scale model's normal draws times scale_sd, P x n_draws; or, with `load`,
# times load_sd, n x n_draws).
dirmult_lm_details <- function (
    counts, formula = NULL, data = NULL, groups = NULL, margin = 1L,
    pseudocount = 0.5, scale_model = c('clr', 'tss'), scale_sd = 0.5,
    load = NULL, load_sd = NULL, n_draws = 1000L,
    se_type = c('hc3', 'hc0', 'classical'), alpha = 0.05, p_adjust = 'BH',
    seed = 0L, cpus = n_cpus(), gamma_draws = NULL, scale_draws = NULL ) {

  dirmult_lm_fit(
    environment(), details = TRUE, gamma_draws = gamma_draws,
    scale_draws = scale_draws, given = c(
      scale_model = !missing(scale_model), scale_sd = !missing(scale_sd),
      se_type = !missing(se_type) ))
}

dirmult_lm_fit <- function (
    env, given, details = FALSE, gamma_draws = NULL, scale_draws = NULL ) {

  info <- dirmult_input(env, 'a Dirichlet-multinomial linear model')
  validate_seed(env)
  seed <- env$seed
  n    <- info$n

  pc <- env$pseudocount
  if (!is.numeric(pc) || length(pc) != 1L || !is.finite(pc) || pc <= 0)
    stop_input('`pseudocount` must be a single positive number.', arg = 'pseudocount')
  pc <- as.double(pc)

  n_draws <- env$n_draws
  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > .Machine$integer.max)
    stop_input('`n_draws` must be a single positive integer.', arg = 'n_draws')
  n_draws <- as.integer(at_most(n_draws, 'n_draws'))

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')
  alpha <- as.double(alpha)

  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  se_type <- env$se_type
  if (!is.character(se_type) || length(se_type) < 1L || anyNA(se_type))
    stop_input("`se_type` must be 'hc3', 'hc0', or 'classical'.", arg = 'se_type')
  se_type <- tryCatch(
    match.arg(tolower(se_type[[1L]]), c('hc3', 'hc0', 'classical')),
    error = function (e) stop_input("`se_type` must be 'hc3', 'hc0', or 'classical'.", arg = 'se_type') )


  #--------------------------------------------------------
  # The design, with an optional random intercept.
  #--------------------------------------------------------
  rnd <- formula_random(env$formula)
  des <- withCallingHandlers(
    da_design(rnd$fixed, env$data, env$groups, info$samples, n, 'dirmult_lm()'),
    warning = function (w)
      if (startsWith(conditionMessage(w), 'The design is rank deficient'))
        invokeRestart('muffleWarning') )
  X <- des$X
  P <- ncol(X)
  dX <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  if (la_rank(dX) < P)
    stop_input(
      'The design is rank deficient: some of its columns are combinations of ',
      'others, so their coefficients are not unique. Remove the redundant ',
      'terms from `formula`.', arg = 'formula' )

  mixed <- !is.null(rnd$random)
  codes <- NULL
  if (mixed) {
    v <- rnd$random
    if (!v %in% names(des$data))
      stop_input('Not found in `data`: ', name_list(v), arg = 'formula')
    idv <- des$data[[v]]
    if (anyNA(idv))
      stop_input('Missing values (NA) in `data` column ', name_list(v), arg = 'data', columns = v, class = 'mieco_na_error')  # nocov: da_design() has left out samples with NA in the formula's columns
    codes <- as.integer(sorted_factor(as.character(idv)))
    J <- max(codes)
    if (J < 2L)
      stop_input('The random intercept\'s `', v, '` must have at least two values.', arg = 'formula')
    if (J >= n)
      stop_input(
        'The random intercept\'s `', v, '` must have fewer values than there ',
        'are samples (', J, ' values, ', n, ' samples).', arg = 'formula' )
    if (given[['se_type']] && se_type != 'classical')
      stop_input(
        '`se_type = "', se_type, '"`: with a random intercept, the standard ',
        'errors are the mixed model\'s (REML), not heteroskedasticity-',
        'consistent ones.', arg = 'se_type' )
    se_type <- 'classical'
  }


  #--------------------------------------------------------
  # The scale model.
  #--------------------------------------------------------
  load <- env$load
  mu <- lsd <- NULL
  scale_sd <- env$scale_sd

  if (!is.null(load)) {
    if (given[['scale_model']] || given[['scale_sd']])
      stop_input(
        'With `load`, the scale model is the measured load and its error ',
        '(`load_sd`): give `scale_model` and `scale_sd` only without ',
        '`load`.' )
    if (is.null(env$load_sd))
      stop_input(
        '`load_sd` is required with `load`: the standard deviation of each ',
        'log2 load\'s error, one value or one per sample.', arg = 'load_sd' )
    load <- qmp_load(load, env$data, info$samples, n)
    mu   <- log2(load)
    lsd  <- env$load_sd
    if (is.character(lsd) || length(lsd) != 1L) {
      idx <- NULL
      dat <- env$data
      if (!is.null(dat)) {
        dat <- as.data.frame(dat, stringsAsFactors = FALSE)
        dn  <- if (.row_names_info(dat) > 0) rownames(dat) else NULL
        idx <- match_rows(info$samples, n, dn, nrow(dat), ref = '`counts`')
      }
      lsd <- per_sample(lsd, 'load_sd', dat, idx, info$samples, n, ref = '`counts`')
    }
    if (!is.numeric(lsd) || is.factor(lsd) || length(lsd) < 1L || !all(is.finite(lsd)) || any(lsd < 0))
      stop_input('`load_sd` must be non-negative numbers: one, or one per sample.', arg = 'load_sd')
    lsd <- rep_len(as.double(lsd), n)
    mode <- 2L
    scale_model <- 'load'
    scale_sd    <- NA_real_
  }
  else {
    if (!is.null(env$load_sd))
      stop_input('`load_sd` is only for `load`, which is not given.', arg = 'load_sd')
    sm <- env$scale_model
    if (!is.character(sm) || length(sm) < 1L || anyNA(sm))
      stop_input("`scale_model` must be 'clr' or 'tss'.", arg = 'scale_model')
    scale_model <- tryCatch(
      match.arg(tolower(sm[[1L]]), c('clr', 'tss')),
      error = function (e) stop_input("`scale_model` must be 'clr' or 'tss'.", arg = 'scale_model') )
    if (!is.numeric(scale_sd) || length(scale_sd) != 1L || !is.finite(scale_sd) || scale_sd < 0)
      stop_input('`scale_sd` must be a single non-negative number.', arg = 'scale_sd')
    scale_sd <- as.double(scale_sd)
    mode <- if (scale_model == 'clr') 0L else 1L
  }


  #--------------------------------------------------------
  # Draws given by the tests.
  #--------------------------------------------------------
  if (!is.null(gamma_draws)) {
    stopifnot(
      is.numeric(gamma_draws),
      identical(as.integer(dim(gamma_draws)), c(n, info$D, n_draws)) )
    storage.mode(gamma_draws) <- 'double'
  }
  if (!is.null(scale_draws)) {
    stopifnot(
      is.numeric(scale_draws),
      identical(as.integer(dim(scale_draws)), c(n, n_draws)) )
    storage.mode(scale_draws) <- 'double'
    mode <- 3L
  }

  hc <- match(se_type, c('classical', 'hc0', 'hc3')) - 1L
  if (hc == 2L) {
    h <- core_row_sums(la_qr_q(la_qr(dX))^2)
    if (any(1 - h <= 1e-10))
      warning(
        'A sample has leverage 1 (such as the only sample of a group), so ',
        'the HC3 standard errors are undefined: they and the p-values are ',
        'NaN. Use `se_type = "classical"`.', call. = FALSE )
  }

  res <- .Call(
    C_dirmult_lm, env$counts, env$margin, pc, n_draws, dX, hc, mode,
    if (mode <= 1L) scale_sd else 0, mu, lsd, codes, p_adjust, seed,
    gamma_draws, scale_draws, details, env$cpus )


  #--------------------------------------------------------
  # The table: a row per feature and design column.
  #--------------------------------------------------------
  D <- info$D
  features   <- if (is.null(info$features)) as.character(seq_len(D)) else info$features
  covariates <- colnames(X)
  vec <- function (m) { v <- as.vector(m); v[is.na(v)] <- NaN; v }

  p_adjusted <- vec(res$p_adjusted)
  out <- data.frame(
    feature    = rep(features, each = P),
    covariate  = rep(covariates, times = D),
    estimate   = vec(res$estimate),
    se         = vec(res$se),
    dof        = vec(res$df),
    p_value    = vec(res$p_value),
    p_adjusted = p_adjusted,
    reject     = !is.na(p_adjusted) & p_adjusted <= alpha,
    stringsAsFactors = FALSE )

  resid_sd <- res$resid_sd
  resid_sd[is.na(resid_sd)] <- NaN

  attr(out, 'method')      <- 'dirmult_lm'
  attr(out, 'formula')     <- if (mixed) formula_with_random(des$formula, rnd$random) else des$formula
  attr(out, 'term')        <- des$groups
  attr(out, 'design')      <- X
  if (mixed) attr(out, 'random') <- rnd$random
  attr(out, 'scale_model') <- scale_model
  attr(out, 'scale_sd')    <- scale_sd
  if (!is.null(lsd)) attr(out, 'load_sd') <- lsd
  attr(out, 'se_type')     <- se_type
  attr(out, 'n_draws')     <- n_draws
  attr(out, 'pseudocount') <- pc
  attr(out, 'alpha')       <- alpha
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'seed')        <- seed
  attr(out, 'log_base')    <- 2
  attr(out, 'mean')        <- stats::setNames(res$mean, features)
  attr(out, 'resid_sd')    <- stats::setNames(resid_sd, features)
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('dirmult_lm', 'da', 'features'), base = 'data.frame')

  if (!details) return (out)

  dr <- res$details
  for (k in c('estimate', 'se', 'df', 'p_lower', 'p_upper'))
    dimnames(dr[[k]]) <- list(covariates, features, NULL)
  list(result = out, draws = dr)
}
