# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# maaslin3() is a port of MaAsLin 3 (maaslin3 1.4.0, Bioconductor; MIT,
# Copyright (c) 2025 Harvard School of Public Health; the notice is in
# src/core/maaslin3.c and inst/COPYRIGHTS): R/maaslin3.R maaslin_fit(),
# R/fit.R add_qvals(), create_combined_pval(),
# flag_abundance_turned_prevalence(), run_median_comparison(),
# restructured for mieco (see plans/maaslin3.md). The fits are in
# src/core/maaslin3.c.
#
# From R/maaslin3.r, for the tests alone: README.md, here.

# maaslin3() for the tests: the same arguments, plus `sims`, a list with
# elements `abundance` and `prevalence`, each NULL or a list named by
# covariate of matrices of standard normal draws (one row per feature
# entering that covariate's median comparison, in table order; one column
# per draw) to use instead of PCG's. Returns list(result, abundance,
# prevalence): per model, the fits (D x K matrices coef, se, df, p, error)
# before the median comparison, and the median comparison's `median`,
# `sd_median`, `cov` (per covariate).
maaslin3_details <- function (
    counts, formula = NULL, data = NULL, groups = NULL, margin = 1L,
    norm = 'percent', transform = 'log', standardize = TRUE, augment = TRUE,
    median_comparison_abundance = TRUE, median_comparison_prevalence = FALSE,
    median_comparison_abundance_threshold = 0,
    median_comparison_prevalence_threshold = 0, subtract_median = FALSE,
    warn_prevalence = TRUE, small_random_effects = FALSE, n_draws = 10000L,
    alpha = 0.05, p_adjust = 'BH', seed = 0L, cpus = n_cpus(), sims = NULL ) {

  maaslin3_fit(environment(), sims = sims)
}

maaslin3_fit <- function (env, sims = NULL) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  norm <- env$norm
  env$norm <- 'none'
  info <- da_input(env)
  counts <- env$counts
  n <- info$n
  D <- info$D

  if (any(stored_values(counts) < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')

  norm <- m3_choice(norm, 'norm', c('percent', 'rclr', 'none'))
  transform <- m3_choice(env$transform, 'transform', c('log', 'none'))
  if (norm == 'rclr' && transform == 'log')
    stop_input(
      "`transform = 'log'` needs positive values, and rclr values are logs ",
      "already (with negative values): use `transform = 'none'`.", arg = 'transform' )

  if (isTRUE(env$warn_prevalence) && (norm == 'rclr' || transform != 'log'))
    stop_input(
      '`warn_prevalence = TRUE` compares with the abundance model of log2 ',
      "proportions, so it needs `transform = 'log'` (and not `norm = 'rclr'`), ",
      'as in maaslin3: set `warn_prevalence = FALSE`.', arg = 'warn_prevalence' )

  flags <- c(
    'standardize', 'augment', 'median_comparison_abundance',
    'median_comparison_prevalence', 'subtract_median', 'warn_prevalence',
    'small_random_effects' )
  for (a in flags)
    if (!isTRUE(env[[a]]) && !isFALSE(env[[a]]))
      stop_input('`', a, '` must be TRUE or FALSE.', arg = a)
  for (a in c('median_comparison_abundance_threshold', 'median_comparison_prevalence_threshold')) {
    v <- env[[a]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0)
      stop_input('`', a, '` must be a single non-negative number.', arg = a)
  }

  n_draws <- env$n_draws
  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 2 || n_draws %% 1 != 0 || n_draws > 1e7)
    stop_input('`n_draws` must be a whole number from 2 to 10,000,000.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)

  validate_seed(env)
  alpha    <- env$alpha
  p_adjust <- env$p_adjust
  cpus     <- env$cpus


  #--------------------------------------------------------
  # The design, with an optional random intercept.
  #--------------------------------------------------------
  rnd <- formula_random(env$formula)
  des <- da_design(
    rnd$fixed, env$data, env$groups, info$samples, n, 'maaslin3()',
    standardize = env$standardize )
  X  <- des$X
  P  <- ncol(X)
  dX <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'

  keep <- setdiff(seq_len(P), des$intercept + 1L)
  if (!length(keep))
    stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
  covariates <- colnames(X)[keep]
  K <- length(keep)

  mixed <- !is.null(rnd$random)
  codes <- NULL
  small <- FALSE
  if (mixed) {
    v <- rnd$random
    if (!v %in% names(des$data))
      stop_input('Not found in `data`: ', name_list(v), arg = 'formula')
    idv <- des$data[[v]]
    if (anyNA(idv))
      stop_input('Missing values (NA) in `data` column ', name_list(v), arg = 'data', columns = v, class = 'mieco_na_error')  # nocov: da_design() has left out samples with NA in the formula's columns
    idf   <- factor(as.character(idv), levels = sort(unique(as.character(idv)), method = 'radix'))
    codes <- as.integer(idf)
    J <- max(codes)
    if (J < 2L)
      stop_input('The random intercept\'s `', v, '` must have at least two values.', arg = 'formula')
    if (J >= n)
      stop_input(
        'The random intercept\'s `', v, '` must have fewer values than there ',
        'are samples (', J, ' values, ', n, ' samples).', arg = 'formula' )
    small <- env$small_random_effects
  }
  else if (env$small_random_effects) {
    stop_input('`small_random_effects = TRUE` needs a random intercept, `(1 | id)`, in `formula`.', arg = 'small_random_effects')
  }

  # The prevalence model's design: with small_random_effects, the grouping
  # as a fixed effect (treatment contrasts), as maaslin3's.
  Xp <- dX
  if (small) {
    Xp <- cbind(dX, treatment_columns(as.integer(idf), nlevels(idf)))
  }

  # Each factor's levels (1: the reference), for maaslin3's check that a
  # feature is present in some sample at the reference level, and lm()'s
  # that it is present at two levels.
  base <- NULL
  for (v in des$terms$columns) {
    x <- des$data[[v]]
    if (is.factor(x)) base <- cbind(base, as.integer(x))
  }
  if (!is.null(base)) storage.mode(base) <- 'integer'

  ncode  <- match(norm, c('none', 'percent', 'rclr')) - 1L
  is_log <- as.integer(transform == 'log')
  a_aug  <- if (env$augment) (ncol(Xp) - 1) / (2 * n) else 0


  #--------------------------------------------------------
  # The fits.
  #--------------------------------------------------------
  ab <- .Call(
    C_maaslin3_fit, counts, env$margin, ncode, is_log, dX, 0L, codes, base, 0, cpus )
  pr <- .Call(
    C_maaslin3_fit, counts, env$margin, ncode, is_log, Xp, 1L,
    if (mixed && !small) codes, NULL, as.double(a_aug), cpus )

  abt <- m3_table(ab, keep, 'abundance', mixed, covariates)
  prt <- m3_table(pr, keep, 'prevalence', mixed && !small, covariates)
  ab_raw <- abt

  # The median comparisons.
  mca <- mcp <- NULL
  if (env$median_comparison_abundance) {
    mca <- m3_median(
      abt, ab$xsd[, keep, drop = FALSE], env$median_comparison_abundance_threshold,
      env$subtract_median, n_draws, env$seed, 0L, sims$abundance, covariates, cpus )
    abt <- mca$table
  }
  if (env$median_comparison_prevalence) {
    mcp <- m3_median(
      prt, pr$xsd[, keep, drop = FALSE], env$median_comparison_prevalence_threshold,
      env$subtract_median, n_draws, env$seed, 1L, sims$prevalence, covariates, cpus )
    prt <- mcp$table
  }

  # Prevalence fits that look like misfits: a feature in under 5% (or over
  # 95%) of the samples, and fewer than 50 of them, with |coef| > 15 or
  # p < 1e-10.
  nz   <- matrix(ab$n_obs, D, K)
  big  <- (!is.na(prt$coef) & abs(prt$coef) > 15) | (!is.na(prt$p) & prt$p < 1e-10)
  rare <- nz < 50 & nz / n < 0.05 & big
  prt$error[rare & is.na(prt$error)] <- M3_TEXT[['rare']]
  comm <- (n - nz) < 50 & nz / n > 0.95 & big
  prt$error[comm & is.na(prt$error)] <- M3_TEXT[['common']]

  # q-values: abundance and prevalence together.
  q <- m3_adjust(abt, prt, p_adjust)
  abt$q <- q$a
  prt$q <- q$b

  # Prevalence associations that a stronger abundance association may have
  # induced: the abundance model as percent + log, without a median
  # comparison. A coefficient that is 0 but for rounding (as many samples of
  # each group with the feature) has no sign.
  if (env$warn_prevalence) {
    nab <- if (norm == 'percent' && transform == 'log') ab_raw
           else m3_table(
             .Call(C_maaslin3_fit, counts, env$margin, 1L, 1L, dX, 0L, codes, base, 0, cpus),
             keep, 'abundance', mixed, covariates )
    nq  <- m3_adjust(nab, prt, p_adjust)$a
    tst <- !is.na(prt$coef) & !is.na(nab$coef) & !is.na(prt$p) & !is.na(nab$p)
    way <- function (t) sign(t$coef) * (abs(t$coef) > 1e-6 * t$se)
    inner <- is.na(prt$error) & is.na(nab$error) & !is.na(nq) & nq < alpha &
      way(prt) == way(nab) & abs(nab$coef) > abs(prt$coef)
    prt$error[tst & !is.na(inner) & inner] <- M3_TEXT[['induced']]
  }

  # The joint p-value: the smaller of the two, as the minimum of two
  # independent uniforms (pbeta(p, 1, 2)), or the one without an error.
  ab_bad <- is.na(abt$p) | !is.na(abt$error)
  pr_bad <- is.na(prt$p) | !is.na(prt$error)
  pj <- core_pbeta(pmin(abt$p, prt$p), 1, 2)
  pj[ab_bad] <- prt$p[ab_bad]
  pj[pr_bad] <- abt$p[pr_bad]
  pj[ab_bad & pr_bad] <- NA
  qj <- pj
  ok <- !is.na(pj)
  qj[ok] <- core_p_adjust(pj[ok], p_adjust)

  # Too few samples per random intercept group for the logistic model.
  if (mixed && !small && mean(table(codes)) < 4)
    prt$error[is.na(prt$error)] <- M3_TEXT[['small_groups']]

  rej_ab <- !is.na(abt$q) & abt$q <= alpha & is.na(abt$error)
  rej_pr <- !is.na(prt$q) & prt$q <= alpha &
    (is.na(prt$error) | prt$error == M3_TEXT[['small_groups']])
  rej    <- (!is.na(qj) & qj <= alpha) | rej_ab | rej_pr


  #--------------------------------------------------------
  # The result, a row per feature and covariate.
  #--------------------------------------------------------
  byrow <- function (m) { v <- as.vector(t(m)); if (is.double(v)) v[is.na(v)] <- NaN; v }
  bychr <- function (m) as.vector(t(m))
  features <- info$features

  out <- data.frame(
    feature           = rep(features, each = K),
    covariate         = rep(covariates, times = D),
    coef_abundance    = byrow(abt$coef),
    se_abundance      = byrow(abt$se),
    dof_abundance     = byrow(abt$df),
    null_abundance    = byrow(abt$null),
    p_abundance       = byrow(abt$p),
    q_abundance       = byrow(abt$q),
    coef_prevalence   = byrow(prt$coef),
    se_prevalence     = byrow(prt$se),
    null_prevalence   = byrow(prt$null),
    p_prevalence      = byrow(prt$p),
    q_prevalence      = byrow(prt$q),
    n_nonzero         = rep(as.integer(ab$n_obs), each = K),
    flag_abundance    = bychr(abt$error),
    flag_prevalence   = bychr(prt$error),
    p_value           = byrow(matrix(pj, D, K)),
    p_adjusted        = byrow(matrix(qj, D, K)),
    reject            = as.vector(t(rej)),
    reject_abundance  = as.vector(t(rej_ab)),
    reject_prevalence = as.vector(t(rej_pr)),
    stringsAsFactors  = FALSE )

  nan <- function (v) { v[is.na(v)] <- NaN; stats::setNames(v, features) }

  attr(out, 'method')      <- 'maaslin3'
  attr(out, 'formula')     <- if (mixed) formula_with_random(des$formula, rnd$random) else des$formula
  attr(out, 'term')        <- des$groups
  attr(out, 'design')      <- X
  if (mixed) attr(out, 'random') <- rnd$random
  attr(out, 'norm')        <- norm
  attr(out, 'transform')   <- transform
  attr(out, 'alpha')       <- alpha
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'log_base')    <- if (transform == 'log') 2 else if (norm == 'rclr') exp(1) else NA_real_
  attr(out, 'mean')        <- nan(ab$mean)
  attr(out, 'prevalence')  <- nan(ab$n_obs / n)
  attr(out, 'resid_sd')    <- nan(ab$resid_sd)
  if (mixed) attr(out, 'random_sd') <- nan(ab$theta * ab$resid_sd)
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('maaslin3', 'da', 'features'), base = 'data.frame', norm = da_norm_record(out))

  list(
    result     = out,
    abundance  = c(ab_raw, list(median = mca$median, sd_median = mca$sd_median, cov = mca$cov)),
    prevalence = c(m3_table(pr, keep, 'prevalence', mixed && !small, covariates),
                   list(median = mcp$median, sd_median = mcp$sd_median, cov = mcp$cov)) )
}

# A single choice among `opts`, by name.
m3_choice <- function (x, what, opts) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !tolower(x) %in% opts)
    stop_input('`', what, '` must be ', paste0("'", opts[-length(opts)], "'", collapse = ', '),
         ", or '", opts[[length(opts)]], "'.", arg = what)
  tolower(x)
}

# One model's fits as D x K matrices (coef, se, df, p, error, null), for
# the columns `keep` of the design.
m3_table <- function (fit, keep, model, mixed, names) {

  D <- nrow(fit$coef)
  K <- length(keep)
  coef <- fit$coef[, keep, drop = FALSE]
  se   <- fit$se[, keep, drop = FALSE]
  df   <- fit$df[, keep, drop = FALSE]
  p    <- 2 * core_pt(-abs(coef / se), df)

  st  <- fit$status
  txt <- rep(NA_character_, D)
  txt[st == 1L] <- if (model == 'abundance') M3_TEXT[['same_abundance']] else M3_TEXT[['same_prevalence']]
  txt[st == 2L] <- M3_TEXT[['baseline']]
  txt[st == 3L] <- M3_TEXT[['one_group']]
  txt[st == 4L] <- M3_TEXT[['many_groups']]
  txt[st == 5L] <- M3_TEXT[['failed']]
  txt[st == 6L] <- M3_TEXT[['no_conv']]
  txt[st == 7L] <- M3_TEXT[['one_level']]
  txt[st == 8L] <- M3_TEXT[['no_variance']]
  txt[st == 9L] <- M3_TEXT[['separated']]
  txt[fit$warn == 1L] <- M3_TEXT[['glm_conv']]
  txt[bitwAnd(fit$warn, 2L) > 0L] <- M3_TEXT[['glm_01']]

  error <- matrix(txt, D, K)
  error[is.na(error) & is.na(p)] <- M3_TEXT[['na_p']]

  # A failed fit has no estimates.
  fail <- st > 0L
  coef[fail, ] <- se[fail, ] <- df[fail, ] <- p[fail, ] <- NA

  out <- list(coef = coef, se = se, df = df, p = p, error = error, null = matrix(0, D, K))
  lapply(out, function (m) { colnames(m) <- names; m })
}

# Adjusts the p-values of two models together, leaving out those with an
# error: list(a, b) of q-values.
m3_adjust <- function (ta, tb, p_adjust) {
  pa <- ta$p; pa[!is.na(ta$error)] <- NA
  pb <- tb$p; pb[!is.na(tb$error)] <- NA
  p  <- c(as.vector(pa), as.vector(pb))
  q  <- p
  ok <- !is.na(p)
  q[ok] <- core_p_adjust(p[ok], p_adjust)
  list(a = matrix(q[seq_along(pa)], nrow(pa)), b = matrix(q[-seq_along(pa)], nrow(pb)))
}

# The median comparison of one model's coefficients (maaslin3's
# run_median_comparison()): each covariate's coefficients are tested
# against their median over the features whose p-value is below 0.95,
# allowing for the median's own variance and its covariance with each.
m3_median <- function (tab, xsd, threshold, subtract, n_draws, seed, model, sims, covariates, cpus) {

  K <- ncol(tab$coef)
  med <- sdm <- stats::setNames(rep(NA_real_, K), covariates)
  cvl <- stats::setNames(vector('list', K), covariates)
  tab$null[] <- NA

  for (k in seq_len(K)) {

    ok <- which(is.na(tab$error[, k]))
    if (!length(ok)) next
    b  <- tab$coef[ok, k]
    s  <- tab$se[ok, k]
    p0 <- tab$p[ok, k]
    use <- !is.na(p0) & p0 < 0.95
    m   <- core_median(b[use])
    med[[k]] <- m

    if (is.na(m)) {
      pn <- rep(NA_real_, length(ok))
    }
    else {
      sd_median <- sqrt(0.25 * 2 * base::pi * core_var(b[use]) / sum(use))
      sdm[[k]] <- sd_median
      z <- if (!is.null(sims)) sims[[covariates[[k]]]]
      if (!is.null(z)) {
        z <- as.matrix(z)
        storage.mode(z) <- 'double'
        if (nrow(z) != length(ok) || ncol(z) != n_draws)
          stop_input('`sims` for ', covariates[[k]], ' must be ', length(ok), ' x ', n_draws, '.', arg = 'sims')
      }
      mc <- .Call(
        C_maaslin3_median, as.double(b), as.double(s), use, n_draws, seed,
        as.integer(model * 65536L + k), z, as.double(m), cpus )
      cvl[[k]] <- mc$cov

      offsets <- abs(m - b) * suppressWarnings(sqrt(s^2 / (s^2 + sd_median^2 - 2 * mc$cov))) + b
      thr <- ifelse(is.na(xsd[ok, k]), threshold, threshold / xsd[ok, k])
      tt  <- (b - offsets) / s
      pn  <- 2 * core_pt(-abs(tt), tab$df[ok, k])
      pn[!is.na(b) & abs(b - m) < thr] <- 1
      pn[is.na(b)] <- NA
      if (subtract) tab$coef[ok, k] <- b - m
    }

    became <- is.na(pn) & !is.na(p0)
    tab$error[ok[became], k] <- M3_TEXT[['median_na']]
    tab$p[ok, k]    <- pn
    tab$null[ok, k] <- m
  }

  list(table = tab, median = med, sd_median = sdm, cov = cvl)
}
