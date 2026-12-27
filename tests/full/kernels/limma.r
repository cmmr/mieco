# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/limma.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# limma() and limma_voom(): checks, the C fits, empirical Bayes, the result.
#------------------------------------------------------------------------------
limma_fit <- function (env, voom, details = FALSE) {

  id <- if (voom) 'limma_voom' else 'limma'

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    v
  }

  if (voom) {
    opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
    norm <- env$norm
    if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
      stop_input(
        "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
        "or 'gmpr'.", arg = 'norm' )
    env$norm        <- tolower(norm)
    env$pseudocount <- NULL
    filter <- flag('filter')
    span   <- env$span
    if (is_auto(span)) span <- NULL
    if (!is.null(span) && (!is.numeric(span) || length(span) != 1L || is.na(span) ||
                           !(span > 0 && span <= 1)))
      stop_input('`span` must be "auto" or a single number in (0, 1].', arg = 'span')
  }
  else {
    trend <- flag('trend')
  }

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  if (voom) {
    counts <- env$counts
    pkg  <- get_matrix_package(counts)
    vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
    if (any(vals < 0))
      stop_input('`counts` must not contain negative values.', arg = 'counts')
    remove('vals', 'counts')
  }

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, id)
  X   <- des$X
  P   <- ncol(X)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'

  # da_design() has checked that n > ncol(X), so residual df >= 1.
  qx <- la_qr(dX)

  ct <- deseq2_contrast(env$contrast, des)


  #--------------------------------------------------------
  # The per-feature fits.
  #--------------------------------------------------------
  if (voom) {
    res <- c_sample_error(.Call(
      C_limma_voom, env$counts, env$margin, match(info$norm, NORM_NAMES) - 1L,
      dX, filter, if (is.null(span)) NA_real_ else as.double(span), env$cpus, details ), info$samples)
    keep <- res$keep
    # "auto": the span the C code chose, shown to 3 digits.
    if (is.null(span)) {
      G <- sum(keep)
      say_auto('span', signif(res$span, 3), auto_line(
        'span', signif(res$span, 3), sprintf('limma 4\'s rule for %d features', G) ), record = res$span)
    }
  }
  else {
    res  <- c_sample_error(.Call(
      C_limma, env$counts, env$margin, env$norm, as.double(env$pseudocount),
      dX, env$cpus ), info$samples)
    keep <- rep(TRUE, D)
  }


  #--------------------------------------------------------
  # Empirical Bayes.
  #--------------------------------------------------------
  # limma 4's eBayes(): the original estimator (fitFDist()) when every
  # feature has the same residual df, else fitFDistUnequalDF1().
  cov <- if (!voom && trend) res$amean
  dfu <- unique(res$df[is.finite(res$df)])
  eb  <- ebayes_squeeze(res$sigma^2, res$df, cov, method = if (length(dfu) > 1L) 'unequal' else 'legacy')

  # The design's coefficient correlations (unweighted, as limma's
  # cov.coefficients), for contrasts and the F-test.
  est  <- qx$pivot[seq_len(qx$rank)]
  V    <- matrix(NA_real_, P, P)
  V[est, est] <- la_qr_xtxi(qx)
  sds  <- sqrt(diag(V))
  Rcor <- V / outer(sds, sds)
  diag(Rcor) <- 1

  coef <- res$coef
  sdu  <- res$stdev_unscaled
  int  <- des$intercept + 1L

  if (!is.null(ct)) {
    # contrasts.fit(): the contrast's coefficient and its unscaled SD,
    # from each feature's SDs and the design's correlations.
    w    <- ct$vec
    j    <- which(w != 0)
    cf   <- la_matmul(coef[, j, drop = FALSE], w[j])
    S    <- sdu[, j, drop = FALSE] * rep(w[j], each = nrow(sdu))
    su   <- sqrt(core_row_sums(la_matmul(S, Rcor[j, j, drop = FALSE]) * S))
    coefM <- matrix(cf, ncol = 1L)
    sduM  <- matrix(su, ncol = 1L)
    covs  <- ct$label
    fcols <- integer(0)
  }
  else {
    tst <- setdiff(seq_len(P), int)
    if (!length(tst))
      stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
    coefM <- coef[, tst, drop = FALSE]
    sduM  <- sdu[, tst, drop = FALSE]
    covs  <- colnames(X)[tst]

    # The F-test's columns: those of the term of interest (`groups`,
    # else the first term), without aliased ones.
    asg   <- attr(X, 'assign')
    terms <- label_name(des$terms$labels)
    term  <- if (!is.null(des$groups) && des$groups %in% terms) match(des$groups, terms) else
             min(asg[tst])
    fcols <- which(asg[tst] == term & tst %in% est)
  }

  chol <- if (length(fcols)) t(la_chol(Rcor[tst[fcols], tst[fcols], drop = FALSE])) else matrix(0, 0, 0)
  mod  <- .Call(
    C_ebayes_moderate, coefM, sduM, as.double(res$df), eb$var_post,
    as.double(eb$df_prior), as.integer(fcols - 1L), chol )

  tstat <- mod$t
  dft   <- mod$df_total
  K     <- ncol(coefM)
  pval  <- 2 * core_pt(-abs(tstat), dft)
  qq    <- core_qt((1 + env$conf_level) / 2, dft)
  marg  <- sqrt(eb$var_post) * sduM * qq


  #--------------------------------------------------------
  # Every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  est_m <- full(coefM)
  t_m   <- full(tstat)
  p_m   <- full(pval)
  lo_m  <- full(coefM - marg)
  hi_m  <- full(coefM + marg)
  dft_m <- full(matrix(dft, ncol = 1L))
  ave   <- full(matrix(res$amean, ncol = 1L))[, 1]

  padj   <- p_m
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(p_m[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features
  effect   <- if (voom) 'log2_fc' else 'estimate'

  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(covs, times = D),
    est        = byrow(est_m),
    ci_lower   = byrow(lo_m),
    ci_upper   = byrow(hi_m),
    t          = byrow(t_m),
    df_total   = rep(dft_m[, 1], each = K),
    ave_expr   = rep(ave, each = K),
    p_value    = byrow(p_m),
    p_adjusted = byrow(padj),
    reject     = byrow(reject),
    stringsAsFactors = FALSE )
  names(out)[[3]] <- effect

  ftab <- NULL
  if (length(fcols)) {
    q   <- length(fcols)
    fv  <- full(matrix(mod$f, ncol = 1L))[, 1]
    # limma's F-test uses df_prior + df_residual, not capped as df_total.
    df2 <- full(matrix(eb$df_prior + res$df, ncol = 1L))[, 1]
    fp  <- core_pf(fv, q, df2, lower.tail = FALSE)
    fp[is.na(fp)] <- NaN
    adj <- da_adjust(fp, env$p_adjust, env$alpha)
    ftab <- data.frame(
      feature    = features,
      f          = fv,
      df1        = rep(q, D),
      df2        = df2,
      p_value    = fp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ftab, 'covariates') <- covs[fcols]
  }

  by_feat <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  s2_prior <- if (length(eb$var_prior) > 1L) by_feat(eb$var_prior) else eb$var_prior

  attr(out, 'method')      <- id
  attr(out, 'formula')     <- des$formula
  attr(out, 'term')        <- des$groups
  attr(out, 'contrast')    <- env$contrast
  attr(out, 'design')      <- X
  attr(out, 'norm')        <- info$norm
  if (!voom) {
    attr(out, 'pseudocount') <- env$pseudocount
    attr(out, 'trend')       <- trend
  }
  else {
    samples <- info$samples
    attr(out, 'filtered')     <- stats::setNames(!keep, features)
    attr(out, 'lib_size')     <- stats::setNames(res$lib_size, samples)
    attr(out, 'norm_factors') <- stats::setNames(res$norm_factors, samples)
    attr(out, 'span')         <- res$span
    kept <- features[keep]
    attr(out, 'voom_xy')      <- data.frame(
      feature = kept[res$voom_i], x = res$voom_x, y = res$voom_y, stringsAsFactors = FALSE )
    attr(out, 'voom_line')    <- data.frame(x = res$line_x, y = res$line_y)
  }
  attr(out, 'df_prior')    <- eb$df_prior
  attr(out, 's2_prior')    <- s2_prior
  attr(out, 's2_post')     <- by_feat(eb$var_post)
  attr(out, 'df_residual') <- by_feat(res$df)
  attr(out, 'mean')        <- stats::setNames(ave, features)
  attr(out, 'f_test')      <- ftab
  attr(out, 'conf_level')  <- env$conf_level
  attr(out, 'alpha')       <- env$alpha
  attr(out, 'p_adjust')    <- env$p_adjust
  attr(out, 'log_base')    <- if (voom) 2 else info$log_base
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c(id, 'da', 'features'), base = 'data.frame', norm = da_norm_record(out))

  if (details) return (list(result = out, fit = res, eb = eb))
  out
}

# For the tests: limma_voom() (voom = TRUE) or limma() returning
# list(result, fit (the C fits of the kept features; for voom, with the
# weights), eb (ebayes_squeeze()'s list)).
limma_details <- function (counts, ..., voom = TRUE) {
  f    <- if (voom) limma_voom else limma
  args <- lapply(as.list(formals(f))[-1L], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  limma_fit(env, voom, details = TRUE)
}

#------------------------------------------------------------------------------
# limma's squeezeVar(var, df, covariate) (src/core/ebayes.c), with its
# warnings. For limma(), limma_voom(), edger() and metagenomeseq().
# method: 'legacy' (fitFDist(), limma's eBayes(legacy = TRUE)), 'unequal'
# (fitFDistUnequalDF1(), limma 4's default for unequal df) or 'robust'
# (fitFDistUnequalDF1(robust = TRUE)). Returns list(var_post, var_prior
# (one, or one per feature with a covariate), df_prior (one per feature
# when robust), flags, df_outlier (robust: NaN without outliers)).
#------------------------------------------------------------------------------
ebayes_squeeze <- function (var, df, covariate = NULL, method = 'legacy') {
  r <- .Call(
    C_ebayes_squeeze, as.double(var), as.double(df),
    if (!is.null(covariate)) as.double(covariate),
    switch(method, legacy = 0L, unequal = 1L, robust = 2L) )
  if (bitwAnd(r$flags, 2L))
    warning(
      'More than half of the residual variances are exactly zero: the ',
      'empirical Bayes moderation is unreliable.', call. = FALSE )
  else if (bitwAnd(r$flags, 1L))
    warning(
      'Some residual variances are exactly zero; they were raised to ',
      '1e-5 times the median to estimate the prior (as limma does).', call. = FALSE )
  r
}
