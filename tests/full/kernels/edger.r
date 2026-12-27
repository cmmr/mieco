# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/edger.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# edger(): checks, the C pipeline, empirical Bayes, F-tests, the result.
# dispersion: NA to estimate (only edger_details() sets it).
#------------------------------------------------------------------------------
edger_fit <- function (env, details = FALSE, dispersion = NA_real_) {

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    v
  }

  opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
    stop_input(
      "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
      "or 'gmpr'.", arg = 'norm' )
  env$norm        <- tolower(norm)
  env$pseudocount <- NULL
  filter <- flag('filter')
  trend  <- flag('abundance_trend')
  robust <- flag('robust')

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  counts <- env$counts
  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  remove('vals', 'counts')

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'edger')
  X   <- des$X
  P   <- ncol(X)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  tst  <- edger_tests(des, dX, env$contrast)
  red  <- tst$red
  cw   <- tst$cw
  covs <- tst$covs
  fcols <- tst$fcols
  K <- ncol(cw)


  #--------------------------------------------------------
  # The fits (C).
  #--------------------------------------------------------
  res <- c_sample_error(.Call(
    C_edger, env$counts, env$margin, match(info$norm, NORM_NAMES) - 1L, dX,
    lapply(red, function (m) { storage.mode(m) <- 'double'; m }), filter,
    as.double(dispersion), env$cpus, details ), info$samples)
  keep <- res$keep
  G    <- sum(keep)


  #--------------------------------------------------------
  # Empirical Bayes (limma's fitFDistUnequalDF1()), F-tests.
  #--------------------------------------------------------
  eb <- ebayes_squeeze(
    res$s2, res$df, if (trend) res$ave_log_cpm, method = if (robust) 'robust' else 'unequal' )

  df_res   <- G * (n - P)
  df_total <- pmin(eb$df_prior + res$df, df_res)
  lr       <- res$lr
  fstat    <- pmax(lr[, seq_len(K), drop = FALSE], 0) / eb$var_post
  pval     <- core_pf(fstat, 1, df_total, lower.tail = FALSE)
  lfc      <- la_matmul(res$coef, cw) / log(2)


  #--------------------------------------------------------
  # Every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  lfc_m <- full(lfc)
  f_m   <- full(fstat)
  p_m   <- full(pval)
  dft   <- full(matrix(df_total, ncol = 1L))[, 1]
  lcpm  <- full(matrix(res$ave_log_cpm, ncol = 1L))[, 1]

  padj   <- p_m
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(p_m[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features

  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(covs, times = D),
    log2_fc    = byrow(lfc_m),
    log_cpm    = rep(lcpm, each = K),
    f          = byrow(f_m),
    df_total   = rep(dft, each = K),
    p_value    = byrow(p_m),
    p_adjusted = byrow(padj),
    reject     = byrow(reject),
    stringsAsFactors = FALSE )

  ftab <- NULL
  if (length(fcols) > 1L) {
    q    <- length(fcols)
    fv   <- pmax(lr[, K + 1L], 0) / q / eb$var_post
    fp   <- core_pf(fv, q, df_total, lower.tail = FALSE)
    fv   <- full(matrix(fv, ncol = 1L))[, 1]
    fp   <- full(matrix(fp, ncol = 1L))[, 1]
    adj  <- da_adjust(fp, env$p_adjust, env$alpha)
    ftab <- data.frame(
      feature    = features,
      f          = fv,
      df1        = rep(q, D),
      df2        = dft,
      p_value    = fp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ftab, 'covariates') <- covs[fcols]
  }

  by_feat  <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  s2_prior <- if (length(eb$var_prior) > 1L) by_feat(eb$var_prior) else eb$var_prior
  samples  <- info$samples

  attr(out, 'method')          <- 'edger'
  attr(out, 'formula')         <- des$formula
  attr(out, 'term')            <- des$groups
  attr(out, 'contrast')        <- env$contrast
  attr(out, 'design')          <- X
  attr(out, 'norm')            <- info$norm
  attr(out, 'filtered')        <- stats::setNames(!keep, features)
  attr(out, 'lib_size')        <- stats::setNames(res$lib_size, samples)
  attr(out, 'norm_factors')    <- stats::setNames(res$norm_factors, samples)
  attr(out, 'dispersion')      <- res$dispersion
  attr(out, 'average_ql')      <- res$average_ql
  attr(out, 'df_prior')        <- if (robust) by_feat(eb$df_prior) else eb$df_prior
  attr(out, 'df_outlier')      <- if (robust) eb$df_outlier
  attr(out, 's2_prior')        <- s2_prior
  attr(out, 's2')              <- by_feat(res$s2)
  attr(out, 's2_post')         <- by_feat(eb$var_post)
  attr(out, 'df_residual')     <- by_feat(res$df)
  attr(out, 'mean')            <- by_feat(res$ave_log_cpm)
  attr(out, 'f_test')          <- ftab
  attr(out, 'abundance_trend') <- trend
  attr(out, 'robust')          <- robust
  attr(out, 'alpha')           <- env$alpha
  attr(out, 'p_adjust')        <- env$p_adjust
  attr(out, 'log_base')        <- 2
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('edger', 'da', 'features'), base = 'data.frame', norm = da_norm_record(out))

  if (details) return (list(result = out, fit = res, eb = eb))
  out
}

# For the tests: edger() returning list(result, fit (the C list, with
# unit matrices of the kept features), eb), optionally at a given NB
# dispersion.
edger_details <- function (counts, ..., dispersion = NA_real_) {
  args <- lapply(as.list(formals(edger))[-1L], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  edger_fit(env, details = TRUE, dispersion = dispersion)
}

#------------------------------------------------------------------------------
# The tests of edger() and edger_lrt(): each a reduced design (the design
# without the column, or for a contrast its null space), the log fold
# changes' weights (cw, p x K), the covariates' labels, and the term of
# interest's columns (fcols: tested together, as one more reduced design,
# when it has more than one).
#------------------------------------------------------------------------------
edger_tests <- function (des, dX, contrast) {
  X   <- des$X
  P   <- ncol(X)
  int <- des$intercept + 1L
  ct  <- deseq2_contrast(contrast, des)
  if (!is.null(ct)) {
    N <- la_qr_q(la_qr(ct$vec), P)[, -1L, drop = FALSE]
    return (list(
      red = list(la_matmul(dX, N)), cw = matrix(ct$vec, ncol = 1L), covs = ct$label,
      fcols = integer(0) ))
  }
  tst <- setdiff(seq_len(P), int)
  if (!length(tst))
    stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
  red  <- lapply(tst, function (j) dX[, -j, drop = FALSE])
  cw   <- diag(P)[, tst, drop = FALSE]
  covs <- colnames(X)[tst]

  # The term of interest (`groups`, else the first term): its columns
  # tested together when it has more than one.
  asg   <- attr(X, 'assign')
  terms <- label_name(des$terms$labels)
  term  <- if (!is.null(des$groups) && des$groups %in% terms) match(des$groups, terms) else
           min(asg[tst])
  fcols <- which(asg[tst] == term)
  if (length(fcols) > 1L) red <- c(red, list(dX[, -tst[fcols], drop = FALSE]))
  list(red = red, cw = cw, covs = covs, fcols = fcols)
}
