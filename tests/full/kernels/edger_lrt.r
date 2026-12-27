# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/edger_lrt.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# edger_lrt() and edger_exact(): checks, the C pipeline (src/core/edger_disp.c),
# the result. details = TRUE returns list(result, fit (the C list)).
#------------------------------------------------------------------------------
edger_disp_fit <- function (env, test, details = FALSE) {

  opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
    stop_input(
      "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
      "or 'gmpr'.", arg = 'norm' )
  env$norm        <- tolower(norm)
  env$pseudocount <- NULL
  filter <- env$filter
  if (!isTRUE(filter) && !isFALSE(filter)) stop_input('`filter` must be TRUE or FALSE.', arg = 'filter')

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  counts <- env$counts
  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  remove('vals', 'counts')
  norm_i <- match(info$norm, NORM_NAMES) - 1L


  #--------------------------------------------------------
  # The design and the tests.
  #--------------------------------------------------------
  if (test == 'lrt') {
    des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'edger_lrt')
    X   <- des$X
    P   <- ncol(X)
    dX  <- X
    attributes(dX) <- list(dim = dim(X))
    storage.mode(dX) <- 'double'
    tst <- edger_tests(des, dX, env$contrast)
    res <- c_sample_error(.Call(
      C_edger_disp, env$counts, env$margin, norm_i, dX,
      lapply(tst$red, function (m) { storage.mode(m) <- 'double'; m }), NULL, NULL,
      filter, env$cpus ), info$samples)
    covs  <- tst$covs
    K     <- ncol(tst$cw)
    fcols <- tst$fcols
  }
  else {
    g   <- test_group_values(env$groups, env$data, n, info$samples, ref = '`counts`')
    val <- g$groups
    lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
    lab <- as.character(lev)
    gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)
    ct  <- env$contrast
    if (is.null(ct)) {
      if (length(lab) != 2L)
        stop_input(
          'edger_exact() compares two groups, and `groups` has ', length(lab),
          ': choose two with `contrast = c(treatment, reference)`.', arg = 'contrast' )
      trt <- 2L
      ref <- 1L
    }
    else {
      if (is.factor(ct)) ct <- as.character(ct)
      if (!is.atomic(ct) || length(ct) != 2L || anyNA(ct))
        stop_input('`contrast` must be two groups, c(treatment, reference).', arg = 'contrast')
      find <- function (v) {
        i <- match(as.character(v), lab)
        if (is.na(i))
          stop_input(
            '`contrast` group "', v, '" is not one of the groups in `groups`: ',
            paste0('"', lab, '"', collapse = ', '), '.', arg = 'contrast' )
        i
      }
      trt <- find(ct[[1]])
      ref <- find(ct[[2]])
      if (trt == ref)
        stop_input('The two groups in `contrast` must be different.', arg = 'contrast')
    }
    if (n - length(lab) < 1L)
      stop_input('edger_exact() needs replicates: more samples than groups.', arg = 'groups')
    dX <- cbind(1, treatment_columns(as.integer(gi), length(lab)))
    res <- c_sample_error(.Call(
      C_edger_disp, env$counts, env$margin, norm_i, dX, list(),
      as.integer(gi) - 1L, as.integer(c(ref, trt)) - 1L, filter, env$cpus ), info$samples)
    covs  <- sprintf('%s: %s vs %s', g$col, lab[[trt]], lab[[ref]])
    K     <- 1L
    fcols <- integer(0)
  }
  keep <- res$keep
  G    <- sum(keep)


  #--------------------------------------------------------
  # Statistics: every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  if (test == 'lrt') {
    lr   <- res$lr
    lrK  <- lr[, seq_len(K), drop = FALSE]
    pval <- core_pchisq(lrK, 1, lower.tail = FALSE)
    lfc  <- la_matmul(res$coef, tst$cw) / log(2)
    lr_m <- full(lrK)
  }
  else {
    pval <- matrix(res$p_value, ncol = 1L)
    lfc  <- matrix(res$log_fc, ncol = 1L)
  }
  lfc_m <- full(lfc)
  p_m   <- full(pval)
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
    stringsAsFactors = FALSE )
  if (test == 'lrt') out$lr <- byrow(lr_m)
  out$p_value    <- byrow(p_m)
  out$p_adjusted <- byrow(padj)
  out$reject     <- byrow(reject)

  ltab <- NULL
  if (test == 'lrt' && length(fcols) > 1L) {
    q    <- length(fcols)
    lv   <- lr[, K + 1L]
    lp   <- core_pchisq(lv, q, lower.tail = FALSE)
    lv   <- full(matrix(lv, ncol = 1L))[, 1]
    lp   <- full(matrix(lp, ncol = 1L))[, 1]
    adj  <- da_adjust(lp, env$p_adjust, env$alpha)
    ltab <- data.frame(
      feature    = features,
      lr         = lv,
      df         = rep(q, D),
      p_value    = lp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ltab, 'covariates') <- covs[fcols]
  }

  by_feat <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  samples <- info$samples

  attr(out, 'method')       <- paste0('edger_', test)
  if (test == 'lrt') {
    attr(out, 'formula')    <- des$formula
    attr(out, 'term')       <- des$groups
    attr(out, 'contrast')   <- env$contrast
    attr(out, 'design')     <- X
  }
  else {
    attr(out, 'groups')     <- stats::setNames(as.character(val), samples)
    attr(out, 'contrast')   <- c(treatment = lab[[trt]], reference = lab[[ref]])
  }
  attr(out, 'norm')         <- info$norm
  attr(out, 'filtered')     <- stats::setNames(!keep, features)
  attr(out, 'lib_size')     <- stats::setNames(res$lib_size, samples)
  attr(out, 'norm_factors') <- stats::setNames(res$norm_factors, samples)
  attr(out, 'dispersion')   <- res$common
  attr(out, 'trended')      <- by_feat(res$trended)
  attr(out, 'tagwise')      <- by_feat(res$tagwise)
  attr(out, 'mean')         <- by_feat(res$ave_log_cpm)
  attr(out, 'prior_df')     <- res$prior_df
  attr(out, 'prior_n')      <- res$prior_n
  attr(out, 'span')         <- res$span
  if (test == 'lrt') attr(out, 'lr_test') <- ltab
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- 2
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(
    out, c(paste0('edger_', test), 'da', 'features'), base = 'data.frame',
    norm = da_norm_record(out) )

  if (details) return (list(result = out, fit = res))
  out
}

# For the tests: edger_lrt() or edger_exact() returning list(result, fit).
edger_disp_details <- function (counts, ..., test = 'lrt') {
  f    <- if (test == 'lrt') edger_lrt else edger_exact
  args <- formals(f)[-1L]
  args <- lapply(args[!vapply(args, function (a) identical(a, quote(expr = )), logical(1))], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  if (is.null(env$groups)) env$groups <- NULL
  edger_disp_fit(env, test, details = TRUE)
}
