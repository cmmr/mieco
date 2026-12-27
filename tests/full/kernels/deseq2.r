# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# DESeq2, written clean room from Love, Huber & Anders (2014), the
# documentation of DESeq2 1.42.1 and PyDESeq2 0.6.0, and both packages'
# outputs; neither's code (LGPL, MIT) was read. How each rule was settled
# from outputs is recorded in plans/deseq2.md. The per-feature work is in
# src/core/deseq2.c.
#
# From R/deseq2.r, for the tests alone: README.md, here.

# The pipeline. `inject` (for the tests): list(dispersions =, size_factors =)
# fixes the final dispersions (skipping their estimation) and/or the size
# factors. Returns list(result, and every intermediate).
deseq2_fit <- function (env, inject = NULL) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula'))
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin
  cpus   <- env$cpus
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (any(vals != round(vals)))
    stop_input(
      'DESeq2 models counts: `counts` must be whole numbers (not ',
      'proportions or normalized values).' )
  if (!any(vals != 0))
    stop_input('Every feature is zero in every sample.')
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]) else as.character(seq_len(D))
  samples  <- if (length(dn[[margin]])) as.character(dn[[margin]])

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    v
  }
  cooks   <- flag('cooks')
  refit   <- flag('refit_outliers')
  ifilter <- flag('independent_filter')

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')
  alpha    <- as.double(alpha)
  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  one_of <- function (arg, opts) {
    v <- env[[arg]]
    if (!is.character(v) || length(v) != 1L || is.na(v) || !tolower(v) %in% opts)
      stop_input('`', arg, '` must be ', paste0("'", opts, "'", collapse = ', '), '.', arg = arg)
    tolower(v)
  }
  fit_type    <- one_of('fit_type', c('parametric', 'mean'))
  test        <- one_of('test', c('wald', 'lrt'))
  alternative <- one_of('alternative', c('two.sided', 'equivalence', 'greater', 'less'))
  shrink      <- one_of('shrink', c('none', 'apeglm'))

  min_rep <- env$min_replicates
  if (!is.numeric(min_rep) || length(min_rep) != 1L || is.na(min_rep) || min_rep < 1 ||
      (is.finite(min_rep) && min_rep != round(min_rep)))
    stop_input('`min_replicates` must be a whole number of at least 1, or Inf.', arg = 'min_replicates')
  min_rep <- as.double(min_rep)

  lfc_t <- env$lfc_threshold
  if (!is.numeric(lfc_t) || length(lfc_t) != 1L || !is.finite(lfc_t) || lfc_t < 0)
    stop_input('`lfc_threshold` must be a single non-negative number.', arg = 'lfc_threshold')
  lfc_t <- as.double(lfc_t)
  if (test == 'lrt' && (lfc_t > 0 || alternative != 'two.sided'))
    # nocov start: deseq2_lrt() takes neither `lfc_threshold` nor `alternative`
    stop_input(
      '`lfc_threshold` and `alternative` apply to the Wald test, not to ',
      '`deseq2_lrt()`.', arg = 'lfc_threshold' )
    # nocov end
  if (alternative == 'equivalence' && lfc_t == 0)
    stop_input('`alternative = "equivalence"` needs a positive `lfc_threshold`.', arg = 'alternative')


  #--------------------------------------------------------
  # The design (and the reduced one, for the LRT).
  #--------------------------------------------------------
  if (!is.null(formula_random(env$formula)$random))
    stop_input('deseq2() fits fixed effects only: `formula` must not have `(1 | ...)`.', arg = 'formula')
  des <- withCallingHandlers(
    da_design(env$formula, env$data, env$groups, samples, n, 'DESeq2'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w))) invokeRestart('muffleWarning') )
  X <- des$X
  P <- ncol(X)
  Xd <- X
  attributes(Xd) <- list(dim = dim(X))
  storage.mode(Xd) <- 'double'
  if (la_rank(Xd) < P)
    stop_input(
      'The design is rank deficient: some of its columns are combinations ',
      'of others. Remove the redundant terms from `formula`.', arg = 'formula' )
  if (n - P < 1)  # nocov: da_design() needs more samples than columns
    stop_input('DESeq2 needs more samples than design columns.', arg = 'formula')  # nocov

  cells  <- deseq2_cells(Xd)
  cell_n <- tabulate(cells)

  X0 <- NULL
  if (test == 'lrt') {
    if (is.null(env$reduced))
      stop_input('`deseq2_lrt()` needs `reduced`, a formula nested in `formula`, such as `~ 1`.')
    X0 <- deseq2_reduced(env$reduced, des, samples, n)
  }
  else if (!is.null(env$reduced))
    stop_input('`reduced` is for `deseq2_lrt()`.', arg = 'reduced')  # nocov: deseq2() has no `reduced`

  ct <- deseq2_contrast(env$contrast, des)


  #--------------------------------------------------------
  # Size factors.
  #--------------------------------------------------------
  norm <- env$norm
  if (!is.null(inject$size_factors)) {
    sf <- as.double(inject$size_factors)
    norm <- 'given'
  }
  else if (is.numeric(norm)) {
    if (length(norm) != n || !all(is.finite(norm)) || any(norm <= 0))
      stop_input('Size factors given as `norm` must be positive, one per sample.')
    sf   <- as.double(norm)
    norm <- 'given'
  }
  else {
    if (!is.character(norm) || length(norm) != 1L || is.na(norm))
      stop_input(
        "`norm` must be 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', ",
        "'iterate', or a vector of size factors.", arg = 'norm' )
    opts <- c('rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', 'iterate')
    if (!tolower(norm) %in% opts)
      stop_input(
        "`norm` must be 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', ",
        "'iterate', or a vector of size factors.", arg = 'norm' )
    norm <- tolower(norm)
    sf <- if (norm == 'iterate') NULL
          else as.double(size_factors(counts, norm, margin, cpus))
  }

  ctl <- c(
    min_disp = 1e-8, max_disp = max(10, n), minmu = 0.5,
    lam = 1e-6 / log(2)^2, beta_tol = 1e-8, maxit = 100,
    linear_mu = as.double(max(cells) == P) )

  if (is.null(sf)) sf <- deseq2_iterate_sf(counts, margin, fit_type, cpus)
  names(sf) <- samples
  if (any(!is.finite(sf) | sf <= 0))  # nocov: size_factors() checks
    stop_mieco('The size factors must be positive.')  # nocov


  #--------------------------------------------------------
  # Gene-wise dispersions, the trend, the prior.
  #--------------------------------------------------------
  A <- .Call(C_deseq2_gene, counts, margin, sf, Xd, ctl, cpus)

  cutoff <- core_qf(0.99, P, n - P)
  Cm     <- if (is.null(ct)) matrix(0, P, 0) else matrix(ct$vec, P, 1)

  if (!is.null(inject$dispersions)) {
    disp_in <- as.double(inject$dispersions)
    trend   <- list(fit_type = 'given', coef = NULL, values = rep(NaN, D))
    prior   <- list(var_log = NaN, prior_var = NaN)
    fixed   <- TRUE
    ltrend  <- NULL
  }
  else {
    trend <- deseq2_trend(A$disp_gene, A$base_mean, A$all_zero, fit_type)
    prior <- deseq2_prior(A$disp_gene, trend$values, A$all_zero, n, P)
    disp_in <- A$disp_gene
    fixed   <- FALSE
    ltrend  <- log(trend$values)
  }
  replacing <- refit && any(cell_n >= min_rep)
  pr <- c(prior$prior_var, 2 * sqrt(prior$var_log), cutoff, min_rep, 0, replacing)
  B  <- .Call(C_deseq2_fit, counts, margin, sf, Xd, ctl, disp_in, ltrend, fixed, pr, X0, Cm, cpus)


  #--------------------------------------------------------
  # Outliers: replace and refit.
  #--------------------------------------------------------
  refitted <- rep(FALSE, D)
  replaced <- NULL
  if (replacing && any(B$n_replace > 0L)) {

    idx <- which(B$n_replace > 0L)
    K   <- .Call(C_deseq2_columns, counts, margin, idx)
    pr1 <- c(0, 0, cutoff, min_rep, 1, 1)
    ck  <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, B$dispersion[idx], NULL, TRUE, pr1, NULL, matrix(0, P, 0), cpus)$cooks
    out <- ck > cutoff & cell_n[cells] >= min_rep
    for (k in seq_along(idx)) {
      o <- out[, k]
      tm <- core_mean_trim(K[, k] / sf, 0.2)
      K[o, k] <- trunc(tm * sf[o])
    }
    replaced <- list(features = idx, samples = out, counts = K)

    A2 <- .Call(C_deseq2_gene, K, 1L, sf, Xd, ctl, cpus)
    if (fixed) {
      B2 <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, disp_in[idx], NULL, TRUE, pr, X0, Cm, cpus)
    }
    else {
      lt2 <- log(trend$fun(A2$base_mean))
      B2  <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, A2$disp_gene, lt2, FALSE, pr, X0, Cm, cpus)
      trend$values[idx] <- exp(lt2)
    }
    for (nm in c('base_mean', 'base_var', 'disp_gene', 'all_zero')) A[[nm]][idx] <- A2[[nm]]
    for (nm in names(B2)) {
      if (is.null(B2[[nm]]) || nm %in% c('cooks', 'n_replace', 'max_cooks', 'n_above')) next
      if (is.matrix(B2[[nm]])) B[[nm]][idx, ] <- B2[[nm]] else B[[nm]][idx] <- B2[[nm]]
    }
    refitted[idx] <- TRUE
  }


  #--------------------------------------------------------
  # The tests.
  #--------------------------------------------------------
  cook_out <- rep(FALSE, D)
  if (cooks) cook_out <- !is.na(B$max_cooks) & B$max_cooks > cutoff & B$n_above < 3L

  zero <- A$all_zero

  # With `contrast`, a feature that is zero in every sample of both levels
  # compared has log2_fc 0 (DESeq2's results(contrast = )).
  if (!is.null(ct)) {
    side <- des$data[[ct$var]] %in% ct$levels
    both_zero <- !.Call(C_deseq2_nonzero, counts, margin, side) & !zero
  }

  if (test == 'lrt') {
    stat <- B$deviance0 - B$deviance
    p    <- core_pchisq(stat, P - ncol(X0), lower.tail = FALSE)
    j    <- if (!is.null(ct)) 0L else deseq2_lrt_column(X, X0)
    est  <- if (j == 0L) B$contrast[, 1] else B$beta[, j]
    se   <- if (j == 0L) B$contrast_se[, 1] else B$se[, j]
    if (j == 0L) est[both_zero] <- 0
    tab  <- list(list(
      covariate = deseq2_lrt_label(attr(X0, 'formula'), des, X, X0),
      est = est / log(2), se = se / log(2), stat = stat, p = p, j = j ))
  }
  else {
    js <- if (!is.null(ct)) 0L else setdiff(seq_len(P), des$intercept + 1L)
    if (!length(js))
      stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')
    tab <- lapply(js, function (j) {
      est <- (if (j == 0L) B$contrast[, 1] else B$beta[, j]) / log(2)
      se  <- (if (j == 0L) B$contrast_se[, 1] else B$se[, j]) / log(2)
      if (j == 0L) est[both_zero] <- 0
      w   <- deseq2_wald(est, se, lfc_t, alternative)
      list(covariate = if (j == 0L) ct$label else colnames(X)[[j]],
           est = est, se = se, stat = w$stat, p = w$p, j = j)
    })
  }

  filt <- list()
  for (k in seq_along(tab)) {
    t <- tab[[k]]
    t$p[zero | cook_out] <- NA
    t$est[zero] <- NA; t$se[zero] <- NA; t$stat[zero] <- NA
    f <- if (ifilter) deseq2_filter(t$p, A$base_mean, alpha, p_adjust)
         else list(p_adjusted = da_adjust(t$p, p_adjust, alpha)$p_adjusted, threshold = NA_real_, theta = NA_real_)
    t$padj <- f$p_adjusted
    tab[[k]] <- t
    filt[[k]] <- f
  }

  shrink_scale <- NULL
  if (shrink == 'apeglm') {
    for (k in seq_along(tab)) {
      sh <- deseq2_shrink(tab[[k]], counts, margin, sf, Xd, ctl, B, ct, des, replaced, cpus)
      tab[[k]]$shr    <- sh$est
      tab[[k]]$shr_se <- sh$se
      shrink_scale[[tab[[k]]$covariate]] <- sh$scale
    }
  }

  K  <- length(tab)
  nn <- function (x) { x[is.na(x)] <- NA_real_; x }
  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(vapply(tab, `[[`, '', 'covariate'), times = D),
    base_mean  = rep(A$base_mean, each = K),
    log2_fc    = nn(as.vector(t(sapply(tab, `[[`, 'est')))),
    lfc_se     = nn(as.vector(t(sapply(tab, `[[`, 'se')))),
    stat       = nn(as.vector(t(sapply(tab, `[[`, 'stat')))),
    p_value    = nn(as.vector(t(sapply(tab, `[[`, 'p')))),
    p_adjusted = nn(as.vector(t(sapply(tab, `[[`, 'padj')))),
    stringsAsFactors = FALSE )
  if (K == 1L) for (nm in names(out)[-(1:3)]) out[[nm]] <- as.vector(out[[nm]])
  out$reject <- !is.na(out$p_adjusted) & out$p_adjusted < alpha
  if (shrink == 'apeglm') {
    out$log2_fc_shrunk <- nn(as.vector(t(sapply(tab, `[[`, 'shr'))))
    out$lfc_se_shrunk  <- nn(as.vector(t(sapply(tab, `[[`, 'shr_se'))))
  }

  by_feat <- function (x) stats::setNames(x, features)
  attr(out, 'method')         <- if (test == 'lrt') 'deseq2_lrt' else 'deseq2'
  attr(out, 'formula')        <- des$formula
  attr(out, 'term')           <- des$groups
  attr(out, 'contrast')       <- env$contrast
  attr(out, 'design')         <- X
  attr(out, 'norm')           <- norm
  attr(out, 'size_factors')   <- sf
  attr(out, 'fit_type')       <- trend$fit_type
  attr(out, 'trend')          <- trend$coef
  attr(out, 'prior_var')      <- prior$prior_var
  if (shrink == 'apeglm') attr(out, 'shrink_scale') <- unlist(shrink_scale)
  attr(out, 'test')           <- test
  attr(out, 'alpha')          <- alpha
  attr(out, 'p_adjust')       <- p_adjust
  attr(out, 'filter_threshold') <- stats::setNames(vapply(filt, `[[`, 0, 'threshold'), vapply(tab, `[[`, '', 'covariate'))
  attr(out, 'log_base')       <- 2
  attr(out, 'dispersion')     <- by_feat(B$dispersion)
  attr(out, 'disp_gene')      <- by_feat(A$disp_gene)
  attr(out, 'disp_trend')     <- by_feat(trend$values)
  attr(out, 'disp_map')       <- by_feat(B$disp_map)
  attr(out, 'disp_outlier')   <- by_feat(B$disp_outlier)
  attr(out, 'cooks_outlier')  <- by_feat(cook_out)
  attr(out, 'refitted')       <- by_feat(refitted)
  attr(out, 'converged')      <- by_feat(B$converged)
  attr(out, 'mean')           <- by_feat(log2(A$base_mean))
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('deseq2', 'da', 'features'), base = 'data.frame', norm = da_norm_record(out))

  list(
    result = out, sf = sf, A = A, B = B, trend = trend, prior = prior,
    cutoff = cutoff, replaced = replaced, filter = filt, X = Xd, X0 = X0 )
}

# Each sample's cell: its distinct row of the design (1-based, in order of
# first appearance).
deseq2_cells <- function (X) {
  key <- apply(X, 1L, function (r) paste(format(r, digits = 17), collapse = '\r'))
  match(key, unique(key))
}

# The steps between the passes over the features are the core's
# (src/core/deseq2_steps.c).
deseq2_step <- function (step, ...) .Call(C_deseq2_steps, step, list(...))

# The dispersion trend: list(fit_type (as used), coef, values (per
# feature, NaN for all-zero ones), fun (the trend at given means)).
# 'parametric': a0 + a1 / mean, a gamma GLM with identity link of the
# gene-wise dispersions (>= 1e-7) on 1 / mean, refitted on the features
# whose ratio to the fit lies in (1e-4, 15) until the coefficients' log
# changes square-sum below 1e-6; falls back to 'mean' (with a warning)
# when that fails. 'mean': the 0.1%-trimmed mean of those dispersions.
deseq2_trend <- function (disp, m, zero, fit_type) {

  r <- deseq2_step(0L, as.double(disp), as.double(m), zero, fit_type == 'mean')
  if (r$status == 2L)
    stop_input(
      'Every gene-wise dispersion estimate is below 1e-7 (no counts vary ',
      'more than Poisson): DESeq2 can\'t fit a trend.' )
  if (r$status == 1L) {
    if (fit_type != 'mean') warning(
      'The dispersions\' trend on the mean isn\'t captured by a0 + a1 / mean: ',
      'using fit_type = "mean" instead (DESeq2 uses a local fit here).', call. = FALSE )
    v <- r$coef[[1]]
    return (list(fit_type = 'mean', coef = c(mean = v), values = r$values, fun = function (x) rep(v, length(x))))
  }
  coefs <- r$coef
  list(fit_type = 'parametric', coef = c(a0 = coefs[[1]], a1 = coefs[[2]]), values = r$values,
       fun = function (x) coefs[[1]] + coefs[[2]] / x)
}

# The prior on the log dispersions: var_log (the squared MAD of the log
# gene-wise dispersions about the trend, over those >= 1e-6) and
# prior_var (var_log less the expected sampling variance trigamma((n - P)
# / 2), at least 0.25). With 3 or fewer residual degrees of freedom f,
# where that approximation fails, Love et al. (2014) model the residuals
# as log(X / f) + N(0, sigma^2), X ~ chi^2_f, and choose sigma^2 by
# simulation; mieco takes the maximum likelihood sigma^2 under that
# model instead (deterministic, from the exact density), with a warning.
deseq2_prior <- function (disp, trend, zero, n, P) {
  f <- n - P
  if (f <= 3) warning(
    'With ', f, ' residual degree', if (f > 1) 's', ' of freedom (samples ',
    'less design columns), the prior variance of the log dispersions is ',
    'estimated by maximum likelihood; DESeq2 estimates it by simulation, so ',
    'the two differ slightly.', call. = FALSE )
  r <- deseq2_step(1L, as.double(disp), as.double(trend), zero, f)
  list(var_log = r[[1]], prior_var = r[[2]])
}

# Wald statistics and p-values for estimates and standard errors (log2),
# against `lfc_threshold` with `alternative`.
deseq2_wald <- function (est, se, thr, alternative) {
  if (thr == 0 && alternative == 'two.sided') {
    stat <- est / se
    return (list(stat = stat, p = 2 * core_pnorm(-abs(stat))))
  }
  switch(
    alternative,
    two.sided = {
      stat <- sign(est) * pmax((abs(est) - thr) / se, 0)
      p    <- pmin(1, 2 * core_pnorm((abs(est) - thr) / se, lower.tail = FALSE))
    },
    equivalence = {
      up   <- core_pnorm((est - thr) / se)
      lo   <- core_pnorm((est + thr) / se, lower.tail = FALSE)
      p    <- pmax(up, lo)
      stat <- pmax(pmin(thr - est, est + thr) / se, 0)
    },
    greater = {
      stat <- pmax((est - thr) / se, 0)
      p    <- core_pnorm((est - thr) / se, lower.tail = FALSE)
    },
    less = {
      stat <- pmin((est + thr) / se, 0)
      p    <- core_pnorm((est + thr) / se)
    } )
  list(stat = stat, p = p)
}

# Independent filtering by the base means (Bourgon et al. 2010), as
# DESeq2's results(): at 50 quantiles theta of the base means, from the
# fraction of them that are zero to 0.95, the number of rejections at
# alpha after adjusting the p-values of the features at or above that
# quantile; a lowess() fit (f = 1/5) of those numbers on theta; the
# smallest theta whose number exceeds the fit's maximum less the root mean
# square of its residuals where there are rejections; where no number does,
# 0.9 of that maximum, or 0.8 (the first theta, when none does, or no
# number exceeds 10). In C: src/core/deseq2_steps.c. Returns
# list(p_adjusted (NA below the threshold), threshold, theta).
deseq2_filter <- function (p, m, alpha, p_adjust) {
  r <- deseq2_step(2L, as.double(p), as.double(m), alpha, p_adjust)
  c(list(p_adjusted = r$p_adjusted, threshold = r$threshold, theta = if (length(r$thetas)) r$thetas[[r$at + 1L]] else NA_real_),
    if (length(r$thetas)) r[c('rejections', 'thetas')])
}

# R's lowess(x, y, f) (iter = 3, delta = 0.01 diff(range(x))) for x
# sorted increasing, in C (src/core/lowess.c).
deseq2_lowess <- function (x, y, f = 2 / 3, iter = 3L, delta = 0.01 * diff(range(x))) {
  .Call(C_lowess, as.double(x), as.double(y), as.double(f), as.integer(iter), as.double(delta))
}

# The reduced design for the LRT: its model matrix, which must have fewer
# columns than the full design and lie in its span.
deseq2_reduced <- function (reduced, des, samples, n) {
  data <- des$data
  rownames(data) <- NULL
  hint <- backtick_hint(reduced, names(data))
  if (is.character(reduced) && length(reduced) == 1L && !is.na(reduced)) {
    f       <- formula_lang(reduced, names(data))
    reduced <- if (!is.null(f)) text_formula(code_text(f))
  }
  if (!inherits(reduced, 'formula'))
    stop_input('`reduced` must be a formula, such as `~ 1`.', hint, arg = 'reduced')
  if (length(reduced) == 3L) reduced <- reduced[-2L]

  X0 <- formula_matrix(reduced, data, arg = 'reduced')
  attributes(X0) <- list(dim = dim(X0), dimnames = list(NULL, colnames(X0)))

  X  <- des$X
  attributes(X) <- list(dim = dim(X))
  P0 <- ncol(X0)
  if (P0 >= ncol(X))
    stop_input('`reduced` must have fewer design columns than `formula`.', arg = 'reduced')
  if (la_rank(X0) < P0)
    stop_input('The reduced design is rank deficient.', arg = 'reduced')
  if (la_rank(cbind(X, X0)) > ncol(X))
    stop_input('`reduced` must be nested in `formula`.', arg = 'reduced')
  attr(X0, 'formula') <- reduced
  X0
}

# The design column whose coefficient an LRT result reports: the last one
# not in the reduced design (DESeq2 reports the design's last coefficient).
deseq2_lrt_column <- function (X, X0) {
  max(setdiff(seq_len(ncol(X)), match(colnames(X0), colnames(X))))
}

# The `covariate` of an LRT result: the terms of `formula` that `reduced`
# drops, such as "group" or "group + age".
deseq2_lrt_label <- function (reduced, des, X, X0) {
  lab  <- setdiff(des$terms$labels, formula_model(reduced, des$data)$labels)
  if (!length(lab)) lab <- setdiff(colnames(X), colnames(X0))  # nocov: a reparametrized term
  paste(lab, collapse = ' + ')
}

# `contrast = c(treatment, reference)`: two levels of the term of interest
# (`groups`, else the first factor of the formula with both levels).
# Returns NULL, or list(vec (one weight per design column), label, var,
# levels).
deseq2_contrast <- function (contrast, des) {
  if (is.null(contrast)) return (NULL)
  if (!is.character(contrast) || length(contrast) != 2L || anyNA(contrast) ||
      contrast[[1]] == contrast[[2]])
    stop_input('`contrast` must be two different levels: c(treatment, reference).', arg = 'contrast')

  X   <- des$X
  lev <- attr(X, 'xlevels')
  v   <- des$groups
  if (is.null(v) || !v %in% names(lev)) {
    hit <- names(lev)[vapply(lev, function (l) all(contrast %in% l), logical(1))]
    if (!length(hit))
      stop_input(
        '`contrast` must name two levels of a categorical variable of ',
        '`formula`: ', name_list(contrast), arg = 'contrast' )
    v <- hit[[1]]
  }
  if (!all(contrast %in% lev[[v]]))
    stop_input('`contrast` must name two levels of `', v, '`: ', name_list(lev[[v]]), arg = 'contrast')

  vec <- stats::setNames(rep(0, ncol(X)), colnames(X))
  for (k in 1:2) {
    nm <- paste0(name_code(v), contrast[[k]])
    if (nm %in% names(vec)) vec[[nm]] <- if (k == 1L) 1 else -1
    else if (contrast[[k]] != lev[[v]][[1]])  # nocov start: a level of an interaction only
      stop_input('`contrast`: no design column for level `', contrast[[k]], '` of `', v, '`.', arg = 'contrast')  # nocov end
  }
  list(vec = unname(vec), label = sprintf('%s: %s vs %s', v, contrast[[1]], contrast[[2]]),
       var = v, levels = contrast)
}

# apeglm-style shrinkage of one table's coefficient (Zhu et al. 2019): a
# Cauchy prior of scale min(sqrt(A), 1), A the maximum likelihood
# variance of the true effects given the MLEs b and standard errors s (b ~
# N(0, A + s^2), over features with both; within [1e-6, 400]), on that
# coefficient, and N(0, 15^2) on the others; the MAP and posterior SD
# (log2) of each feature, from src/core/deseq2.c. A contrast is shrunk as the
# coefficient of the design releveled to its reference; refitted features
# use their replaced counts. Returns list(est, se, scale).
deseq2_shrink <- function (t, counts, margin, sf, X, ctl, B, ct, des, replaced, cpus) {

  b  <- t$est * log(2)
  s  <- t$se * log(2)
  scale <- deseq2_step(3L, b, s)

  beta <- B$beta
  Xs   <- X
  j    <- t$j
  if (j == 0L) {
    rel <- deseq2_relevel(des, ct)
    Xs  <- rel$X
    j   <- rel$j
    beta <- t(la_qr_coef(la_qr(Xs), la_matmul(X, t(beta))))
    beta[!is.finite(B$beta[, 1L]), ] <- NaN
  }
  storage.mode(beta) <- 'double'

  sh <- .Call(C_deseq2_shrink, counts, margin, sf, Xs, ctl, beta, B$dispersion, j, scale, cpus)
  if (!is.null(replaced)) {
    idx <- replaced$features
    s2  <- .Call(C_deseq2_shrink, replaced$counts, 1L, sf, Xs, ctl,
                 beta[idx, , drop = FALSE], B$dispersion[idx], j, scale, cpus)
    sh$map[idx] <- s2$map
    sh$sd[idx]  <- s2$sd
  }
  list(est = sh$map / log(2), se = sh$sd / log(2), scale = scale)
}

# The design with the contrast's variable releveled to its reference level,
# and the column of its treatment level: list(X, j).
deseq2_relevel <- function (des, ct) {
  data <- des$data
  rownames(data) <- NULL
  v <- data[[ct$var]]
  data[[ct$var]] <- factor(as.character(v), levels = c(ct$levels[[2]], setdiff(levels(v), ct$levels[[2]])))
  Xs <- formula_matrix(des$formula, data)
  j  <- match(paste0(name_code(ct$var), ct$levels[[1]]), colnames(Xs))
  attributes(Xs) <- list(dim = dim(Xs))
  storage.mode(Xs) <- 'double'
  list(X = Xs, j = j)
}

# norm = 'iterate' (DESeq2's type = "iterate"): from size factors of 1,
# alternately the dispersions of the intercept-only model (gene-wise, the
# trend, MAP) and an update of the size factors (C_deseq2_iterate_sf():
# each sample's maximum of the likelihood of the features whose negative
# log likelihood is at most its 0.95 quantile, the features' means fixed;
# geometric mean 1), until the factors change by less than 1e-7 in log, at
# most 30 times.
deseq2_iterate_sf <- function (counts, margin, fit_type, cpus) {

  if (any(.Call(C_deseq2_sample_totals, counts, margin) <= 0))
    stop_input("norm = 'iterate' needs every sample to have a non-zero count.", arg = 'norm')
  n   <- count_samples(counts, margin)$n
  X1  <- matrix(1, n, 1)
  ctl <- c(1e-8, max(10, n), 0.5, 1e-6 / log(2)^2, 1e-8, 100, 1)
  sf  <- rep(1, n)

  for (it in seq_len(30)) {
    A <- .Call(C_deseq2_gene, counts, margin, sf, X1, ctl, cpus)
    if (all(A$all_zero)) break  # nocov: checked by the caller
    tr <- suppressWarnings(deseq2_trend(A$disp_gene, A$base_mean, A$all_zero, fit_type))
    pr <- suppressWarnings(deseq2_prior(A$disp_gene, tr$values, A$all_zero, n, 1L))
    pr <- c(pr$prior_var, 2 * sqrt(pr$var_log), Inf, Inf, 0, 0)
    B  <- .Call(C_deseq2_fit, counts, margin, sf, X1, ctl, A$disp_gene, log(tr$values), FALSE, pr, NULL, matrix(0, 1, 0), cpus)
    q  <- ifelse(A$all_zero, NaN, A$base_mean)
    new <- .Call(C_deseq2_iterate_sf, counts, margin, sf, B$dispersion, q, 0.95)
    done <- max(abs(log(new) - log(sf))) < 1e-7
    sf <- new
    if (done) break
  }
  sf
}

# For the tests: deseq2() with `dispersions` (final) and/or `size_factors`
# fixed, returning every intermediate (deseq2_fit()'s list).
deseq2_details <- function (counts, ..., dispersions = NULL, size_factors = NULL) {
  args <- c(lapply(as.list(formals(deseq2))[-1L], eval), list(test = 'wald', reduced = NULL))
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  deseq2_fit(env, inject = list(dispersions = dispersions, size_factors = size_factors))
}
