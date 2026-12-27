# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# coda_lasso() and coda_lasso_pairwise(): penalized log-contrast regression.
# coda_lasso() ports zeroSum 2.0.7's solver, lambda path and CV driver (MIT:
# Copyright (c) 2019 Thorsten Rehberg; see src/core/coda_lasso.c and
# inst/COPYRIGHTS). coda_lasso_pairwise() follows coda4microbiome 0.2.4's
# coda_glmnet() (MIT: Copyright (c) 2022 coda4microbiome authors): its zero
# handling (here mieco's shared rule instead), covariate offset and
# performance summary, on mieco's own coordinate descent
# (src/core/coda_lasso_pairwise.c) in place of glmnet's.
#
# From R/coda_lasso.r, for the tests alone: README.md, here.

# Average precision (scikit-learn's average_precision_score(), see
# rf_pr_curve()) of `score` for 0/1 `y`; NA without positives.
cl_ap <- function (score, y) {
  r <- rf_pr_curve(y, score)
  rf_ap(r$recall, r$precision)
}

#------------------------------------------------------------------------------
# coda_lasso(): zeroSum.
#------------------------------------------------------------------------------
# `lambda_min_ratio = "auto"`: 0.01 when there are fewer samples (`n`)
# than coefficients (`m`), else 1e-4 (glmnet's and zeroSum's rule). Said
# with say_auto().
cl_auto_lmr <- function (n, m) {
  lmr <- if (n < m) 0.01 else 1e-4
  say_auto('lambda_min_ratio', lmr, auto_line('lambda_min_ratio', lmr, sprintf(
    '%d samples, %s %s coefficients', n, if (n < m) 'fewer than' else 'at least', format(m, big.mark = ',') )))
}

cl_zerosum <- function (L, y, Z, fold, K, binom, alpha, lambda, n_lambdas, lmr,
                        standardize, select, tol, max_iters, cpus, zero_sum = TRUE) {

  n <- nrow(L); p <- ncol(L); q <- if (is.null(Z)) 0L else ncol(Z)
  X <- if (q) cbind(L, Z) else L
  u <- c(rep(1, p), rep(0, q))
  v <- c(rep(1, p), rep(0, q))
  if (!zero_sum) u[] <- 1

  constant <- !binom && all(y == y[[1]])
  if (constant)
    warning('`y` is constant, so every coefficient is 0.', call. = FALSE)

  if (is.null(lambda)) {
    lmax <- if (constant) 1 else cl_zs_lambda_max(L, y, Z, binom, alpha, standardize, zero_sum)
    if (!(lmax > 0) || !is.finite(lmax)) lmax <- 1   # nocov
    if (is.null(lmr)) lmr <- cl_auto_lmr(n, p + q)
    lambda <- exp(seq(log(lmax), log(lmax * lmr), length.out = n_lambdas))
  }
  nl <- length(lambda)

  if (constant) {
    out <- list(beta = matrix(0, p + q, nl), intercept = rep(y[[1]], nl),
                cv_error = rep(0, nl), cv_sd = rep(0, nl),
                cv_link = matrix(y[[1]], n, nl), n_fit = nl)
    if (K < 2) { out$cv_error[] <- NA; out$cv_sd[] <- NA; out$cv_link[] <- NA }
  }
  else {
    out <- .Call(
      C_coda_lasso, X, as.double(y), as.integer(if (K >= 2) fold else rep(1L, n)),
      as.integer(K), as.integer(binom), alpha, as.double(lambda), as.double(u),
      as.double(v), as.integer(standardize), as.double(tol), as.integer(max_iters),
      1L, as.integer(zero_sum), as.integer(cpus) )
    if (out$n_fit < nl) {
      # Without the constraint (elastic_net()), `max_iters` caps the sweeps
      # of each training set along the path, as glmnet's `maxit` does.
      hit <- any(out$maxit)
      if (out$n_fit < 1) {
        if (hit) stop_input('`max_iters` was reached at the first `lambda`.', arg = 'max_iters')
        stop_mieco('The fit failed at the first `lambda`.')
      }
      if (hit)
        warning(sprintf('`max_iters` was reached at lambda %d of %d; the path stops there.',
                        out$n_fit + 1L, nl), call. = FALSE)
      else
        # nocov start (zeroSum's guard: an error that becomes NaN or
        # infinite only after the first lambda; the binomial link is
        # bounded, and a gaussian y large enough to overflow does so at the
        # first lambda)
        warning(sprintf('The fit diverged at lambda %d of %d; the path stops there.',
                        out$n_fit + 1L, nl), call. = FALSE)
        # nocov end
      keep <- seq_len(out$n_fit)
      lambda <- lambda[keep]; nl <- length(lambda)
      out$beta <- out$beta[, keep, drop = FALSE]; out$intercept <- out$intercept[keep]
      out$cv_error <- out$cv_error[keep]; out$cv_sd <- out$cv_sd[keep]
      out$cv_link <- out$cv_link[, keep, drop = FALSE]
    }
  }

  # zeroSum's choice: the smallest CV error (the first, on ties); '1se' the
  # lambda no smaller whose error is closest to that plus its SD.
  if (K >= 2) {
    imin <- which.min(out$cv_error)
    sel  <- if (select == 'min') imin else
      which.min(abs(out$cv_error[seq_len(imin)] - (out$cv_error[imin] + out$cv_sd[imin])))
  }
  else sel <- 1L

  B   <- out$beta
  cov <- NULL
  if (q) {
    cov <- B[p + seq_len(q), sel]
    names(cov) <- colnames(Z)
  }
  link <- drop(la_matmul(X, B[, sel])) + out$intercept[sel]
  list(lambda = lambda, coef_path = B[seq_len(p), , drop = FALSE],
       intercept = out$intercept, covariates = cov, link = link,
       cv_error = if (K >= 2) out$cv_error else rep(NA_real_, nl),
       cv_se = if (K >= 2) out$cv_sd else rep(NA_real_, nl),
       cv_link = out$cv_link, sel = sel,
       measure = if (binom) 'deviance' else 'mse')
}

# zeroSum's lambdaMax: the largest |u_k g_s / u_s - g_k| / (alpha (v_k +
# v_s u_k/u_s)) over pairs of features, g the gradient at the null model
# (here, the model of the covariates alone).
cl_zs_lambda_max <- function (L, y, Z, binom, alpha, standardize, zero_sum) {
  n <- nrow(L)
  D <- if (is.null(Z)) matrix(1, n, 1) else cbind(1, Z)
  if (binom) {
    mu <- if (is.null(Z)) rep(core_mean(y), n) else
      la_logistic_fit(D, y)$fitted.values
    res <- (y - mu) / n
  }
  else {
    res <- if (is.null(Z)) y - core_mean(y) else la_lm_fit(D, y)$residuals
    res <- res / n
  }
  a <- if (alpha == 0) 0.01 else alpha
  g <- drop(la_crossprod(L, res))
  v <- if (standardize) sqrt(core_col_means(sweep(L, 2, core_col_means(L))^2)) else rep(1, ncol(L))
  if (!zero_sum) {
    # A constant column stays at zero (en_path() in src/core/coda_lasso.c).
    ok <- v > 0 & apply(L, 2, function (z) any(z != z[[1]]))
    return (if (any(ok)) max(abs(g[ok]) / (a * v[ok])) else 0)
  }
  if (!standardize) return ((max(g) - min(g)) / (2 * a))
  m <- 0
  for (j in seq_len(ncol(L) - 1L)) {
    k <- (j + 1L):ncol(L)
    e <- abs(g[j] - g[k]) / (a * (v[j] + v[k]))
    m <- max(m, e[v[j] + v[k] > 0])   # (Two constant features have no ratio.)
  }
  m
}
