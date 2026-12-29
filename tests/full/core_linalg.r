# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# For test-core_linalg.r, in the build and validation tiers: calls to the
# core's linear algebra, and comparisons with R's own functions.

la <- function (fn, ...) .Call(C_core_linalg, fn, list(...))

# The core promises R's bits only where R runs on the reference BLAS (of
# LAPACK 3.10 or later: dnrm2 was another before) on x86-64, which is what
# Debian and Ubuntu give it. la_exact says that this is such a machine: only
# then do the test files run their sweeps, with ill-conditioned matrices and
# columns at the edge of the tolerance. Elsewhere (OpenBLAS, Accelerate, Arm's
# fused multiply-adds) la_same() allows 1e-9, for well-conditioned inputs of
# order 1, and the paths of the searches aren't compared.
la_exact <- local({
  blas <- tryCatch(utils::sessionInfo()$BLAS, error = function (e) '')
  grepl('^x86_64', R.version$platform) && .Machine$sizeof.longdouble == 16L &&
    isTRUE(grepl('/blas/libblas\\.so', blas)) && isTRUE(package_version(La_version()) >= '3.10')
})
la_same <- function (a, b) {
  a <- as.double(a)
  b <- as.double(b)
  if (la_exact) return (identical(a, b))
  if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (FALSE)
  all(abs(a - b) <= 1e-9 * pmax(1, abs(b)), na.rm = TRUE)
}

# Runs `fn(i)` for i = 1 .. n, each returning a named logical vector, and
# returns the names and the first i of what was FALSE.
la_sweep <- function (n, fn) {
  bad <- list()
  for (i in seq_len(n)) {
    v <- fn(i)
    for (k in names(v)[!v]) if (is.null(bad[[k]])) bad[[k]] <- i
  }
  if (length(bad)) print(unlist(bad))
  length(bad)
}


# Every result of a QR decomposition of X, and the least squares fit of y.
# Past the rank, the core's qraux may be 0 where R's isn't, and with a `tol`
# of 0 anywhere (linalg_qr.c says why): Q isn't compared then.
la_check_qr <- function (X, y, tol = 1e-7) {
  q <- qr(X, tol = tol)
  m <- la('qr', X, tol)
  k <- min(dim(X))
  past <- m$qraux == 0 & (tol == 0 | seq_along(m$qraux) > m$rank)
  q$qraux[past] <- 0
  out <- c(
    rank = identical(m$rank, q$rank), pivot = identical(m$pivot, q$pivot),
    qr = la_same(m$qr, q$qr), qraux = la_same(m$qraux, q$qraux),
    rank_only = identical(la('rank', X, tol), q$rank),
    qty = la_same(la('qr_y', m, y, 1L), qr.qty(q, y)), qy = la_same(la('qr_y', m, y, 2L), qr.qy(q, y)),
    resid = la_same(la('qr_y', m, y, 3L), qr.resid(q, y)),
    Q = la_same(la('qr_q', m, k), qr.Q(q)), Q_all = la_same(la('qr_q', m, nrow(X)), qr.Q(q, complete = TRUE)),
    R = la_same(la('qr_r', m, k, ncol(X)), qr.R(q)) )
  if (tol == 0) return (out[c('rank', 'pivot', 'qr', 'qraux', 'rank_only', 'R')])
  if (q$rank > 0L) {
    f <- function (e) tryCatch(e, error = function (e) 'singular')
    a <- f(la('qr_y', m, y, 0L))
    b <- f(qr.coef(q, y))
    out[['coef']]   <- if (is.character(a) || is.character(b)) identical(a, b) else la_same(a, b)
    out[['fitted']] <- la_same(la('qr_y', m, y, 4L), qr.fitted(q, y))
  }
  f <- lm.fit(X, y[, 1L])
  m <- la('lm_fit', X, y[, 1L], 1e-7)
  for (v in c('coefficients', 'residuals', 'effects', 'rank', 'fitted.values'))
    out[[paste('lm', v)]] <- la_same(m[[v]], f[[v]])
  out
}

# solve(X, b), with its two errors, and the condition number.
la_check_solve <- function (X, b) {
  s <- tryCatch(solve(X, b), error = conditionMessage)
  m <- la('solve', X, b, .Machine$double.eps)
  if (!is.character(s)) return (c(solve = m$status == 0L && la_same(m$x, s), rcond = la_same(m$rcond, rcond(X))))
  if (grepl('exactly', s))
    return (c(singular = m$status == 1L && grepl(sprintf('U[%d,%d] = 0', m$at, m$at), s, fixed = TRUE)))
  c(near_singular = m$status == 2L && (!la_exact || grepl(sprintf('= %g', m$rcond), s, fixed = TRUE)))
}

# chol(S) or its error, and what follows from the factor.
la_check_chol <- function (S, b) {
  R <- tryCatch(chol(S), error = conditionMessage)
  m <- tryCatch(la('chol', S), error = conditionMessage)
  # (Before R 4.3: "... is not positive definite".)
  if (is.character(R) || is.character(m)) return (c(chol_error = identical(sub(' definite$', '', R), m)))
  n <- nrow(S)
  c(chol = la_same(m, R), chol2inv = la_same(la('chol2inv', R, n), chol2inv(R)),
    backsolve    = la_same(la('backsolve', R, b, n, TRUE, FALSE), backsolve(R, b)),
    backsolve_t  = la_same(la('backsolve', R, b, n, TRUE, TRUE), backsolve(R, b, transpose = TRUE)),
    forwardsolve = la_same(la('backsolve', t(R), b, n, FALSE, FALSE), forwardsolve(t(R), b)),
    forward_t    = la_same(la('backsolve', t(R), b, n, FALSE, TRUE), forwardsolve(t(R), b, transpose = TRUE)) )
}

# eigen()'s values alone: the same bits where la_exact, else within `tol` n of
# the largest (what either is sure of: the small ones of a matrix of 1e-8 to
# 1e8 have no digits of their own). With vectors, and svd(): the values
# within `tol` of the largest; unit vectors, orthogonal, that rebuild the
# matrix to `tol`; the sign rule; and R's vectors up to sign where the
# values are apart.
la_check_eigen <- function (S, tol = 1e-13) {
  n  <- nrow(S)
  e  <- eigen(S, symmetric = TRUE)
  m  <- la('eigen', S)
  V  <- m$vectors
  top <- max(abs(e$values), 1e-300)
  gap <- pmin(c(Inf, -diff(e$values)), c(-diff(e$values), Inf)) / top
  a <- la('eigenvalues', S)
  b <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  c(values_only = if (la_exact) identical(a, b) else max(abs(a - b)) <= tol * n * top,
    values  = max(abs(m$values - e$values)) <= tol * n * top,
    ortho   = max(abs(crossprod(V) - diag(n))) <= tol * n,
    rebuild = max(abs(V %*% (m$values * t(V)) - S)) <= tol * n * top,
    signs   = identical(ord_flip(V), V),
    vectors = max(0, (1 - abs(colSums(V * e$vectors)))[gap > 1e-3]) <= 1e-12 )
}

la_check_svd <- function (X, tol = 1e-13) {
  s <- svd(X)
  m <- la('svd', X)
  k <- length(s$d)
  top <- max(s$d, 1e-300)
  gap <- pmin(c(Inf, -diff(s$d)), c(-diff(s$d), Inf)) / top
  big <- max(dim(X))
  own <- s$d > 1e-9 * top
  c(d = max(abs(m$d - s$d)) <= tol * big * top,
    u = max(abs(crossprod(m$u) - diag(k))) <= tol * big, v = max(abs(crossprod(m$v) - diag(k))) <= tol * big,
    rebuild = max(abs(m$u %*% (m$d * t(m$v)) - X)) <= tol * big * top,
    signs = identical(ord_flip(m$v), m$v),
    vectors = max(0, (1 - abs(colSums(m$v * s$v)))[own & gap > 1e-3]) <= 1e-12 )
}

# glm.fit(), with its warnings.
la_check_glm <- function (x, y, weights = NULL, offset = NULL, start = NULL, epsilon = 1e-8, maxit = 25L, gamma = FALSE) {
  w <- character(0)
  n <- length(y)
  fam <- if (gamma) Gamma(link = 'identity') else binomial()
  r <- tryCatch(withCallingHandlers(
    glm.fit(x, y, weights = if (is.null(weights)) rep(1, n) else weights,
      offset = if (is.null(offset)) rep(0, n) else offset, start = start, family = fam,
      control = list(epsilon = epsilon, maxit = maxit)),
    warning = function (cnd) { w <<- c(w, sub('^glm.fit: ', '', conditionMessage(cnd))); invokeRestart('muffleWarning') }),
    error = conditionMessage)
  m <- la('glm', x, as.double(y), weights, offset, start, epsilon, maxit, as.integer(gamma))
  if (is.character(r)) return (c(glm_error = m$status != 0L))
  w <- setdiff(w, c('NaNs produced', 'step size truncated due to divergence', 'step size truncated: out of bounds'))
  mw <- c(if (m$non_integer) 'non-integer #successes in a binomial glm!', if (!m$converged) 'algorithm did not converge',
          if (m$boundary) 'algorithm stopped at boundary value', if (m$fitted_01) 'fitted probabilities numerically 0 or 1 occurred')
  c(status = m$status == 0L, coef = la_same(m$coefficients, r$coefficients),
    fitted = la_same(m$fitted.values, r$fitted.values), eta = la_same(m$linear.predictors, r$linear.predictors),
    residuals = la_same(m$residuals, r$residuals), weights = la_same(m$weights, r$weights),
    deviance = abs(m$deviance - r$deviance) <= 1e-14 * max(1, r$deviance),   # A compensated sum, not R's.
    rank = m$rank == r$rank,
    iter = !la_exact || m$iter == r$iter, warnings = !la_exact || identical(as.character(mw), w) )
}

# uniroot() and optimize(): the same result from the same points.
la_check_uniroot <- function (f, lower, upper, tol, maxiter = 1000L) {
  at <- NULL
  g  <- function (x) { at <<- c(at, x); f(x) }
  r  <- suppressWarnings(uniroot(g, c(lower, upper), tol = tol, maxiter = maxiter))
  ra <- at[-c(1:2, length(at))]
  at <- NULL
  m  <- la('uniroot', g, lower, upper, f(lower), f(upper), tol, as.integer(maxiter))
  if (!la_exact) return (c(root = abs(m$root - r$root) <= 4 * max(tol, 1e-8)))
  c(root = identical(m$root, r$root), points = identical(at, if (length(ra)) ra),
    iter = r$iter == (if (m$iter < 0L) maxiter else m$iter), prec = identical(m$estim.prec, r$estim.prec))
}

la_check_optimize <- function (f, lower, upper, tol) {
  at <- NULL
  g  <- function (x) { at <<- c(at, x); f(x) }
  r  <- optimize(g, c(lower, upper), tol = tol)
  ra <- at[-length(at)]
  at <- NULL
  m  <- la('optimize', g, lower, upper, tol)
  if (!la_exact) return (c(minimum = abs(f(m) - r$objective) <= 4 * max(tol, 1e-8)))
  c(minimum = identical(m, r$minimum), points = identical(at, ra))
}

la_roots <- list(
  function (x) x^3 - 2 * x - 5,  function (x) x - 0.75 - sin(x) / 4,  function (x) tanh(5 * (x - 0.3)) + 0.2,
  function (x) sign(x - 0.7) * sqrt(abs(x - 0.7)),  function (x) if (x < 0.4) -1 else 2,
  function (x) (x - 0.5)^9,  function (x) x - 1e-9 )
la_minima <- list(
  function (x) (x - 1 / 3)^2,  function (x) abs(x - 0.2),  function (x) cos(3 * x),  function (x) x,
  function (x) -x,  function (x) (x - 0.1)^4,  function (x) round(x, 2)^2,  function (x) 1 )
