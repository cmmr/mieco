# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

#------------------------------------------------------------------------------
# The core's linear algebra, model fits and searches (src/core/linalg.h), with
# the results of R's functions of the same names, bit for bit where R runs on
# the reference BLAS, but the same on every platform and in every binding
# (plans/core_linalg.md). Internal. Matrices of numbers, without missing or
# infinite values: an error, as in R's.
#------------------------------------------------------------------------------

la_num <- function (x) {
  if (storage.mode(x) != 'double') storage.mode(x) <- 'double'
  x
}
la_mat <- function (x) la_num(if (is.matrix(x)) x else as.matrix(x))


# qr(x, tol): the same list, less its dimnames. la_rank(): its `rank` alone.
la_qr   <- function (x, tol = 1e-7) .Call(C_core_linalg, 'qr',   list(la_mat(x), tol))
la_rank <- function (x, tol = 1e-7) .Call(C_core_linalg, 'rank', list(la_mat(x), tol))


# Of la_qr()'s list: qr.R(q) (columns in q$pivot's order), the first `k` columns of qr.Q(q), the inverse of the
# leading k x k block of qr.R(q) (backsolve(R, diag(k))), chol2inv() of the
# same block, and qr.coef(q, y).
la_qr_r    <- function (q) .Call(C_core_linalg, 'qr_r', list(q, min(dim(q$qr)), ncol(q$qr)))
la_qr_q    <- function (q, k = q$rank) .Call(C_core_linalg, 'qr_q', list(q, as.integer(k)))
la_qr_rinv <- function (q, k = q$rank) {
  k <- as.integer(k)
  .Call(C_core_linalg, 'backsolve', list(q$qr, diag(1, k, k), k, TRUE, FALSE))
}
la_qr_xtxi <- function (q, k = q$rank) .Call(C_core_linalg, 'chol2inv', list(q$qr, as.integer(k)))
la_qr_coef <- function (q, y) drop(.Call(C_core_linalg, 'qr_y', list(q, la_mat(y), 0L)))


# lm.fit(x, y): coefficients, residuals, effects, rank, fitted.values, qr.
la_lm_fit <- function (x, y, tol = 1e-7)
  .Call(C_core_linalg, 'lm_fit', list(la_mat(x), as.double(y), tol))


# glm.fit(x, y, offset =, family = binomial()): its components, and `warnings`,
# the text of those that glm.fit() would raise, in its order.
la_logistic_fit <- function (x, y, offset = NULL) {
  fit <- .Call(C_core_linalg, 'glm', list(
    la_mat(x), as.double(y), NULL, if (!is.null(offset)) as.double(offset), NULL, 1e-8, 25L, 0L))
  if (fit$status) stop('glm.fit: no fit (status ', fit$status, ')') # nocov
  fit$converged <- fit$converged == 1L
  fit$warnings  <- c(
    if (fit$non_integer) 'non-integer #successes in a binomial glm!',
    if (!fit$converged)  'algorithm did not converge',
    if (fit$boundary)    'algorithm stopped at boundary value', # nocov
    if (fit$fitted_01)   'fitted probabilities numerically 0 or 1 occurred' )
  fit
}


# solve(a), chol(a), and eigen(a, symmetric = TRUE, only.values = TRUE)$values.
la_inverse <- function (a) {
  n   <- nrow(a)
  res <- .Call(C_core_linalg, 'solve', list(la_num(a), diag(1, n, n), .Machine$double.eps))
  if (res$status == 1L) stop(sprintf('Lapack routine dgesv: system is exactly singular: U[%d,%d] = 0', res$at, res$at))
  if (res$status) stop(sprintf('system is computationally singular: reciprocal condition number = %g', res$rcond))
  res$x
}
la_chol        <- function (a) .Call(C_core_linalg, 'chol',        list(la_num(a)))
la_eigenvalues <- function (a) .Call(C_core_linalg, 'eigenvalues', list(la_num(a)))


# uniroot(f, c(lower, upper), tol = tol)$root, for an f with a zero there.
la_uniroot <- function (f, lower, upper, tol)
  .Call(C_core_linalg, 'uniroot', list(f, lower, upper, f(lower), f(upper), tol, 1000L))$root
