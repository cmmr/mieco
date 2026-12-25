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


# Of la_qr()'s list: qr.R(q) (columns in q$pivot's order), the first `k`
# columns of qr.Q(q); of the leading k x k block of qr.R(q), backsolve(R, b),
# its inverse, and chol2inv(); and qr.coef(q, y).
la_qr_r    <- function (q) .Call(C_core_linalg, 'qr_r', list(q, min(dim(q$qr)), ncol(q$qr)))
la_qr_q    <- function (q, k = q$rank) .Call(C_core_linalg, 'qr_q', list(q, as.integer(k)))
la_qr_back <- function (q, b, k = q$rank)
  .Call(C_core_linalg, 'backsolve', list(q$qr, la_mat(b), as.integer(k), TRUE, FALSE))
la_qr_rinv <- function (q, k = q$rank) la_qr_back(q, diag(1, k, k), k)
la_qr_xtxi <- function (q, k = q$rank) .Call(C_core_linalg, 'chol2inv', list(q$qr, as.integer(k)))
la_qr_coef <- function (q, y) drop(.Call(C_core_linalg, 'qr_y', list(q, la_mat(y), 0L)))


# a %*% b, crossprod(a, b) and tcrossprod(a, b), in the core's order of sums,
# whatever BLAS R has. A vector is one column.
la_matmul     <- function (a, b)     .Call(C_core_linalg, 'matmul', list(la_mat(a), la_mat(b), 0L))
la_crossprod  <- function (a, b = a) .Call(C_core_linalg, 'matmul', list(la_mat(a), la_mat(b), 1L))
la_tcrossprod <- function (a, b = a) .Call(C_core_linalg, 'matmul', list(la_mat(a), la_mat(b), 2L))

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


# solve(a, b), with its errors: a matrix, or for a vector `b` a vector.
la_solve <- function (a, b) {
  res <- .Call(C_core_linalg, 'solve', list(la_num(a), la_mat(b), .Machine$double.eps))
  if (res$status == 1L) stop(sprintf('Lapack routine dgesv: system is exactly singular: U[%d,%d] = 0', res$at, res$at))
  if (res$status) stop(sprintf('system is computationally singular: reciprocal condition number = %g', res$rcond))
  if (is.matrix(b)) res$x else as.vector(res$x)
}
la_inverse <- function (a) la_solve(a, diag(1, nrow(a), nrow(a)))
la_chol    <- function (a) .Call(C_core_linalg, 'chol', list(la_num(a)))


# eigen(a, symmetric = TRUE), its values alone, and svd(x): list(d, u, v).
# The vectors have the sign that ord_flip() gives them (svd()'s, by v).
la_eigenvalues <- function (a) .Call(C_core_linalg, 'eigenvalues', list(la_num(a)))
la_eigen       <- function (a) .Call(C_core_linalg, 'eigen', list(la_num(a)))
la_svd         <- function (x) .Call(C_core_linalg, 'svd',   list(la_mat(x)))


# uniroot(f, c(lower, upper), tol = tol)$root, for an f with a zero there;
# optimize(f, c(lower, upper), maximum = maximum, tol = tol)'s place.
la_uniroot <- function (f, lower, upper, tol, f_lower = f(lower), f_upper = f(upper))
  .Call(C_core_linalg, 'uniroot', list(f, lower, upper, f_lower, f_upper, tol, 1000L))$root
la_optimize <- function (f, lower, upper, tol, maximum = FALSE)
  .Call(C_core_linalg, 'optimize', list(if (maximum) function (x) -f(x) else f, lower, upper, tol))
