# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/linalg.r, for the tests alone: README.md, here.

# qr(x, tol): the same list, less its dimnames. la_rank(): its `rank` alone.
la_qr   <- function (x, tol = 1e-7) .Call(C_core_linalg, 'qr',   list(la_mat(x), tol))

la_rank <- function (x, tol = 1e-7) .Call(C_core_linalg, 'rank', list(la_mat(x), tol))

la_qr_q    <- function (q, k = q$rank) .Call(C_core_linalg, 'qr_q', list(q, as.integer(k)))

la_qr_xtxi <- function (q, k = q$rank) .Call(C_core_linalg, 'chol2inv', list(q$qr, as.integer(k)))

la_qr_coef <- function (q, y) drop(.Call(C_core_linalg, 'qr_y', list(q, la_mat(y), 0L)))

# a %*% b, crossprod(a, b) and tcrossprod(a, b), in the core's order of sums,
# whatever BLAS R has. A vector is one column.
la_matmul     <- function (a, b)     .Call(C_core_linalg, 'matmul', list(la_mat(a), la_mat(b), 0L))

la_crossprod  <- function (a, b = a) .Call(C_core_linalg, 'matmul', list(la_mat(a), la_mat(b), 1L))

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

la_chol    <- function (a) .Call(C_core_linalg, 'chol', list(la_num(a)))

la_svd         <- function (x) .Call(C_core_linalg, 'svd',   list(la_mat(x)))

la_optimize <- function (f, lower, upper, tol, maximum = FALSE)
  .Call(C_core_linalg, 'optimize', list(if (maximum) function (x) -f(x) else f, lower, upper, tol))
