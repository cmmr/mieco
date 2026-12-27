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
la_rank <- function (x, tol = 1e-7) .Call(C_core_linalg, 'rank', list(la_mat(x), tol))


# solve(a, b), with its errors: a matrix, or for a vector `b` a vector.
la_solve <- function (a, b) {
  res <- .Call(C_core_linalg, 'solve', list(la_num(a), la_mat(b), .Machine$double.eps))
  if (res$status == 1L) stop(sprintf('Lapack routine dgesv: system is exactly singular: U[%d,%d] = 0', res$at, res$at))
  if (res$status) stop(sprintf('system is computationally singular: reciprocal condition number = %g', res$rcond))
  if (is.matrix(b)) res$x else as.vector(res$x)
}
