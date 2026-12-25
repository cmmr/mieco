# The core's linear algebra, model fits and searches (src/core/linalg.h)
# against R's own functions: every edge case, and a small grid.
# tests/full/validation/test-core_linalg.r has the dense sweeps;
# core_linalg.r has the comparisons, and what is asked of them where.

source('../core_linalg.r')

ok <- function (v, info = '') expect_true(all(v), info = paste(info, paste(names(v)[!v], collapse = ', ')))

# Where R's BLAS is not the reference one (GitHub's R runs on OpenBLAS and
# on Accelerate), a design that lacks rank has in `qr`, `qraux` and Q, past
# its rank, what rounding left, which is each library's own: there its rank,
# its pivots and its residuals are held to R's, and no more. And R before 4.3
# words chol()'s error otherwise.
ok_rank <- function (v, info = '') {
  if (!la_exact) v <- v[names(v) %in% c('rank', 'pivot', 'rank_only', 'resid')]
  ok(v, info)
}
ok_chol <- function (v, info = '') {
  if (getRversion() < '4.3.0') v <- v[names(v) != 'chol_error']
  ok(v, info)
}

set.seed(20261225)
rn <- function (n, p) matrix(stats::rnorm(n * p), n, p)
y  <- function (n) rn(n, 2)


# qr() and lm.fit(): shapes, then designs with zero, repeated, dependent and
# nearly dependent columns, whose places and rank are R's.
for (d in list(c(1, 1), c(1, 3), c(3, 1), c(2, 2), c(5, 5), c(4, 7), c(12, 3), c(40, 8)))
  ok(la_check_qr(rn(d[[1]], d[[2]]), y(d[[1]])), paste(d, collapse = ' x '))
g <- rep(1:4, each = 5)
G <- outer(g, 1:4, '==') + 0
x <- stats::rnorm(20)
designs <- list(
  over      = cbind(1, G),
  factors   = cbind(1, G[, -1], rep(0:1, 10), G[, 2] + G[, 3], x),
  repeated  = cbind(x, 1, x, x),
  zero      = cbind(0, x, 0, 1),
  all_zero  = matrix(0, 6, 3),
  constant  = matrix(2, 6, 3),
  integer   = matrix(1:12, 4),
  scales    = cbind(1e-9, x * 1e9, x + 1, x^2 * 1e-5),
  near      = cbind(1, x, x + 1e-9 * stats::rnorm(20)),
  not_near  = cbind(1, x, x + 1e-5 * stats::rnorm(20)) )
for (k in names(designs)) {
  X <- designs[[k]] + 0
  if (k == 'scales' && !la_exact) next
  ok_rank(la_check_qr(X, y(nrow(X))), k)
}
# The tolerance: 0 moves no column.
ok_rank(la_check_qr(designs$over + 0, y(20), tol = 0.5), 'tol 0.5')
if (la_exact) ok(la_check_qr(designs$over + 0, y(20), tol = 0), 'tol 0')
expect_identical(la('qr', designs$zero, 0)$pivot, 1:4)
expect_identical(la('qr', designs$zero, 1e-7)$pivot, c(2L, 4L, 1L, 3L))
expect_identical(la('qr', matrix(0, 5, 0), 1e-7)$rank, 0L)
expect_error(la('qr', matrix(c(1, NA, 2, 3), 2), 1e-7), 'NA/NaN/Inf')
expect_error(la('rank', matrix(c(1, Inf, 2, 3), 2), 1e-7), 'NA/NaN/Inf')
# At rank 0 qr.fitted() returns y itself; the core, as lm.fit(), 0.
expect_identical(la('qr_y', la('qr', designs$all_zero, 1e-7), matrix(1:6 + 0), 4L), matrix(0, 6, 1))


# Products, triangular systems, chol(), chol2inv() and solve(). At 65 and 130
# columns LAPACK works in blocks.
for (n in c(1:4, 9, 65, 130)) {
  X <- rn(n, n) + diag(2 * sqrt(n), n)
  b <- y(n)
  B <- rn(3, 2)
  ok(c(
    matmul     = la_same(la('matmul', X, b, 0L), X %*% b),
    crossprod  = la_same(la('matmul', X, b, 1L), crossprod(X, b)),
    itself     = la_same(la('matmul', X, X, 1L), crossprod(X)),
    tcrossprod = la_same(la('matmul', b, B, 2L), tcrossprod(b, B)) ), n)
  ok(la_check_solve(X, b), n)
  ok(la_check_chol(crossprod(X) / n, b), n)
}
hilbert <- function (n) 1 / outer(seq_len(n) - 1, seq_len(n), `+`)
if (la_exact) {
  ok(la_check_solve(hilbert(7), y(7)), 'Hilbert 7')
  for (s in c(1e-290, 1e-150, 1e150, 1e290)) ok(la_check_solve(rn(5, 5) * s, y(5)), s)
}
ok(la_check_solve(hilbert(14), y(14)), 'Hilbert 14')
ok(la_check_solve(cbind(c(1, 2), c(2, 4)), y(2)), 'singular')
ok(la_check_solve(matrix(0, 3, 3), y(3)), 'zero')
ok_chol(la_check_chol(diag(c(1, 2, -1, 3)), y(4)), 'not positive definite')
ok_chol(la_check_chol(matrix(0, 1, 1), y(1)), 'zero')
expect_error(la('backsolve', diag(c(1, 0, 2)), y(3), 3L, TRUE, FALSE), 'diagonal element 2')
expect_error(la('chol2inv', diag(c(1, 2, 0)), 3L), 'diagonal element 3')


# eigen() and svd(): the eigenvalues alone are R's bits; with vectors, the
# contract is accuracy and a sign rule.
sym <- function (n) { a <- rn(n, n); (a + t(a)) / 2 }
for (n in c(1:5, 20, 32, 33, 61, 80)) ok(la_check_eigen(sym(n)), n)
ok(la_check_eigen(diag(3)), 'identity')
ok(la_check_eigen(matrix(1, 6, 6)), 'rank 1')
ok(la_check_eigen(matrix(0, 4, 4)), 'zero')
ok(la_check_eigen(diag(c(1e-200, 3e-200, 2e-200))), 'tiny')
ok(la_check_eigen(sym(5) * 1e200), 'huge')
expect_error(la('eigenvalues', matrix(NaN, 2, 2)), 'NA/NaN/Inf')

for (d in list(c(1, 1), c(1, 5), c(5, 1), c(4, 4), c(30, 6), c(6, 30), c(25, 24)))
  ok(la_check_svd(rn(d[[1]], d[[2]])), paste(d, collapse = ' x '))
ok(la_check_svd(designs$over + 0), 'rank 4 of 5')
ok(la_check_svd(t(designs$repeated)), 'rank 2 of 4')
ok(la_check_svd(matrix(0, 4, 2)), 'zero')
ok(la_check_svd(rn(5, 3) * 1e-200), 'tiny')


# sum(), in the 80 bits of an x86 long double.
v <- c(1, 1e-17, 3e-18, -1, 1e16, 0.1, -1e16, 1e-300)
if (la_exact) for (i in 1:200) {
  z <- sample(c(v, stats::rnorm(50) * 10^stats::runif(50, -18, 18)))
  if (!identical(la('sum', z), sum(z))) { expect_true(FALSE, info = paste('sum', i)); break }
}
expect_identical(la('sum', c(1, Inf)), Inf)
expect_identical(la('sum', c(1, Inf, -Inf)), NaN)
expect_identical(la('sum', numeric(0)), 0)


# glm.fit(): the logistic model.
n <- 40
x <- cbind(1, stats::rnorm(n), rep(0:1, n / 2))
b <- stats::rbinom(n, 1, 0.4)
o <- stats::rnorm(n) / 2
w <- rep(c(0, 1, 2, 3), n / 4)
ok(la_check_glm(x, b), 'plain')
ok(la_check_glm(x[, 1, drop = FALSE], b, offset = o), 'offset')
ok(la_check_glm(x, b, weights = w), 'weights, some 0')
ok(la_check_glm(x, (b * 2 + 1) / 4, weights = rep(4, n)), 'proportions')
ok(la_check_glm(x, (b * 2 + 1) / 4), 'not whole counts')
ok(la_check_glm(x, b, start = c(0.1, 0, -0.2)), 'start')
ok(la_check_glm(cbind(x, x[, 2] - 2), b), 'aliased')
ok(la_check_glm(x, b, maxit = 2L), 'maxit')
# (All ones have no finite fit: where each step ends is the BLAS's.)
if (la_exact) ok(la_check_glm(x, rep(1, n)), 'all 1')
if (la_exact) ok(la_check_glm(cbind(x, b), b), 'separated')
expect_identical(la('glm', x, as.double(b), NULL, NULL, c(NaN, 0, 0), 1e-8, 25L, 0L)$status, 10L)
expect_identical(la('glm', x, as.double(b), rep(0, n), NULL, NULL, 1e-8, 25L, 0L)$status, 11L)

# Gamma with the identity link: a step out of range is halved.
z <- 10^seq(-3, 1.5, length.out = 25)
u <- (0.05 + 2 * z) * rep(c(0.6, 1.9, 0.9, 1.3, 0.2), 5)
ok(la_check_glm(cbind(1, z), u, start = c(0.05, 2), gamma = TRUE), 'Gamma')
expect_identical(la('glm', cbind(1, z), u, NULL, NULL, c(-1, 0), 1e-8, 25L, 1L)$status, 10L)


# uniroot() and optimize(): the same points, one by one.
for (k in seq_along(la_roots)) for (tol in c(1e-3, 1e-8, 1e-15))
  ok(la_check_uniroot(la_roots[[k]], -2.3, 3.1, tol), paste('root', k, tol))
if (la_exact) ok(la_check_uniroot(la_roots[[1]], 2, 3, 1e-14, 4L), 'maxiter')
expect_identical(la('uniroot', function (x) x, 0, 2, 0, 2, 1e-8, 100L), list(root = 0, iter = 0L, estim.prec = 0))
for (k in seq_along(la_minima)) for (tol in c(1e-3, 1e-8, 1e-13))
  ok(la_check_optimize(la_minima[[k]], -2.3, 3.1, tol), paste('minimum', k, tol))
