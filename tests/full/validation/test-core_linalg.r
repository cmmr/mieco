# The core's linear algebra, model fits and searches (src/core/linalg.h)
# against R's own functions: dense sweeps over random and awkward inputs. The
# edge cases are in tests/full/build/test-core_linalg.r.
#
# Everything here asks for the same bits (la_exact: R on the reference BLAS
# on x86-64), but for eigen() with vectors and svd(): 1e-13 n of the largest
# value.

source('../core_linalg.r')

set.seed(20261226)
rn <- function (n, p) matrix(stats::rnorm(n * p), n, p)

if (la_exact) {

  # Designs of 1 to 60 rows and 1 to 14 columns: dependent and nearly
  # dependent columns (down to and across the tolerance), zeros, factors,
  # columns of very different sizes; five tolerances.
  design <- function () {
    n <- sample(60, 1)
    p <- sample(14, 1)
    X <- switch(sample(6, 1),
      rn(n, p),
      matrix(stats::rbinom(n * p, 1, 0.5), n) + 0,
      rn(n, p) * rep(10^stats::runif(p, -6, 6), each = n),
      rn(n, p) * 10^stats::runif(1, -140, 140),
      { X <- rn(n, p); X[, sample(p, 1)] <- 0; X },
      cbind(1, outer(sample(p, n, TRUE), seq_len(p), '==') + 0)[, seq_len(p), drop = FALSE] )
    if (p > 2) for (j in 2:p) if (stats::runif(1) < 0.25) {
      s <- X[, seq_len(j - 1), drop = FALSE] %*% stats::rnorm(j - 1)
      X[, j] <- s * (1 + sample(c(0, 10^stats::runif(1, -9, -5)), 1) * stats::rnorm(n))
    }
    X
  }
  expect_identical(info = 'qr', target = 0L, current = la_sweep(20000, function (i) {
    X <- design()
    la_check_qr(X, rn(nrow(X), 2), sample(c(1e-7, 1e-7, 1e-7, 1e-11, 1e-4, 0), 1))
  }))
  expect_identical(info = 'large qr', target = 0L, current = la_sweep(40, function (i) {
    n <- sample(c(200, 700), 1)
    p <- sample(c(30, 150, 250), 1)
    la_check_qr(rn(n, p), rn(n, 2))
  }))

  # Columns whose length after one reflection is `r` of what it was, tried at
  # tolerances just below and above r: the downdated norm, and the rule for
  # computing it anew, decide.
  expect_identical(info = 'the tolerance', target = 0L, current = la_sweep(20000, function (i) {
    n <- sample(3:12, 1)
    x <- stats::rnorm(n)
    z <- x * sample(c(-3, 1), 1) + 10^stats::runif(1, -8, 0) * stats::rnorm(n)
    X <- cbind(x, z, stats::rnorm(n))
    r <- sqrt(sum(stats::lm.fit(X[, 1, drop = FALSE], z)$residuals^2) / sum(z^2))
    v <- vapply(c(-1e-2, -1e-6, -1e-12, -2e-16, 0, 2e-16, 1e-12, 1e-6, 1e-2),
      function (e) identical(la('rank', X, r * (1 + e)), qr(X, tol = r * (1 + e))$rank), TRUE)
    c(rank = all(v))
  }))

  # Square systems, well and badly conditioned, singular, of any size.
  expect_identical(info = 'solve', target = 0L, current = la_sweep(4000, function (i) {
    n <- if (i %% 100) sample(14, 1) else sample(c(64, 65, 128, 129, 200), 1)
    X <- switch(1 + i %% 6, rn(n, n), matrix(sample(-2:2, n * n, TRUE), n) + 0, rn(n, n) * rep(10^stats::runif(n, -9, 9), each = n),
      { X <- rn(n, n); if (n > 2) X[, n] <- X[, 1] + X[, 2] * (1 + 10^stats::runif(1, -17, -12)); X },
      1 / outer(seq_len(n) - 1, seq_len(n), `+`), rn(n, n) * 10^stats::runif(1, -280, 280) )
    la_check_solve(X, rn(n, 2))
  }))
  expect_identical(info = 'chol', target = 0L, current = la_sweep(4000, function (i) {
    n <- if (i %% 100) sample(14, 1) else sample(c(64, 65, 128, 129, 200), 1)
    S <- crossprod(rn(n + 2, n)) * 10^stats::runif(1, -8, 8)
    if (i %% 5 == 0) S <- S - diag(stats::runif(1) * mean(diag(S)), n)
    la_check_chol(S, rn(n, 2))
  }))

  expect_identical(info = 'sum', target = 0L, current = la_sweep(50000, function (i) {
    x <- stats::rnorm(sample(300, 1)) * 10^stats::runif(1, -3, 3)
    if (i %% 3 == 0) x <- c(x, -x * (1 + 1e-15))
    if (i %% 5 == 0) x <- c(x, 2^sample(60, 3))
    if (i %% 7 == 0) x <- x * 10^stats::runif(length(x), -15, 15)
    c(sum = identical(la('sum', x), sum(x)))
  }))

  # Logistic models, near and past separation, and with every option.
  expect_identical(info = 'glm', target = 0L, current = la_sweep(20000, function (i) {
    n <- sample(3:80, 1)
    p <- sample(min(7, n), 1)
    x <- cbind(1, rn(n, p - 1))
    if (i %% 4 == 0 && p > 2) x[, p] <- x[, 2] * 2 - 1
    if (i %% 9 == 0 && p > 1) x[, p] <- x[, p] * 1e6
    if (i %% 10 == 0 && p > 1) x[, p] <- 1 + 10^stats::runif(1, -13, -6) * x[, p]
    b <- stats::rnorm(p) * sample(c(0.03, 0.3, 1, 5), 1)
    y <- if (i %% 6 == 0) stats::runif(n) else stats::rbinom(n, 1, stats::plogis(drop(x %*% b)))
    la_check_glm(
      x, y,
      weights = switch(1 + i %% 5, sample(0:5, n, TRUE) + 0, stats::runif(n) * 3, NULL),
      offset  = if (i %% 3 == 0) stats::rnorm(n),
      start   = if (i %% 8 == 0) stats::rnorm(p) / 10,
      epsilon = if (i %% 13 == 0) 1e-12 else 1e-8,
      maxit   = if (i %% 11 == 0) 3L else 25L )
  }))
  expect_identical(info = 'Gamma glm', target = 0L, current = la_sweep(5000, function (i) {
    n <- sample(4:40, 1)
    a <- 10^stats::runif(1, -3, 1)
    x <- 10^stats::runif(n, -4, 2)
    y <- (a + x) * stats::rgamma(n, sample(c(0.5, 2, 10), 1))
    suppressWarnings(la_check_glm(
      cbind(1, x), y, start = switch(1 + i %% 3, c(a, 1), c(mean(y), 0), NULL),
      weights = if (i %% 4 == 0) stats::runif(n) * 2, gamma = TRUE ))
  }))

  # Searches from random intervals, at tolerances to 1e-16.
  expect_identical(info = 'uniroot', target = 0L, current = la_sweep(7000, function (i) la_check_uniroot(
    la_roots[[1 + i %% length(la_roots)]], stats::runif(1, -3, -0.1), stats::runif(1, 2.2, 4),
    10^stats::runif(1, -16, -1), if (i %% 9 == 0) 5L else 1000L )))
  expect_identical(info = 'optimize', target = 0L, current = la_sweep(8000, function (i) {
    a <- stats::runif(1, -3, 0.2)
    la_check_optimize(la_minima[[1 + i %% length(la_minima)]], a, a + 10^stats::runif(1, -6, 2), 10^stats::runif(1, -14, -1))
  }))
}


# eigen() and svd(): random, of low rank, with equal and with widely spread
# values.
expect_identical(info = 'eigen', target = 0L, current = la_sweep(1500, function (i) {
  n <- if (i %% 50) sample(25, 1) else sample(c(33, 60, 61, 120, 250), 1)
  a <- rn(n, n)
  la_check_eigen(switch(1 + i %% 4, (a + t(a)) / 2, crossprod(a[seq_len(1 + n %/% 3), , drop = FALSE]),
    { q <- qr.Q(qr(a)); s <- q %*% (sample(3, n, TRUE) * t(q)); (s + t(s)) / 2 },
    { s <- a * outer(10^stats::runif(n, -4, 4), rep(1, n)); crossprod(s) } ))
}))
expect_identical(info = 'svd', target = 0L, current = la_sweep(1500, function (i) {
  n <- if (i %% 50) sample(30, 1) else sample(c(60, 150), 1)
  p <- if (i %% 50) sample(30, 1) else sample(c(60, 150), 1)
  X <- rn(n, p)
  if (i %% 3 == 0) { k <- 1 + min(n, p) %/% 3; X <- rn(n, k) %*% rn(k, p) }
  if (i %% 3 == 1) X <- X * rep(10^stats::runif(p, -4, 4), each = n)
  la_check_svd(X)
}))
