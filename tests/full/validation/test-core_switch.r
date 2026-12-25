# Sweeps for tests/full/build/test-core_switch.r.

source('../core_linalg.r')
source('../core_switch.r')
set.seed(20261225)

# Random designs, a third with dependent columns: feature_lm.c's fits are
# lm()'s.
bad <- la_sweep(3000L, function (i) {
  n <- sample(3:60, 1L)
  p <- sample(1:8, 1L)
  X <- matrix(stats::rnorm(n * p), n) * rep(10^stats::runif(p, -3, 3), each = n)
  if (i %% 2L) X[, 1L] <- 1
  if (i %% 3L == 0L && p > 2L) X[, sample(p, 1L)] <- X[, 1L] - 2 * X[, p]
  if (i %% 5L == 0L) X <- cbind(X, outer(sample(3L, n, TRUE), 1:3, `==`))
  Y <- matrix(stats::rnorm(2L * n, sample(c(0, 50), 1L)), n)
  Y[sample(n, n %/% 4L), 2L] <- NA
  check_feature_lm(X, Y)
})
if (la_exact) expect_identical(bad, 0L)

# svd() of designs without full rank, whose iteration must end (with a
# stricter test of orthogonal columns it didn't in 3 of 100,000), and whose
# rank by ancombc()'s cutoff is qr()'s.
set.seed(3)
failed <- wrong <- 0L
for (i in 1:20000) {
  n <- sample(8:80, 1L)
  g <- sample(3L, n, TRUE)
  X <- cbind(1, g == 2, g == 3, sample(2L, n, TRUE) == 2, stats::rnorm(n) * 10^stats::runif(1L, -2, 3)) + 0
  X <- cbind(X, switch(sample(3L, 1L), X[, 2L] + X[, 4L], 1 - X[, 2L], X[, 5L] * 3 + 1))
  s <- tryCatch(la_svd(X), error = function (e) NULL)
  if (is.null(s)) { failed <- failed + 1L; next }
  if (sum(s$d > 1e-15 * s$d[[1L]]) != la_rank(X)) wrong <- wrong + 1L
}
expect_identical(c(failed, wrong), c(0L, 0L))

# The generalized fold change: the mean difference of quantile()'s.
worst <- 0
for (i in 1:300) {
  n <- sample(4:60, 1L)
  y <- cbind(stats::rnorm(n), round(stats::rexp(n), 1L))
  s <- c(1L, 2L, sample(0:2, n - 2L, TRUE))
  p <- sort(stats::runif(sample(1:9, 1L)))
  want <- apply(y, 2L, function (v) mean(stats::quantile(v[s == 1L], p) - stats::quantile(v[s == 2L], p)))
  worst <- max(worst, abs(.Call(C_da_gfc, y, s, p, 1L) - want) / max(abs(y)))
}
expect_true(worst <= 1e-15, info = format(worst))
