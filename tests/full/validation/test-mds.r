# (Validation tier. The build tier's tests/full/build/test-mds.r has the rest.)

#test_that("mds", {


  # Reproducible test data.
  set.seed(1)
  rand_counts <- function (n, p = 40) {
    m <- matrix(rpois(n * p, 3) * rbinom(n * p, 1, 0.4), n, p)
    m[, 1] <- m[, 1] + 1
    dimnames(m) <- list(paste0('S', seq_len(n)), paste0('OTU', seq_len(p)))
    m
  }

  d_bray <- bray(rand_counts(60))
  d_jacc <- jaccard(rand_counts(50, 8))  # Many tied distances.

  # The Guttman transform, in plain R.
  guttman_r <- function (x, d) {
    x <- matrix(unclass(x), nrow(x))
    n <- nrow(x); dx <- as.double(dist(x))
    R <- matrix(0, n, n); R[lower.tri(R)] <- ifelse(dx > 0, as.double(d) / dx, 0); R <- R + t(R)
    B <- -R; diag(B) <- rowSums(R)
    B %*% x / n
  }

  # Metric SMACOF in plain R, written from scikit-learn's description: the
  # per-iteration raw stress, and the final configuration.
  smacof_r <- function (d, init, max_iters = 300L, tol = 1e-6) {
    dv <- as.double(d)
    x  <- init; trace <- numeric(0); old <- NA
    for (it in seq_len(max_iters)) {
      x  <- guttman_r(x, d)
      dx <- as.double(dist(x))
      st <- sum((dx - dv)^2)
      trace <- c(trace, st)
      if (it > 1 && (old - st) / sum(dx^2) <= tol) break
      old <- st
    }
    list(x = x, trace = trace)
  }



  # Identical across runs and thread counts (and, in test-nmds.r, ====
  # sessions).

  for (args in list(list(dm = d_bray), list(dm = d_jacc, n_axes = 3))) {
    x <- do.call(mds, c(args, cpus = 1))
    expect_identical(do.call(mds, c(args, cpus = 1)), x)
    for (cpus in c(2, 3, 4, 100))
      expect_identical(do.call(mds, c(args, cpus = cpus)), x)
  }

#})
