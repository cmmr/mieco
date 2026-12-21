# (Validation tier. The build tier's tests/full/build/test-nmds.r has the rest.)

#test_that("nmds", {

  many <- 4L  # threads for direct .Call()s

  # Reproducible test data.
  set.seed(1)
  rand_counts <- function (n, p = 40) {
    m <- matrix(rpois(n * p, 3) * rbinom(n * p, 1, 0.4), n, p)
    m[, 1] <- m[, 1] + 1
    dimnames(m) <- list(paste0('S', seq_len(n)), paste0('OTU', seq_len(p)))
    m
  }

  # Points near a plane, with noise: a clear NMDS solution.
  plane <- function (n) {
    pts <- cbind(runif(n), runif(n) * 0.6, rnorm(n, sd = 0.02))
    rownames(pts) <- paste0('P', seq_len(n))
    dist(pts)
  }

  d_bray <- bray(rand_counts(60))
  d_jacc <- jaccard(rand_counts(50, 8))  # Many tied distances.
  d_big  <- bray(rand_counts(150))       # Sorted in several buckets.


  # The power of 2 that nmds() reads dm at.
  dscale_of <- function (d) 2^-ceiling(log2(max(d)))

  # The C engine, from given starting configurations (n x k x m array).
  engine <- function (
      d, init = NULL, k = dim(init)[2], n_starts = 0L, max_iters = 300L, tol = 1e-6,
      ties = 'secondary', cpus = 1L, seed = 0L, mem = 1024L, relax = 0L,
      metric = 0L, check = 2^26, parmin = 2^18, dscale = 1 ) {
    .Call(
      C_nmds, as.double(d), attr(d, 'Size'), as.integer(k), init,
      as.integer(c(n_starts, seed, max_iters, cpus, 1L, ties == 'primary', mem,
                   relax, metric, check, parmin)),
      c(tol, dscale) )
  }

  # nmds()'s PCoA start, as an n x k x 1 array in the units of dm * dscale.
  pcoa_init <- function (d, k) {
    n <- attr(d, 'Size')
    array(.Call(C_pcoa, as.double(d), n, as.integer(k), 1L)$points * dscale_of(d), c(n, k, 1))
  }

  # Weighted pool-adjacent-violators, in plain R.
  pava_r <- function (y, w = rep(1, length(y))) {
    v <- y; ww <- w; len <- rep(1L, length(y)); top <- 0L
    for (i in seq_along(y)) {
      top <- top + 1L; v[top] <- y[i]; ww[top] <- w[i]; len[top] <- 1L
      while (top > 1L && v[top - 1L] >= v[top]) {
        sw <- ww[top - 1L] + ww[top]
        v[top - 1L]   <- (ww[top - 1L] * v[top - 1L] + ww[top] * v[top]) / sw
        ww[top - 1L]  <- sw
        len[top - 1L] <- len[top - 1L] + len[top]
        top <- top - 1L
      }
    }
    rep(v[seq_len(top)], len[seq_len(top)])
  }

  # Isotonic regression of distances `dx` on dissimilarities `dv` (both in
  # dist order), with zero dissimilarities fixed at 0.
  iso_r <- function (dv, dx, ties) {
    dhat <- numeric(length(dv))
    idx  <- which(dv != 0)
    if (ties == 'secondary') {
      o   <- idx[order(dv[idx])]
      g   <- cumsum(c(TRUE, diff(dv[o]) != 0))
      fit <- pava_r(as.double(tapply(dx[o], g, mean)), tabulate(g))
      dhat[o] <- fit[g]
    } else {
      o <- idx[order(dv[idx], dx[idx])]
      dhat[o] <- pava_r(dx[o])
    }
    dhat
  }

  # The Guttman transform of x for disparities dhat (dist order).
  guttman_r <- function (x, dhat) {
    n <- nrow(x)
    dx <- as.double(dist(x))
    R <- matrix(0, n, n); R[lower.tri(R)] <- ifelse(dx > 0, dhat / dx, 0); R <- R + t(R)
    B <- -R; diag(B) <- rowSums(R)
    B %*% x / n
  }

  # Non-metric SMACOF in plain R, written from scikit-learn's description:
  # the per-iteration raw stress, and the final configuration.
  smacof_r <- function (d, init, max_iters = 300L, tol = 1e-6, ties = 'secondary') {
    dv <- as.double(d); N <- length(dv)
    x  <- init; trace <- numeric(0); old <- NA
    for (it in seq_len(max_iters)) {
      dx   <- as.double(dist(x))
      dhat <- if (it == 1) dv else iso_r(dv, dx, ties)
      dhat <- dhat * sqrt(N / sum(dhat^2))
      x    <- guttman_r(x, dhat)
      dx   <- as.double(dist(x))
      st   <- sum((dx - dhat)^2)
      trace <- c(trace, st)
      if (it > 1 && (old - st) / sum(dx^2) <= tol) break
      old <- st
    }
    list(x = x, trace = trace)
  }

  # How far x is from a fixed point of the Guttman transform (with
  # disparities fitted to x): the distance between the two
  # configurations, each centered and scaled to unit size.
  unit <- function (x) { x <- scale(x, scale = FALSE); x / sqrt(sum(x^2)) }
  stationarity <- function (d, x, ties) {
    x <- matrix(unclass(x), nrow(x))
    sqrt(sum((unit(x) - unit(guttman_r(x, iso_r(as.double(d), as.double(dist(x)), ties))))^2))
  }


  # Stored results from scikit-learn. ====


  # The primary approach to ties matches plain R.
  init <- array(runif(50 * 2), c(50, 2, 1))


  # Tied dissimilarities and zeros are recognized. ====


  # Values within 1e-15 of the largest of a group's first value are tied,
  # as in scikit-learn, even when chains of such values cross the
  # boundaries of the parallel tie scan.
  set.seed(3)



  # The returned configuration is a fixed point of the Guttman ====
  # transform, and its stress is the one plain steps reach from the same
  # start, for k = 1, 2, 3.

  for (k in 1:3) for (ties in c('primary', 'secondary')) {
    ord <- nmds(d_bray, n_axes = k, ties = ties, n_starts = 0, tol = 1e-12, max_iters = 1e5, cpus = 1)
    expect_true(attr(ord, 'converged'))
    expect_true(stationarity(d_bray, ord, ties) < 1e-5, info = paste(k, ties))
    res <- engine(d_bray, pcoa_init(d_bray, k), ties = ties, tol = 1e-12,
                  max_iters = 100000L, dscale = dscale_of(d_bray))
    expect_equal(attr(ord, 'stress'), res$stress, tolerance = 1e-6, info = paste(k, ties))
  }



  # Identical across runs, thread counts and sessions. ====

  for (args in list(
      list(dm = d_bray),                                  # several starts at once
      list(dm = d_jacc, ties = 'secondary', n_axes = 3) )) {
    x <- do.call(nmds, c(args, cpus = 1))
    expect_identical(do.call(nmds, c(args, cpus = 1)), x)
    for (cpus in c(2, 3, 4, 100))
      expect_identical(do.call(nmds, c(args, cpus = cpus)), x)
  }

  # Several starts at once, or one at a time when memory is short, with
  # threads within a start (passes in waves between interrupt checks,
  # parallel re-sorting of tie groups): the same results.
  init <- pcoa_init(d_big, 2)
  for (ties in c('primary', 'secondary')) {
    r1 <- engine(d_big, init, n_starts = 3L, max_iters = 25L, ties = ties, relax = 1L)
    for (cpus in unique(c(2L, many))) for (mem in c(1L, 1024L)) for (check in c(2^26, 1000))
      expect_identical(
        engine(d_big, init, n_starts = 3L, max_iters = 25L, ties = ties, relax = 1L,
               cpus = cpus, mem = mem, check = check, parmin = 1000),
        r1 )
  }

#})
