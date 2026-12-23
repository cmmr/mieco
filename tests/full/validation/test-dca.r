# (Validation tier. The build tier's tests/full/build/test-dca.r has the rest.)

#test_that("dca", {

  # Inputs and vegan::decorana()'s results, written by data-raw/expected/dca.r.
  ref   <- readRDS(file.path('..', 'expected', 'dca.rds'))
  plain <- function (x) unclass(x)[, , drop = FALSE]
  gap   <- function (a, b) max(abs(unname(a) - unname(b)))


  #--------------------------------------------------
  # The method written out in R, with a dense matrix for each step, to
  # check the solver and the rescaling apart from decorana(), which stops
  # at 6 to 9 digits.
  #--------------------------------------------------

  # The matrix that detrends sample scores against an axis `a`.
  detrend_matrix <- function (a, r, k) {
    n   <- length(a)
    s   <- pmin(floor((a - min(a)) / diff(range(a)) * k + 1e-9) + 1, k)
    W   <- matrix(0, k + 4, n)
    W[cbind(s + 2, seq_len(n))] <- r
    sum3 <- function (M) rbind(0, M[-nrow(M), ]) + M + rbind(M[-1, ], 0)
    A   <- sum3(W)
    d   <- rowSums(A)
    A   <- A / ifelse(d > 0, d, 1)
    diag(n) - (sum3(A) / 3)[s + 2, ]
  }

  smooth_ref <- function (z) {
    k <- length(z)
    passes <- 0
    while (passes < 3) {
      full <- all(z[-(1:2)] > 0)
      z    <- (c(z[1], z[-k]) + 2 * z + c(z[-1], z[k])) / 4
      if (full) passes <- passes + 1
    }
    z
  }

  dispersion_ref <- function (x, u, k) {
    r <- rowSums(x)
    y <- drop(x %*% u) / r
    s <- pmin(floor((y - min(y)) / diff(range(y)) * k + 1e-9) + 1, k)
    v <- rowSums(x * outer(y, u, '-') ^ 2) / r
    v[rowSums(x > 0) == 1] <- 0
    q <- pmax(1 - rowSums((x / r) ^ 2), 1.0001659393310547e-4)
    s <- factor(s, seq_len(k))
    smooth_ref(as.vector(tapply(v, s, sum, default = 0))) /
      smooth_ref(as.vector(tapply(q, s, sum, default = 0)))
  }

  rescale_ref <- function (x, u, cycles) {
    r      <- rowSums(x)
    score  <- function (u) drop(x %*% u) / r
    linear <- function (u) (u - min(score(u))) / sqrt(mean(dispersion_ref(x, u, 20)))
    u <- linear(u)
    for (i in seq_len(cycles)) {
      len  <- max(score(u))
      k    <- min(45, max(10, floor(5 * len + 1e-9) + 1))
      step <- len / k / sqrt(dispersion_ref(x, u, k) + 0.2 / len)
      at   <- u / (len / k)
      s    <- pmin(pmax(floor(at), 0), k - 1)
      u    <- linear(c(0, cumsum(step))[s + 1] + (at - s) * step[s + 1])
    }
    u
  }


  # Every case matches decorana() as closely as it converges, and its own
  # equations to rounding. ====

  for (cs in ref$cases) {

    lbl <- cs$name
    x   <- cs$counts
    a   <- utils::modifyList(list(n_segments = 26, n_rescales = 4, downweight = FALSE), cs$args)
    ord <- do.call(dca, c(list(x, n_axes = 4, cpus = 1), cs$args))
    ld  <- attr(ord, 'loadings')

    expect_false(cs$warn, info = lbl)
    expect_identical(dimnames(ord), dimnames(cs$sites), info = lbl)
    expect_identical(dimnames(ld), dimnames(cs$species), info = lbl)
    expect_true(gap(plain(ord), cs$sites) < 2e-5, info = lbl)
    expect_true(gap(ld, cs$species) < 4e-5, info = lbl)
    expect_true(gap(attr(ord, 'eig') / cs$decorana, 1) < 1e-9, info = lbl)
    expect_true(gap(attr(ord, 'dispersion') / cs$evals, 1) < 2e-6, info = lbl)
    expect_true(gap(attr(ord, 'axis_lengths'), cs$lengths) < 1e-5, info = lbl)
    # Without rescaling, decorana() leaves the axis at the weighted mean.
    if (a$n_rescales > 0) expect_true(gap(attr(ord, 'origin'), cs$origin) < 1e-5, info = lbl)

    if (a$downweight) {
      expect_equal(attr(ord, 'downweights'), cs$v, check.attributes = FALSE, tolerance = 1e-8, info = lbl)
      x <- sweep(x, 2, attr(ord, 'downweights'), '*')
    }

    # Each axis is an eigenvector of the detrended averaging, with the
    # largest eigenvalue; and rescaled by the rules above.
    r <- rowSums(x)
    f <- colSums(x)
    y <- plain(ord)
    for (j in 1:4) {
      D <- diag(nrow(x)) - outer(rep(1, nrow(x)), r / sum(r))
      if (j > 1)
        for (i in c(seq_len(j - 1), rev(seq_len(j - 2))))
          D <- detrend_matrix(y[, i], r, a$n_segments) %*% D
      e  <- eigen((x / r) %*% (t(x) / f) %*% D)
      re <- abs(Im(e$values)) < 1e-10
      expect_equal(max(Re(e$values[re])), attr(ord, 'eig')[[j]], tolerance = 1e-9, info = lbl)

      v  <- Re(e$vectors[, which.max(ifelse(re, Re(e$values), -Inf))])
      u  <- drop((t(x) / f) %*% (D %*% v))
      u  <- u - sum(f * u) / sum(f)
      u  <- u * sign(u[which.max(abs(u))])
      u  <- if (a$n_rescales > 0) rescale_ref(x, u, a$n_rescales) else
        u / sqrt(sum(x * outer(drop(x %*% u) / r, u, '-') ^ 2) / sum(x))
      u  <- u - sum(f * u) / sum(f)
      expect_true(gap(u, ld[, j]) < 1e-8, info = paste(lbl, j))
    }
  }


  # Whatever the table, the axes keep their promises. ====

  set.seed(20261223)
  for (i in 1:60) {
    n <- sample(5:80, 1)
    p <- sample(5:80, 1)
    x <- matrix(rnbinom(n * p, size = 0.7, mu = sample(c(0.3, 2, 20), 1)), n, p) *
         (runif(n * p) < sample(c(0.2, 0.6, 1), 1))
    if (i %% 3 == 0) x <- sign(x)
    x <- x[rowSums(x) > 0, colSums(x) > 0, drop = FALSE]
    if (is.null(dim(x)) || nrow(x) < 3 || ncol(x) < 3) next
    ord <- suppressWarnings(dca(x, n_axes = 5, downweight = i %% 2 == 0, cpus = 1))
    ld  <- attr(ord, 'loadings')
    if (i %% 2 == 0) x <- sweep(x, 2, attr(ord, 'downweights'), '*')
    expect_true(all(is.finite(ord)) && all(is.finite(ld)), info = i)
    expect_true(all(attr(ord, 'eig') > 0 & attr(ord, 'eig') < 1 + 1e-9), info = i)
    expect_true(ncol(ord) <= min(dim(x)) - 1L, info = i)
    expect_equal(plain(ord), (x / rowSums(x)) %*% ld, check.attributes = FALSE, tolerance = 1e-8, info = i)
  }


  # The order of the samples makes no difference (Oksanen & Minchin 1997),
  # nor do the units. ====

  x <- ref$cases[[6]]$counts
  a <- dca(x, n_axes = 4, cpus = 1)
  for (i in 1:10) {
    o <- sample(nrow(x))
    q <- sample(ncol(x))
    b <- dca(x[o, q] * 10 ^ (i - 5), n_axes = 4, cpus = 1)
    expect_true(gap(plain(b)[rownames(a), ], plain(a)) < 1e-8, info = i)
  }


  # A gradient of known length: species with normal responses of SD 1, evenly
  # spread and sampled. The axis is as long as the gradient, but for its
  # ends. ====

  for (len in c(3, 5, 8, 12)) {
    g <- seq(0, len, length.out = 60)
    x <- round(1e4 * exp(-outer(g, seq(-4, len + 4, by = 0.1), '-') ^ 2 / 2))
    x <- x[, colSums(x) > 0]
    o <- dca(x, n_axes = 1, cpus = 1)
    expect_true(abs(attr(o, 'axis_lengths')[[1]] / len - 1) < 0.1, info = len)
    expect_true(abs(cor(o[, 1], g)) > 0.999, info = len)
  }


  # Any number of cpus, with enough non-zero values (over 2 million) for the
  # products to run in threads. ====

  set.seed(5)
  g <- runif(1500, 0, 4)
  s <- runif(1600, -1, 5)
  x <- matrix(1 + rpois(1500 * 1600, 5 * exp(-outer(g, s, '-') ^ 2 / 2)), 1500)
  o <- dca(x, cpus = 1)
  expect_identical(dca(x, cpus = 2), o)
  expect_identical(dca(x, cpus = 4), o)

#})
