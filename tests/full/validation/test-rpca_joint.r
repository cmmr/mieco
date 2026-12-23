# (Validation tier. The build tier's tests/full/build/test-rpca_joint.r has the rest.)

#test_that("rpca_joint", {

  max_cpus <- if (at_home()) 4L else 2L

  # Largest absolute difference relative to the largest value of `y`, after
  # matching each column's sign.
  rel <- function (x, y) {
    x <- unname(as.matrix(x)); y <- unname(as.matrix(y))
    attributes(x) <- list(dim = dim(x))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }
  rclr_na <- function (x) { l <- log(x); l[x == 0] <- NA; l - rowMeans(l, na.rm = TRUE) }



  # ====================================================================
  # gemelli 0.0.13 reference results (see data-raw/expected/rpca_joint.r):
  # two and three tables with partly shared samples, one table
  # (rpca_with_cv()), filters, and tables already transformed, each with
  # an explicit train/test split.
  # ====================================================================

  expected <- readRDS('../expected/rpca_joint.rds')

  for (fx in expected) {

    info <- fx$name
    tabs <- fx$tables
    norm <- 'rclr'
    if (fx$pre) { tabs <- lapply(tabs, rclr_na); norm <- 'none' }

    ord <- suppressWarnings(rpca_joint(
      tabs, n_axes = fx$k, max_iters = fx$iters, test_samples = fx$test, norm = norm,
      min_sample_count = fx$filters[1], min_feature_count = fx$filters[2],
      min_feature_frequency = fx$filters[3], distances = TRUE, cpus = 1 ))

    # The same samples and features.
    expect_identical(sort(rownames(ord)), sort(fx$samples), info = info)
    expect_identical(sort(rownames(attr(ord, 'loadings'))), sort(fx$features), info = info)
    expect_identical(sort(rownames(ord)[attr(ord, 'test')]), sort(intersect(fx$test, fx$samples)), info = info)

    # gemelli's units: singular values, sample loadings (u, and the test
    # samples' projection), feature loadings.
    n_tr <- sum(!attr(ord, 'test'))
    s    <- sqrt(attr(ord, 'eig') * (n_tr - 1))
    u    <- sweep(unclass(ord)[fx$samples, , drop = FALSE], 2, s, '/')
    v    <- attr(ord, 'loadings')[fx$features, , drop = FALSE]
    expect_equal(s, fx$eig, tolerance = 1e-10, info = info)
    expect_equal(attr(ord, 'prop'), fx$prop, tolerance = 1e-10, info = info)
    expect_true(rel(u, fx$u) < 1e-10, info = info)
    expect_true(rel(v, fx$v) < 1e-10, info = info)

    # The cross-validation table.
    cv <- attr(ord, 'cv_error')
    expect_equal(cv$mean, fx$cv[, 1], tolerance = 1e-10, info = info)
    expect_true(max(abs(cv$sd - fx$cv[, 2])) < 1e-10 * max(fx$cv[, 1]), info = info)

    # The distances.
    dm <- as.matrix(attr(ord, 'dm'))[fx$samples, fx$samples]
    expect_equal(dm[lower.tri(dm)], fx$dist, tolerance = 1e-10, info = info)

    # The initial factors (svds()'s order, smallest singular value first)
    # and S, with the training samples in gemelli's order.
    tb  <- suppressWarnings(rpca_joint_tables(
      tabs, 1L, norm, fx$filters[1], fx$filters[2], fx$filters[3], 'error', 1L ))
    res <- .Call(C_rpca_joint, tb$csr, tb$samples %in% fx$test, fx$k, fx$iters, 1e4, FALSE, TRUE, 1L)
    d   <- res$debug
    tr  <- tb$samples[!tb$samples %in% fx$test]
    u0  <- d$u0[match(fx$train, tr), , drop = FALSE]
    sg  <- sign(colSums(u0 * fx$u0))
    expect_true(max(abs(sweep(u0, 2, sg, '*') - fx$u0)) < 1e-10 * max(abs(fx$u0)), info = info)
    expect_true(max(abs(sweep(d$v0, 2, sg, '*') - fx$v0)) < 1e-10 * max(abs(fx$v0)), info = info)
    expect_true(max(abs(d$s0 * outer(sg, sg) - fx$s0)) < 1e-10 * max(abs(fx$s0)), info = info)
    expect_equal(d$sv0, fx$sv0, tolerance = 1e-10, info = info)
  }



  # ====================================================================
  # gemelli's own choice of test samples: rpca() of the first table along
  # its first axis.
  # ====================================================================

  fx  <- expected$two
  ord <- suppressWarnings(rpca_joint(fx$tables, n_axes = fx$k, n_test_samples = 5, cpus = 1))
  expect_identical(sort(rownames(ord)[attr(ord, 'test')]), sort(fx$auto_test))
  pc1 <- suppressWarnings(rpca(fx$tables$T1[rownames(ord), ], n_axes = fx$k, cpus = 1))[fx$auto_pc1_samples, 1]
  expect_equal(abs(cor(pc1, fx$auto_pc1)), 1, tolerance = 1e-12)



  # ====================================================================
  # Sweeps: ranks, iterations, the number of test samples, scaled samples,
  # tables in another order.
  # ====================================================================

  set.seed(2)
  joint_tables <- function (n, ps, depth = 3000, dropout = 0.25) {
    g <- rep_len(1:3, n)
    out <- lapply(seq_along(ps), function (t) {
      p  <- ps[[t]]
      mu <- matrix(rnorm(3 * p, 0, 1.5), 3) + rep(rnorm(p, 0, 1.5), each = 3)
      x  <- t(vapply(seq_len(n), function (i) {
        l <- mu[g[[i]], ] + rnorm(p, 0, 0.5)
        v <- rpois(p, depth * exp(rnorm(1, 0, 0.5)) * exp(l) / sum(exp(l)))
        pmax(v * (runif(p) >= dropout), c(1, 1, rep(0, p - 2)))
      }, numeric(p)))
      dimnames(x) <- list(paste0('S', seq_len(n)), paste0(letters[t], seq_len(p)))
      x
    })
    stats::setNames(out, letters[seq_along(ps)])
  }

  tabs <- joint_tables(40, c(30, 20, 12))
  for (k in 1:5) for (it in c(1L, 3L, 12L)) for (nt in c(0L, 1L, 6L)) {
    info <- sprintf('k = %d, iters = %d, n_test = %d', k, it, nt)
    o <- rpca_joint(tabs, n_axes = k, max_iters = it, n_test_samples = nt, cpus = 1)
    expect_true(all(is.finite(unclass(o))), info = info)
    expect_identical(sum(attr(o, 'test')), nt, info = info)
    expect_identical(nrow(attr(o, 'cv_error')), it, info = info)
    expect_identical(all(is.finite(attr(o, 'cv_error')$mean)), nt > 0L, info = info)
    expect_equal(sum(attr(o, 'prop')), 1, tolerance = 1e-12, info = info)
  }

  # Scaled samples, and proportions: the same model.
  ref <- rpca_joint(tabs, n_test_samples = 6, distances = TRUE, cpus = 1)
  sc  <- lapply(tabs, function (x) x * 10^seq(-200, 200, length.out = nrow(x)))
  o   <- rpca_joint(sc, n_test_samples = 6, distances = TRUE, cpus = 1)
  expect_true(rel(o, ref) < 1e-9)
  expect_true(rel(attr(o, 'loadings'), attr(ref, 'loadings')) < 1e-9)
  expect_equal(attr(o, 'cv_error'), attr(ref, 'cv_error'), tolerance = 1e-9)

  # The tables in another order: the same samples and features, the
  # loadings in the new order; up to rounding, the same model.
  o <- rpca_joint(tabs[c(2, 3, 1)], test_samples = attr(ref, 'test'), distances = TRUE, cpus = 1)
  ld <- attr(o, 'loadings')[rownames(attr(ref, 'loadings')), ]
  expect_identical(levels(attr(attr(o, 'loadings'), 'table')), c('b', 'c', 'a'))
  expect_true(rel(o, ref) < 1e-9)
  expect_true(rel(ld, attr(ref, 'loadings')) < 1e-9)
  expect_equal(attr(o, 'cv_error'), attr(ref, 'cv_error'), tolerance = 1e-9)



  # ====================================================================
  # Threads: identical results for any `cpus`.
  # ====================================================================

  big <- joint_tables(160, c(300, 260), depth = 50000, dropout = 0.1)
  b1  <- rpca_joint(big, n_test_samples = 12, distances = TRUE, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(rpca_joint(big, n_test_samples = 12, distances = TRUE, cpus = cpus), b1, info = cpus)

  big3 <- joint_tables(400, c(200, 150, 100), depth = 20000, dropout = 0.2)
  b3   <- rpca_joint(big3, n_axes = 5, max_iters = 8, n_test_samples = 20, distances = TRUE, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(rpca_joint(big3, n_axes = 5, max_iters = 8, n_test_samples = 20, distances = TRUE, cpus = cpus), b3, info = cpus)

#})
