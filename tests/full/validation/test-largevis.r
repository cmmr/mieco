# (Validation tier. The build tier's tests/full/build/test-largevis.r has the rest.)

#test_that("largevis", {

  # Reference results from uwot::lvish(), from data-raw/expected/largevis.r.
  ref   <- readRDS('../expected/largevis.rds')
  n     <- attr(ref$d, 'Size')
  db    <- bray(ref$counts)
  quiet <- function (expr) suppressMessages(expr)
  plain <- function (x) unname(unclass(no_mieco(x))[, , drop = FALSE])

  weights <- function (d, perplexity, n_neighbors, scale = tsne_scale(d), cpus = 1L)
    .Call(C_tsne_p, as.double(d), attr(d, 'Size'), perplexity, as.integer(n_neighbors - 1), NA, scale, cpus)

  # The per-sample seeds that uwot's batch mode draws from R's RNG after
  # set.seed(seed): two per sample per epoch.
  batch_seeds <- function (seed, n, n_epochs) {
    set.seed(seed)
    floor(runif(2 * n * n_epochs) * 4294967295)
  }

  # As in data-raw/expected/largevis.r.
  fingerprint <- function (x) {
    x <- as.double(x)
    c(length(x), sum(x), sum(x * x), sum(x * cos(seq_along(x))))
  }
  nn_preservation <- function (d, x, m = 15) {
    dm <- as.matrix(d)
    de <- as.matrix(dist(x))
    mean(sapply(seq_len(nrow(dm)), function (i)
      length(intersect(order(dm[, i])[2:(m + 1)], order(de[, i])[2:(m + 1)])) / m ))
  }
  trustworthiness <- function (d, x, m = 15) {
    dm <- as.matrix(d)
    de <- as.matrix(dist(x))
    n  <- nrow(dm)
    s  <- sum(sapply(seq_len(n), function (i) {
      rk <- integer(n)
      rk[order(dm[, i])] <- 0:(n - 1)
      nn <- order(de[, i])[2:(m + 1)]
      sum(pmax(rk[nn] - m, 0))
    }))
    1 - 2 * s / (n * m * (2 * n - 3 * m - 1))
  }


  #--------------------------------------------------
  # Weights: lvish()'s P (which adds up to n) to
  # rounding, whatever power of 2 scales the distances.
  #--------------------------------------------------
  P <- weights(ref$d, 10, 30)
  for (scale in c(1, 0.125, 2^20)) {
    p <- weights(ref$d, 10, 30, scale)
    expect_identical(p$ptr, ref$weights$p)
    expect_identical(p$col, ref$weights$i)
    expect_true(max(abs(p$val * n / ref$weights$x - 1)) < 1e-12, info = scale)
  }
  for (g in ref$graphs) {
    p    <- weights(db, g$perplexity, g$n_neighbors)
    info <- paste(g$perplexity, g$n_neighbors)
    # Whole numbers: their count, sum and sum of squares exactly. The last of
    # the four is of cos(), whose last bit is the maths library's own: 1e-6,
    # where the least change of an order or a value makes about 1.
    same_ints <- function (x, y) expect_true(identical(x[1:3], y[1:3]) && abs(x[[4]] - y[[4]]) < 1e-6, info = info)
    same_ints(fingerprint(p$ptr), g$p)
    same_ints(fingerprint(p$col), g$i)
    expect_equal(fingerprint(p$val * 300), g$x, tolerance = 1e-12, info = info)
    expect_identical(weights(db, g$perplexity, g$n_neighbors, cpus = 4L), p, info = info)
  }

  # lvish()'s default number of epochs, from the original program's 1e9
  # sampled pairs, is in the same units as largevis()'s from 1e4 per sample.
  for (perp in c(10, 20)) {
    w <- weights(ref$d, perp, 3 * perp)$val
    expect_equal(round(1e9 * max(w) / sum(w)), ref$default_epochs[[paste0('perp', perp)]])
    x <- quiet(largevis(ref$d, perplexity = perp))
    expect_identical(attr(x, 'n_epochs'), as.integer(round(1e4 * n * max(w) / sum(w))))
  }


  #--------------------------------------------------
  # Layouts, from the same start and seeds: uwot's.
  # mieco's arithmetic is the same on every 64-bit
  # platform; the reference was made on x86-64 Linux.
  #--------------------------------------------------
  if (.Machine$sizeof.pointer == 8) {
    for (ep in c(5L, 200L)) {
      seeds <- batch_seeds(ref$sgd$seed, n, ep)
      opt   <- c(7, 1, 5, 0.5, 0.9, 1e-7)
      x     <- .Call(C_largevis_sgd, P, ref$sgd$init, ep, opt, seeds, 1L)
      expect_equal(scale(x, scale = FALSE), ref$sgd[[paste0('epochs', ep)]], tolerance = 1e-5,
                   check.attributes = FALSE, info = ep)
      expect_identical(.Call(C_largevis_sgd, P, ref$sgd$init, ep, opt, seeds, 4L), x, info = ep)
    }

    a <- ref$sgd3$args
    x <- .Call(
      C_largevis_sgd, weights(ref$d, a$perplexity, a$n_neighbors), ref$sgd3$init, as.integer(a$n_epochs),
      c(a$repulsion_strength, a$learning_rate, a$negative_sample_rate, 0.5, 0.9, 1e-7),
      batch_seeds(ref$sgd3$seed, n, a$n_epochs), 1L )
    expect_equal(scale(x, scale = FALSE), ref$sgd3$embedding, tolerance = 1e-5, check.attributes = FALSE)
  }


  #--------------------------------------------------
  # Quality: near neighbours kept as well as by uwot's
  # default optimizer, one edge at a time, in 5000
  # epochs; from either start. (Over 12 seeds, both range
  # over 0.64 to 0.68 of the clusters' neighbours.)
  #--------------------------------------------------
  for (nm in c('clusters', 'bray')) {
    d <- if (nm == 'bray') db else ref$d
    q <- ref$quality[nm, ]
    for (init in c('pcoa', 'random')) {
      x <- quiet(largevis(d, init = init))
      expect_equal(attr(x, 'perplexity'), q[['perplexity']])
      expect_true(nn_preservation(d, x) > q[['preservation']] - 0.05, info = paste(nm, init))
      expect_true(trustworthiness(d, x) > q[['trustworthiness']] - 0.01, info = paste(nm, init))
    }
  }


  #--------------------------------------------------
  # The same for any number of threads.
  #--------------------------------------------------
  set.seed(2)
  d7 <- dist(matrix(rnorm(700 * 4), 700))
  x1 <- quiet(largevis(d7, n_epochs = 100, cpus = 1))
  for (cpus in c(2, 4))
    expect_identical(quiet(largevis(d7, n_epochs = 100, cpus = cpus)), x1, info = cpus)
  expect_identical(quiet(largevis(db, init = 'random', n_axes = 3, cpus = 4)),
                   quiet(largevis(db, init = 'random', n_axes = 3, cpus = 1)))

#})
