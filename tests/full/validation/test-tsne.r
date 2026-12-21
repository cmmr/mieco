# (Validation tier. The build tier's tests/full/build/test-tsne.r has the rest.)

#test_that("tsne", {


  # Helpers. ====

  rows <- function (v, n) matrix(v, nrow = n, byrow = TRUE)
  rel  <- function (x, y) max(abs(x - y)) / max(abs(y))

  # Joint probabilities P: dense (K = 0) or K nearest neighbors (CSR).
  tsne_p <- function (d, n, perp, K = 0L, f32 = FALSE, scale = 1, cpus = 1L)
    .Call(C_tsne_p, as.double(d), as.integer(n), perp, as.integer(K), f32, scale, cpus)

  # C_tsne_run() from layout Y: `m` iterations (`exag_iter` of them with
  # exaggeration 12), uncentered. With m = 0, the KL divergence and
  # gradient at Y (exact for dense P, Barnes-Hut with `theta` for sparse).
  # `start`: 0 = Y as given, 1 = Y scaled as the PCoA start, 2 = random.
  tsne_run <- function (P, Y, m = 0L, theta = 0.5, exag_iter = 250L,
                        no_progress = 300L, lr = NULL, start = 0L, seed = 0L,
                        cpus = 1L, dims = dim(Y)) {
    if (is.null(lr)) lr <- max(dims[[1]] / 12 / 4, 50)
    iopt <- as.integer(c(dims, m, exag_iter, cpus, 50L, no_progress, 0L, start, seed))
    .Call(C_tsne_run, P, Y, iopt, c(theta, 12, lr, 1e-7, 0.5, 0.8))
  }

  # Exact gradient and KL divergence in plain R, from a full P matrix.
  ref_grad <- function (P, Y) {
    W <- 1 / (1 + as.matrix(dist(Y))^2)
    diag(W) <- 0
    Q <- W / sum(W)
    M <- (P - Q) * W
    G <- 4 * (rowSums(M) * Y - M %*% Y)
    pe <- P[row(P) != col(P)]
    q  <- pmax(Q[row(Q) != col(Q)], .Machine$double.eps)
    list(kl = sum(pe * log(pmax(pe, .Machine$double.eps) / q)), grad = unname(G))
  }

  # Full matrix from a packed lower triangle, or from CSR.
  full_dense <- function (p, n) { m <- matrix(0, n, n); m[lower.tri(m)] <- p; m + t(m) }
  full_csr   <- function (s, n) {
    m <- matrix(0, n, n)
    m[cbind(rep(seq_len(n), diff(s$ptr)), s$col + 1L)] <- s$val
    m
  }

  # Trustworthiness with m neighbors, as sklearn.manifold.trustworthiness().
  trust <- function (d, y, m = 5) {
    D <- as.matrix(d); diag(D) <- Inf
    E <- as.matrix(dist(y)); diag(E) <- Inf
    n <- nrow(D)
    rk <- t(apply(D, 1, function (v) rank(v, ties.method = 'first')))
    t  <- 0
    for (i in seq_len(n)) {
      r <- rk[i, order(E[i, ])[seq_len(m)]] - m
      t <- t + sum(r[r > 0])
    }
    1 - t * 2 / (n * m * (2 * n - 3 * m - 1))
  }

  # Leave-one-out 5-nearest-neighbor label accuracy on the plot.
  knn_acc <- function (y, labels, m = 5) {
    E <- as.matrix(dist(y)); diag(E) <- Inf
    mean(vapply(seq_along(labels), function (i) {
      tb <- table(labels[order(E[i, ])[seq_len(m)]])
      as.numeric(names(tb)[which.max(tb)]) == labels[[i]]
    }, logical(1)))
  }

  dist_of <- function (v) {
    n <- (1 + sqrt(1 + 8 * length(v))) / 2
    structure(v, Size = as.integer(n), Diag = FALSE, Upper = FALSE, class = 'dist')
  }

  # Threads for direct .Call()s.
  many <- 4L


  set.seed(1)
  m60 <- matrix(rpois(60 * 25, 4), 60, 25, dimnames = list(paste0('S', 1:60), NULL))
  m60[1:20, 1:8] <- m60[1:20, 1:8] + 10
  d60 <- bray(m60)



  # Against scikit-learn 1.9.1 and Rtsne: stored results. ====


  # Frozen reference values, from data-raw/expected/tsne.r: a list of
  # numeric vectors per dataset.
  ref      <- readRDS('../expected/tsne.rds')
  fx_blobs <- ref$blobs
  fx_bray  <- ref$bray


  # Objective and gradient match scikit-learn's _kl_divergence(_bh).

  # With the same affinities, the exact KL divergence and gradient agree to
  # the fixtures' 12 digits. scikit-learn's Barnes-Hut runs in single
  # precision, so agrees to about 1e-7 (relative; KL to ~1e-6 absolute).

  for (fx in list(fx_blobs, fx_bray)) {

    d <- fx$dist
    n <- (1 + sqrt(1 + 8 * length(d))) / 2
    K <- min(n - 1, floor(3 * fx$perp_nn + 1))
    P <- tsne_p(d, n, fx$perp, 0L, TRUE)
    S <- tsne_p(d, n, fx$perp_nn, K, TRUE)

    for (k in 1:3) {

      Y <- rows(fx[[paste0('Y', k)]], n)

      g <- tsne_run(P, Y)
      expect_equal(g$kl, fx[[paste0('exact', k, '_kl')]], tolerance = 1e-10)
      expect_true(rel(g$grad, rows(fx[[paste0('exact', k, '_grad')]], n)) < 1e-10)

      b <- tsne_run(S, Y, theta = 0.5)
      expect_true(abs(b$kl - fx[[paste0('bh', k, '_kl')]]) < 1e-5)
      expect_true(rel(b$grad, rows(fx[[paste0('bh', k, '_grad')]], n)) < 1e-6)
    }

    Y <- rows(fx$Y2, n)
    for (theta in c(0, 0.2, 0.8)) {
      b   <- tsne_run(S, Y, theta = theta)
      ref <- rows(fx[[sprintf('bh2_t%g_grad', theta)]], n)
      expect_true(rel(b$grad, ref) < 1e-6)
    }
  }


  # Final quality is as good as scikit-learn's and Rtsne's.

  # Same affinities (perplexity `qperp`), exact gradients. The fixtures
  # hold scikit-learn's KL divergence, trustworthiness (5 neighbors), and
  # 5-NN label accuracy for seeds 0-9 with a random start, and for the
  # PCoA start; and the same for Rtsne(theta = 0), seeds 0-9. Each run
  # ends in one of many local minima, and which one is chaotic (the last
  # bits of the arithmetic decide it), so medians over 10 random starts
  # are compared; and a single PCoA start is checked to be within the
  # range of scikit-learn's random starts, with a margin.

  check_quality <- function (fx, d) {

    q <- vapply(0:9, function (s) {
      o <- tsne(d, perplexity = fx$qperp, init = 'random', seed = s, cpus = 1)
      c(attr(o, 'kl_divergence'), trust(d, o), knn_acc(o, fx$labels))
    }, numeric(3))
    med <- apply(q, 1, stats::median)

    expect_true(med[[1]] <= 1.05 * min(stats::median(fx$q_random_kl), stats::median(fx$rtsne$kl)))
    expect_true(med[[2]] >= max(stats::median(fx$q_random_trust), stats::median(fx$rtsne$trust)) - 0.005)
    expect_true(min(q[3, ]) >= min(fx$q_random_knn, fx$rtsne$knn))

    o <- tsne(d, perplexity = fx$qperp, cpus = 1)
    expect_true(attr(o, 'kl_divergence') <= 1.1 * max(fx$q_random_kl, fx$q_pcoa_kl))
    expect_true(trust(d, o) >= min(fx$q_random_trust, fx$q_pcoa_trust) - 0.005)
    expect_true(knn_acc(o, fx$labels) >= min(fx$q_random_knn, fx$q_pcoa_knn))
  }

  check_quality(fx_blobs, dist_of(fx_blobs$dist))
  check_quality(fx_bray,  bray(rows(fx_bray$counts, fx_bray$counts_dim[[1]])))



  # Affinities and gradients: identities within the package. ====

  set.seed(3)
  n  <- 150
  X  <- matrix(rnorm(n * 4), n) + matrix(rep(c(0, 6), each = n / 2 * 4), n, byrow = FALSE)
  dv <- as.vector(dist(X))
  P  <- tsne_p(dv, n, 10)
  S  <- tsne_p(dv, n, 10, 31L)

  # The exact gradient and KL divergence, as in plain R, for k = 1 to 5
  # (k > 3 runs the generic code), over several row blocks.
  for (k in 1:5) {
    Y <- matrix(rnorm(n * k), n)
    g <- tsne_run(P, Y)
    r <- ref_grad(full_dense(P, n), Y)
    expect_equal(g$kl, r$kl, tolerance = 1e-12)
    expect_true(rel(g$grad, r$grad) < 1e-12)
  }

  # Barnes-Hut converges to the exact gradient as theta -> 0: with
  # theta = 0 no cell is summarized, so it is exact (with the same sparse
  # P). The error grows with theta.
  Pf <- full_csr(S, n)
  Pd <- Pf[lower.tri(Pf)]
  for (k in 1:3) {
    Y   <- matrix(rnorm(n * k) * 5, n)
    ex  <- tsne_run(Pd, Y)
    r   <- ref_grad(Pf, Y)
    expect_true(rel(ex$grad, r$grad) < 1e-12)
    err <- vapply(c(0, 0.1, 0.3, 0.6, 1), function (theta)
      rel(tsne_run(S, Y, theta = theta)$grad, ex$grad), 0)
    expect_true(err[[1]] < 1e-12)
    expect_true(all(diff(err) > 0))
    expect_true(err[[4]] < 0.05)
    expect_equal(tsne_run(S, Y, theta = 0)$kl, ex$kl, tolerance = 1e-12)
  }

  # Barnes-Hut trees with identical points, and with points too close
  # together for the tree to separate them (they interact pairwise).
  S  <- tsne_p(as.vector(d60), 60L, 5, 16L)
  Pf <- full_csr(S, 60)
  Pd <- Pf[lower.tri(Pf)]
  for (k in 1:3) {
    Y <- matrix(rnorm(60 * k), 60)
    Y[2:6, ] <- Y[rep(1, 5), ]                       # Identical.
    Y[7, ]   <- Y[8, ] + 2^-60 * (1 + abs(Y[8, ]))   # Too close.
    Y[9, ]   <- 1e70                                 # Far out.
    b <- tsne_run(S, Y, theta = 0.5)
    e <- tsne_run(Pd, Y)
    expect_true(all(is.finite(b$grad)))
    expect_true(rel(tsne_run(S, Y, theta = 0)$grad, e$grad) < 1e-10)
    expect_true(rel(b$grad, e$grad) < 0.05)
  }

  # Random starts: normal, with mean 0 and sd 1e-4, from the seed; filled
  # column by column.
  P200 <- tsne_p(as.vector(dist(matrix(rnorm(200 * 3), 200))), 200L, 30)


  # Return value. ====

  set.seed(2)
  d501 <- dist(matrix(rnorm(501 * 3), 501))



  # Bit-identical for any number of threads, every path. ====

  # 200 samples are enough for every parallel step to use threads. The
  # attributes (KL divergence, iterations) are compared too.

  set.seed(4)
  n  <- 200
  db <- dist(matrix(rnorm(n * 5), n) + rep(c(0, 5, 10, 15), length.out = n))

  for (k in 1:3) {
    for (g in c('exact', 'barnes_hut')) {
      cps <- if (k == 2) c(2L, 3L, 4L, 1500L) else many
      x1  <- tsne(db, n_axes = k, gradient = g, max_iters = 30, cpus = 1)
      for (cp in cps)
        expect_identical(tsne(db, n_axes = k, gradient = g, max_iters = 30, cpus = cp), x1)
    }
  }

  # The whole schedule (both phases), with threads.
  for (g in c('exact', 'barnes_hut')) {
    x1 <- tsne(db, gradient = g, max_iters = 260, cpus = 1)
    expect_identical(tsne(db, gradient = g, max_iters = 260, cpus = many), x1)
    expect_identical(tsne(db, gradient = g, max_iters = 260, cpus = 1), x1)
  }

  # R's random number generator is neither used nor changed.
  set.seed(5); r1 <- runif(1)
  set.seed(5); x <- tsne(d60, init = 'random', max_iters = 30, cpus = 1); r2 <- runif(1)
  set.seed(6); x6 <- tsne(d60, init = 'random', max_iters = 30, cpus = 1)


  # Small and degenerate inputs. ====


  # 2, 3, and 4 samples: perplexity 1, `n_axes` as given, finite results.
  for (n in 2:4) {
    d <- dist(matrix(c(0, 1, 3, 7)[seq_len(n)], n))
    for (g in c('exact', 'barnes_hut')) for (k in 1:3) {
      o <- tsne(d, n_axes = k, gradient = g, cpus = 1)
      expect_true(all(is.finite(o)))
      expect_identical(attr(o, 'perplexity'), 1)
      expect_identical(dim(o), c(n, k))
    }
  }
  expect_true(all(is.finite(tsne(dist(matrix(rnorm(40), 20)) * 1e100, cpus = 1))))

  # Rows that scikit-learn's search can't calibrate in its 100 steps from a
  # precision of 1: three groups whose distances are about 1e-20 of the
  # largest (set by two outliers). The fallback search still separates them.
  set.seed(7)
  lab <- rep(1:3, each = 12)
  Xg  <- rbind(matrix(rnorm(36 * 2), 36) * 1e-20 + lab * 1e-19, c(1, 0), c(0, 1))
  o   <- tsne(dist(Xg), perplexity = 5, cpus = 1)
  expect_identical(knn_acc(unclass(o)[1:36, ], lab), 1)
  for (K in c(0L, 15L)) {
    P <- tsne_p(as.vector(dist(Xg)), 38L, 5, K)
    expect_true(all(is.finite(if (K) P$val else P)))
  }



  # Invalid input. ====

  expect_error(tsne(d60, n_axes = 0),        '`n_axes` must be a whole number of at least 1')
  expect_error(tsne(d60, n_axes = 1.5),      '`n_axes` must be a whole number')
  expect_error(tsne(d60, n_axes = NA),       '`n_axes` must be a whole number')
  expect_error(tsne(d60, n_axes = 'a'),      '`n_axes` must be a whole number')
  expect_error(tsne(d60, n_axes = 1:2),      '`n_axes` must be a whole number')
  expect_error(tsne(d60, perplexity = 0.5), '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, perplexity = -1),  '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, perplexity = NA),  '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, perplexity = Inf), '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, perplexity = c(5, 6)), '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, perplexity = '5'), '`perplexity` must be a number of at least 1')
  expect_error(tsne(d60, theta = -0.1), '`theta` must be a number from 0 to 1')
  expect_error(tsne(d60, theta = 1.1),  '`theta` must be a number from 0 to 1')
  expect_error(tsne(d60, theta = NaN),  '`theta` must be a number from 0 to 1')
  expect_error(tsne(d60, max_iters = 0),   '`max_iters` must be a whole number of at least 1')
  expect_error(tsne(d60, max_iters = 2.5), '`max_iters` must be a whole number of at least 1')
  expect_error(tsne(d60, max_iters = Inf), '`max_iters` must be a whole number of at least 1')
  expect_error(tsne(d60, early_exaggeration = 0.5), '`early_exaggeration` must be a number of at least 1')
  expect_error(tsne(d60, early_exaggeration = Inf), '`early_exaggeration` must be a number of at least 1')
  expect_error(tsne(d60, learning_rate = 0),      '`learning_rate` must be "auto" or a number greater than 0')
  expect_error(tsne(d60, learning_rate = -5),     '`learning_rate` must be "auto" or a number greater than 0')
  expect_error(tsne(d60, learning_rate = 'fast'), '`learning_rate` must be "auto" or a number greater than 0')
  expect_error(tsne(d60, learning_rate = NA),     '`learning_rate` must be "auto" or a number greater than 0')
  expect_error(tsne(d60, learning_rate = Inf),    '`learning_rate` must be "auto" or a number greater than 0')
  expect_error(tsne(d60, gradient = 1),      '`gradient` must be "auto", "exact", or "barnes_hut"')
  expect_error(tsne(d60, gradient = NA),     '`gradient` must be "auto", "exact", or "barnes_hut"')
  expect_error(tsne(d60, gradient = c('exact', 'barnes_hut')), '`gradient` must be')
  expect_error(tsne(d60, init = 'pca'),       '`init` must be "pcoa", "random", or a numeric matrix')
  expect_error(tsne(d60, init = NA),          '`init` must be "pcoa", "random", or a numeric matrix')
  expect_error(tsne(d60, init = 1:120),       '`init` must be "pcoa", "random", or a numeric matrix')
  expect_error(tsne(d60, init = NULL),        '`init` must be "pcoa", "random", or a numeric matrix')
  expect_error(tsne(d60, init = c('pcoa', 'random')), '`init` must be')
  expect_error(tsne(d60, init = matrix(0, 60, 3)), '`init` must be a numeric matrix with 60 rows and 2 columns')
  expect_error(tsne(d60, init = matrix(0, 59, 2)), '`init` must be a numeric matrix with 60 rows and 2 columns')
  expect_error(tsne(d60, init = matrix(NA_real_, 60, 2)), '`init` must be a numeric matrix')
  expect_error(tsne(d60, init = matrix('a', 60, 2)), '`init` must be a numeric matrix')
  expect_error(tsne(d60, init = matrix(0, 60, 2)), 'must not have a column whose values are all the same')
  expect_error(tsne(d60, seed = 1.5),  '`seed` must be an integer')
  expect_error(tsne(d60, seed = NA),   '`seed` must be an integer')
  expect_error(tsne(d60, cpus = 0),    '`cpus` must be an integer greater than 0')
  expect_error(tsne(d60, cpus = 1.5),  '`cpus` must be an integer greater than 0')
  expect_error(tsne(d60, cpus = NA),   '`cpus` must be an integer greater than 0')

  dna <- d60; dna[3] <- NA
  expect_error(tsne(dna), '`dm` must not contain NA, NaN, or infinite values')
  dna[3] <- Inf
  expect_error(tsne(dna), '`dm` must not contain NA, NaN, or infinite values')
  dna[3] <- NaN
  expect_error(tsne(dna), '`dm` must not contain NA, NaN, or infinite values')
  dna[3] <- -0.1
  expect_error(tsne(dna), '`dm` must not contain negative distances')
  dna[3] <- 1e200
  expect_error(tsne(dna), 'too large')

  expect_error(tsne(matrix(1:6, 2)),           'symmetric numeric matrix')
  expect_error(tsne(matrix(c(0, 1, 2, 0), 2)), 'symmetric numeric matrix')
  expect_error(tsne(matrix('a', 2, 2)),        'symmetric numeric matrix')
  expect_error(tsne(structure(1:2, Size = 3L, class = 'dist')), 'not a valid dist object')
  expect_error(tsne(list()),                   'symmetric numeric matrix')
  expect_error(tsne(NULL),                     'symmetric numeric matrix')

  # A perplexity too large for n is reduced, with a warning only if given.
  expect_warning(o <- tsne(d60, perplexity = 25, max_iters = 10, cpus = 1), 'reduced from 25 to 19.6667')
  expect_identical(attr(o, 'perplexity'), 59 / 3)
  expect_silent(tsne(d60, max_iters = 10, cpus = 1))

  # Integer storage is converted.
  di <- dist(matrix(c(1L, 5L, 2L, 8L, 9L), 5))
  storage.mode(di) <- 'integer'
  expect_true(all(is.finite(tsne(di, cpus = 1))))

#})
