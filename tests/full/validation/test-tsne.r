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


  # Return value. ====

  set.seed(2)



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

#})
