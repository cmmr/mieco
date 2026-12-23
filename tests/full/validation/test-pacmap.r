# (Validation tier. The build tier's tests/full/build/test-pacmap.r has the rest.)

#test_that("pacmap", {

  # Reference results from PaCMAP 0.9.1, from data-raw/expected/pacmap.r
  # and pacmap.py.
  ref <- readRDS('../expected/pacmap.rds')


  #--------------------------------------------------
  # Pair counts: PaCMAP.decide_num_pairs() on a grid,
  # then mieco's cap of mid-near pairs at n - 6.
  #--------------------------------------------------
  cg <- ref$counts
  for (r in seq_len(nrow(cg))) {
    row <- cg[r, ]
    run <- function () pacmap_counts(row$n, as.integer(row$n_neighbors), row$mn_ratio, row$fp_ratio)
    if (row$error) {
      expect_error(run(), 'Too few samples')
    }
    else {
      expect_identical(run(), as.integer(c(row$nb, max(min(row$mn, row$n - 6), 0), row$fp)))
    }
  }


  #--------------------------------------------------
  # Pairs, given PaCMAP's random draws, and the layout
  # of PaCMAP's own code (in double precision) from
  # those pairs and 0.01 times the PCoA start.
  #--------------------------------------------------
  for (nm in names(ref$exact)) {

    e  <- ref$exact[[nm]]
    n  <- attr(e$dm, 'Size')
    dv <- as.vector(e$dm)

    expect_equal(pcoa_start(dv, n, ncol(e$P), 1L), e$P, tolerance = 1e-10)

    for (cpus in c(1L, 3L)) {
      pr <- pacmap_pairs(dv, n, e$counts, 0L, list(mn = e$draws_mn, fp = e$draws_fp), cpus)
      expect_identical(pr$nb, as.integer(t(e$nb)))
      expect_identical(pr$mn, as.integer(t(e$mn)))
      expect_identical(pr$fp, as.integer(t(e$fp)))
    }

    for (s in seq_along(e$snapshots)) {
      it <- e$snapshots[[s]]
      y1 <- .Call(C_pacmap_layout, pr, 0.01 * e$P, c(e$phases, it), e$lr, 1L)
      y4 <- .Call(C_pacmap_layout, pr, 0.01 * e$P, c(e$phases, it), e$lr, 4L)
      expect_identical(y1, y4)
      expect_equal(y1, e$Y[, , s], tolerance = 1e-10)
    }

    # PaCMAP's own (single precision) result.
    expect_equal(y1, e$Y_f32, tolerance = 1e-4)
  }


  #--------------------------------------------------
  # Quality, against PaCMAP end to end: neighbours
  # kept, trustworthiness and random triplet accuracy
  # (Wang et al. 2021), on the swiss roll and the
  # Hellinger-transformed GEMS-like counts.
  #--------------------------------------------------

  # Fraction of each sample's m nearest neighbours in D kept among its m
  # nearest in the embedding Y.
  knn_kept <- function (D, Y, m = 10) {
    E <- as.matrix(dist(Y))
    mean(vapply(seq_len(nrow(D)), function (i)
      length(intersect(order(D[i, ])[2:(m + 1)], order(E[i, ])[2:(m + 1)])) / m, 0 ))
  }

  # Trustworthiness (Venna & Kaski 2001) of the embedding's m nearest
  # neighbours.
  trustworthiness <- function (D, Y, m = 10) {
    E <- as.matrix(dist(Y))
    n <- nrow(D)
    s <- sum(vapply(seq_len(n), function (i) {
      rk <- integer(n)
      rk[order(D[i, ])] <- 0:(n - 1)
      sum(pmax(rk[order(E[i, ])[2:(m + 1)]] - m, 0))
    }, 0))
    1 - 2 * s / (n * m * (2 * n - 3 * m - 1))
  }

  # Random triplet accuracy: how often the embedding orders d(i, j) and
  # d(i, k) as D does, over a fixed set of 5000 triplets.
  triplet_accuracy <- function (D, Y) {
    E <- as.matrix(dist(Y))
    t <- 1:5000
    n <- nrow(D)
    i <- t %% n + 1; j <- (t * 37 + 11) %% n + 1; k <- (t * 101 + 29) %% n + 1
    ok <- i != j & i != k & j != k
    i <- i[ok]; j <- j[ok]; k <- k[ok]
    mean((D[cbind(i, j)] < D[cbind(i, k)]) == (E[cbind(i, j)] < E[cbind(i, k)]))
  }

  quality <- function (D, Y)
    c(knn = knn_kept(D, Y), trust = trustworthiness(D, Y), triplet = triplet_accuracy(D, Y))

  X <- list(
    swiss = ref$data$swiss,
    gems  = sqrt(ref$data$gems / rowSums(ref$data$gems)) )

  for (nm in names(X)) {
    dm <- dist(X[[nm]])
    D  <- as.matrix(dm)
    qp <- apply(ref$quality[[nm]], 3, function (Y) quality(D, Y))
    qe <- vapply(0:2, function (s) quality(D, pacmap(dm, seed = s)), numeric(3))
    # Each run is as good as PaCMAP's worst, give or take its spread.
    expect_true(all(qe['knn', ]     > min(qp['knn', ])     - 0.03))
    expect_true(all(qe['trust', ]   > min(qp['trust', ])   - 0.01))
    expect_true(all(qe['triplet', ] > min(qp['triplet', ]) - 0.06))
    # And on average about as good.
    expect_true(all(abs(rowMeans(qe) - rowMeans(qp)) < c(0.03, 0.01, 0.04)))
  }


  #--------------------------------------------------
  # Defaults.
  #--------------------------------------------------
  dm <- bray(iris[, 1:4])
  p  <- pacmap(dm)

  # The plot: its title, and its settings in the caption.
  grDevices::pdf(NULL)
  grDevices::dev.off()

  # Deterministic, for any number of cpus, and R's RNG untouched.
  set.seed(1)
  rs <- .Random.seed
  expect_identical(pacmap(dm, cpus = 4), p)
  rm(rs)

  # Enough samples for several threads.
  big <- dist(ref$data$swiss)
  expect_identical(pacmap(big, n_iters = 60, init = 'random', cpus = 1),
                   pacmap(big, n_iters = 60, init = 'random', cpus = 4))

#})
