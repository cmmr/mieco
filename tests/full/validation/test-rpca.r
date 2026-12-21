# (Validation tier. The build tier's tests/full/build/test-rpca.r has the rest.)

#test_that("rpca", {

  # Threads for direct .Call()s and cpus arguments: on CRAN, at most 2
  # (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  # Largest absolute difference relative to the largest value of `y`, after
  # matching each column's sign.
  rel <- function (x, y) {
    x <- unname(as.matrix(x)); y <- unname(as.matrix(y))
    attributes(x) <- list(dim = dim(x))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # Distance between the column spaces of `a` and `b`: the largest
  # difference between their orthogonal projectors.
  subspace <- function (a, b) {
    qa <- qr.Q(qr(a)); qb <- qr.Q(qr(b))
    max(abs(tcrossprod(qa) - tcrossprod(qb)))
  }

  # rpca()'s C function, with its intermediate results.
  run <- function (counts, k = 3L, filters = c(0, 0, 0), step = 1e4, cpus = 1L)
    .Call(C_rpca, counts, 1L, as.integer(k), 5L, 1e-5,
          filters[1], filters[2], filters[3], TRUE, TRUE, step, as.integer(cpus))

  # Tables with planted groups.
  set.seed(1)
  group_counts <- function (sizes, p, depth = 2000, dropout = 0) {
    base <- rnorm(p, 0, 1.5)
    do.call(rbind, lapply(seq_along(sizes), function (g) {
      mu <- base + rnorm(p, 0, 1.5)
      t(replicate(sizes[g], {
        x <- rpois(p, depth * exp(rnorm(1, 0, 0.5)) * exp(mu + rnorm(p, 0, 0.5)) / sum(exp(mu)))
        x * (runif(p) >= dropout)
      }))
    }))
  }
  named <- function (m) {
    dimnames(m) <- list(paste0('S', seq_len(nrow(m))), paste0('F', seq_len(ncol(m))))
    m
  }



  # ====================================================================
  # gemelli 0.0.13 reference results (see data-raw/expected/rpca.r), stage
  # by stage.
  #
  # OptSpace is deterministic once its start is fixed, and its iterations
  # are equivariant under rotations of the initial factors, so rpca()
  # should give gemelli's results up to rounding error, and up to the
  # tolerance of the initial SVD (gemelli: ARPACK with tol = 0, i.e. to
  # machine precision; here: block Lanczos, to a residual of 1e-14 times
  # ||M||^2). The remaining differences come from computing the rclr as
  # log(x) - mean(log(x)) rather than log(x / sum(x)) - mean(...), from the
  # order of summation, and from the different SVD algorithms. On these
  # well-conditioned tables they are about 1e-13 (relative) at most; the
  # tolerance leaves a factor of 1000 for other compilers and platforms.
  # ====================================================================

  if (at_home()) {

    TOL      <- 1e-10
    expected <- readRDS('../expected/rpca.rds')

    for (fx in expected) {

      name <- fx$name
      k    <- fx$k[1]
      res  <- run(fx$counts, k, fx$filters)
      n    <- length(res$samples)

      # Filtering keeps the same samples and features.
      expect_identical(res$samples,  as.integer(fx$e2e_samples), info = name)
      expect_identical(res$features, as.integer(fx$e2e_features), info = name)
      expect_identical(res$k, as.integer(k), info = name)

      # gemelli's sample loadings are u and its eigenvalues s; the C code's
      # scores are u * s and its eig s^2.
      u <- sweep(res$scores, 2, sqrt(res$eig), '/')
      expect_true(rel(u, fx$e2e_u) < TOL, info = name)
      expect_true(rel(res$loadings, fx$e2e_v) < TOL, info = name)
      expect_equal(sqrt(res$eig), c(fx$e2e_eig), tolerance = TOL, info = name)
      expect_equal(res$eig / sum(res$eig), c(fx$e2e_prop), tolerance = TOL, info = name)
      expect_equal(res$dist, c(fx$e2e_dist), tolerance = TOL, info = name)

      # Through rpca() itself, whose eig is s^2 / (n - 1).
      ord <- rpca(fx$counts, n_axes = k, min_sample_count = fx$filters[1],
                  min_feature_count = fx$filters[2],
                  min_feature_frequency = fx$filters[3], distances = TRUE,
                  cpus = 1)
      expect_identical(rownames(ord), rownames(fx$counts)[fx$e2e_samples], info = name)
      expect_identical(rownames(attr(ord, 'loadings')), colnames(fx$counts)[fx$e2e_features], info = name)
      expect_true(rel(ord, fx$e2e_u %*% diag(c(fx$e2e_eig), k)) < TOL, info = name)
      expect_true(rel(attr(ord, 'loadings'), fx$e2e_v) < TOL, info = name)
      expect_equal(sqrt(attr(ord, 'eig') * (n - 1)), c(fx$e2e_eig), tolerance = TOL, info = name)
      expect_equal(attr(ord, 'prop'), c(fx$e2e_prop), tolerance = TOL, info = name)
      expect_equal(c(attr(ord, 'dm')), c(fx$e2e_dist), tolerance = TOL, info = name)

      # And with threads.
      expect_identical(rpca(fx$counts, n_axes = k, min_sample_count = fx$filters[1],
                            min_feature_count = fx$filters[2],
                            min_feature_frequency = fx$filters[3],
                            distances = TRUE, cpus = max_cpus), ord, info = name)

      if (is.null(fx$rclr)) next

      # rclr values, in the order of the non-zero counts by sample.
      expect_equal(res$rclr, t(fx$rclr)[!is.na(t(fx$rclr))], tolerance = TOL, info = name)

      # Initial factors: the same subspaces (their bases are arbitrary), and
      # the same scaling.
      expect_true(subspace(res$u0, fx$u0) < TOL, info = name)
      expect_true(subspace(res$v0, fx$v0) < TOL, info = name)
      expect_equal(colSums(res$u0^2), colSums(fx$u0^2), tolerance = TOL, info = name)
      expect_equal(colSums(res$v0^2), colSums(fx$v0^2), tolerance = TOL, info = name)

      # The distortion after initialization and after each iteration.
      expect_equal(res$cost, c(fx$cost), tolerance = TOL, info = name)
      expect_identical(res$n_iters, 5L, info = name)

      # OptSpace's final factors, up to the rotation that the starting bases
      # leave free: the same completed matrix, the same singular values of
      # S, and the same distances between rows of U.
      expect_true(rel(res$u %*% res$s %*% t(res$v), fx$U %*% fx$S %*% t(fx$V)) < TOL, info = name)
      expect_equal(svd(res$s)$d, svd(fx$S)$d, tolerance = TOL, info = name)
      expect_true(subspace(res$u, fx$U) < TOL, info = name)
      expect_true(subspace(res$v, fx$V) < TOL, info = name)

      # The final PCA.
      expect_true(rel(u, fx$u) < TOL, info = name)
      expect_true(rel(res$loadings, fx$v) < TOL, info = name)
      expect_equal(sqrt(res$eig), c(fx$eig), tolerance = TOL, info = name)
      expect_equal(res$eig / sum(res$eig), c(fx$prop), tolerance = TOL, info = name)
    }


    # OptSpace's Grassmann penalty terms, which gemelli's default step size
    # leaves at zero for tables of this size, against gemelli's OptSpace
    # with step_size = 2.
    fx  <- expected$groups
    res <- run(fx$counts, 3, step = fx$pen_step[1])
    expect_equal(res$cost, c(fx$pen_cost), tolerance = TOL)
    expect_true(res$cost[6] != fx$cost[6])
    expect_true(rel(res$u %*% res$s %*% t(res$v), fx$pen_U %*% fx$pen_S %*% t(fx$pen_V)) < TOL)

    # Smaller steps make OptSpace diverge, in gemelli too (NaN).
    expect_error(run(fx$counts, 3, step = 0.5), 'diverged')


    # Planted groups: recovered, with the same separation as gemelli.
    ord <- rpca(fx$counts, cpus = 1)
    grp <- rep(1:3, c(7, 7, 6))

    # Between-group share of the variance on the first two axes.
    separation <- function (x) {
      x  <- as.matrix(x)[, 1:2]
      mu <- apply(x, 2, function (col) ave(col, grp))
      sum(sweep(mu, 2, colMeans(x))^2) / sum(sweep(x, 2, colMeans(x))^2)
    }
    gem <- fx$e2e_u %*% diag(c(fx$e2e_eig))
    expect_equal(separation(ord), separation(gem), tolerance = TOL)
    expect_true(separation(ord) > 0.9)

    # Every sample is nearest its own group's centroid.
    cen  <- apply(ord[, 1:2], 2, function (col) tapply(col, grp, mean))
    near <- apply(ord[, 1:2], 1, function (x) which.min(colSums((t(cen) - x)^2)))
    expect_identical(unname(near), grp)
  }



  # ====================================================================
  # Compositional scale invariance.
  #
  # Multiplying a sample's counts by c adds log(c) to each of its log
  # counts, which the centering removes exactly, but only up to rounding
  # error of order 1e-16 * |log(c)|. So the results agree to about
  # 1e-13 even for c = 1e-300 or 1e300.
  # ====================================================================

  m     <- named(group_counts(c(10, 10), 30, dropout = 0.3))



  # ====================================================================
  # Relation to pca() and robust_aitchison(): with no zeros, and k at the
  # rank of the clr matrix, the completed matrix is the clr matrix itself,
  # so the scores and variances are pca()'s with norm = 'clr', and the
  # distances between scores are the (robust) Aitchison distances.
  # gemelli's distances (from OptSpace's U) are not.
  # ====================================================================

  x <- named(matrix(rpois(60, 20) + 1, 12))



  # ====================================================================
  # Input types and margins give identical results.
  # ====================================================================

  ord <- rpca(m, cpus = 1)

  if (requireNamespace('Matrix', quietly = TRUE)) {

    sp <- methods::as(m, 'CsparseMatrix')
    expect_identical(rpca(sp, cpus = 1), ord)
    expect_identical(no_mieco(rpca(Matrix::t(sp), margin = 2, cpus = 1)), no_mieco(ord))
    expect_identical(rpca(methods::as(sp, 'TsparseMatrix'), cpus = 1), ord)
    expect_identical(rpca(Matrix::Matrix(m, sparse = FALSE), cpus = 1), ord)
    expect_identical(rpca(methods::as(sp, 'RsparseMatrix'), cpus = 1), ord)

    # A dgTMatrix's repeated entries are added together.
    tm <- methods::as(sp, 'TsparseMatrix')
    i  <- which(tm@x > 1)[1:5]
    half <- tm@x[i] / 2
    tm2 <- tm
    tm2@x[i] <- half
    tm2@i <- c(tm2@i, tm@i[i]); tm2@j <- c(tm2@j, tm@j[i]); tm2@x <- c(tm2@x, half)
    expect_identical(rpca(tm2, cpus = 1), ord)

    # Explicit zeros are zeros.
    sp0 <- sp
    sp0@x[1:3] <- 0
    m0 <- m; m0[cbind(sp@i[1:3] + 1, rep(1, 3))] <- 0
    expect_identical(rpca(sp0, cpus = 1), rpca(m0, cpus = 1))

    # Repeated entries that overflow.
    # (Built slot by slot: sparseMatrix(repr = 'T') needs Matrix >= 1.3,
    # which R 3.6 doesn't have.)
    triplet <- function (i, j, x, dims) {
      tm <- methods::as(matrix(0, dims[1], dims[2]), 'CsparseMatrix')
      tm <- methods::as(tm, 'TsparseMatrix')
      tm@i <- as.integer(i - 1L); tm@j <- as.integer(j - 1L); tm@x <- as.double(x)
      tm
    }
    tm3 <- triplet(c(1, 1, 1:4), c(1, 1, 2:5), c(1e308, 1e308, 1:4), c(4, 5))
    expect_error(rpca(tm3), 'NA, NaN, or infinite')

    # A dgTMatrix in reverse order.
    rev_t <- triplet(rev(rep(1:300, each = 20)), rev(rep(1:20, 300)),
      rev(as.double(rep(1:7, length.out = 6000))), c(300, 20))
    expect_identical(rpca(rev_t, n_axes = 2, cpus = 1), rpca(methods::as(rev_t, 'CsparseMatrix'), n_axes = 2, cpus = 1))
  }

  # A slam simple_triplet_matrix (built by hand, as slam may not be
  # installed): 1-based, unsorted, with double, integer or logical values.
  stm <- function (x, v = x[x != 0], perm = TRUE) {
    w <- which(x != 0, arr.ind = TRUE)
    o <- if (perm) rev(seq_len(nrow(w))) else seq_len(nrow(w))
    structure(
      list(i = w[o, 1], j = w[o, 2], v = v[o], nrow = nrow(x), ncol = ncol(x),
           dimnames = dimnames(x)),
      class = 'simple_triplet_matrix' )
  }
  bad_stm <- stm(m); bad_stm$i[1] <- 999L
  expect_error(rpca(bad_stm), 'out of range')
  bad_stm <- stm(m); bad_stm$i <- as.double(bad_stm$i)
  expect_error(rpca(bad_stm), 'invalid')
  bad_stm <- stm(m); bad_stm$v[1] <- -1
  expect_error(rpca(bad_stm), 'negative')
  bad_stm <- stm(m); bad_stm$v[1] <- Inf
  expect_error(rpca(bad_stm), 'NA, NaN, or infinite')



  # ====================================================================
  # Filters.
  # ====================================================================

  f <- m
  f[1:3, ] <- f[1:3, ] * (runif(length(f[1:3, ])) < 0.4)  # sparse samples
  f[, 1]   <- c(5, rep(0, nrow(f) - 1))                   # rare feature
  f[, 2]   <- 0                                           # absent feature



  # ====================================================================
  # Determinism: identical results for any number of threads, run to
  # run, and regardless of R's RNG.
  # ====================================================================

  # Big enough for threads, with the initial SVD's restarts in use.
  set.seed(2)
  big <- matrix(0, 400, 180)
  nz  <- sample(length(big), 45000)
  big[nz] <- rpois(length(nz), 3 + 4 * ((row(big)[nz] %% 2) == (col(big)[nz] %% 2))) + 1
  big <- named(big)

  ref <- rpca(big, distances = TRUE, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(rpca(big, distances = TRUE, cpus = cpus), ref)

#})
