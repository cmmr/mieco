# (Validation tier. The build tier's tests/full/build/test-isomap.r has the rest.)

#test_that("isomap", {

  # Threads for direct .Call()s: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  # isomap() itself caps `cpus` with n_cpus().
  max_cpus <- if (at_home()) 4L else 2L

  # Largest absolute difference between two coordinate matrices, relative to
  # the largest coordinate, after matching each axis's sign.
  coord_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # Largest elementwise relative difference; zeros must match exactly.
  rel_diff <- function (x, y) {
    if (any(x[y == 0] != 0)) return (Inf)
    nz <- y != 0
    if (!any(nz)) return (0)
    max(abs(x[nz] - y[nz]) / abs(y[nz]))
  }

  # The coordinates alone.
  vals <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }

  # join = c(bytes, ratio, floor); isomap() uses c(16 * 2^20, 10, 65536).
  geodesics <- function (d, n_neighbors = 0L, radius = NA_real_, cpus = 1L, join = c(16 * 2^20, 10, 65536))
    .Call(C_isomap, as.double(d), attr(d, 'Size'), as.integer(n_neighbors),
          as.double(radius), as.integer(cpus), as.double(join), TRUE)



  # scikit-learn reference results (see data-raw/expected/isomap.r). ====

  if (at_home()) {

    expected <- readRDS('../expected/isomap.rds')

    for (fx in expected) {

      name  <- fx$name
      knn   <- !is.na(fx$n_neighbors)
      split <- fx$components > 1

      # Neighbor graph, including joining edges, and components.
      g <- if (knn) geodesics(fx$dm, n_neighbors = fx$n_neighbors)
           else     geodesics(fx$dm, radius = fx$radius)
      e <- unname(g$edges)
      expect_identical(e[order(e[, 1], e[, 2]), , drop = FALSE], fx$edges, info = name)
      expect_identical(g$components, fx$components, info = name)
      expect_identical(g$membership, fx$membership, info = name)

      # Edge weights are the distances.
      dmat <- as.matrix(fx$dm)
      expect_identical(g$weights, dmat[g$edges], info = name)

      # Geodesic distances.
      if (!is.null(fx$geo)) {
        expect_true(rel_diff(g$geo, fx$geo) < 1e-12, info = name)
        expect_identical(g$max, max(g$geo), info = name)
      }

      # Embedding and eigenvalues.
      run <- function ()
        if (knn) isomap(fx$dm, n_axes = fx$k, n_neighbors = fx$n_neighbors, cpus = 1)
        else     isomap(fx$dm, n_axes = fx$k, radius = fx$radius, cpus = 1)

      if (split) { expect_warning(ord <- run(), 'connected components', info = name) }
      else       { ord <- run()                                                  }

      expect_identical(dim(ord), dim(fx$embedding), info = name)
      expect_true(coord_diff(ord, fx$embedding) < 1e-9, info = name)
      expect_true(rel_diff(attr(ord, 'eig'), fx$eig) < 1e-10, info = name)
      expect_identical(attr(ord, 'components'), fx$components, info = name)

      # Same signs as scikit-learn, whose largest |value| on each axis is
      # positive, except on axes whose largest |values| are tied, where
      # isomap() makes the first of them positive, as pcoa() does.
      emb  <- fx$embedding
      tied <- apply(emb, 2, function (v) sum(abs(v) >= max(abs(v)) * (1 - 1e-8)) > 1)
      same <- sign(colSums(vals(ord) * emb)) == 1
      expect_true(all(same[!tied]), info = name)
      expect_identical(ord_flip(vals(ord)), vals(ord), info = name)
    }
  }



  # Shared ordination result format. ====

  set.seed(1)
  m <- matrix(rpois(120 * 30, 2), 120, 30, dimnames = list(paste0('S', 1:120), NULL))



  # With every pair linked, Euclidean distances are their own geodesics,
  # and isomap() is pcoa(). ====

  set.seed(2)
  pts <- matrix(rnorm(130 * 4), 130, 4)

  # Many components. Each thread that scans for the closest pairs between
  # them has a table of 16 bytes per pair of components; extra threads are
  # only used while all tables fit in the byte limit, but one always is.
  set.seed(4)
  d <- dist(matrix(rnorm(150 * 2), 150, 2) + 20 * rep(1:15, 10))



  # A long ecological gradient: Isomap keeps its order; PCoA bends it. ====

  set.seed(3)
  pos    <- sort(runif(80, 0, 20))
  opt    <- seq(-2, 22, by = 1)
  counts <- matrix(rpois(80 * 25, 50 * exp(-outer(pos, opt, '-')^2 / 4.5)), 80, 25)



  # Identical across runs, thread counts, and R's RNG state. ====

  # Duplicate samples (5 or 6 copies each of 20 profiles), tied distances,
  # disconnected graphs, and radius graphs. At least 100 samples each, so
  # that threads are used.
  cases <- list(
    list(d = bray(big_mtx),    args = list(n_neighbors = 3)),
    list(d = bray(big_mtx),    args = list(n_neighbors = 40)),
    list(d = bray(m),          args = list(n_neighbors = 4, n_axes = 3)),
    list(d = bray(m),          args = list(radius = 0.55)),
    list(d = dist(round(pts)), args = list(n_neighbors = 2)) )

  for (case in cases) {

    run <- function (cpus) suppressWarnings(do.call(isomap, c(list(case$d, cpus = cpus), case$args)))
    nbr <- case$args[names(case$args) %in% c('n_neighbors', 'radius')]

    x <- run(1)
    for (cpus in 2:max_cpus)
      expect_identical(run(cpus), x)

    g <- do.call(geodesics, c(list(case$d), nbr, cpus = 1))
    expect_identical(do.call(geodesics, c(list(case$d), nbr, cpus = max_cpus)), g)
  }

  # R's random number generator is neither used nor disturbed.
  set.seed(10); seed <- .Random.seed
  x <- isomap(bray(m), n_neighbors = 10, cpus = 1)
  expect_identical(.Random.seed, seed)
  set.seed(11)

  # Identical in a fresh R session, loading mieco from the same library
  # as this session.
  if (at_home()) {
    lib     <- dirname(getNamespaceInfo('mieco', 'path'))
    # Forward slashes: Windows' backslashes would be escapes in the script.
    f_in    <- gsub('\\', '/', tempfile(fileext = '.rds'), fixed = TRUE)
    f_out   <- gsub('\\', '/', tempfile(fileext = '.rds'), fixed = TRUE)
    saveRDS(bray(m), f_in)
    script  <- sprintf(paste(
      ".libPaths(c('%s', .libPaths()));",
      "ns <- loadNamespace('mieco');",
      "stopifnot(normalizePath(getNamespaceInfo(ns, 'path')) == normalizePath('%s'));",
      "saveRDS(ns$isomap(readRDS('%s'), n_neighbors = 10, cpus = 2), '%s')" ),
      lib, getNamespaceInfo('mieco', 'path'), f_in, f_out )
    rscript <- file.path(R.home('bin'), 'Rscript')
    status  <- system2(rscript, c('--vanilla', '-e', shQuote(script)), stdout = FALSE, stderr = FALSE)
    expect_identical(status, 0L)
    expect_identical(readRDS(f_out), x)
    unlink(c(f_in, f_out))
  }

#})
