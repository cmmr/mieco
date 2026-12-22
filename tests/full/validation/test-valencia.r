# (Validation tier. The build tier's tests/full/build/test-valencia.r has the rest.)

#test_that("valencia", {

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- 4L

  cents <- mieco::valencia_centroids
  subs  <- rownames(cents)

  # Read counts drawn around the centroids, with taxa they lack, and the
  # centroids' taxa in another order.
  set.seed(1)
  draw <- function (k, depth) {
    x <- stats::rmultinom(1, depth, cents[k, ] + 1e-4)[, 1]
    c(x, Extra_1 = stats::rpois(1, 20), Extra_2 = 0)
  }
  counts <- t(sapply(rep(seq_along(subs), each = 9), draw, depth = 5000))
  rownames(counts) <- sprintf('S%03d', seq_len(nrow(counts)))
  counts <- counts[, c(ncol(counts):1)]
  storage.mode(counts) <- 'integer'



  # Results from Valencia.py (data-raw/expected/valencia.r). ====


  ref <- readRDS(file.path('..', 'expected', 'valencia.rds'))

  # The warnings of the synthetic case: an all-zero sample and a sample
  # that shares no taxa with the centroids.
  r <- ref$synthetic

  # Sparse tables give the same results as dense ones, and threads change
  # nothing.
  v <- suppressWarnings(valencia(r$counts, totals = r$totals, cpus = 1L))

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(r$counts, sparse = TRUE)
    expect_inherits(sp, 'dgCMatrix')
    expect_identical(suppressWarnings(valencia(sp, totals = r$totals, cpus = 2L)), v)
    expect_identical(no_mieco(suppressWarnings(valencia(Matrix::t(sp), totals = r$totals, margin = 2L))), no_mieco(v))
    expect_identical(suppressWarnings(valencia(methods::as(sp, 'TsparseMatrix'), totals = r$totals)), v)
  }


  # The result. ====


  # Threads.
  big <- counts[rep(seq_len(nrow(counts)), 2), ]
  rownames(big) <- sprintf('B%03d', seq_len(nrow(big)))
  vb <- valencia(big, cpus = 1L)
  for (cpus in 2:max_cpus)
    expect_identical(valencia(big, cpus = cpus), vb, info = cpus)

#})
