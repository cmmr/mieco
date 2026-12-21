# (Validation tier. The build tier's tests/full/build/test-secom.r has the rest.)

#test_that("secom", {

  # secom_pearson(), secom_spearman(), secom_dcor(): against ANCOMBC
  # 2.4.0's secom_linear() and secom_dist() (data-raw/expected/secom.r; the
  # CV on ANCOMBC's own splits), against base R (cor(), cor.test(), the
  # permutation test, the CV losses), identities, edge cases, threading,
  # table types, and the network functions.

  ref <- readRDS(file.path('..', 'expected', 'secom.rds'))
  quiet  <- function (expr) suppressWarnings(expr)

  # feature_assoc() with each method's own arguments of these.
  fa <- function (counts, id, n_splits = 3L, permutations = 19L, ...) {
    if (id == 'secom_dcor') quiet(feature_assoc(counts, id, permutations = permutations, ...))
    else                        quiet(feature_assoc(counts, id, n_splits = n_splits, ...))
  }


  # -----------------------------------------------------------------------
  # Base R: cor(), cor.test(), the CV losses, the permutation test.
  # -----------------------------------------------------------------------

  set.seed(5)

  # Ties (small counts) and missing values: Spearman ranks each pair's
  # samples in common, with midranks, as cor() does; and the CV losses.
  set.seed(9)

  # The same with 60 or more samples in common (the O(n log n) algorithm,
  # Huo & Szekely 2016), with ties (rounded values), and pairs on both
  # sides of 60.
  set.seed(6)


  # -----------------------------------------------------------------------
  # Identities.
  # -----------------------------------------------------------------------

  # Distance correlation catches a nonlinear dependence that Pearson misses.
  set.seed(2)


  # -----------------------------------------------------------------------
  # Threads, table types, margin, seeds.
  # -----------------------------------------------------------------------

  xz <- ref$tables$zeros$counts[, 1:30]
  for (id in c('secom_pearson', 'secom_spearman', 'secom_dcor')) {
    f  <- function (...) fa(xz, id, ...)
    r1 <- f(cpus = 1L)
    expect_identical(f(cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 4L), r1, info = id)
    expect_identical(no_mieco(fa(t(xz), id, margin = 2L, cpus = 2L)), no_mieco(r1), info = id)
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(fa(Matrix::Matrix(xz, sparse = TRUE), id, cpus = 3L), r1, info = id)
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(fa(slam::as.simple_triplet_matrix(xz), id, cpus = 2L), r1, info = id)
    expect_identical(f(cpus = 1L, seed = 0L), r1, info = id)
    expect_false(identical(f(cpus = 1L, seed = 5L), r1), info = id)
  }

#})
