# (Validation tier. The build tier's tests/full/build/test-ancombc_posthoc.r has the rest.)

#test_that("ancombc_posthoc", {

  # ancombc_global(), ancombc_pairwise(), ancombc_dunnett(), ancombc_trend()
  # and structural_zeros(): scikit-bio 0.7.4's global_test(),
  # pairwise_test(), dunnett_test(), trend_test() and struc_zero()
  # (data-raw/expected/ancombc.py), including the bootstraps on scikit-bio's
  # own null draws; ANCOMBC 2.8.1's deterministic post-hoc results where its
  # EM converges; the samplers by distribution; the QP solver against brute
  # force; threading, seeds and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'ancombc.rds'))


  # -----------------------------------------------------------------------
  # structural_zeros()
  # -----------------------------------------------------------------------


  tb <- ref$tables$struc
  x  <- tb$counts
  grp <- tb$data$grouping
  r0 <- structural_zeros(x, grp)
  expect_identical(structural_zeros(Matrix::Matrix(x, sparse = TRUE), grp), r0)

#})
