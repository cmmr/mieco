# (Validation tier. The build tier's tests/full/build/test-edger_lrt.r has the rest.)

#test_that("edger_lrt, edger_exact, edger(robust = TRUE)", {

  # edger_lrt(), edger_exact() and edger(robust = TRUE): edgeR 5.0.0 and
  # limma 4.0.0 (data-raw/expected/edger_lrt.r) on the cases described
  # there; locfitByCol() and fitFDistUnequalDF1(robust = TRUE) on designed
  # inputs.

  ref <- readRDS(file.path('..', 'expected', 'edger_lrt.rds'))


  # -----------------------------------------------------------------------
  # Case b: ~ g + x, sparse (edgeR's GLM iterations stop at 1e-6, mieco's
  # converge, so this case agrees to about 1e-4).
  # -----------------------------------------------------------------------
  m  <- ref$b_meta


  # -----------------------------------------------------------------------
  # Threads, input types, da_test().
  # -----------------------------------------------------------------------
  x <- ref$b_counts
  r1 <- edger_lrt(x, ~ g + x, m, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(edger_lrt(Matrix::Matrix(x, sparse = TRUE), ~ g + x, m, cpus = 2L), r1)
  q1 <- edger(x, ~ g + x, m, robust = TRUE, cpus = 1L)
  expect_identical(edger(x, ~ g + x, m, robust = TRUE, cpus = 3L), q1)

  expect_identical(da_test(x, 'edger_lrt', formula = ~ g + x, data = m, cpus = 1L), r1)
  expect_identical(da_test(x, 'glmLRT', formula = ~ g + x, data = m, cpus = 1L), r1)

#})
