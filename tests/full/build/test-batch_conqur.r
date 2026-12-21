# (Build tier. The validation tier's tests/full/validation/test-batch_conqur.r has the rest.)

#test_that("conqur", {

  # conqur() and conqur_tune(): against ConQuR 2.0 (GPL-3, run
  # for its outputs only), given ConQuR's own random draws, stored by
  # data-raw/expected/batch_conqur.r; the quantile regression solvers;
  # invariants; threads and table classes; arguments; the wrapper,
  # printing and plotting.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  fx <- readRDS(file.path('..', 'expected', 'batch_conqur.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }


  #--------------------------------------------------
  # The quantile regression solver: the optimum
  # (no descent along any coordinate), the intercept-
  # only fit is a sample quantile, and the lasso's.
  #--------------------------------------------------

  set.seed(1)


  #--------------------------------------------------
  # Threads, table classes, orientation, seeds.
  #--------------------------------------------------
  x   <- fx$counts
  cov <- fx$covar
  tq  <- seq(0.05, 0.95, by = 0.05)
  a1  <- conqur(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)
  expect_identical(
    plain(conqur(Matrix::Matrix(x, sparse = TRUE), fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)),
    plain(a1) )
  expect_identical(
    plain(conqur(slam::as.simple_triplet_matrix(x), fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)),
    plain(a1) )
  expect_identical(
    t(plain(conqur(t(x), fx$batch, ~ sex + age, cov, margin = 2L, taus = tq, cpus = 1L))),
    plain(a1) )

  # The other options run, and give counts.
  for (args in list(
      list(ref_batch = '2'), list(interpolate = TRUE), list(simple_match = TRUE),
      list(quantile_type = 'composite'), list(libsize = TRUE),
      list(quantile_type = 'lasso', lambda_quantile = '2p/logn', interpolate = TRUE),
      list(libsize = TRUE, logistic_lasso = TRUE, interpolate = TRUE) )) {
    z <- do.call(conqur, c(list(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = 2L), args))
    expect_true(is_mieco(z, 'batch') && all(plain(z) == round(plain(z))) && all(plain(z) >= 0),
                info = paste(names(args), collapse = ' '))
  }


  #--------------------------------------------------
  # Tuning.
  #--------------------------------------------------
  tn <- conqur_tune(
    x, fx$batch, ~ sex + age, cov, ref_batch = c('0', '1'),
    quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
    prevalence = c(0.2, 0.6, 1), taus = tq, cpus = 2L )
  expect_identical(
    conqur_tune(x, fx$batch, ~ sex + age, cov, ref_batch = c('0', '1'),
                      quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
                      prevalence = c(0.2, 0.6, 1), taus = tq, cpus = 1L), tn )
  expect_error(conqur_tune(x, fx$batch, ref_batch = 'q'), '`ref_batch` must be one or more of the batches')
  expect_error(conqur_tune(x, fx$batch, logistic_lasso = NA), '`logistic_lasso` must be TRUE, FALSE, or both')
  expect_error(conqur_tune(x, fx$batch, quantile_type = 'x'), '`quantile_type` must be one or more')
  expect_error(conqur_tune(x, fx$batch, lambda_quantile = 'x'), '`lambda_quantile` must be one or both')
  expect_error(conqur_tune(x, fx$batch, prevalence = 0.5), '`prevalence` must be two or more')
  expect_error(conqur_tune(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(conqur_tune(x), '`batch` is required')
  expect_identical(
    mieco:::conqur_label(list(simple_match = FALSE, quantile_type = 'lasso', lambda_quantile = '2p/n',
                                logistic_lasso = TRUE, interpolate = TRUE)),
    'logistic lasso + lasso (2p/n), interpolated' )


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------

  grDevices::pdf(NULL)
  expect_silent(plot(a1))
  expect_identical(attr(a1, '.mieco')$plots, 'means')
  expect_error(plot(a1, type = 'shrinkage'))
  expect_error(plot_shrinkage(a1), 'cannot draw a result of conqur')
  expect_error(plot_mieco_batch(a1, type = 'shrinkage'), 'estimates no batch effects')
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------

  expect_error(conqur(x), '`batch` is required')
  expect_error(conqur(x, fx$batch, ref_batch = 'q'), '`ref_batch` must be one of the batches')
  expect_error(conqur(x, fx$batch, quantile_type = 'x'), '`quantile_type` must be')
  expect_error(conqur(x, fx$batch, lambda_quantile = 'x'), '`lambda_quantile` must be')
  expect_error(conqur(x, fx$batch, delta = 0.5), '`delta` must be a single number in \\(0, 0.5\\)')
  expect_error(conqur(x, fx$batch, taus = c(0, 0.5)), '`taus` must be quantile levels')
  expect_error(conqur(x, fx$batch, n_folds = 2), '`n_folds` must be a whole number')

#})
