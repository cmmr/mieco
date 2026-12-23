# (Validation tier. The build tier's tests/full/build/test-batch_conqur.r has the rest.)

#test_that("conqur", {

  # conqur() and conqur_tune(): against ConQuR 2.0 (GPL-3, run
  # for its outputs only), given ConQuR's own random draws, stored by
  # data-raw/expected/batch_conqur.r; the quantile regression solvers;
  # invariants; threads and table classes; arguments; the wrapper,
  # printing and plotting.

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  fx <- readRDS(file.path('..', 'expected', 'batch_conqur.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
  r2 <- function (x) {
    k <- rowSums(x) > 0
    permanova(bray(x[k, ], cpus = 1L), fx$batch[k], permutations = 0, cpus = 1L)$r2[[1]]
  }

  # ConQuR's cases, through the internal hook with ConQuR's draws.
  run_case <- function (cs, draws) {
    counts <- fx$counts; margin <- 1L; cpus <- 1L
    info   <- mieco:::batch_input()
    design <- mieco:::batch_design(fx$batch, ~ sex + age, fx$covar, info, 1L)
    o <- mieco:::conqur_options(
      design, cs$batch_ref, isTRUE(cs$logistic_lasso),
      if (is.null(cs$quantile_type)) 'standard' else cs$quantile_type,
      isTRUE(cs$simple_match),
      if (is.null(cs$lambda_quantile)) '2p/n' else cs$lambda_quantile,
      isTRUE(cs$interplt), 0.4999,
      if (is.null(cs$taus)) seq(0.005, 0.995, by = 0.005) else cs$taus,
      isTRUE(cs$libsize), 10L )
    mieco:::conqur_core(info, design, o, 0L, 1L, draws = draws)$adjusted
  }

  # Count by count where ConQuR's fits are exact: simple matching is
  # identical; the regressions differ only where a quantile regression's
  # solution is not unique (any optimal vertex; quantreg's differs). The
  # lasso (quantreg's interior point stops short of the optimum), the
  # composite (cqrReg's coordinate descent, likewise) and the library-size
  # model (ConQuR compares continuous quantiles exactly) agree in
  # distribution: the batch R^2 after correction.
  share <- c(standard = 0.03, ref2 = 0.03, taus = 0.06, interp = 0.03, simple = 0,
             llasso = 0.04, lasso = 0.15, lasso_log = 0.35, composite = 0.35,
             libsize = 0.3, penalized = 0.2)
  for (nm in names(fx$cases)) {
    r   <- fx$results[[nm]]
    res <- run_case(fx$cases[[nm]], list(U = r$U, folds = r$folds))
    expect_true(mean(res != r$out) <= share[[nm]], info = nm)
    expect_true(abs(r2(res) - r2(r$out)) < 0.005, info = nm)
    expect_true(all(res == round(res)) && all(res >= 0), info = nm)
  }
  expect_identical(run_case(fx$cases$simple, NULL), fx$results$simple$out)


  #--------------------------------------------------
  # Threads, table classes, orientation, seeds.
  #--------------------------------------------------
  x   <- fx$counts
  cov <- fx$covar
  tq  <- seq(0.05, 0.95, by = 0.05)
  a1  <- conqur(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(conqur(x, fx$batch, ~ sex + age, cov, taus = tq, cpus = cpus), a1)
  l1 <- conqur(x, fx$batch, ~ sex + age, cov, logistic_lasso = TRUE, quantile_type = 'lasso',
                     taus = tq, cpus = 1L)
  expect_identical(conqur(x, fx$batch, ~ sex + age, cov, logistic_lasso = TRUE,
                                quantile_type = 'lasso', taus = tq, cpus = 4L), l1)
  a2 <- conqur(x, fx$batch, ~ sex + age, cov, taus = tq, seed = 2L, cpus = 1L)
  expect_false(identical(plain(a2), plain(a1)))

  # The attributes.
  expect_identical(attr(a1, 'method'), 'conqur')
  expect_identical(attr(a1, 'ref_batch'), '0')
  expect_null(attr(a1, 'batch_effects'))
  nnz <- colSums(x > 0)
  expect_identical(unname(attr(a1, 'adjusted')), unname(nnz > 5))
  expect_identical(plain(a1)[, nnz <= 5], x[, nnz <= 5])
  expect_identical(names(attr(a1, 'adjusted')), colnames(x))
  expect_identical(attr(conqur(x, fx$batch, ref_batch = '2', taus = tq), 'ref_batch'), '2')
  # The default reference: the first batch.
  expect_identical(no_mieco(conqur(x, fx$batch, ~ sex + age, cov, ref_batch = '0', taus = tq, cpus = 1L)), no_mieco(a1))

  # Without covariates, and a covariate constant among a taxon's non-zero
  # samples (dropped from its regressions).
  z <- conqur(x, fx$batch, taus = tq, cpus = 1L)
  expect_true(all(dim(z) == dim(x)))
  cov2 <- cov; cov2$flag <- factor(ifelse(x[, 3] > 0, 'a', 'b'))
  z <- conqur(x, fx$batch, ~ flag, cov2, taus = tq, cpus = 1L)
  expect_true(all(plain(z) == round(plain(z))))

  # The wrapper.
  expect_identical(batch_correct(x, 'conqur', fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L), a1)
  expect_identical(batch_correct(x, 'conditional quantile regression', fx$batch, ~ sex + age, cov, taus = tq, cpus = 1L), a1)


  #--------------------------------------------------
  # Tuning.
  #--------------------------------------------------
  tn <- conqur_tune(
    x, fx$batch, ~ sex + age, cov, ref_batch = c('0', '1'),
    quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
    prevalence = c(0.2, 0.6, 1), taus = tq, cpus = 2L )
  st <- attr(tn, 'strategies')
  expect_identical(names(st), c('band', 'taxa', 'strategy', 'r_squared', 'r_squared_original'))
  expect_identical(st$band, c('0.2-0.6', '0.6-1'))
  expect_true(all(st$r_squared <= st$r_squared_original))
  expect_true(attr(tn, 'ref_batch') %in% c('0', '1'))
  expect_identical(names(attr(tn, 'r_squared')), c('0', '1'))
  expect_true(all(plain(tn) == round(plain(tn))))
  tn2 <- conqur_tune(
    x[, 20:24], fx$batch, ref_batch = '1', logistic_lasso = c(FALSE, TRUE),
    quantile_type = 'composite', simple_match = FALSE, lambda_quantile = c('2p/n', '2p/logn'),
    interpolate = TRUE, prevalence = c(0, 1), taus = tq, cpus = 2L )
  expect_identical(nrow(attr(tn2, 'strategies')), 1L)

  # A band too sparse to score (taxa present in fewer than 3 samples):
  # the original counts.
  sp <- x[, 1:3]; sp[, 1] <- 0; sp[1:2, 1] <- 4
  tn3 <- conqur_tune(sp, fx$batch, prevalence = c(0, 0.05, 1), simple_match = TRUE,
                           quantile_type = 'standard', taus = tq, cpus = 1L)
  expect_identical(attr(tn3, 'strategies')$strategy[[1]], 'original')
  expect_true(is.na(attr(tn3, 'strategies')$r_squared[[1]]))


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------
  out <- utils::capture.output(print(a1))
  expect_true(any(grepl('Batch-corrected (ConQuR)', out, fixed = TRUE)))
  grDevices::pdf(NULL)
  expect_silent(plot(a1))
  expect_identical(attr(a1, '.mieco')$plots, 'means')
  expect_error(plot(a1, type = 'shrinkage'))
  expect_error(plot_shrinkage(a1), 'cannot draw a result of conqur')
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------
  expect_error(conqur(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(conqur(x, fx$batch, interpolate = NA), '`interpolate` must be TRUE or FALSE')
  expect_error(conqur(x, fx$batch, seed = 'a'), '`seed` must be an integer')

#})
