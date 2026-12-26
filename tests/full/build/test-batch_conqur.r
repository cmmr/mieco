# (Build tier. The validation tier's tests/full/validation/test-batch_conqur.r has the rest.)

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

  # A covariate constant among a taxon's non-zero samples is dropped from
  # its regressions; the columns after it move up.
  cov2 <- cov; cov2$flag <- factor(ifelse(x[, 3] > 0, 'a', 'b'))
  z <- conqur(x, fx$batch, ~ flag + age, cov2, taus = tq, cpus = 1L)
  expect_true(all(plain(z) == round(plain(z))) && all(plain(z) >= 0))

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
  expect_error(conqur_tune(x, fx$batch, prevalence = c(0.001, 0.002)), 'No feature is in a band of `prevalence`, which goes from 0.001 to 0.002: ', class = 'mieco_input_error')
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


  #--------------------------------------------------
  # The quantile regression solver: the optimum
  # (no descent along any coordinate), the intercept-
  # only fit is a sample quantile, and the lasso's.
  #--------------------------------------------------
  obj <- function (X, y, b, t, lam = 0) { r <- y - X %*% b; sum(r * (t - (r < 0))) + sum(lam * abs(b)) }
  set.seed(1)
  X <- cbind(1, matrix(stats::rnorm(60 * 3), 60))
  y <- drop(X %*% c(2, 1, -1, 0.5)) + stats::rexp(60)
  taus <- c(0.1, 0.5, 0.9)
  for (lam in list(NULL, c(0, 1, 1, 1))) {
    B <- .Call(mieco:::C_rq_simplex, X, y, taus, lam, TRUE)
    expect_equal(.Call(mieco:::C_rq_simplex, X, y, taus, lam, FALSE)[, 2], B[, 2], tolerance = 1e-12)
    l <- if (is.null(lam)) 0 else lam
    for (k in seq_along(taus)) {
      o0 <- obj(X, y, B[, k], taus[[k]], l)
      for (j in 1:4) for (h in c(-1e-4, 1e-4)) {
        b <- B[, k]; b[[j]] <- b[[j]] + h
        expect_true(obj(X, y, b, taus[[k]], l) >= o0 - 1e-12)
      }
    }
  }
  B <- .Call(mieco:::C_rq_simplex, matrix(1, 60, 1), y, taus, NULL, TRUE)
  expect_equal(as.vector(B), unname(stats::quantile(y, taus, type = 1)))

  # Ties (unjittered counts, repeated rows): degenerate vertices, where
  # rows other than the basis' fit exactly. Still optimal.
  Xt <- cbind(1, rep(c(0, 1), 15))
  yt <- rep(c(1, 1, 2, 3, 3, 5), 5)
  for (tt in c(0.2, 0.5, 0.8)) {
    bt <- .Call(mieco:::C_rq_simplex, Xt, yt, tt, NULL, FALSE)[, 1]
    o0 <- obj(Xt, yt, bt, tt)
    for (j in 1:2) for (h in c(-1e-3, 1e-3)) {
      b <- bt; b[[j]] <- b[[j]] + h
      expect_true(obj(Xt, yt, b, tt) >= o0 - 1e-12)
    }
  }

  # The composite fit: no descent along any coordinate.
  Z  <- X[, -1]
  tc <- seq(0.1, 0.9, by = 0.1)
  cb <- .Call(mieco:::C_cqr_composite, Z, y, tc, 0.5)
  cobj <- function (v) {
    e <- y - drop(Z %*% v[1:3]); s <- 0.5 * sum(abs(v[1:3]))
    for (k in seq_along(tc)) { r <- e - v[3 + k]; s <- s + sum(r * (tc[[k]] - (r < 0))) }
    s
  }
  o0 <- cobj(cb)
  for (j in seq_along(cb)) for (h in c(-1e-4, 1e-4)) {
    v <- cb; v[[j]] <- v[[j]] + h
    expect_true(cobj(v) >= o0 - 1e-12)
  }

  # A taxon (203 non-zero counts, 199 levels) whose composite fit once
  # stalled at a degenerate vertex (residuals rounded to zero: two rows
  # trading places with steps of length zero). It converges in a few
  # hundred steps, and no coordinate descends.
  dg <- readRDS(file.path('..', 'expected', 'cqr_degenerate.rds'))
  td <- seq(0.005, 0.995, by = 0.005)
  cd <- .Call(mieco:::C_cqr_composite, dg$Z, dg$W, td, dg$lambda)
  expect_true(attr(cd, 'steps') >= 0L && attr(cd, 'steps') < 2000L)
  dobj <- function (v) {
    e <- dg$W - drop(dg$Z %*% v[1:4]); s <- dg$lambda * sum(abs(v[1:4]))
    for (k in seq_along(td)) { r <- e - v[4 + k]; s <- s + sum(r * (td[[k]] - (r < 0))) }
    s
  }
  o0 <- dobj(cd)
  for (j in c(1:4, 5, 104, 203)) for (h in c(-1e-4, 1e-4)) {
    v <- cd; v[[j]] <- v[[j]] + h
    expect_true(dobj(v) >= o0 - 1e-9)
  }


  #--------------------------------------------------
  # ConQuR's own random draws, through the internal
  # hook (its jitter, and its folds for the logistic
  # lasso): the counts agree with ConQuR's but for the
  # share the validation tier allows; it runs every case.
  #--------------------------------------------------
  run_hooked <- function (cs, draws) {
    counts <- fx$counts; margin <- 1L; cpus <- 1L
    info   <- batch_input()
    design <- batch_design(fx$batch, ~ sex + age, fx$covar, info, 1L)
    o <- conqur_options(
      design, cs$batch_ref, isTRUE(cs$logistic_lasso),
      if (is.null(cs$quantile_type)) 'standard' else cs$quantile_type,
      isTRUE(cs$simple_match),
      if (is.null(cs$lambda_quantile)) '2p/n' else cs$lambda_quantile,
      isTRUE(cs$interplt), 0.4999,
      if (is.null(cs$taus)) seq(0.005, 0.995, by = 0.005) else cs$taus,
      isTRUE(cs$libsize), 10L )
    conqur_core(info, design, o, 0L, 1L, draws = draws)$adjusted
  }
  share <- c(standard = 0.03, llasso = 0.04)
  for (nm in names(share)) {
    r   <- fx$results[[nm]]
    res <- run_hooked(fx$cases[[nm]], list(U = r$U, folds = r$folds))
    expect_true(mean(res != r$out) <= share[[nm]], info = nm)
  }

#})
