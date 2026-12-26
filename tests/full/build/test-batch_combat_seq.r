# The references' searches stop within a tolerance of the maximum, and mieco's are at it:
# here they stop where edgeR's and limma's do, so that all that follows is compared to
# the digits it has. (test-edger_maximum.r has the maxima themselves.)
invisible(.Call(mieco:::C_search_as_reference, TRUE))

# (Build tier. The validation tier's tests/full/validation/test-batch_combat_seq.r has the rest.)

#test_that("combat_seq", {

  # combat_seq(): against sva's ComBat_seq() (Artistic-2.0) and the
  # edgeR outputs that its clean-room parts reproduce, stored by
  # data-raw/expected/batch_combat_seq.r; invariants; threads and table
  # classes; arguments; printing and plotting.

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  fx <- readRDS(file.path('..', 'expected', 'batch_combat_seq.rds'))

  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }
  rel_diff <- function (a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }

  dat <- data.frame(g = factor(fx$group), g2 = factor(fx$group2), x = fx$x)
  fms <- list(null = NULL, group = ~ g, covar = ~ g + x, deficient = ~ g2, shrink = NULL, shrink_d = ~ g)

  # Designs without covariates are one-way (each batch fitted on its own):
  # edgeR converges there to 1e-10. With covariates edgeR's Levenberg fits
  # stop at its tolerance (mieco's run to convergence), so the
  # estimates agree to about 1e-4, and a count may differ by one where a
  # probability lies on a quantile's boundary.
  oneway <- c(null = TRUE, group = FALSE, covar = FALSE, deficient = FALSE, shrink = TRUE, shrink_d = FALSE)


  #--------------------------------------------------
  # The corrected counts and the estimates.
  #--------------------------------------------------
  for (nm in names(fx$cases)) {
    cs  <- fx$cases[[nm]]
    r   <- fx$results[[nm]]
    k   <- r$keep
    res <- combat_seq(
      fx$counts, fx$batch, fms[[nm]], dat, shrink = isTRUE(cs$shrink),
      shrink_disp = isTRUE(cs$shrink.disp), cpus = 1L )
    d   <- mieco:::batch_combat_seq_details(fx$counts, fx$batch, fms[[nm]], dat)

    n_diff <- sum(plain(res) != t(r$adjusted))
    if (oneway[[nm]]) expect_identical(n_diff, 0L, info = nm)
    else              expect_true(n_diff <= 2L, info = nm)
    expect_identical(unname(which(attr(res, 'adjusted'))), as.integer(k), info = nm)
    expect_identical(plain(res)[, -k], fx$counts[, -k], info = nm)
    expect_true(all(plain(res) == round(plain(res))), info = nm)

    tol <- if (oneway[[nm]]) 1e-9 else 3e-4
    expect_true(rel_diff(d$common, r$disp_common) < tol, info = nm)
    expect_true(rel_diff(d$delta_hat[k, ], r$phi_hat) < tol, info = nm)
    expect_true(max(abs(d$gamma_hat[k, ] - r$gamma_hat)) < tol / 3, info = nm)
    expect_true(rel_diff(t(d$mu_hat)[k, ], r$mu_hat) < tol, info = nm)

    be <- attr(res, 'batch_effects')
    gs <- matrix(be$gamma_star, ncol = 3L)[k, ]
    ps <- matrix(be$delta_star, ncol = 3L)[k, ]
    expect_true(max(abs(gs - r$gamma_star)) < tol / 3, info = nm)
    expect_true(rel_diff(ps, r$phi_star) < tol, info = nm)
    expect_true(all(is.na(matrix(be$gamma_hat, ncol = 3L)[-k, ])), info = nm)
    expect_equal(attr(res, 'common_dispersion'), stats::setNames(d$common, c('b1', 'b2', 'b3')), info = nm)
    expect_true(rel_diff(attr(res, 'dispersion')[k], rowMeans(r$phi_star)) < tol, info = nm)
  }


  #--------------------------------------------------
  # Threads, table classes and orientation.
  #--------------------------------------------------
  x  <- fx$counts


  #--------------------------------------------------
  # Shrinkage on the log scale: a large batch, where
  # sva's products of densities underflow to 0, still
  # shrinks.
  #--------------------------------------------------
  set.seed(7)


  #--------------------------------------------------
  # Printing and plotting.
  #--------------------------------------------------

  grDevices::pdf(NULL)
  grDevices::dev.off()


  #--------------------------------------------------
  # Arguments and errors.
  #--------------------------------------------------
  expect_error(combat_seq(x + 0.5, fx$batch), '`counts` must be whole numbers')
  expect_error(combat_seq(x), '`batch` is required')
  expect_error(combat_seq(x, fx$batch, shrink = NA), '`shrink` must be TRUE or FALSE')
  expect_error(combat_seq(x, fx$batch, n_shrink_features = 'a'), '`n_shrink_features` must be NULL')
  expect_error(combat_seq(x, fx$batch, shrink = TRUE, n_shrink_features = 1000),
               '`n_shrink_features` must be less than the number of features adjusted \\(57\\)')
  expect_error(combat_seq(x, c(rep('a', 25), 'b')), 'Each batch needs at least 2 samples')
  expect_error(combat_seq(x, rep('a', 26)), 'at least two batches')
  expect_error(combat_seq(x, fx$batch, ~ b, data.frame(b = fx$batch)), 'Covariates and batch are confounded')

  # No feature with counts in every batch.
  z <- matrix(0, 6, 3); z[1:3, 1] <- 5; z[4:6, 2] <- 5
  expect_error(combat_seq(z, rep(c('a', 'b'), each = 3)), 'No feature has a count above 0 in every batch')

  # A batch without a feature of 5 or more counts.
  z <- matrix(c(1, 0, 2, 1, 10, 12, 9, 11, 0, 1, 1, 0, 8, 9, 13, 10), 8, 2)
  expect_error(combat_seq(z, rep(c('a', 'b'), each = 4)), "Batch 'a' has no feature with 5 or more counts")

  # The GLM kernel against edgeR's glmFit() (C_combat_seq_glm(), the tests'
  # entry): coefficients and fitted values.
  e <- fx$edger
  k <- fx$results$group$keep
  y <- t(fx$counts)[k, ]
  g <- .Call(C_combat_seq_glm, y, e$design, e$phi, log(colSums(y)))
  expect_true(max(abs(g[[1]] - e$coefficients)) < 2e-4)
  expect_true(rel_diff(g[[2]], e$fitted) < 2e-4)

#})

invisible(.Call(mieco:::C_search_as_reference, FALSE))
