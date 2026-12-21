# (Validation tier. The build tier's tests/full/build/test-dirmult_ttest.r has the rest.)

#test_that("dirmult_ttest", {

  # dirmult_ttest(): scikit-bio 0.7.4's dirmult_ttest() on the same Gamma
  # draws, each draw's Welch statistics, SciPy's t distribution, and
  # scikit-bio's run with its own draws (data-raw/expected/dirmult_ttest.py);
  # the Gamma, normal and uniform samplers by distribution; threading,
  # input types, contrasts and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'dirmult_ttest.rds'))

  given <- function (r, contrast = r$contrast, scale_sd = 0, ...)
    suppressWarnings(dirmult_ttest_details(
      ref$tables[[r$table]], r$groups, contrast = contrast,
      scale_sd = scale_sd, n_draws = r$n_draws, gamma_draws = r$gamma,
      cpus = 1L, ... ))

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.nan(a), is.nan(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  cols <- c('t', 'log2_fc', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted')


  # -----------------------------------------------------------------------
  # scikit-bio, on the same draws (no scale model)
  # -----------------------------------------------------------------------

  for (cs in names(ref$cases)) {
    r <- ref$cases[[cs]]
    for (pa in names(r$results)) {
      res <- given(r, p_adjust = pa)$result
      e   <- r$results[[pa]]
      for (k in cols)
        expect_true(maxrel(res[[k]], e[[k]]) < 1e-12, info = paste(cs, pa, k))
      expect_identical(res$reject, e$reject, info = paste(cs, pa))
    }

    # Each draw's statistics. The bounds are differences, so are compared
    # on the scale of their parts.
    d <- given(r)$draws
    for (k in c('diff', 'se', 'dof', 't', 'p_tail'))
      expect_true(maxrel(d[[k]], r$draws[[k]]) < 1e-12, info = paste(cs, k))
    for (k in c('lower', 'upper'))
      expect_true(
        maxrel(d[[k]], r$draws[[k]], floor = max(abs(r$draws$diff), na.rm = TRUE)) < 1e-12,
        info = paste(cs, k) )
  }


  # -----------------------------------------------------------------------
  # The scale model (ALDEx3's clr.sm()): one shift per draw, added to every
  # difference
  # -----------------------------------------------------------------------


  big0 <- matrix(rpois(10 * 6, 30), 10, 6)


  # -----------------------------------------------------------------------
  # Threads, seeds and input types
  # -----------------------------------------------------------------------

  set.seed(1)
  big <- matrix(rpois(40 * 300, rep(rlnorm(300, 1, 1.5), each = 40)), 40, 300,
    dimnames = list(paste0('s', 1:40), paste0('f', 1:300)) )
  big[, 300] <- 0L                   # a feature absent everywhere
  bg  <- rep(c('u', 'v', 'w'), c(15, 13, 12))

  d1 <- dirmult_ttest_details(big, bg, contrast = c('v', NA), n_draws = 20L, cpus = 1L)
  for (cpus in c(2L, 3L, 4L, 8L))
    expect_identical(
      dirmult_ttest_details(big, bg, contrast = c('v', NA), n_draws = 20L, cpus = cpus),
      d1, info = cpus )

  sp <- Matrix::Matrix(big, sparse = TRUE)
  f  <- function (x, ...) dirmult_ttest_details(x, bg, contrast = c('v', NA), n_draws = 20L, ...)
  expect_identical(f(sp, cpus = 4L), d1)
  expect_identical(f(Matrix::t(sp), margin = 2L, cpus = 4L), d1)

#})
