# (Validation tier. The build tier's tests/full/build/test-log_ratio_plots.r has the rest.)

#test_that("log_ratio_plots", {

  # log_ratio_features() against Qurro 0.9.0's autoselection, and the log
  # ratios of its features against qarcoal() and the sample plot's
  # computeBalance() (data-raw/expected/log_ratio_plots.r, .py, .js); the
  # rankings that each result defines; the mieco_log_ratio class; and the
  # rank and log-ratio plots, drawn on a null device.

  ref <- readRDS(file.path('..', 'expected', 'log_ratio_plots.rds'))

  plain <- function (v) { attributes(v) <- NULL; v }


  # -----------------------------------------------------------------------
  # Qurro's autoselection and log ratios
  # -----------------------------------------------------------------------

  max_q <- 0
  max_b <- 0
  for (cs in ref$cases) {

    # Qurro's rank plot keeps every ranked feature, in the ranking's order.
    expect_identical(cs$qurro_features, names(cs$ranking), info = cs$id)

    # The same features, in the same order: Qurro returns the top n in
    # ascending order, mieco the largest first.
    sel <- log_ratio_features(cs$ranking, cs$n)
    expect_identical(sel$numerator, rev(cs$top), info = cs$id)
    expect_identical(sel$denominator, cs$bot,    info = cs$id)

    # Their log ratio without a pseudocount: NA exactly where Qurro drops a
    # sample.
    lr <- suppressWarnings(log_ratio(ref$tables[[cs$table]], sel$numerator, sel$denominator, pseudocount = 0))
    expect_identical(names(lr), names(cs$qarcoal), info = cs$id)
    expect_identical(is.na(plain(lr)), is.na(plain(cs$qarcoal)), info = cs$id)
    expect_identical(is.na(plain(lr)), is.na(plain(cs$balance)), info = cs$id)
    max_q <- max(max_q, abs(plain(lr) - plain(cs$qarcoal)), na.rm = TRUE)
    max_b <- max(max_b, abs(plain(lr) - plain(cs$balance)), na.rm = TRUE)
  }
  # qarcoal()'s log(N / D) differs only where numpy's log() and C's differ
  # by an ulp; computeBalance()'s log(N) - log(D) rounds differently.
  expect_true(max_q < 1e-16)
  expect_true(max_b < 1e-14)


  # The rankings that mieco's results define are those Qurro was given.
  x    <- ref$tables$da
  meta <- ref$meta

  fit_dm <- dirmult_ttest(x, meta$grp, contrast = c('a', 'b'), n_draws = 64L, seed = 1L, cpus = 1L)
  ord <- pca(x, norm = 'clr', pseudocount = 0.5)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    xs  <- Matrix::Matrix(x, sparse = TRUE)
    sel <- log_ratio_features(fit_dm, 5)
    expect_identical(do.call(log_ratio, c(list(xs), sel)), do.call(log_ratio, c(list(x), sel)))
    expect_identical(
      log_ratio_features(pca(xs, norm = 'clr', pseudocount = 0.5), 5),
      log_ratio_features(ord, 5) )
  }

#})
