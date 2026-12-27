# (Validation tier. The build tier's tests/full/build/test-log_ratio_plots.r has the rest.)

#test_that("log_ratio_plots", {

source('../figure_parts.r', local = TRUE)
lr_caption <- function (x) figure_text('caption', x, 'log_ratio')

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
  fit_bc <- ancombc2(x, ~ grp + age, meta, term = 'grp')
  fit_lm <- da_lm(x, ~ grp + age, meta, term = 'grp', pseudocount = 0.5)
  fit_ld <- linda(x, ~ grp + age, meta, term = 'grp')
  ord <- pca(x, norm = 'clr', pseudocount = 0.5)
  expect_identical(rank_source(ord, axes = 2L)$axis, 'PC2')
  if (requireNamespace('Matrix', quietly = TRUE)) {
    xs  <- Matrix::Matrix(x, sparse = TRUE)
    sel <- log_ratio_features(fit_dm, 5)
    expect_identical(do.call(log_ratio, c(list(xs), sel)), do.call(log_ratio, c(list(x), sel)))
    expect_identical(
      log_ratio_features(pca(xs, norm = 'clr', pseudocount = 0.5), 5),
      log_ratio_features(ord, 5) )
  }


  # -----------------------------------------------------------------------
  # log_ratio_features(): exact cases and errors
  # -----------------------------------------------------------------------


  # ANCOM-BC's NaN estimates are left out.
  fit_nan <- fit_bc
  fit_nan$log_fc[fit_nan$covariate == 'grpb'][1:3] <- NaN

  # rpca_phylo(): the tips only, with a message.
  op <- rpca_phylo(mieco::ex_counts, mieco::ex_tree, n_axes = 2)


  # -----------------------------------------------------------------------
  # The log_ratio kind
  # -----------------------------------------------------------------------

  lr <- log_ratio(iris[, 1:4], 'Petal.Width', c('Sepal.Length', 'Sepal.Width'))
  bl <- balance(iris[, 1:4], 3:4, 1:2)
  expect_identical(attr(lr, '.mieco')$plots, 'log_ratio')


  # -----------------------------------------------------------------------
  # Rank plots
  # -----------------------------------------------------------------------

  grDevices::pdf(NULL)
  set.seed(1)
  seed <- .Random.seed

  invisibly <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }

  # Every DA result with a signed effect, and ordinations with loadings.
  sel <- log_ratio_features(fit_dm, 3)
  expect_true(invisibly(fit_dm, 'rank'))
  expect_true(invisibly(fit_dm, type = 'rank', numerator = sel$numerator, denominator = sel$denominator))
  expect_true(invisibly(fit_dm, type = 'rank', labels = 0, main = 'x', ylim = c(-5, 5)))
  expect_true(invisibly(fit_bc, type = 'rank'))
  expect_true(invisibly(fit_bc, 'rank', 'age', numerator = 'f1', denominator = 2:3))
  expect_true(invisibly(fit_nan, type = 'rank'))
  expect_true(invisibly(ancombc(x, ~ grp, meta, pseudocount = 0.5), type = 'rank'))
  expect_true(invisibly(da_ttest(x, meta$grp, pseudocount = 0.5), 'rank'))
  expect_true(invisibly(da_wilcoxon(x, meta$grp, pseudocount = 0.5), 'rank'))
  expect_true(invisibly(fit_lm, type = 'rank'))
  expect_true(invisibly(fit_lm, 'age', type = 'rank', numerator = sel$numerator))
  expect_true(invisibly(fit_ld, type = 'rank', denominator = c(TRUE, rep(FALSE, 39))))
  expect_true(invisibly(ord, type = 'rank'))
  expect_true(invisibly(ord, type = 'rank', axes = 2, numerator = 'f1', denominator = 'f2'))
  expect_true(invisibly(ord, type = 'rank', loadings = 0, legend = NULL, numerator = 'f1'))
  expect_true(invisibly(rpca(x), type = 'rank'))
  expect_true(invisibly(op, type = 'rank', numerator = 'n7'))
  expect_true(invisibly(rda(iris[, 1:4], data = iris, formula = ~ Species), type = 'rank'))

  # Other types of an ordination are still plot.default()'s.
  # (plot() called directly: a named `type` passed on through `...` reads
  # as positional.)
  v <- withVisible(plot(ord, type = 'n'))
  v <- withVisible(plot(ord, type = 'p', axes = c(2, 1)))
  expect_true(invisibly(ord))

  # Errors.
  expect_error(
    plot(pcoa(bray(x)), type = 'rank'),
    'plot_rank() cannot draw a result of pcoa(), which has plot_scatter().',
    fixed = TRUE, class = 'mieco_input_error' )
  expect_error(core_figure(pcoa(bray(x)), 'rank'), 'no feature loadings')
  expect_error(plot(fit_dm, 'rank', numerator = 'f1', denominator = c('f2', 'f1')),
    "must not share features, but they share 1 feature: 'f1'")
  expect_error(plot(fit_dm, 'rank', numerator = c('f1', 'f2'), denominator = c('f2', 'f1')),
    "they share 2 features: 'f1', 'f2'")
  expect_error(plot(fit_dm, 'rank', numerator = 'zz'), "`numerator` names a feature not in the result: 'zz'")
  expect_error(plot(ord, type = 'rank', denominator = 99), '`denominator` has an index outside 1 to 40 \\(the result has 40 features\\)')
  expect_error(plot(fit_dm, type = 'x'), '`type` must be')
  expect_error(plot(fit_bc, type = 'x'), '`type` must be')
  expect_error(plot(fit_dm, 'volcano', numerator = 'f1'), 'are for `type = "rank"`')
  expect_error(plot(ord, numerator = 'f1'), 'are for `type = "rank"`')
  expect_error(plot(ord, type = 'rank', axes = 9), '`axes` must be an axis number from 1 to')


  # -----------------------------------------------------------------------
  # Log-ratio plots
  # -----------------------------------------------------------------------

  expect_true(invisibly(lr))
  expect_true(invisibly(lr, 'Species', iris))
  expect_true(invisibly(lr, 'Sepal.Length', iris))
  expect_true(invisibly(lr, iris$Species, col = c('red', 'green', 'blue'), pch = 1:3, legend = NULL))
  expect_true(invisibly(lr, iris$Species == 'setosa', main = 'x', ylab = 'y'))
  expect_true(invisibly(bl, iris$Species))
  sp <- factor(iris$Species, levels = c('virginica', 'setosa', 'versicolor', 'other'))
  expect_true(invisibly(lr, sp))
  # Colours and symbols: per sample or for all against a numeric variable;
  # for all with no groups; one per group in the legend.
  expect_true(invisibly(lr, 'Sepal.Length', iris, col = as.integer(iris$Species), pch = rep(1:3, 50)))
  expect_true(invisibly(lr, 'Sepal.Length', iris, col = 'red', pch = 2))
  expect_true(invisibly(lr, col = 'red', pch = 2))
  expect_true(invisibly(lr, iris$Species, pch = 1:3))

  # Undefined values are left out and counted.
  xz <- rbind(s1 = c(1, 2, 3, 4), s2 = c(0, 0, 3, 4), s3 = c(5, 1, 0, 0), s4 = c(2, 2, 2, 2))
  colnames(xz) <- c('a', 'b', 'c', 'd')
  z  <- suppressWarnings(log_ratio(xz, c('a', 'b'), c('c', 'd'), pseudocount = 0))
  expect_true(invisibly(z, c('x', 'x', 'y', 'y')))
  expect_true(invisibly(z, c(1, 2, 3, 4)))
  # Drawn under the plot, in grey; no subtitle.
  grDevices::pdf(NULL)
  grDevices::dev.control('enable')
  plot(z, c('x', 'x', 'y', 'y'))
  txt <- list()
  for (cl in grDevices::recordPlot()[[1]])
    if (identical(cl[[2]][[1]]$name, 'C_text')) txt[[length(txt) + 1L]] <- cl[[2]]
  grDevices::dev.off()
  cap <- Filter(function (a) identical(a[[9]], '#4D4D4D') && identical(as.numeric(a[[4]]), c(0, 1)), txt)
  expect_identical(lapply(cap, `[[`, 3L), list(lr_caption(z)))
  expect_false(any(vapply(txt, function (a) identical(as.numeric(a[[4]]), c(0, 0)), TRUE)))

  # The spread within a box: by value, from the golden ratio, no RNG.
  w  <- z
  sp <- local({ v <- c(3, 1, 2, 5); w[] <- v; figure_marks(figure_of(w, 'log_ratio', groups = c('x', 'x', 'x', 'y')), 'samples')[[1]] })
  expect_identical(sp$y, c(3, 1, 2, 5))
  expect_equal(sp$x, c(
    1 + 0.6 * ((3 * 0.618034) %% 1 - 0.5), 1 + 0.6 * ((1 * 0.618034) %% 1 - 0.5),
    1 + 0.6 * ((2 * 0.618034) %% 1 - 0.5), 2 + 0.6 * ((1 * 0.618034) %% 1 - 0.5) ))

  # Nothing touched R's random number generator.
  expect_identical(.Random.seed, seed)

#})
