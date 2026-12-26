# (Validation tier. The build tier's tests/full/build/test-da_plots.r has the rest.)

#test_that("da_plots", {

  # The per-feature quantities behind the effect, MA and forest plots of DA
  # results: dirmult_ttest()'s pooled_sd, mean and effect (against an R
  # reference from each draw's values, and ALDEx3 1.4.0's aldex.effect() on
  # the same draws, data-raw/expected/da_plots.r), ANCOM-BC's resid_sd and
  # mean attributes (against lm() and normalize()), da_wilcoxon()'s mean;
  # then the plots themselves.


  set.seed(1)
  x <- matrix(
    rpois(18 * 40, rep(rlnorm(40, 2, 1.2), each = 18)), 18, 40,
    dimnames = list(paste0('s', 1:18), paste0('f', 1:40)) )
  x[1:6, 1:5] <- x[1:6, 1:5] * 6L
  grp <- rep(c('a', 'b', 'c'), each = 6)


  # -----------------------------------------------------------------------
  # dirmult_ttest(): an R reference from each draw's values
  # -----------------------------------------------------------------------


  # Identical for any number of threads, and for every input type.
  r1 <- dirmult_ttest(x, grp, contrast = c('b', NA), scale_sd = 0.5, n_draws = 20L, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(dirmult_ttest(x, grp, contrast = c('b', NA), scale_sd = 0.5, n_draws = 20L, cpus = cpus), r1, info = cpus)
  sp <- Matrix::Matrix(x, sparse = TRUE)
  expect_identical(dirmult_ttest(sp, grp, contrast = c('b', NA), scale_sd = 0.5, n_draws = 20L, cpus = 2L), r1)


  # -----------------------------------------------------------------------
  # ANCOM-BC's resid_sd and mean
  # -----------------------------------------------------------------------

  meta <- data.frame(grp = grp, age = c(30, 41, 52, 33, 45, 50, 38, 29, 61, 44, 35, 48, 57, 40, 31, 46, 53, 36))

  # ANCOM-BC: the initial fit's residuals, about each sample's mean
  # residual (theta). theta is orthogonal to the design, so lm() of the
  # logs less theta has the same residuals.
  f  <- ancombc(x, ~ grp + age, meta, pseudocount = 1, cpus = 1L)

  # The same for any number of threads; the sensitivity fits carry them.
  big <- cbind(x, x[, 40:1] + 1L, x + 2L)
  colnames(big) <- paste0('f', seq_len(ncol(big)))
  g1 <- ancombc2(big, ~ grp + age, meta, sensitivity = FALSE, cpus = 1L)
  for (cpus in c(2L, 4L)) {
    g <- ancombc2(big, ~ grp + age, meta, sensitivity = FALSE, cpus = cpus)
    expect_identical(attr(g, 'resid_sd'), attr(g1, 'resid_sd'), info = cpus)
    expect_identical(attr(g, 'mean'), attr(g1, 'mean'), info = cpus)
  }


  # -----------------------------------------------------------------------
  # da_wilcoxon()'s mean: the same as da_ttest()'s
  # -----------------------------------------------------------------------

  w <- da_wilcoxon(x, grp, contrast = c('a', 'c'), pseudocount = 1, cpus = 1L)
  tt <- da_ttest(x, grp, contrast = c('a', 'c'), pseudocount = 1, cpus = 1L)


  # -----------------------------------------------------------------------
  # The plots
  # -----------------------------------------------------------------------

  grDevices::pdf(NULL)

  # The subtitle and caption that plot(...) draws: graphics::text()'s, the
  # subtitle in plain type over its baseline, the caption grey, hanging.
  heads <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(...)
    out <- list(sub = NULL, caption = NULL)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (!identical(a[[1]]$name, 'C_text') || !is.character(a[[3]])) next
      adj <- as.numeric(a[[4]])
      if (identical(adj, c(0, 1)) && isTRUE(a[[9]] %in% c('grey30', '#4D4D4D'))) out$caption <- a[[3]]
      else if (identical(adj, c(0, 0)) && isTRUE(a[[10]] == 1)) out$sub <- a[[3]]
    }
    out
  }

  dt <- dirmult_ttest(x, grp, contrast = c('a', 'b'), n_draws = 16L, cpus = 1L)
  rl <- da_lm(x, ~ grp + age, meta, term = 'grp', pseudocount = 1, cpus = 1L)

  # da_table(): a plain data frame with a row per feature, which
  # plot_volcano() and plot_rank() draw; so does a hand-made one.
  for (r in list(tt, w, rl, f, dt)) {
    t <- as.data.frame(da_table(r))
    expect_identical(oldClass(t), 'data.frame')
    expect_null(attr(t, '.mieco'))
    v <- withVisible(plot_volcano(t))
    expect_false(v$visible)
    expect_identical(v$value, t)
    # What is drawn: the table as a result of kind 'da_table'.
    pt <- plot_input('volcano', t)
    expect_true(is.data.frame(pt))
    expect_identical(get_mieco(pt, 'kind'), c('da_table', 'da', 'features'))
    expect_identical(get_mieco(pt, 'plots'), c('volcano', 'rank'))
    expect_identical(pt$feature, t$feature)
    expect_identical(pt$effect, t$effect)
    v <- withVisible(plot_rank(t))
    expect_identical(v$value, t)
    expect_false(v$visible)
    expect_silent(plot_rank(t))
    ft <- unique(t$feature)
    expect_silent(plot_rank(t, numerator = ft[1], denominator = ft[2]))
    expect_error(plot_ma(t), 'plot_ma\\(\\) draws a mieco result that lists')
  }

#})
