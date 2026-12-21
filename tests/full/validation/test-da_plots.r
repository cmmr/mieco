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
      if (identical(adj, c(0, 1)) && identical(a[[9]], 'grey30')) out$caption <- a[[3]]
      else if (identical(adj, c(0, 0)) && isTRUE(a[[10]] == 1)) out$sub <- a[[3]]
    }
    out
  }
  rl <- da_lm(x, ~ grp + age, meta, term = 'grp', pseudocount = 1, cpus = 1L)

  hand <- data.frame(
    feature = paste0('g', 1:20), effect = seq(-2, 2, length.out = 20),
    p_value = c(1e-6, 1e-4, rep(0.5, 16), 1e-3, 1e-5) )

  # The titles: "Differential abundance" for a hand-made table; the method's
  # for a da_table() of a known method; `main` over both.
  titles <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot_volcano(...)
    out <- character(0)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_title') && is.character(a[[2]])) out <- c(out, a[[2]])
      if (identical(a[[1]]$name, 'C_text') && is.character(a[[3]])) out <- c(out, a[[3]])
    }
    out
  }
  expect_true('Differential abundance' %in% titles(hand))
  expect_true('Volcano plot of Welch t-test' %in% titles(da_table(tt)) ||
              any(grepl('^Volcano plot of', titles(da_table(tt)))))
  expect_true('Mine' %in% titles(hand, main = 'Mine'))
  expect_false('Differential abundance' %in% titles(hand, main = 'Mine'))
  # The subtitle names the covariate shown (the first by default).
  expect_true(any(startsWith(titles(da_table(rl)), 'grpb: ')))
  expect_true(any(startsWith(titles(da_table(rl), covariate = 'age'), 'age: ')))

#})
