# (Validation tier. The build tier's tests/full/build/test-deseq2.r has the rest.)

#test_that("deseq2", {

  # deseq2(): DESeq2 1.42.1, apeglm 1.24.0 and PyDESeq2 0.6.0
  # (data-raw/expected/deseq2.r and .py) on the cases described there.
  # The references' dispersion optimizers stop short of the optimum that
  # mieco solves for, so the dispersions are compared through their
  # likelihood, and everything downstream exactly by injecting the
  # references' own dispersions and size factors (deseq2_details()).

  ref <- readRDS(file.path('..', 'expected', 'deseq2.rds'))
  dd  <- mieco:::deseq2_details

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  run <- function (case, ..., inject = FALSE) {
    args <- utils::modifyList(
      list(formula = ~ g, data = ref[[paste0(case, '_meta')]], norm = 'rle', alpha = 0.1, cpus = 1L),
      list(...) )
    args <- c(list(ref[[paste0(case, '_counts')]]), args)
    if (inject) {
      args$dispersions  <- ref[[paste0(case, '_mcols')]]$dispersion
      args$size_factors <- ref[[paste0(case, '_sf')]]$sf
    }
    do.call(dd, args)
  }
  rows <- function (f, cov) f$result[f$result$covariate == cov, ]


  # -----------------------------------------------------------------------
  # The trend and the prior from DESeq2's own gene-wise dispersions.
  # -----------------------------------------------------------------------


  # Two residual degrees of freedom: DESeq2 simulates; mieco's maximum
  # likelihood estimate under the same model is close (and warns).
  mc <- ref$i_mcols
  expect_warning(pr <- mieco:::deseq2_prior(mc$dispGeneEst, mc$dispFit, mc$allZero, 4L, 2L), 'by simulation')
  expect_true(abs(pr$prior_var / ref$i_info[['prior_var']] - 1) < 0.1)


  # -----------------------------------------------------------------------
  # With DESeq2's dispersions and size factors: coefficients, standard
  # errors, statistics, p-values, Cook's distances and the independent
  # filter equal DESeq2's. Features where IRLS fails (DESeq2 then uses
  # optim()) agree at optim()'s tolerance.
  # -----------------------------------------------------------------------

  inj <- list(
    a = list(f = run('a', inject = TRUE), covs = c(gb = 'gb')),
    b = list(f = run('b', formula = ~ g + x, norm = 'rle_poscounts', inject = TRUE), covs = c(gb = 'gb', gc = 'gc', x = 'x')),
    c = list(f = run('c', inject = TRUE), covs = c(gB = 'gB', gC = 'gC')),
    f = list(f = run('f', inject = TRUE), covs = c(gb = 'gb', gc = 'gc')) )
  inj$d <- NULL
  for (cs in c('a', 'b', 'c', 'f')) {
    f  <- inj[[cs]]$f
    mc <- ref[[paste0(cs, '_mcols')]]
    ok <- mc$betaIter < 100
    cf <- grep('^(Intercept|g_|x$)', names(mc), value = TRUE)
    expect_true(maxrel(f$B$beta[ok, ] / log(2), as.matrix(mc[ok, cf])) < 1e-9, info = cs)
    expect_true(maxrel(f$B$se[ok, ] / log(2), as.matrix(mc[ok, paste0('SE_', cf)])) < 1e-12, info = cs)
    expect_true(maxrel(f$B$beta[!ok, ] / log(2), as.matrix(mc[!ok, cf])) < 2e-3, info = cs)
    expect_true(maxrel(f$B$deviance[ok], mc$deviance[ok]) < 1e-10, info = cs)
    expect_identical(f$B$iter[ok], as.integer(mc$betaIter[ok]), info = cs)
    if (cs != 'c') {
      expect_true(maxrel(f$B$max_cooks[ok], mc$maxCooks[ok]) < 1e-10, info = cs)
      expect_identical(is.na(f$B$max_cooks), is.na(mc$maxCooks), info = cs)
    }
    for (cv in names(inj[[cs]]$covs)) {
      o <- rows(f, cv)
      r <- ref[[paste0(cs, '_res_', cv)]]
      expect_true(maxrel(o$log2_fc[ok], r$log2FoldChange[ok]) < 1e-9, info = paste(cs, cv))
      expect_true(maxrel(o$lfc_se[ok], r$lfcSE[ok]) < 1e-12, info = paste(cs, cv))
      expect_true(maxrel(o$stat[ok], r$stat[ok]) < 1e-9, info = paste(cs, cv))
      expect_true(maxrel(o$p_value[ok], r$pvalue[ok], 1e-300) < 1e-8, info = paste(cs, cv))
      expect_true(maxrel(o$p_adjusted[ok], r$padj[ok], 1e-300) < 1e-8, info = paste(cs, cv))
      expect_identical(is.na(o$p_value), is.na(r$pvalue), info = paste(cs, cv))
      expect_identical(is.na(o$p_adjusted), is.na(r$padj), info = paste(cs, cv))
      flt <- ref[[paste0(cs, '_filter_', cv)]]
      k <- match(cv, inj[[cs]]$covs)
      expect_true(maxrel(f$filter[[k]]$threshold, flt$threshold[[1]]) < 1e-12, info = paste(cs, cv))
      expect_identical(unname(f$filter[[k]]$rejections), as.numeric(flt$num_rej), info = paste(cs, cv))
      expect_true(maxrel(f$filter[[k]]$thetas, flt$theta) < 1e-14, info = paste(cs, cv))
    }
  }


  # -----------------------------------------------------------------------
  # lowess() equals R's (windows of at least 4 points; with fewer, every
  # local fit interpolates and R's robustness weights follow rounding).
  # -----------------------------------------------------------------------

  set.seed(1)


  # -----------------------------------------------------------------------
  # Threads, input types, margin, and the wrapper.
  # -----------------------------------------------------------------------

  set.seed(3)
  nb <- 24; Db <- 1200
  gb <- rep(c('u', 'v', 'w'), length.out = nb)
  mb <- exp(stats::rnorm(Db, log(40), 1.3))
  big <- matrix(stats::rnbinom(nb * Db, mu = rep(mb, each = nb), size = rep(1 / (0.05 + 2 / mb), each = nb)), nb, Db)
  big[gb == 'v', 1:60] <- big[gb == 'v', 1:60] * 3
  big[matrix(stats::runif(nb * Db) < 0.15, nb, Db)] <- 0
  big[5, 61:70] <- big[5, 61:70] * 30 + 200
  dimnames(big) <- list(sprintf('s%02d', 1:nb), sprintf('t%04d', 1:Db))
  bmeta <- data.frame(g = gb, z = stats::rnorm(nb), row.names = rownames(big))
  b1 <- deseq2(big, ~ g + z, bmeta, shrink = 'apeglm', cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(deseq2(big, ~ g + z, bmeta, shrink = 'apeglm', cpus = cpus), b1, info = cpus)
  b8 <- deseq2(big, ~ g, bmeta, norm = 'iterate', min_replicates = 7, cpus = 1L)
  expect_identical(deseq2(big, ~ g, bmeta, norm = 'iterate', min_replicates = 7, cpus = 4L), b8)
  expect_true(any(attr(b8, 'refitted')))

  x  <- ref$f_counts
  m  <- ref$f_meta
  r0 <- deseq2(x, ~ g, m, cpus = 2L)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(deseq2(Matrix::Matrix(x, sparse = TRUE), ~ g, m, cpus = 2L), r0)
    expect_identical(no_mieco(deseq2(Matrix::Matrix(t(x), sparse = TRUE), ~ g, m, margin = 2L, cpus = 2L)), no_mieco(r0))
  }


  # -----------------------------------------------------------------------
  # Options.
  # -----------------------------------------------------------------------

  rm <- deseq2(x, ~ g, m, fit_type = 'mean', cpus = 1L)


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------


  # A trend that a0 + a1 / mean doesn't capture falls back to the mean.
  set.seed(5)
  # Dispersions rising with the mean: a1 < 0 (-0.0026). Constant ones gave
  # a1 = 0 only to rounding, whose sign depends on the BLAS (ATLAS: > 0).
  expect_identical(mieco:::deseq2_step(0L, c(1e-3, 2e-3, 3e-3), c(1, 2, 3), rep(FALSE, 3), FALSE)$status, 1L)


  # -----------------------------------------------------------------------
  # Attributes, print and plot.
  # -----------------------------------------------------------------------

  expect_identical(names(b1)[10:11], c('log2_fc_shrunk', 'lfc_se_shrunk'))
  grDevices::pdf(NULL)
  # Statistics in the subtitle, notes in the caption (grey): the texts the
  # plot draws with text() or mtext(), sorted by colour.
  heads <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    out <- list(sub = character(0), caption = character(0))
    for (cl in grDevices::recordPlot()[[1]]) {
      a  <- cl[[2]]
      nm <- a[[1]]$name
      if (!nm %in% c('C_text', 'C_mtext')) next
      lab <- if (nm == 'C_text') a[[3]] else a[[2]]
      col <- if (nm == 'C_text') a[[9]] else a[[10]]
      k   <- if (isTRUE(col %in% c('grey30', '#4D4D4D'))) 'caption' else 'sub'
      if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
    }
    out
  }
  expect_silent(plot(b1, type = 'ma'))
  expect_silent(plot(b1, type = 'forest', shrunk = FALSE))

#})
