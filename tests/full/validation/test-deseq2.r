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
  X_of <- function (meta, f) { X <- stats::model.matrix(f, meta); attributes(X) <- list(dim = dim(X)); X }
  ctl_of <- function (n, X) c(1e-8, max(10, n), 0.5, 1e-6 / log(2)^2, 1e-8, 100,
                              nrow(unique(X)) == ncol(X))
  cr  <- function (K, sf, X, d) .Call(mieco:::C_deseq2_cr, K, 1L, sf, X, ctl_of(nrow(K), X), d)$value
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
  for (k in 1:300) {
    n <- sample(c(8:30, 50, 100), 1)
    f <- sample(c(1/5, 2/3, 1, 0.3, 0.5), 1)
    if (floor(f * n + 1e-7) < 4) next
    x <- sort(switch(k %% 3 + 1, stats::runif(n), (1:n) / n, round(stats::runif(n) * 20) / 20))
    y <- switch(k %% 4 + 1, stats::rnorm(n) + 3 * x, round(50 * x + stats::rnorm(n) * 3),
                stats::rpois(n, 30), cumsum(stats::rnorm(n)))
    it <- sample(0:4, 1)
    d  <- if (k %% 2) 0.01 * diff(range(x)) else 0
    a  <- stats::lowess(x, y, f = f, iter = it, delta = d)$y
    b  <- mieco:::deseq2_lowess(x, y, f, it, d)
    expect_true(max(abs(a - b) / (abs(a) + 1)) < 1e-10, info = k)
  }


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
  bl <- deseq2_lrt(big, ~ g + z, bmeta, reduced = ~ z, cpus = 1L)
  expect_identical(deseq2_lrt(big, ~ g + z, bmeta, reduced = ~ z, cpus = 4L), bl)

  x  <- ref$f_counts
  m  <- ref$f_meta
  r0 <- deseq2(x, ~ g, m, cpus = 2L)
  expect_identical(no_mieco(deseq2(t(x), ~ g, m, margin = 2L, cpus = 2L)), no_mieco(r0))
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(deseq2(Matrix::Matrix(x, sparse = TRUE), ~ g, m, cpus = 2L), r0)
    expect_identical(no_mieco(deseq2(Matrix::Matrix(t(x), sparse = TRUE), ~ g, m, margin = 2L, cpus = 2L)), no_mieco(r0))
  }
  xi <- x; storage.mode(xi) <- 'integer'
  expect_identical(deseq2(xi, ~ g, m, cpus = 2L), r0)

  expect_identical(da_test(x, 'deseq2', formula = ~ g, data = m, cpus = 2L), r0)
  expect_identical(da_test(x, 'DESeq2', 'g', m, cpus = 2L), deseq2(x, groups = 'g', data = m, cpus = 2L))
  expect_identical(match_da_test('PyDESeq2')$id, 'deseq2')
  expect_identical(match_da_test('deseq')$id, 'deseq2')
  expect_identical(deseq2(x, groups = m$g, cpus = 1L)$p_value, deseq2(x, ~ g, m, cpus = 1L)$p_value)
  expect_identical(deseq2(x, 'g', m, cpus = 1L)$p_value, deseq2(x, ~ g, m, cpus = 1L)$p_value)
  # Size factors given as `norm`.
  expect_identical(deseq2(x, ~ g, m, norm = attr(r0, 'size_factors'), cpus = 2L)$p_value, r0$p_value)


  # -----------------------------------------------------------------------
  # Options.
  # -----------------------------------------------------------------------

  ra <- deseq2(x, ~ g, m, cooks = FALSE, independent_filter = FALSE, p_adjust = 'holm', cpus = 1L)
  expect_false(anyNA(ra$p_adjusted[1:190]))
  expect_true(all(is.na(attr(ra, 'filter_threshold'))))
  expect_identical(ra$p_adjusted[ra$covariate == 'gb'], stats::p.adjust(ra$p_value[ra$covariate == 'gb'], 'holm'))
  rh <- deseq2(x, ~ g, m, p_adjust = 'holm', cpus = 1L)
  expect_true(all(is.finite(attr(rh, 'filter_threshold'))))
  rm <- deseq2(x, ~ g, m, fit_type = 'mean', cpus = 1L)
  expect_identical(attr(rm, 'fit_type'), 'mean')
  expect_identical(names(attr(rm, 'trend')), 'mean')
  expect_false(isTRUE(all.equal(rm$p_value, r0$p_value)))
  rn <- deseq2(ref$c_counts, ~ g, ref$c_meta, refit_outliers = FALSE, cpus = 1L)
  expect_false(any(attr(rn, 'refitted')))
  expect_true(sum(attr(rn, 'cooks_outlier')[1:8]) >= 4)
  ri <- deseq2(ref$c_counts, ~ g, ref$c_meta, min_replicates = Inf, cpus = 1L)
  expect_identical(no_mieco(ri), no_mieco(rn))


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # A feature zero everywhere: NA results, base mean 0; one non-zero in a
  # single sample: finite.
  xz <- x; xz[, 1] <- 0; xz[, 2] <- 0; xz[3, 2] <- 7
  rz <- deseq2(xz, ~ g, m, cpus = 1L)
  z1 <- rz[rz$feature == 'F001', ]
  expect_true(all(z1$base_mean == 0) && all(is.na(z1$log2_fc)) && all(is.na(z1$p_value)) && !any(z1$reject))
  expect_true(is.na(attr(rz, 'dispersion')[['F001']]))
  expect_true(all(is.finite(rz$log2_fc[rz$feature == 'F002'])))
  expect_true(all(rz$base_mean[rz$feature == 'F002'] > 0))

  # Every feature with a zero and norm = 'rle'.
  xr <- x; xr[1, ] <- 0; xr[1, 1] <- 3
  xr[2, 1] <- 0
  expect_error(deseq2(xr, ~ g, m, norm = 'rle'), 'rle_poscounts')
  expect_true(is_mieco(suppressWarnings(deseq2(xr, ~ g, m, cpus = 1L)), 'deseq2'))

  # No replicates: as many samples as design columns.
  expect_error(deseq2(x[1:3, ], groups = c('a', 'b', 'c')), 'more samples than design columns')

  # A trend that a0 + a1 / mean doesn't capture falls back to the mean.
  set.seed(5)
  xc <- matrix(stats::rnbinom(10 * 200, mu = rep(exp(stats::runif(200, 1, 8)), each = 10), size = 4), 10, 200)
  xc[matrix(stats::runif(2000) < 0.3, 10, 200)] <- 0
  expect_warning(rc <- deseq2(xc, groups = rep(c('a', 'b'), 5), cpus = 1L), 'local fit')
  expect_identical(attr(rc, 'fit_type'), 'mean')
  # Dispersions rising with the mean: a1 < 0 (-0.0026). Constant ones gave
  # a1 = 0 only to rounding, whose sign depends on the BLAS (ATLAS: > 0).
  expect_null(mieco:::deseq2_parametric(c(1e-3, 2e-3, 3e-3), c(1, 2, 3)))

  # Argument checks.
  expect_error(deseq2(x, ~ g, m, fit_type = 'local'), 'fit_type')
  expect_error(deseq2(x, ~ g, m, test = 'nope'), 'test')
  expect_error(deseq2(x, ~ g, m, shrink = 'normal'), 'shrink')
  expect_error(deseq2(x, ~ g, m, p_adjust = 'nope'), 'p_adjust')
  expect_error(deseq2(x, ~ g, m, min_replicates = 0), 'min_replicates')
  expect_error(deseq2(x, ~ g, m, reduced = ~ 1), 'unused argument')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = ~ 1, lfc_threshold = 1), 'unused argument')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = 'nope ~ ~'), 'formula')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = 3), 'formula')
  m3 <- data.frame(g = m$g, z = stats::rnorm(18), w = stats::rnorm(18))
  expect_identical(unique(deseq2_lrt(x, ~ g + z, m3, reduced = ~ 1, cpus = 1L)$covariate), 'g + z')
  expect_error(deseq2(x, ~ g, m, contrast = c('b', 'b')), 'contrast')
  expect_identical(attr(deseq2(x, ~ g, m, norm = 'tmm', cpus = 1L), 'norm'), 'tmm')


  # More paths: an LRT reporting a contrast; reduced formulas with a left
  # side or rank deficient; contrast levels of `groups`; counts that aren't
  # numeric, or logical; no variation beyond Poisson; the filter with no
  # p-values or mostly empty features; shrinkage of refitted features.
  lc <- deseq2_lrt(x, ~ g, m, reduced = ~ 1, contrast = c('c', 'b'), cpus = 1L)
  wc <- deseq2(x, ~ g, m, contrast = c('c', 'b'), cpus = 1L)
  expect_identical(lc$log2_fc, wc$log2_fc)
  expect_identical(unique(lc$covariate), 'g')
  expect_error(deseq2(x, groups = 'g', data = m, contrast = c('b', 'zz')), 'two levels of `g`')
  f0 <- mieco:::deseq2_filter(rep(NA_real_, 5), 1:5, 0.1, 'BH')
  expect_true(all(is.na(f0$p_adjusted)) && is.na(f0$threshold))
  f1 <- mieco:::deseq2_filter(c(0.01, 0.2, rep(NA, 98)), c(5, 6, rep(0, 98)), 0.1, 'BH')
  expect_identical(f1$theta, 0.98)
  cs <- deseq2(ref$c_counts, ~ g, ref$c_meta, shrink = 'apeglm', cpus = 1L)
  expect_true(all(is.finite(cs$log2_fc_shrunk[cs$feature %in% names(which(attr(cs, 'refitted')))])))
  Kc <- ref$a_counts; Kc[, 1] <- 0
  Xc <- X_of(ref$a_meta, ~ g)
  expect_true(is.nan(cr(Kc, ref$a_sf$sf, Xc, rep(0.1, ncol(Kc)))[[1]]))


  # -----------------------------------------------------------------------
  # Attributes, print and plot.
  # -----------------------------------------------------------------------

  expect_identical(class(r0), c('mieco', 'data.frame'))
  expect_identical(get_mieco(r0, 'kind'), c('deseq2', 'da', 'features'))
  expect_identical(names(r0), c('feature', 'covariate', 'base_mean', 'log2_fc', 'lfc_se', 'stat',
                                'p_value', 'p_adjusted', 'reject'))
  expect_identical(unique(r0$covariate), c('gb', 'gc'))
  expect_identical(attr(r0, 'method'), 'deseq2')
  expect_identical(attr(r0, 'log_base'), 2)
  expect_identical(attr(r0, 'alpha'), 0.05)
  expect_identical(attr(r0, 'p_adjust'), 'BH')
  expect_identical(attr(r0, 'norm'), 'rle_poscounts')
  expect_identical(attr(r0, 'test'), 'wald')
  expect_identical(attr(r0, 'fit_type'), 'parametric')
  expect_identical(names(attr(r0, 'trend')), c('a0', 'a1'))
  expect_identical(names(attr(r0, 'filter_threshold')), c('gb', 'gc'))
  for (a in c('dispersion', 'disp_gene', 'disp_trend', 'disp_map', 'disp_outlier',
              'cooks_outlier', 'refitted', 'converged', 'mean'))
    expect_identical(names(attr(r0, a)), colnames(x), info = a)
  expect_identical(r0$reject, !is.na(r0$p_adjusted) & r0$p_adjusted < 0.05)
  expect_null(attr(r0, 'display'))
  expect_true(is.list(attr(r0, '.mieco')))
  expect_true(any(grepl('DESeq2', utils::capture.output(print(r0)))))
  expect_identical(names(b1)[10:11], c('log2_fc_shrunk', 'lfc_se_shrunk'))

  expect_identical(mieco:::da_plot_title(r0), 'Volcano plot of DESeq2')
  expect_identical(mieco:::da_plot_title(r0, 'dispersion'), 'Dispersion plot of DESeq2')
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
      k   <- if (identical(col, 'grey30')) 'caption' else 'sub'
      if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
    }
    out
  }
  # The outliers counted in the subtitle, the fit in the caption.
  h <- heads(r0, type = 'dispersion')
  expect_true(any(grepl('^[0-9]+ dispersion outliers$', h$sub)))
  expect_true(sprintf('Fit: %s', attr(r0, 'fit_type')) %in% h$caption)

#})
