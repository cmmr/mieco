# (Build tier. The validation tier's tests/full/validation/test-deseq2.r has the rest.)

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
  # Size factors (rle and rle_poscounts) equal both references'.
  # -----------------------------------------------------------------------

  fa <- run('a')
  fb <- run('b', formula = ~ g + x, norm = 'rle_poscounts')
  for (cs in c('a', 'b')) {
    f <- if (cs == 'a') fa else fb
    expect_true(maxrel(f$sf, ref[[paste0(cs, '_sf')]]$sf) < 1e-12, info = cs)
    expect_true(maxrel(f$sf, ref[[paste0('py_', cs, '_sf')]]$sf) < 1e-12, info = cs)
    expect_identical(names(attr(f$result, 'size_factors')), rownames(ref[[paste0(cs, '_counts')]]))
  }


  # -----------------------------------------------------------------------
  # Gene-wise dispersions: mieco's maximum of the Cox-Reid adjusted
  # likelihood is never below the references' estimates, and case b's
  # equal DESeq2's run with tight tolerances.
  # -----------------------------------------------------------------------

  for (cs in c('a', 'b', 'f')) {
    K  <- ref[[paste0(cs, '_counts')]]
    m  <- ref[[paste0(cs, '_meta')]]
    X  <- X_of(m, if (cs == 'b') ~ g + x else ~ g)
    f  <- if (cs == 'a') fa else if (cs == 'b') fb else run('f')
    sf <- f$sf
    mine <- cr(K, sf, X, f$A$disp_gene)
    for (other in list(ref[[paste0(cs, '_mcols')]]$dispGeneEst, ref[[paste0(cs, '_tight_mcols')]]$dispGeneEst,
                       ref[[paste0('py_', cs, '_fit')]]$disp_gene))
      expect_true(min(mine - cr(K, sf, X, other), na.rm = TRUE) > -1e-8, info = cs)
    # A maximum: moving log(a) by 1e-5 either way doesn't gain.
    for (h in c(-1e-5, 1e-5))
      expect_true(max(cr(K, sf, X, f$A$disp_gene * exp(h)) - mine, na.rm = TRUE) < 1e-9, info = cs)
  }
  mt <- ref$b_tight_mcols
  expect_true(maxrel(fb$A$disp_gene, mt$dispGeneEst) < 1e-5)
  expect_true(maxrel(fb$A$base_mean, mt$baseMean) < 1e-12)
  expect_true(maxrel(fb$trend$values, mt$dispFit) < 1e-5)
  expect_true(maxrel(fb$B$dispersion, mt$dispersion) < 1e-5)
  expect_identical(fb$B$disp_outlier, mt$dispOutlier)
  irls <- mt$betaIter < 100   # else DESeq2's optim() (tolerance about 1e-4)
  for (cv in c('gb', 'gc', 'x')) {
    o <- rows(fb, cv)
    r <- ref[[paste0('b_tight_res_', cv)]]
    expect_true(max(abs(o$log2_fc - r$log2FoldChange)[irls], na.rm = TRUE) < 1e-5, info = cv)
    expect_true(max(abs(o$log2_fc - r$log2FoldChange)[!irls], na.rm = TRUE) < 2e-3, info = cv)
    expect_true(maxrel(o$p_value[irls], r$pvalue[irls], 1e-12) < 1e-3, info = cv)
    expect_identical(o$reject, (r$padj < 0.1) %in% TRUE, info = cv)
  }
  # Every case's decisions equal both references' (at alpha = 0.1).
  for (cs in c('a', 'b', 'f')) {
    f <- if (cs == 'a') fa else if (cs == 'b') fb else run('f')
    o <- rows(f, 'gb')
    expect_identical(o$reject, (ref[[paste0(cs, '_res_gb')]]$padj < 0.1) %in% TRUE, info = cs)
    expect_identical(o$reject, (ref[[paste0('py_', cs, '_res_gb')]]$p_adjusted < 0.1) %in% TRUE, info = cs)
  }


  # -----------------------------------------------------------------------
  # The trend and the prior from DESeq2's own gene-wise dispersions.
  # -----------------------------------------------------------------------

  for (cs in c('a', 'b', 'd', 'f')) {
    mc <- ref[[paste0(cs, '_mcols')]]
    ft <- if (cs == 'd') 'mean' else 'parametric'
    tr <- mieco:::deseq2_trend(mc$dispGeneEst, mc$baseMean, mc$allZero, ft)
    info <- ref[[paste0(cs, '_info')]]
    if (ft == 'mean') expect_true(maxrel(tr$coef[['mean']], info[['mean']]) < 1e-14, info = cs)
    else expect_true(maxrel(tr$coef, info[c('asymptDisp', 'extraPois')]) < 1e-10, info = cs)
    expect_true(maxrel(tr$values, mc$dispFit) < 1e-10, info = cs)
    n <- nrow(ref[[paste0(if (cs == 'd') 'a' else cs, '_counts')]])
    P <- if (cs == 'b') 4L else if (cs == 'f') 3L else 2L
    pr <- mieco:::deseq2_prior(mc$dispGeneEst, mc$dispFit, mc$allZero, n, P)
    expect_true(maxrel(pr$var_log, info[['var_log']]) < 1e-12, info = cs)
    expect_true(maxrel(pr$prior_var, info[['prior_var']]) < 1e-12, info = cs)
  }
  expect_warning(run('i', fit_type = 'mean'), 'residual degrees of freedom')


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

  # Outliers (case c): the counts replaced equal DESeq2's replaceCounts,
  # the refitted features are those, and Cook's filtering of the others
  # (an outlier in the 3-sample cell) matches.
  fc <- inj$c$f
  rc <- ref$c_replace_counts
  K  <- ref$c_counts
  chg <- which(colSums(rc != K) > 0)
  expect_identical(unname(which(attr(fc$result, 'refitted'))), unname(chg))
  expect_identical(fc$replaced$counts, unname(rc[, chg]) + 0)
  expect_identical(unname(attr(fc$result, 'cooks_outlier')), is.na(ref$c_res_gB$pvalue) & !ref$c_mcols$allZero)
  expect_true(any(attr(fc$result, 'cooks_outlier')[9:16]))
  expect_false(any(attr(fc$result, 'cooks_outlier')[1:8]))
  expect_true(maxrel(fc$A$base_mean[chg], ref$c_mcols$baseMean[chg]) < 1e-12)

  # The likelihood ratio test (case e: ~ g + x against ~ x).
  fe <- dd(ref$b_counts, formula = ~ g + x, data = ref$b_meta, norm = 'rle_poscounts', alpha = 0.1,
           test = 'lrt', reduced = ~ x, dispersions = ref$e_mcols$dispersion, size_factors = ref$e_sf$sf, cpus = 1L)
  re <- ref$e_res_g
  ok <- ref$e_mcols$betaIter < 100
  expect_identical(unique(fe$result$covariate), 'g')
  expect_true(maxrel(fe$result$stat[ok], re$stat[ok]) < 1e-8)
  expect_true(maxrel(fe$result$p_value[ok], re$pvalue[ok], 1e-300) < 1e-8)
  expect_true(maxrel(fe$result$p_adjusted[ok], re$padj[ok], 1e-300) < 1e-8)
  expect_true(maxrel(fe$result$log2_fc[ok], re$log2FoldChange[ok]) < 1e-9)
  expect_identical(is.na(fe$result$p_adjusted), is.na(re$padj))

  # Contrasts, alpha, and the four alternative hypotheses (case f).
  f6 <- function (...) run('f', inject = TRUE, ...)$result
  cmp_res <- function (o, r, info) {
    expect_true(maxrel(o$log2_fc, r$log2FoldChange) < 1e-9, info = info)
    expect_true(maxrel(o$lfc_se, r$lfcSE) < 1e-12, info = info)
    expect_true(maxrel(o$stat, r$stat) < 1e-9, info = info)
    expect_true(maxrel(o$p_value, r$pvalue, 1e-300) < 1e-8, info = info)
    expect_true(maxrel(o$p_adjusted, r$padj, 1e-300) < 1e-8, info = info)
  }
  cmp_res(f6(contrast = c('c', 'b')), ref$f_res_cb, 'cb')
  o <- f6(contrast = c('b', 'c'))
  cmp_res(o, ref$f_res_bc, 'bc')
  expect_identical(o$log2_fc[191:195], rep(0, 5))   # zero in both groups
  expect_identical(unique(o$covariate), 'g: b vs c')
  cmp_res(rows(run('f', inject = TRUE, alpha = 0.05), 'gb'), ref$f_res_a05, 'alpha')
  alts <- c(greaterAbs = 'two.sided', lessAbs = 'equivalence', greater = 'greater', less = 'less')
  for (al in names(alts))
    cmp_res(rows(run('f', inject = TRUE, lfc_threshold = 0.5, alternative = alts[[al]]), 'gb'),
            ref[[paste0('f_res_thr_', al)]], al)


  # -----------------------------------------------------------------------
  # Shrinkage: apeglm's prior scale (it root-finds to about 1e-4), and its
  # MAP and posterior SD at its optimizer's tolerance.
  # -----------------------------------------------------------------------

  fs <- run('f', inject = TRUE, shrink = 'apeglm')
  for (cv in c('gb', 'gc')) {
    o  <- rows(fs, cv)
    r  <- ref[[paste0('f_shrink_', cv)]]
    nf <- ref[[paste0('f_shrink_', cv, '_info')]]
    expect_true(abs(attr(fs$result, 'shrink_scale')[[cv]] / nf[['prior_scale']] - 1) < 1e-4, info = cv)
    d <- abs(o$log2_fc_shrunk - r$shrunk)
    expect_true(stats::median(d, na.rm = TRUE) < 1e-4 && max(d, na.rm = TRUE) < 0.02, info = cv)
    e <- abs(o$lfc_se_shrunk / r$shrunk_se - 1)
    expect_true(stats::median(e, na.rm = TRUE) < 1e-3 && max(e, na.rm = TRUE) < 0.05, info = cv)
    expect_identical(o$p_value, rows(inj$f$f, cv)$p_value, info = cv)
  }
  fg <- run('g', inject = TRUE, shrink = 'apeglm')
  expect_identical(unname(attr(fg$result, 'shrink_scale')), 1)
  expect_identical(ref$g_shrink_gb_info[['prior_scale']], 1)
  d <- abs(fg$result$log2_fc_shrunk - ref$g_shrink_gb$shrunk)
  expect_true(stats::median(d, na.rm = TRUE) < 1e-3)
  # A contrast is shrunk as the releveled design's coefficient.
  s1 <- rows(fs, 'gc')
  s2 <- run('f', inject = TRUE, shrink = 'apeglm', contrast = c('c', 'a'))$result
  # Two optimizations, so to the optimizer's tolerance (Apple silicon: over 1e-7).
  d <- max(abs(s2$log2_fc_shrunk - s1$log2_fc_shrunk), na.rm = TRUE)
  expect_true(d < 1e-6, info = paste('contrast vs releveled', signif(d, 3)))
  s3 <- run('f', inject = TRUE, shrink = 'apeglm', contrast = c('c', 'b'))$result
  expect_true(all(is.finite(s3$log2_fc_shrunk[1:190])))
  expect_true(cor(s3$log2_fc_shrunk, s3$log2_fc, use = 'complete') > 0.9)
  sl <- run('f', inject = TRUE, shrink = 'apeglm', test = 'lrt', reduced = ~ 1)$result
  expect_true(maxrel(sl$log2_fc_shrunk, s1$log2_fc_shrunk) < 1e-12)


  # -----------------------------------------------------------------------
  # norm = 'iterate' (case h): within about 1% of both references (which
  # stop some features' dispersions at the lower bound).
  # -----------------------------------------------------------------------

  sh <- mieco:::deseq2_iterate_sf(ref$h_counts, 1L, 'parametric', 1L)
  expect_true(max(abs(sh / ref$h_sf$sf - 1)) < 0.015)
  expect_true(max(abs(sh / ref$py_h_sf$sf - 1)) < 0.015)
  expect_true(abs(exp(mean(log(sh))) - 1) < 1e-12)
  hi <- deseq2(ref$h_counts, groups = 'g', data = ref$h_meta, norm = 'iterate', cpus = 1L)
  expect_identical(unname(attr(hi, 'size_factors')), sh)
  expect_identical(attr(hi, 'norm'), 'iterate')
  zs <- ref$h_counts; zs[3, ] <- 0
  expect_error(deseq2(zs, groups = 'g', data = ref$h_meta, norm = 'iterate'), 'non-zero count')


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
  expect_identical(mieco:::deseq2_lowess(1, 5), 5)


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

  x  <- ref$f_counts
  m  <- ref$f_meta
  r0 <- deseq2(x, ~ g, m, cpus = 2L)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(deseq2(slam::as.simple_triplet_matrix(x), ~ g, m, cpus = 2L), r0)


  # -----------------------------------------------------------------------
  # Options.
  # -----------------------------------------------------------------------

  rm <- deseq2(x, ~ g, m, fit_type = 'mean', cpus = 1L)


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # Rank deficient design.
  m2 <- data.frame(g = m$g, h = m$g)
  expect_error(deseq2(x, ~ g + h, m2), 'rank deficient')
  # Non-counts.
  expect_error(deseq2(x + 0.5, ~ g, m), 'whole numbers')
  xn <- x; xn[1, 1] <- -1
  expect_error(deseq2(xn, ~ g, m), 'negative')
  xn[1, 1] <- NA
  expect_error(deseq2(xn, ~ g, m), 'NA')
  expect_error(deseq2(x * 0, ~ g, m), 'zero in every sample')
  expect_error(deseq2(x, ~ g + (1 | g), m), 'fixed effects')
  expect_error(deseq2(x, ~ 1, m), 'besides the intercept')

  # A trend that a0 + a1 / mean doesn't capture falls back to the mean.
  set.seed(5)
  xc <- matrix(stats::rnbinom(10 * 200, mu = rep(exp(stats::runif(200, 1, 8)), each = 10), size = 4), 10, 200)
  xc[matrix(stats::runif(2000) < 0.3, 10, 200)] <- 0
  expect_error(deseq2(x, ~ g, m, alternative = 'greaterAbs'), 'alternative')
  expect_error(deseq2(x, ~ g, m, cooks = NA), 'cooks')
  expect_error(deseq2(x, ~ g, m, alpha = 1), 'alpha')
  expect_error(deseq2(x, ~ g, m, min_replicates = 2.5), 'min_replicates')
  expect_error(deseq2(x, ~ g, m, lfc_threshold = -1), 'lfc_threshold')
  expect_error(deseq2(x, ~ g, m, alternative = 'equivalence'), 'positive `lfc_threshold`')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = NULL), 'needs `reduced`')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = ~ g), 'fewer design columns')
  expect_error(deseq2_lrt(x, ~ g, m, reduced = ~ zz), 'Not found')
  m3 <- data.frame(g = m$g, z = stats::rnorm(18), w = stats::rnorm(18))
  expect_error(deseq2_lrt(x, ~ g + z, m3, reduced = ~ w), 'nested')
  expect_identical(
    no_mieco(deseq2_lrt(x, ~ g + z, m3, reduced = 'z', cpus = 1L)),
    no_mieco(deseq2_lrt(x, ~ g + z, m3, reduced = ~ z, cpus = 1L)) )
  expect_error(deseq2(x, ~ g, m, contrast = 'b'), 'contrast')
  expect_error(deseq2(x, ~ g, m, contrast = c('b', 'zz')), 'two levels')
  expect_error(deseq2(x, ~ g, m, norm = 'percent'), 'norm')
  expect_error(deseq2(x, ~ g, m, norm = NA), 'norm')
  expect_error(deseq2(x, ~ g, m, norm = c(1, 2)), 'Size factors')
  expect_identical(deseq2_lrt(x, ~ g + z, m3, reduced = y ~ z, cpus = 1L)$stat,
                   deseq2_lrt(x, ~ g + z, m3, reduced = ~ z, cpus = 1L)$stat)
  m4 <- data.frame(g = m$g, z = m3$z, zz = 2 * m3$z)
  expect_error(deseq2_lrt(x, ~ g + z, m4, reduced = ~ z + zz), 'reduced design is rank deficient')
  expect_error(deseq2(matrix(letters[1:20], 4, 5), groups = c('a', 'a', 'b', 'b')), 'numeric')
  xl <- x > 30
  expect_true(is_mieco(suppressWarnings(deseq2(xl, ~ g, m, norm = rep(1, 18), fit_type = 'mean', cpus = 1L)), 'deseq2'))
  xp <- matrix(rep(c(10, 20, 30, 40), each = 6), 6, 4)
  expect_error(deseq2(xp, groups = rep(c('a', 'b'), 3)), 'Poisson')
  expect_null(mieco:::deseq2_parametric(c(1, 1e-6, 1e-6, 1e6), 1:4))


  # -----------------------------------------------------------------------
  # Attributes, print and plot.
  # -----------------------------------------------------------------------

  grDevices::pdf(NULL)
  expect_identical(withVisible(plot(r0))$visible, FALSE)
  for (ty in c('volcano', 'ma', 'forest', 'rank', 'dispersion')) expect_silent(plot(r0, type = ty))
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
  expect_silent(plot(r0, 'gc', type = 'forest', n_features = 5, conf_level = 0.9))
  expect_silent(plot(b1, type = 'ma'))
  expect_silent(plot(b1, type = 'forest', shrunk = FALSE))
  expect_silent(plot(b1, type = 'forest'))
  expect_silent(plot(fe$result, type = 'ma'))
  expect_silent(plot(r0, type = 'rank', numerator = 1:3))
  expect_error(plot(r0, 'nope'), '`covariate`')
  expect_error(plot(r0, type = 'forest', conf_level = 1), 'conf_level')
  expect_error(plot(r0, shrunk = NA), 'shrunk')
  expect_error(plot(r0, type = 'dispersion', numerator = 1), 'rank')
  expect_error(plot(r0, type = 'nope'))
  nod <- r0; attr(nod, 'disp_gene')[] <- NaN
  expect_error(plot(nod, type = 'dispersion'), 'No feature')

#})
