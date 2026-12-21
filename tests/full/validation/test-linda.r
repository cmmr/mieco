# (Validation tier. The build tier's tests/full/build/test-linda.r has the rest.)

#test_that("linda", {

  # linda(): MicrobiomeStat 1.4's linda() (data-raw/expected/linda.r) on
  # counts, proportions, factors, numeric and logical covariates, an
  # interaction, both zero handlings and the adaptive choice; modeest's
  # shorth() and meanshift(), LinDA's mode; threading, input types, the
  # wrappers, invariances, edge cases and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'linda.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.nan(a), is.nan(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }


  # -----------------------------------------------------------------------
  # MicrobiomeStat
  # -----------------------------------------------------------------------

  for (cs in names(ref$cases)) {

    r  <- ref$cases[[cs]]
    tb <- ref$tables[[r$table]]
    zh <- switch(r$zero, 'pseudo-count' = 'pseudocount', proportion = 'adaptive', r$zero)

    e <- linda(
      tb$counts, r$formula, tb$meta, zero_handling = zh, pseudocount = 0.5,
      outlier_pct = if (r$winsor) 0.03 else 0, p_adjust = 'BH', cpus = 1L )

    # Mixed models: lme4's optimizer stops short of the exact REML optimum
    # (see the lme4 section below), so compare at its tolerance.
    mixed <- grepl('|', r$formula, fixed = TRUE)
    tl <- if (mixed) c(fc = 1e-3, se = 1e-4, p = 1e-3, dof = 2e-3, bias = 1e-5, cov = 1e-4) else
                     c(fc = 1e-9, se = 1e-10, p = 1e-9, dof = 0, bias = 1e-12, cov = 1e-10)
    fl <- if (mixed) 1e-3 else 1e-8

    o <- r$result
    key <- paste(e$feature, e$covariate)
    i <- match(paste(o$feature, o$covariate), key)
    expect_false(anyNA(i), info = cs)
    expect_identical(nrow(e), nrow(o), info = cs)
    e <- e[i, ]

    expect_identical(attr(e, 'zero_handling'), if (r$zero == 'proportion') 'half_min' else r$chosen, info = cs)
    expect_true(maxrel(e$log2_fc, o$log2_fc, fl) < tl[['fc']], info = cs)
    expect_true(maxrel(e$se, o$se) < tl[['se']], info = cs)
    expect_true(maxrel(e$t, o$t, fl) < tl[['fc']], info = cs)
    expect_true(maxrel(e$p_value, o$p_value, fl) < tl[['p']], info = cs)
    expect_true(maxrel(e$p_adjusted, o$p_adjusted, fl) < tl[['p']], info = cs)
    expect_identical(e$reject, o$reject, info = cs)
    if (mixed) expect_true(maxrel(e$dof, o$dof) < tl[['dof']], info = cs)
    else       expect_identical(e$dof, o$dof, info = cs)

    # Steps 1 to 4: the biased coefficients; step 5: the mode.
    bias <- attr(e, 'bias')
    expect_true(maxrel(e$log2_fc + bias[e$covariate], o$biased, fl) < tl[['fc']], info = cs)
    expect_true(max(abs(bias - r$bias)) < tl[['bias']], info = cs)

    # Covariances, and each feature's residual standard deviation.
    feats <- unique(o$feature)
    if (length(r$cov12)) {
      v <- unique(o$covariate)
      expect_true(maxrel(attr(e, 'vcov')[feats, v[[1]], v[[2]]], r$cov12) < tl[['cov']], info = cs)
    }
    if (length(r$sig))
      expect_true(maxrel(attr(e, 'resid_sd')[feats], r$sig) < 1e-10, info = cs)
    if (mixed) expect_identical(attr(e, 'random'), 'subj', info = cs)
  }


  # -----------------------------------------------------------------------
  # Random intercepts: lme4's lmer() and lmerTest's degrees of freedom
  # -----------------------------------------------------------------------

  for (k in seq_along(ref$lmm)) {
    m  <- ref$lmm[[k]]
    Y  <- matrix(m$y)
    # At lme4's estimate of theta: the same REML fit.
    at <- .Call(C_feature_lmm, m$X, Y, m$groups, m$theta)
    expect_true(maxrel(at$coef, m$coef) < 1e-10, info = k)
    expect_true(maxrel(at$se, m$se) < 1e-10, info = k)
    expect_true(maxrel(at$df, m$df) < 1e-5, info = k)     # lmerTest: numerical derivatives
    expect_true(abs(at$deviance - m$dev) < 1e-9 * abs(m$dev), info = k)
    # The exact optimum: never worse than lme4's, and close to it.
    op <- .Call(C_feature_lmm, m$X, Y, m$groups, NULL)
    expect_true(op$deviance <= m$dev + 1e-10 * abs(m$dev), info = k)
    expect_true(abs(op$theta - m$theta) < 1e-3 * (1 + m$theta), info = k)
    expect_true(maxrel(op$coef, m$coef, 1e-3) < 1e-5, info = k)
    expect_true(maxrel(op$df, m$df) < 1e-3, info = k)
  }


  # -----------------------------------------------------------------------
  # The mode: modeest's shorth() and meanshift()
  # -----------------------------------------------------------------------

  for (k in seq_along(ref$modes)) {
    m <- ref$modes[[k]]
    v <- m$values
    s <- mieco:::linda_shorth(v)
    expect_true(abs(s - m$shorth) <= 1e-13 * max(1, abs(m$shorth)), info = k)
    md <- .Call(C_linda_mode, matrix(v), s, stats::bw.nrd0(v), sqrt(.Machine$double.eps), 1000L)$mode
    expect_true(abs(md - m$mode) <= 1e-12 * max(abs(m$mode), abs(v)), info = k)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, the wrappers
  # -----------------------------------------------------------------------

  tb   <- ref$tables$sparse
  x    <- tb$counts
  meta <- tb$meta
  fo   <- ~ g + x + c2
  base <- linda(x, fo, meta, term = 'g', pseudocount = 0.5, cpus = 1L)
  for (cpus in c(2L, 3L, 4L, 8L))
    expect_identical(linda(x, fo, meta, term = 'g', pseudocount = 0.5, cpus = cpus), base, info = cpus)

  # A larger table, so that the threads really share the work.
  set.seed(1)
  big  <- matrix(rnbinom(60 * 700, mu = 8, size = 0.5), 60, 700)
  bmet <- data.frame(g = rep(c('a', 'b'), 30), z = rnorm(60))
  rb   <- linda(big, ~ g + z, bmet, pseudocount = 0.5, cpus = 1L)
  for (cpus in c(2L, 4L))
    expect_identical(linda(big, ~ g + z, bmet, pseudocount = 0.5, cpus = cpus), rb, info = cpus)

  fn <- function (counts, ...) linda(counts, fo, meta, term = 'g', pseudocount = 0.5, cpus = 2L, ...)
  tx <- t(x)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(no_mieco(fn(Matrix::Matrix(x, sparse = TRUE))), no_mieco(base))
    expect_identical(no_mieco(fn(Matrix::Matrix(tx, sparse = TRUE), margin = 2L)), no_mieco(base))
  }

#})
