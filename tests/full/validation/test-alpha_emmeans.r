# (Validation tier. The build tier's tests/full/build/test-alpha_emmeans.r has the rest.)

#test_that("alpha_emmeans", {

  # alpha_lm()'s model means, slopes and pairs (`pairwise`, `at`, `trend`,
  # `mu`, `alternative`, `cohen_d`) against emmeans on lm() and lmerTest's
  # lmer() (fixtures from data-raw/expected/alpha_emmeans.r).

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  ref  <- readRDS(file.path('..', 'expected', 'alpha_emmeans.rds'))
  x    <- ref$x
  meta <- ref$meta
  md   <- median(meta$day)
  cols <- c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper', 'p_value')

  # A metric's rows of one of alpha_lm()'s tables against an emmeans table:
  # the statistics within `tol` (degrees of freedom `tol_df`), and the
  # grid's columns as given.
  same <- function (ours, theirs, k, tol, tol_df = tol, grid = NULL, info = '') {
    o <- ours[ours$metric == k, , drop = FALSE]
    expect_identical(nrow(o), nrow(theirs), info = info)
    for (j in cols) {
      tl <- if (j == 'dof') tol_df else tol
      expect_true(maxrel(o[[j]], theirs[[j]], floor = 1e-6) < tl, info = paste(info, j))
    }
    for (g in names(grid)) expect_identical(o[[g]], grid[[g]], info = paste(info, g))
  }
  # emtrends()'s forward and backward differences, averaged: a central
  # difference.
  central <- function (r, nm) {
    f <- r[[paste0(nm, '_fwd')]]
    b <- r[[paste0(nm, '_bwd')]]
    for (j in c('estimate', 'se', 't', 'ci_lower', 'ci_upper', 'p_value')) f[[j]] <- (f[[j]] + b[[j]]) / 2
    f
  }

  for (mixed in c(FALSE, TRUE)) {

    rnd  <- if (mixed) ' + (1 | subject)' else ''
    fml  <- function (f) paste(f, rnd)
    pre  <- if (mixed) 'lmm' else 'lm'
    # lme4's optimizer stops at about 1e-7; Satterthwaite's degrees of
    # freedom come from lmerTest's numerical derivatives.
    tol  <- if (mixed) 1e-6 else 1e-10
    tdf  <- if (mixed) 1e-5 else 1e-10
    # emtrends()' difference quotients are good to about 1e-9 (rounding).
    ttol <- if (mixed) 1e-6 else 1e-7
    fit  <- function (f, ...) suppressWarnings(alpha_lm(x, fml(f), meta, cpus = 1, ...))

    for (k in colnames(x)) {
      info <- function (s) paste(pre, k, s)

      # Each group its own curve: means and pairs at the median day (the
      # default), and at days 7 and 21.
      e <- ref$fits[[paste(pre, 'int', k, sep = '_')]]
      fi <- '~ group * splines::ns(day, 3)'
      r <- fit(fi, term = 'group', pairwise = TRUE)
      same(attr(r, 'means'), e$means_med, k, tol, tdf, list(day = rep(md, 2), group = c('ctrl', 'trt')), info('means_med'))
      same(attr(r, 'pairwise'), e$pairs_med, k, tol, tdf, list(day = md, group1 = 'ctrl', group2 = 'trt'), info('pairs_med'))

      r <- fit(fi, term = 'group', pairwise = TRUE, at = c(7, 21), conf_level = 0.9)
      same(attr(r, 'means'), e$means_at, k, tol, tdf, list(day = c(7, 7, 21, 21)), info('means_at'))
      same(attr(r, 'pairwise'), e$pairs_at, k, tol, tdf, list(day = c(7, 21)), info('pairs_at'))
      pw <- attr(r, 'pairwise')
      expect_true(maxrel(pw$cohen_d[pw$metric == k], e$eff_at$estimate) < tol, info = info('cohen_d'))
      if (mixed) expect_true(maxrel(pw$cohen_d, pw$estimate / rep(attr(r, 'resid_sd'), each = 2)) < 1e-14)
      r2 <- fit(fi, term = 'group', pairwise = TRUE, at = list(day = c(7, 21)), conf_level = 0.9)
      expect_identical(attr(r2, 'means'), attr(r, 'means'), info = info('list at'))
      expect_identical(attr(r2, 'pairwise'), attr(r, 'pairwise'), info = info('list at'))

      r <- fit(fi, term = 'group', pairwise = TRUE, at = c(7, 21), mu = 0.1, alternative = 'greater')
      same(attr(r, 'means'), e$means_gt, k, tol, tdf, info = info('means_gt'))
      same(attr(r, 'pairwise'), e$pairs_gt, k, tol, tdf, info = info('pairs_gt'))
      expect_identical(attr(r, 'mu'), 0.1)
      expect_identical(attr(r, 'alternative'), 'greater')
      r <- fit(fi, term = 'group', pairwise = TRUE, at = c(7, 21), mu = 3, alternative = 'less')
      same(attr(r, 'means'), e$means_lt, k, tol, tdf, info = info('means_lt'))
      same(attr(r, 'pairwise'), e$pairs_lt, k, tol, tdf, info = info('pairs_lt'))

      # Slopes of the curves: at the median day by default, as the slope
      # of a curve changes along it.
      r <- fit(fi, term = 'group', pairwise = TRUE, trend = 'day')
      expect_identical(attr(r, 'trend'), 'day')
      same(attr(r, 'means'), central(e, 'trend_med'), k, ttol, tdf, list(day = rep(md, 2)), info('trend_med'))
      same(attr(r, 'pairwise'), central(e, 'tpairs_med'), k, ttol, tdf, list(day = md), info('tpairs_med'))
      r <- fit(fi, term = 'group', pairwise = TRUE, trend = 'day', at = c(7, 21))
      same(attr(r, 'means'), central(e, 'trend_at'), k, ttol, tdf, list(day = c(7, 7, 21, 21)), info('trend_at'))
      same(attr(r, 'pairwise'), central(e, 'tpairs_at'), k, ttol, tdf, list(day = c(7, 21)), info('tpairs_at'))

      # Straight lines: one slope per group (no `day` column), and means
      # at the median day, age at its mean.
      e <- ref$fits[[paste(pre, 'lin', k, sep = '_')]]
      r <- fit('~ group * day + age', term = 'group', pairwise = TRUE, trend = 'day')
      expect_false('day' %in% names(attr(r, 'means')))
      same(attr(r, 'means'), e$trend, k, tol, tdf, info = info('trend lin'))
      same(attr(r, 'pairwise'), e$tpairs, k, tol, tdf, info = info('tpairs lin'))
      r <- fit('~ group * day + age', term = 'group', pairwise = TRUE)
      same(attr(r, 'means'), e$means_med, k, tol, tdf, list(day = rep(md, 2)), info('means lin'))
      same(attr(r, 'pairwise'), e$pairs_med, k, tol, tdf, info = info('pairs lin'))
      # A numeric `at` is on the variable `group` interacts with (day,
      # not age).
      r <- fit('~ group * day + age', term = 'group', pairwise = TRUE, at = md)
      same(attr(r, 'means'), e$means_med, k, tol, tdf, list(day = rep(md, 2)), info('at lin'))

      # Another factor, averaged over; and fixed with `at`.
      e <- ref$fits[[paste(pre, 'fac', k, sep = '_')]]
      r <- fit('~ group + diet + age', term = 'group', pairwise = TRUE)
      expect_identical(names(attr(r, 'means'))[1:3], c('metric', 'group', 'estimate'))
      same(attr(r, 'means'), e$means, k, tol, tdf, info = info('means fac'))
      same(attr(r, 'pairwise'), e$pairs, k, tol, tdf, info = info('pairs fac'))
      r <- fit('~ group + diet + age', term = 'group', pairwise = TRUE, mu = -0.2, alternative = 'less')
      same(attr(r, 'means'), e$means_lt, k, tol, tdf, info = info('means_lt fac'))
      same(attr(r, 'pairwise'), e$pairs_lt, k, tol, tdf, info = info('pairs_lt fac'))

      e <- ref$fits[[paste(pre, 'fix', k, sep = '_')]]
      r <- fit('~ group * diet + day', term = 'group', pairwise = TRUE, at = list(diet = c('x', 'z')))
      same(attr(r, 'means'), e$means, k, tol, tdf, list(diet = c('x', 'x', 'z', 'z')), info('means fix'))
      same(attr(r, 'pairwise'), e$pairs, k, tol, tdf, list(diet = c('x', 'z')), info('pairs fix'))

      # One curve, without groups: its means and slopes, group averaged
      # over.
      e <- ref$fits[[paste(pre, 'curve', k, sep = '_')]]
      r <- fit('~ splines::ns(day, 3) + group', at = c(7, 21))
      expect_identical(names(attr(r, 'means'))[1:3], c('metric', 'day', 'estimate'))
      same(attr(r, 'means'), e$means, k, tol, tdf, list(day = c(7, 21)), info('means curve'))
      expect_null(attr(r, 'pairwise'))
      r <- fit('~ splines::ns(day, 3) + group', at = c(7, 21), trend = 'day')
      same(attr(r, 'means'), central(e, 'trend'), k, ttol, tdf, list(day = c(7, 21)), info('trend curve'))
    }
  }

#})
