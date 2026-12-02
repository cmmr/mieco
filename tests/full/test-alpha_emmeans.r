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

  ref  <- readRDS(file.path('expected', 'alpha_emmeans.rds'))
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


  #--------------------------------------------------------
  # The coefficients against `mu`, one- and two-sided, as
  # summary() and confint() would give them.
  #--------------------------------------------------------
  for (alt in c('two.sided', 'less', 'greater')) {
    r  <- alpha_lm(x, ~ group + day, meta, by = 'onedf', mu = 0.05, alternative = alt, conf_level = 0.9, cpus = 1)
    for (k in colnames(x)) {
      fit <- lm(x[, k] ~ group + day, meta)
      co  <- summary(fit)$coefficients
      df  <- fit$df.residual
      tv  <- (co[, 1] - 0.05) / co[, 2]
      p   <- switch(alt, two.sided = 2 * pt(-abs(tv), df), less = pt(tv, df), greater = pt(tv, df, lower.tail = FALSE))
      q   <- if (alt == 'two.sided') qt(0.95, df) else qt(0.9, df)
      lo  <- if (alt == 'less') rep(-Inf, 3) else co[, 1] - q * co[, 2]
      hi  <- if (alt == 'greater') rep(Inf, 3) else co[, 1] + q * co[, 2]
      rr  <- r[r$metric == k, ]
      expect_true(maxrel(rr$t, tv) < 1e-10, info = alt)
      expect_true(maxrel(rr$p_value, p) < 1e-10, info = alt)
      expect_true(maxrel(rr$ci_lower, lo) < 1e-10, info = alt)
      expect_true(maxrel(rr$ci_upper, hi) < 1e-10, info = alt)
      expect_true(maxrel(rr$estimate, co[, 1]) < 1e-10, info = alt)
    }
  }
  # Two-sided against 0, the default: unchanged.
  r0 <- alpha_lm(x, ~ group + day, meta, by = 'onedf', cpus = 1)
  expect_identical(
    as.data.frame(unclass(r0)),
    as.data.frame(unclass(alpha_lm(x, ~ group + day, meta, by = 'onedf', mu = 0, alternative = 'two.sided', cpus = 1))) )
  expect_null(attr(r0, 'mu'))
  expect_null(attr(r0, 'alternative'))
  expect_null(attr(r0, 'means'))


  #--------------------------------------------------------
  # The pairs of a model without interactions are those of
  # its treatment contrasts (the old pairwise = TRUE).
  #--------------------------------------------------------
  r   <- alpha_lm(x, ~ group + day, meta, term = 'group', pairwise = TRUE, cpus = 1)
  pw  <- attr(r, 'pairwise')
  expect_identical(names(pw), c(
    'metric', 'group1', 'group2', 'estimate', 'se', 'dof', 't', 'ci_lower',
    'ci_upper', 'cohen_d', 'p_value', 'p_adjusted' ))
  fit <- lm(x[, 1] ~ group + day, meta)
  expect_true(maxrel(pw$estimate[[1]], -coef(fit)[['grouptrt']]) < 1e-10)
  expect_true(maxrel(pw$cohen_d[[1]], pw$estimate[[1]] / sigma(fit)) < 1e-10)
  mn  <- attr(r, 'means')
  expect_identical(names(mn), c('metric', 'group', cols))
  nd  <- data.frame(group = c('ctrl', 'trt'), day = mean(meta$day))
  expect_true(maxrel(mn$estimate[1:2], predict(fit, nd)) < 1e-10)
  # Two groups alone: alpha_ttest()'s Cohen's d with a pooled variance.
  d1 <- attr(alpha_lm(x, ~ group, meta, term = 'group', pairwise = TRUE, cpus = 1), 'pairwise')$cohen_d
  expect_true(maxrel(d1, alpha_ttest(x, 'group', meta, var_equal = TRUE, cpus = 1)$cohen_d) < 1e-10)


  #--------------------------------------------------------
  # Results are the same for any number of threads; every
  # metric's p-values are adjusted over its pairs at every
  # `at` value.
  #--------------------------------------------------------
  fm <- ~ group * splines::ns(day, 3) + (1 | subject)
  r1 <- alpha_lm(x, fm, meta, term = 'group', pairwise = TRUE, at = c(3, 7, 21), trend = 'day', p_adjust = 'BH', cpus = 1)
  r2 <- alpha_lm(x, fm, meta, term = 'group', pairwise = TRUE, at = c(3, 7, 21), trend = 'day', p_adjust = 'BH', cpus = 2)
  expect_identical(r1, r2)
  pw <- attr(r1, 'pairwise')
  for (k in colnames(x))
    expect_identical(pw$p_adjusted[pw$metric == k], p.adjust(pw$p_value[pw$metric == k], 'BH'))
  expect_identical(pw$day, rep(c(3, 7, 21), 2))


  #--------------------------------------------------------
  # Printing and plots.
  #--------------------------------------------------------
  out <- capture.output(print(r1))
  expect_true(any(grepl('Slopes along day', out, fixed = TRUE)))
  expect_true(any(grepl('Pairwise contrasts of the slopes along day', out, fixed = TRUE)))
  r <- alpha_lm(x, ~ group + day, meta, term = 'group', pairwise = TRUE, mu = 0.1, alternative = 'less', cpus = 1)
  out <- capture.output(print(r))
  expect_true(any(grepl('Model means, tested against 0.1 (less)', out, fixed = TRUE)))
  pdf(NULL)
  # The box plot has no brackets for pairs of slopes or at chosen days;
  # the forest plot labels them.
  pp <- mieco:::alpha_plot_pairs(r1, 'alpha_lm', 'm1')
  expect_identical(pp$at, c('day 3', 'day 7', 'day 21'))
  expect_identical(attr(pp, 'trend'), 'day')
  expect_silent(plot(r1, metric = 'm1'))
  expect_silent(plot(r1, metric = 'm1', type = 'forest'))
  expect_silent(plot(r, metric = 'm1'))
  dev.off()


  #--------------------------------------------------------
  # Errors.
  #--------------------------------------------------------
  expect_error(alpha_lm(x, ~ group + day, meta, mu = 1), 'F-tests only')
  expect_error(alpha_lm(x, ~ group + day, meta, alternative = 'less'), 'F-tests only')
  expect_error(alpha_lm(x, ~ group + day, meta, by = 'onedf', mu = NA), '`mu` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, by = 'onedf', mu = 1:2), '`mu` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, by = 'onedf', alternative = 'two-sided'), '`alternative` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, at = 'a'), '`at` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, at = list(7)), '`at` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, at = list(day = NA)), 'without NA')
  expect_error(alpha_lm(x, ~ group + day, meta, at = c(1, NA)), '`at` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, trend = 1), '`trend` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, trend = 'age'), 'not')
  expect_error(alpha_lm(x, ~ group + day, meta, trend = 'group'), 'categorical')
  expect_error(alpha_lm(x, ~ group + day, meta, at = list(age = 3)), 'must name variables')
  expect_error(alpha_lm(x, ~ group + day, meta, term = 'group', at = list(group = 'trt')), "can't fix")
  expect_error(alpha_lm(x, ~ group + day, meta, at = list(day = 'a')), 'must be numbers')
  expect_error(alpha_lm(x, ~ group * diet + day, meta, term = 'group', at = list(diet = 'w')), 'must be levels')
  expect_error(alpha_lm(x, ~ group + day + age, meta, term = 'group', at = 7), 'several')
  expect_error(alpha_lm(x, ~ group, meta, at = 7), 'has none')
  expect_error(alpha_lm(x, ~ group * day + group * age, meta, term = 'group', pairwise = TRUE), 'several numeric')
  expect_error(alpha_lm(x, ~ group * diet + day, meta, term = 'group', pairwise = TRUE), "at = list\\(diet = 'x'\\)")
  expect_error(alpha_lm(x, ~ diet * group + day, meta, term = 'diet', pairwise = TRUE, at = list(group = 'trt')), 'column name of the result')
  expect_error(alpha_lm(x, ~ group + day, meta, pairwise = TRUE), 'needs `groups`')
  expect_error(alpha_lm(x, ~ group + day, meta, term = 'day', pairwise = TRUE), 'numeric')

#})
