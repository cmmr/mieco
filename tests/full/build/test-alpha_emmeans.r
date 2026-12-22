# (Build tier. The validation tier's tests/full/validation/test-alpha_emmeans.r has the rest.)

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
  cols <- c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper', 'p_value')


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
  m2 <- meta; m2$diet2 <- rev(m2$diet)
  expect_error(alpha_lm(x, ~ group * diet + group * diet2 + day, m2, term = 'group', pairwise = TRUE),
               'depend on their levels: choose them with `at`', fixed = TRUE)

  # A numeric term's means at positions along it; a trend through a spline,
  # at the middle of the variable; z-tests against one side.
  r <- alpha_lm(x, ~ group + day, meta, term = 'day', at = c(3, 7), cpus = 1)
  expect_identical(attr(r, 'means')$day, c(3, 7, 3, 7))
  r <- alpha_lm(x, ~ group * splines::ns(day, 2), meta, term = 'group', trend = 'day', cpus = 1)
  expect_identical(attr(r, 'means')$day, rep(stats::median(meta$day), 4))
  r <- alpha_lm(x, ~ group + day + (1 | subject), meta, term = 'group', pairwise = TRUE, statistic = 'wald', alternative = 'less', cpus = 1)
  expect_true(all(attr(r, 'pairwise')$ci_lower == -Inf))
  expect_true(any(grepl('Model means, tested against 0 (less)', capture.output(print(r)), fixed = TRUE)))

#})
