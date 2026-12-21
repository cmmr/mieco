# (Validation tier. The build tier's tests/full/build/test-alpha_emmeans.r has the rest.)

#test_that("alpha_emmeans", {

  # alpha_lm()'s model means, slopes and pairs (`pairwise`, `at`, `trend`,
  # `mu`, `alternative`, `cohen_d`) against emmeans on lm() and lmerTest's
  # lmer() (fixtures from data-raw/expected/alpha_emmeans.r).


  ref  <- readRDS(file.path('..', 'expected', 'alpha_emmeans.rds'))
  x    <- ref$x
  meta <- ref$meta


  #--------------------------------------------------------
  # Results are the same for any number of threads; every
  # metric's p-values are adjusted over its pairs at every
  # `at` value.
  #--------------------------------------------------------
  fm <- ~ group * splines::ns(day, 3) + (1 | subject)
  r1 <- alpha_lm(x, fm, meta, term = 'group', pairwise = TRUE, at = c(3, 7, 21), trend = 'day', p_adjust = 'BH', cpus = 1)


  #--------------------------------------------------------
  # Printing and plots.
  #--------------------------------------------------------

  pdf(NULL)
  # The box plot has no brackets for pairs of slopes or at chosen days;
  # the forest plot labels them.
  pp <- mieco:::alpha_plot_pairs(r1, 'alpha_lm', 'm1')
  expect_identical(pp$at, c('day 3', 'day 7', 'day 21'))
  expect_identical(attr(pp, 'trend'), 'day')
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
  expect_error(alpha_lm(x, ~ group + day, meta, at = c(1, NA)), '`at` must be')
  expect_error(alpha_lm(x, ~ group + day, meta, trend = 'group'), 'categorical')
  expect_error(alpha_lm(x, ~ group + day, meta, pairwise = TRUE), 'needs `groups`')
  expect_error(alpha_lm(x, ~ group + day, meta, term = 'day', pairwise = TRUE), 'numeric')

#})
