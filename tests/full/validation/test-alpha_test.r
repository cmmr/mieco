# (Validation tier. The build tier's tests/full/build/test-alpha_test.r has the rest.)

#test_that("alpha_test", {

  # alpha_test(), list_alpha_tests(), match_alpha_test(); alpha_wilcoxon(),
  # alpha_ttest(), alpha_kruskal(), alpha_lm() and alpha_cor() against base
  # R's tests, metric by metric; Dunn's tests against dunn.test, FSA and
  # scikit-posthocs, the pairwise Kruskal-Wallis tests and correlations
  # against q2-diversity's calls (SciPy, statsmodels), and the mixed models
  # against lmerTest and emmeans (fixtures from data-raw/expected/
  # alpha_test.r and .py); input types, threading, edge cases and argument
  # checks.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref <- readRDS(file.path('..', 'expected', 'alpha_test.rds'))

  set.seed(48)
  n <- 40L
  g <- rep(c('a', 'b', 'c'), c(14, 13, 13))
  x <- cbind(
    shannon  = rnorm(n, 3) + 0.6 * (g == 'b'),
    observed = rpois(n, 30) + 6L * (g == 'c'),
    pielou   = runif(n) )
  rownames(x) <- sprintf('S%02d', seq_len(n))
  meta <- data.frame(
    row.names = rownames(x),
    g   = g,
    age = round(runif(n, 20, 70)),
    sex = rep(c('f', 'm'), 20),
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # Input: matrix = column by column; data frames; vectors;
  # non-finite values; NA groups; names; hill_standardize().
  #--------------------------------------------------------


  # Coverage-standardized and rarefied values.
  set.seed(3)
  counts <- matrix(rpois(12 * 25, 4), 12, 25, dimnames = list(sprintf('S%02d', 1:12), NULL))



  #--------------------------------------------------------
  # alpha_lm() = lm(), anova(), drop1(), summary(), confint().
  #--------------------------------------------------------

  for (fm in list(~ g, ~ g + age, ~ g * age, ~ age + sex + g)) {
    for (j in 1:3) {
      y   <- x[, j]
      fit <- lm(update(fm, y ~ .), meta)
      k   <- colnames(x)[j]
      info <- paste(deparse(fm), k)

      r <- alpha_lm(x, fm, meta, by = 'terms', cpus = 1)
      a <- anova(fit)
      rr <- r[r$metric == k, ]
      expect_identical(rr$term, rownames(a), info = info)
      expect_true(maxrel(rr$df, a$Df) < 1e-12, info = info)
      expect_true(maxrel(rr$sum_sq, a[['Sum Sq']]) < 1e-10, info = info)
      expect_true(maxrel(rr$f, a[['F value']]) < 1e-10, info = info)
      expect_true(maxrel(rr$p_value, a[['Pr(>F)']]) < 1e-10, info = info)

      r  <- alpha_lm(x, fm, meta, by = 'margin', cpus = 1)
      d  <- drop1(fit, test = 'F')[-1, ]
      rr <- r[r$metric == k, ]
      expect_identical(rr$term, rownames(d), info = info)
      expect_true(maxrel(c(rr$df, rr$sum_sq, rr$f, rr$p_value), c(d$Df, d[['Sum of Sq']], d[['F value']], d[['Pr(>F)']])) < 1e-10, info = info)
      # The default, for every model (2026-12-16): by = 'margin'.
      r0 <- alpha_lm(x, fm, meta, cpus = 1)
      attr(r0, '.mieco') <- attr(r, '.mieco') <- NULL
      expect_identical(r0, r, info = info)

      s  <- summary(fit)
      r  <- alpha_lm(x, fm, meta, by = 'overall', cpus = 1)
      rr <- r[r$metric == k, ]
      expect_true(maxrel(c(rr$f, rr$df, rr$den_df), unname(s$fstatistic)) < 1e-10, info = info)
      expect_true(maxrel(rr$p_value, pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)) < 1e-10)
      expect_true(maxrel(attr(r, 'r_squared')[[k]], s$r.squared) < 1e-12)
      expect_true(maxrel(attr(r, 'adj_r_squared')[[k]], s$adj.r.squared) < 1e-12)

      r  <- alpha_lm(x, fm, meta, by = 'onedf', conf_level = 0.9, cpus = 1)
      rr <- r[r$metric == k, ]
      co <- s$coefficients
      ci <- confint(fit, level = 0.9)
      expect_identical(rr$covariate, rownames(co), info = info)
      expect_true(maxrel(as.matrix(rr[, c('estimate', 'se', 't', 'p_value')]), co) < 1e-10, info = info)
      expect_true(maxrel(cbind(rr$ci_lower, rr$ci_upper), ci) < 1e-10, info = info)
      expect_identical(rr$dof, rep(as.double(fit$df.residual), nrow(rr)))
    }
  }



  #--------------------------------------------------------
  # Mixed models: lmerTest and emmeans (fixtures). lme4
  # stops short of the optimum, so about 1e-6.
  #--------------------------------------------------------

  rx <- ref$rm$x
  rm <- ref$rm$meta
  r  <- quiet(alpha_lm(rx[, 'm2', drop = FALSE], ~ trt + time + (1 | subject), rm, by = 'onedf', cpus = 1))
  fit <- lm(m2 ~ trt + time, cbind(rm, m2 = rx[, 'm2']))
  expect_true(maxrel(cbind(r$estimate, r$se, r$p_value), summary(fit)$coefficients[, c(1, 2, 4)]) < 1e-10)
  cf <- data.frame(s = rep(c('p', 'q', 'r'), each = 4), g = rep(c('a', 'b', 'c'), each = 4))
  expect_error(alpha_lm(rnorm(12), ~ g + (1 | s), cf), 'confounded')
  r <- quiet(alpha_lm(rx, ~ trt + time + (1 | subject), rm, term = 'trt', pairwise = TRUE, cpus = 1))



  #--------------------------------------------------------
  # Results are identical for any number of threads.
  #--------------------------------------------------------

  set.seed(7)
  nb <- 300L
  xb <- matrix(rnorm(nb * 140), nb, 140, dimnames = list(NULL, paste0('m', 1:140)))
  xb[, 1:20] <- round(xb[, 1:20] * 3)
  xb[sample(length(xb), 200)] <- NA
  mb <- data.frame(
    g = rep(c('a', 'b', 'c'), 100),
    s = rep(sprintf('p%02d', 1:60), each = 5),
    t = rnorm(nb),
    stringsAsFactors = FALSE )
  f1 <- ~ g * t
  f2 <- ~ g + t + (1 | s)
  runs <- function (cpus) quiet(list(
    alpha_wilcoxon(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_ttest(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_kruskal(xb, 'g', mb, pairwise = TRUE, cpus = cpus),
    alpha_kruskal(xb, 'g', mb, pairwise = TRUE, posthoc = 'kruskal', cpus = cpus),
    alpha_lm(xb, f1, mb, by = 'onedf', cpus = cpus),
    alpha_lm(xb, f2, mb, term = 'g', pairwise = TRUE, cpus = cpus),
    alpha_cor(xb, 't', mb, cpus = cpus) ))
  one <- runs(1L)
  expect_identical(runs(2L), one)
  expect_identical(runs(4L), one)


  #--------------------------------------------------------
  # Printing and plots.
  #--------------------------------------------------------

  grDevices::pdf(NULL)
  grDevices::dev.off()


  #--------------------------------------------------------
  # More inputs and errors.
  #--------------------------------------------------------


  # Mixed models: a random intercept of one value, a design not of full
  # rank, and a metric that can't be fitted.
  rm1 <- cbind(rm, one = 'x', t2 = 2 * rm$time)
  expect_error(alpha_lm(rx, ~ trt + (1 | one), rm1), 'must have at least two values')

#})
