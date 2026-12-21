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
  # The registry, matching, and the wrapper.
  #--------------------------------------------------------

  df <- list_alpha_tests()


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
  for (f in c('add', 'int')) {
    fm <- if (f == 'add') ~ trt + time + (1 | subject) else ~ trt * time + (1 | subject)
    w  <- character(0)
    r1 <- withCallingHandlers(alpha_lm(rx, fm, rm, by = 'onedf', cpus = 1),
      warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
    expect_identical(w, 'Metric "m3": 1 sample with a missing or non-finite value (NA, NaN, or Inf) was left out of its test.')
    r2 <- quiet(alpha_lm(rx, fm, rm, cpus = 1))
    expect_identical(attr(r2, 'by'), 'margin')
    expect_identical(attr(r1, 'random'), 'subject')
    expect_identical(attr(r1, 'formula'), if (f == 'add') ~trt + time + (1 | subject) else ~trt * time + (1 | subject))
    for (k in colnames(rx)) {
      e  <- ref$lmm[[paste(f, k, sep = '_')]]
      a  <- r1[r1$metric == k, ]
      info <- paste(f, k)
      th <- attr(r1, 'random_sd')[[k]] / attr(r1, 'resid_sd')[[k]]
      expect_true(abs(th - e$theta) < 1e-5, info = info)
      expect_true(maxrel(attr(r1, 'resid_sd')[[k]], e$sigma) < 1e-6, info = info)
      expect_identical(a$covariate, e$coef$covariate)
      for (col in c('estimate', 'se', 'dof', 't'))
        expect_true(maxrel(a[[col]], e$coef[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(a$p_value, e$coef$p_value) < 1e-5, info = info)
      b <- r2[r2$metric == k, ]
      d <- e$drop1
      expect_identical(b$term, d$term)
      for (col in c('df', 'den_df', 'f', 'sum_sq', 'mean_sq'))
        expect_true(maxrel(b[[col]], d[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(b$p_value, d$p_value) < 1e-5, info = info)
      if (f == 'add') {
        r3 <- quiet(alpha_lm(rx, fm, rm, term = 'trt', pairwise = TRUE, conf_level = 0.9, cpus = 1))
        p  <- attr(r3, 'pairwise')
        p  <- p[p$metric == k, ]
        expect_identical(paste(p$group1, '-', p$group2), e$pairs$contrast)
        for (col in c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper'))
          expect_true(maxrel(p[[col]], e$pairs[[col]], floor = 1) < 1e-6, info = paste(info, col))
        expect_true(maxrel(p$p_value, e$pairs$p_value) < 1e-5, info = info)
      }
    }
  }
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

  r <- alpha_kruskal(x, 'g', meta, pairwise = TRUE, cpus = 1)
  out <- capture.output(print(r))
  expect_true(any(grepl('Kruskal-Wallis Test', out)))
  expect_true(any(grepl("Dunn's tests \\(p-values adjusted by Holm's method\\)", out)))
  expect_true(any(grepl('Linear Mixed Model: coefficients', capture.output(print(r1)))))
  expect_true(any(grepl('Linear Model: sequential F-tests', capture.output(print(alpha_lm(x, ~ g, meta, by = 'terms', cpus = 1))))))
  expect_true(any(grepl("Spearman's rank correlation", capture.output(print(alpha_cor(x, 'age', meta, cpus = 1))))))
  expect_false(any(grepl('.mieco', out, fixed = TRUE)))

  # The result: its kinds, and the plots that apply to it, default first.
  mi <- function (x) attr(x, '.mieco')
  expect_true(is_mieco(r, 'alpha_test') && is.data.frame(r))
  expect_identical(class(r), c('mieco', 'data.frame'))
  expect_identical(mi(r)$kind, c('alpha_kruskal', 'alpha_test'))
  expect_identical(mi(r)$fn, 'alpha_kruskal')
  expect_identical(mi(alpha_ttest(x, 'g', meta, pairwise = TRUE, cpus = 1))$kind, c('alpha_ttest', 'alpha_test'))
  # A history step with the arguments given.
  h <- mi(alpha_kruskal(x, 'g', meta, pairwise = TRUE, p_adjust = 'BH', cpus = 1))$history
  expect_identical(h[[length(h)]]$fn, 'alpha_kruskal')
  expect_identical(h[[length(h)]]$args, list(groups = 'g', pairwise = TRUE, p_adjust = 'BH'))
  expect_identical(h[[length(h)]]$omitted, c('x', 'data'))

  drawn <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(r))
  expect_true(drawn(r, metric = 'observed', type = 'forest'))
  expect_true(drawn(r, metric = 3))
  expect_true(drawn(alpha_wilcoxon(x, 'g', meta, contrast = c('a', 'c'), cpus = 1)))
  expect_true(drawn(alpha_wilcoxon(x, 'g', meta, contrast = c('a', NA), cpus = 1), type = 'forest'))
  expect_true(drawn(alpha_ttest(x, 'g', meta, pairwise = TRUE, cpus = 1), main = 'Mine'))
  expect_true(drawn(alpha_lm(x, ~ g + age, meta, term = 'g', pairwise = TRUE, cpus = 1)))
  expect_true(drawn(alpha_lm(x, ~ age, meta, cpus = 1)))
  expect_true(drawn(alpha_cor(x, 'age', meta, cpus = 1)))
  expect_true(drawn(r, type = 'box'))
  grDevices::dev.off()
  expect_identical(mieco:::alpha_print_label_short(r), 'Kruskal-Wallis Test')
  expect_identical(mieco:::alpha_metric_name('shannon'), 'Shannon Diversity Index')
  expect_identical(mieco:::alpha_metric_name('q1'), 'q1')



  #--------------------------------------------------------
  # More inputs and errors.
  #--------------------------------------------------------

  expect_identical(names(list_alpha_tests('list')), df$id)

  # `groups` is required by every wrapper but alpha_lm().
  expect_error(alpha_wilcoxon(x), '`groups` is required')

  # Sample names with NA are ignored; `data` as a vector, a matrix, or not
  # a table; a factor's NA level is a group.
  xu <- x; rownames(xu) <- NULL
  k0 <- alpha_kruskal(xu, meta$g, cpus = 1)
  expect_identical(alpha_kruskal(x, 'g', as.matrix(meta), cpus = 1)$p_value, k0$p_value)
  expect_identical(alpha_kruskal(x, factor(meta$g), cpus = 1)$p_value, k0$p_value)
  gna <- addNA(factor(replace(meta$g, meta$g == 'c', NA)))
  expect_identical(levels(attr(alpha_kruskal(x, gna, cpus = 1), 'values')$group),
                   c('a', 'b', 'NA'))

  # alpha_lm()'s `groups` as values, with or without `data`; its errors.
  l0 <- alpha_lm(x, ~ g, meta, cpus = 1)
  expect_identical(alpha_lm(x, groups = meta$g, cpus = 1)$p_value, l0$p_value)
  expect_error(alpha_lm(x, ~ 1, meta, by = 'margin'), '`formula` has no terms to test')
  # by = 'margin' for a model without an intercept: the term is all.
  r0 <- alpha_lm(x, ~ 0 + age, meta, by = 'margin', cpus = 1)
  expect_true(all(r0$df == 1))
  expect_equal(r0$sum_sq, unname(colSums(x^2) - colSums(stats::lm.fit(cbind(meta$age), x)$residuals^2)),
               tolerance = 1e-10)

  # Mixed models: a random intercept of one value, a design not of full
  # rank, and a metric that can't be fitted.
  rm1 <- cbind(rm, one = 'x', t2 = 2 * rm$time)
  expect_error(alpha_lm(rx, ~ trt + (1 | one), rm1), 'must have at least two values')
  bad <- cbind(rx, few = NA, few2 = NA)
  bad[1:3, 'few'] <- 1:3
  bad[1:3, 'few2'] <- 3:1
  w <- character(0)
  r <- withCallingHandlers(alpha_lm(bad, ~ trt + time + (1 | subject), rm, cpus = 1),
    warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_true(any(grepl("could not be fitted to metrics 'few', 'few2'", w, fixed = TRUE)))
  expect_true(all(is.nan(r$p_value[r$metric %in% c('few', 'few2')])))
  expect_true(any(grepl("Pearson's correlation",
                        capture.output(print(alpha_cor(x, 'age', meta, method = 'pearson', cpus = 1))))))

  # The other pairwise headers; the other `by` labels.
  out <- capture.output(print(alpha_kruskal(x, 'g', meta, pairwise = TRUE, posthoc = 'kruskal', p_adjust = 'none', cpus = 1)))
  expect_true(any(grepl('Kruskal-Wallis tests of each pair (p-values not adjusted)', out, fixed = TRUE)))
  out <- capture.output(print(alpha_lm(x, ~ g + age, meta, term = 'g', pairwise = TRUE, cpus = 1)))
  expect_true(any(grepl("Pairwise contrasts (p-values adjusted by Holm's method)", out, fixed = TRUE)))
  expect_identical(mieco:::alpha_print_label(alpha_lm(x, ~ g, meta, by = 'margin', cpus = 1)),
                   'Linear Model: F-tests of each term (marginal)')

#})
