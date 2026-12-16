#test_that("alpha_curves", {

  # Curves over time in alpha_lm(): natural spline terms, ns(day, 3), in
  # linear models against lm(), anova(), drop1() and summary(), and in
  # mixed models with a random intercept against lmerTest and emmeans
  # (fixtures from data-raw/expected/alpha_curves.r).

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref  <- readRDS(file.path('expected', 'alpha_curves.rds'))
  x    <- ref$x
  meta <- ref$meta
  kn   <- ref$knots
  bk   <- ref$bknots



  #--------------------------------------------------------
  # Linear models: each metric against lm() of the same
  # formula. m3 has missing values: its spline keeps the
  # knots of every sample's day (one design for all the
  # metrics), so lm() is given those knots.
  #--------------------------------------------------------
  fint <- ~ group * splines::ns(day, 3)
  fadd <- ~ group + splines::ns(day, 3)
  ofit <- function (k, add) {
    d <- cbind(meta, y = x[, k])
    if (add) lm(y ~ group + splines::ns(day, knots = kn, Boundary.knots = bk), d)
    else     lm(y ~ group * splines::ns(day, knots = kn, Boundary.knots = bk), d)
  }
  # The knots are those ns() places on every sample's day (R < 4.1 names
  # them for their quantiles, "33.33333%"; the values are the same).
  b <- splines::ns(meta$day, 3)
  expect_identical(unname(attr(b, 'knots')), kn)
  expect_identical(attr(b, 'Boundary.knots'), bk)

  for (add in c(FALSE, TRUE)) {
    fm <- if (add) fadd else fint
    r1 <- quiet(alpha_lm(x, fm, meta, by = 'onedf', conf_level = 0.9, cpus = 1))
    r2 <- quiet(alpha_lm(x, fm, meta, by = 'terms', cpus = 1))
    r3 <- quiet(alpha_lm(x, fm, meta, by = 'margin', cpus = 1))
    r4 <- quiet(alpha_lm(x, fm, meta, by = 'overall', cpus = 1))
    for (k in colnames(x)) {
      info <- paste(if (add) 'add' else 'int', k)
      fit  <- ofit(k, add)
      s    <- summary(fit)
      a    <- r1[r1$metric == k, ]
      expect_identical(length(a$estimate), length(coef(fit)), info = info)
      expect_true(maxrel(a$estimate, coef(fit)) < 1e-10, info = info)
      expect_true(maxrel(a$se, s$coefficients[, 2]) < 1e-10, info = info)
      expect_true(maxrel(a$t, s$coefficients[, 3]) < 1e-10, info = info)
      expect_true(maxrel(a$p_value, s$coefficients[, 4]) < 1e-9, info = info)
      expect_true(maxrel(cbind(a$ci_lower, a$ci_upper), confint(fit, level = 0.9)) < 1e-10, info = info)
      expect_true(all(a$dof == fit$df.residual), info = info)

      av <- anova(fit)
      b2 <- r2[r2$metric == k, ]
      expect_identical(b2$df, as.integer(av$Df), info = info)
      expect_true(maxrel(b2$sum_sq, av[['Sum Sq']]) < 1e-10, info = info)
      expect_true(maxrel(b2$f[-nrow(b2)], av[['F value']][-nrow(av)]) < 1e-10, info = info)
      expect_true(maxrel(b2$p_value[-nrow(b2)], av[['Pr(>F)']][-nrow(av)]) < 1e-9, info = info)

      d1 <- drop1(fit, test = 'F')[-1, ]
      b3 <- r3[r3$metric == k, ]
      expect_identical(nrow(b3), nrow(d1), info = info)
      expect_true(maxrel(b3$sum_sq, d1[['Sum of Sq']]) < 1e-10, info = info)
      expect_true(maxrel(b3$f, d1[['F value']]) < 1e-10, info = info)
      expect_true(maxrel(b3$p_value, d1[['Pr(>F)']]) < 1e-9, info = info)

      fs <- s$fstatistic
      b4 <- r4[r4$metric == k, ]
      expect_true(maxrel(c(b4$f, b4$df, b4$den_df), fs) < 1e-10, info = info)
      expect_true(maxrel(attr(r4, 'r_squared')[[k]], s$r.squared) < 1e-10, info = info)
    }
  }
  # The term labels are the formula's, as anova()'s.
  r <- quiet(alpha_lm(x, fint, meta, by = 'terms', cpus = 1))
  expect_identical(unique(r$term), c('group', 'splines::ns(day, 3)', 'group:splines::ns(day, 3)', 'Residuals'))
  # The default (by = 'margin'): the interaction alone, as drop1().
  r <- quiet(alpha_lm(x, fint, meta, cpus = 1))
  expect_identical(unique(r$term), 'group:splines::ns(day, 3)')
  expect_identical(attr(r, 'by'), 'margin')

  # Where every metric has every value, the knots are what lm() would
  # place itself.
  y   <- x[, 'm1']
  fit <- lm(y ~ group * splines::ns(day, 3), meta)
  r   <- alpha_lm(y, fint, meta, by = 'onedf', cpus = 1)
  expect_true(maxrel(r$estimate, coef(fit)) < 1e-10)
  expect_identical(r$covariate, names(coef(fit)))

  # The formula as a string, with ns() through splines:: or attached.
  r  <- quiet(alpha_lm(x, fint, meta, cpus = 1))
  expect_identical(quiet(alpha_lm(x, '~ group * splines::ns(day, 3)', meta, cpus = 1))$f, r$f)
  expect_identical(quiet(alpha_lm(x, 'group * splines::ns(day, 3)', meta, cpus = 1))$f, r$f)
  if (!'package:splines' %in% search()) {
    expect_error(alpha_lm(x, ~ group * ns(day, 3), meta), 'could not find function "ns"')
    expect_error(alpha_lm(x, '~ group * ns(day, 3)', meta), 'could not find function "ns"')
  }

  # The spline's degrees of freedom, or its knots, as ns() takes them.
  r5 <- alpha_lm(y, ~ splines::ns(day, df = 4), meta, by = 'onedf', cpus = 1)
  expect_true(maxrel(r5$estimate, coef(lm(y ~ splines::ns(day, df = 4), meta))) < 1e-10)
  r6 <- alpha_lm(y, ~ group + splines::ns(day, knots = c(7, 14)), meta, by = 'onedf', cpus = 1)
  expect_true(maxrel(r6$estimate, coef(lm(y ~ group + splines::ns(day, knots = c(7, 14)), meta))) < 1e-10)

  # A curve with a covariate besides. Samples with missing metadata are
  # left out before the knots are placed, so the knots are those of the
  # samples tested (lm() places them first, then na.omit drops the rows).
  md <- meta
  md$age <- seq_len(nrow(md)) %% 7 + 30
  md$age[[3]] <- NA
  expect_warning(r <- alpha_lm(y, ~ age + group * splines::ns(day, 3), md, by = 'onedf', cpus = 1), 'left out')
  ok  <- !is.na(md$age)
  fit <- lm(y[ok] ~ age + group * splines::ns(day, 3), md[ok, ])
  expect_true(maxrel(r$estimate, coef(fit)) < 1e-10)

  # Pairs of groups when the curve is shared: one contrast of the model.
  r <- alpha_lm(y, fadd, meta, term = 'group', pairwise = TRUE, cpus = 1)
  p <- attr(r, 'pairwise')
  fit <- lm(y ~ group + splines::ns(day, 3), meta)
  expect_true(maxrel(p$estimate, -coef(fit)[['grouptrt']]) < 1e-10)
  expect_true(maxrel(p$p_value, summary(fit)$coefficients['grouptrt', 4]) < 1e-9)
  # When each group has its own curve, their difference depends on the
  # day: compared at the median day (test-alpha_emmeans.r has more).
  p <- attr(alpha_lm(y, fint, meta, term = 'group', pairwise = TRUE, cpus = 1), 'pairwise')
  expect_identical(p$day, median(meta$day))
  # The spline's variable is not a term of its own.
  expect_error(alpha_lm(y, fint, meta, term = 'day'), 'must be a term in `formula`')

  # Plots: the term of interest (or the first term) by group.
  r <- alpha_lm(y, fint, meta, cpus = 1)
  expect_identical(attr(r, 'values')$name, 'group')
  pdf(NULL)
  expect_silent(plot(r))
  dev.off()



  #--------------------------------------------------------
  # Mixed models: lmerTest and emmeans (fixtures). lme4
  # stops short of the optimum, so about 1e-6.
  #--------------------------------------------------------
  for (f in c('int', 'add')) {
    fm <- if (f == 'int') ~ group * splines::ns(day, 3) + (1 | subject)
          else            ~ group + splines::ns(day, 3) + (1 | subject)
    r1 <- quiet(alpha_lm(x, fm, meta, by = 'onedf', cpus = 1))
    r2 <- quiet(alpha_lm(x, fm, meta, cpus = 1))
    expect_identical(attr(r2, 'by'), 'margin')
    expect_identical(attr(r1, 'random'), 'subject')
    expect_identical(attr(r1, 'formula'), fm)
    for (k in colnames(x)) {
      e    <- ref$lmm[[paste(f, k, sep = '_')]]
      info <- paste(f, k)
      a    <- r1[r1$metric == k, ]
      th   <- attr(r1, 'random_sd')[[k]] / attr(r1, 'resid_sd')[[k]]
      expect_true(abs(th - e$theta) < 1e-5, info = info)
      expect_true(maxrel(attr(r1, 'resid_sd')[[k]], e$sigma) < 1e-6, info = info)
      for (col in c('estimate', 'se', 'dof', 't'))
        expect_true(maxrel(a[[col]], e$coef[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(a$p_value, e$coef$p_value) < 1e-5, info = info)
      b <- r2[r2$metric == k, ]
      d <- e$drop1
      expect_identical(nrow(b), nrow(d), info = info)
      for (col in c('df', 'den_df', 'f', 'sum_sq', 'mean_sq'))
        expect_true(maxrel(b[[col]], d[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(b$p_value, d$p_value) < 1e-5, info = info)
      if (f == 'add') {
        r3 <- quiet(alpha_lm(x, fm, meta, term = 'group', pairwise = TRUE, conf_level = 0.9, cpus = 1))
        p  <- attr(r3, 'pairwise')
        p  <- p[p$metric == k, ]
        expect_identical(paste(p$group1, '-', p$group2), e$pairs$contrast, info = info)
        for (col in c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper'))
          expect_true(maxrel(p[[col]], e$pairs[[col]], floor = 1) < 1e-6, info = paste(info, col))
        expect_true(maxrel(p$p_value, e$pairs$p_value) < 1e-5, info = info)
      }
    }
  }
  # The interaction is the one term drop1() can test.
  r <- quiet(alpha_lm(x, ~ group * splines::ns(day, 3) + (1 | subject), meta, cpus = 1))
  expect_identical(unique(r$term), 'group:splines::ns(day, 3)')



  #--------------------------------------------------------
  # The whole-curve test, by = 'joint': the term of interest
  # and every term containing it, in one F-test. Linear
  # models: anova() of the models with and without them.
  #--------------------------------------------------------
  jlab <- 'group + group:splines::ns(day, 3)'
  r <- quiet(alpha_lm(x, fint, meta, term = 'group', by = 'joint', cpus = 1))
  expect_identical(r$metric, colnames(x))
  expect_identical(r$term, rep(jlab, 3))
  expect_identical(attr(r, 'by'), 'joint')
  for (k in colnames(x)) {
    d  <- cbind(meta, y = x[, k])
    m0 <- lm(y ~ splines::ns(day, knots = kn, Boundary.knots = bk), d)
    m1 <- lm(y ~ group * splines::ns(day, knots = kn, Boundary.knots = bk), d)
    av <- anova(m0, m1)
    a  <- r[r$metric == k, ]
    expect_identical(a$df, as.integer(av$Df[[2]]), info = k)
    expect_true(maxrel(c(a$sum_sq, a$f, a$den_df), c(av[['Sum of Sq']][[2]], av$F[[2]], av$Res.Df[[2]])) < 1e-10, info = k)
    expect_true(maxrel(a$mean_sq, a$sum_sq / 4) < 1e-14, info = k)
    expect_true(maxrel(a$p_value, av[['Pr(>F)']][[2]]) < 1e-9, info = k)
  }
  # Without `term`, the first term: here, does the metric change over time?
  r  <- alpha_lm(y, ~ splines::ns(day, 3) * group, meta, by = 'joint', cpus = 1)
  av <- anova(lm(y ~ group, meta), lm(y ~ splines::ns(day, 3) * group, meta))
  expect_identical(r$term, 'splines::ns(day, 3) + splines::ns(day, 3):group')
  expect_true(maxrel(c(r$f, r$p_value), c(av$F[[2]], av[['Pr(>F)']][[2]])) < 1e-9)
  cols <- function (r) lapply(stats::setNames(names(r), names(r)), function (k) r[[k]])
  expect_identical(
    cols(alpha_lm(y, fint, meta, by = 'joint', cpus = 1)),
    cols(alpha_lm(y, fint, meta, term = 'group', by = 'joint', cpus = 1)) )

  # Three groups, a covariate, and the term of interest not first; a term
  # in no interaction is its 'margin' test.
  md <- meta
  md$g3  <- rep(c('x', 'y', 'z'), length.out = nrow(md))
  md$age <- seq_len(nrow(md)) %% 7 + 30
  r  <- alpha_lm(y, ~ age + g3 * splines::ns(day, 3), md, term = 'g3', by = 'joint', cpus = 1)
  av <- anova(lm(y ~ age + splines::ns(day, 3), md), lm(y ~ age + g3 * splines::ns(day, 3), md))
  expect_identical(r$term, 'g3 + g3:splines::ns(day, 3)')
  expect_identical(r$df, 8L)
  expect_true(maxrel(c(r$f, r$den_df, r$p_value), c(av$F[[2]], av$Res.Df[[2]], av[['Pr(>F)']][[2]])) < 1e-9)
  r  <- alpha_lm(y, ~ age + g3 * splines::ns(day, 3), md, term = 'age', by = 'joint', cpus = 1)
  rm <- alpha_lm(y, ~ age + g3 * splines::ns(day, 3), md, by = 'margin', cpus = 1)
  expect_identical(r$term, 'age')
  expect_equal(r, rm[rm$term == 'age', ], check.attributes = FALSE)

  # Mixed models: lmerTest's contest(joint = TRUE) (fixtures).
  fmm <- ~ group * splines::ns(day, 3) + (1 | subject)
  r1  <- quiet(alpha_lm(x, fmm, meta, term = 'group', by = 'joint', cpus = 1))
  r2  <- quiet(alpha_lm(x, ~ splines::ns(day, 3) * group + (1 | subject), meta, by = 'joint', cpus = 1))
  expect_identical(r1$term, rep(jlab, 3))
  expect_identical(r2$term, rep('splines::ns(day, 3) + splines::ns(day, 3):group', 3))
  for (k in colnames(x)) {
    for (w in c('group', 'day')) {
      e <- ref$lmm[[paste0('int_', k)]][[paste0('joint_', w)]]
      a <- if (w == 'group') r1[r1$metric == k, ] else r2[r2$metric == k, ]
      info <- paste(k, w)
      expect_identical(a$df, as.integer(e$df), info = info)
      for (col in c('den_df', 'f', 'sum_sq', 'mean_sq'))
        expect_true(maxrel(a[[col]], e[[col]]) < 1e-6, info = paste(info, col))
      expect_true(maxrel(a$p_value, e$p_value) < 1e-5, info = info)
    }
  }

  # Printing and plots.
  out <- utils::capture.output(print(r1))
  expect_true(any(grepl('Linear Mixed Model: joint F-test of a term and its interactions', out, fixed = TRUE)))
  out <- utils::capture.output(print(alpha_lm(y, fint, meta, by = 'joint', cpus = 1)))
  expect_true(any(grepl('Linear Model: joint F-test of a term and its interactions', out, fixed = TRUE)))
  expect_identical(
    alpha_plot_sub(r1, 'alpha_lm', 'm1'),
    sprintf('%s: F = %s, %s', jlab, alpha_fmt(r1$f[[1]]), alpha_fmt_p(r1$p_value[[1]])) )
  pdf(NULL)
  expect_silent(plot(r1, metric = 'm2'))
  dev.off()

  # Errors.
  expect_error(alpha_lm(y, fint, meta, by = 'jointly'), "'terms', 'margin', 'joint', 'overall', 'onedf', or 'random'")
  expect_error(alpha_lm(y, ~ 1, meta, by = 'joint'), 'no terms to test')
  expect_error(alpha_lm(y, fmm, meta, by = 'terms'), "use 'margin', 'joint', 'onedf', or 'random'")



  #--------------------------------------------------------
  # Results are the same for any number of threads.
  #--------------------------------------------------------
  for (fm in list(fint, ~ group * splines::ns(day, 3) + (1 | subject))) {
    for (by in c('onedf', 'joint')) {
      r <- lapply(c(1L, 2L, 4L), function (cpus) quiet(alpha_lm(x, fm, meta, by = by, cpus = cpus)))
      expect_identical(r[[1]], r[[2]])
      expect_identical(r[[1]], r[[3]])
    }
  }

#})
