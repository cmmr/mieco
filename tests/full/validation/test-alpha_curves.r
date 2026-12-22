# (Validation tier. The build tier's tests/full/build/test-alpha_curves.r has the rest.)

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

  ref  <- readRDS(file.path('..', 'expected', 'alpha_curves.rds'))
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
  pdf(NULL)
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

#})
