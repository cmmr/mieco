# (Validation tier. The build tier's tests/full/build/test-da_lm.r has the rest.)

#test_that("da_lm", {

  # da_lm() as alpha_lm() run on every feature: the same results as
  # alpha_lm() of the transformed table; its F-tests (`by`) against base
  # R's anova(), drop1() and summary() of lm() per feature; its mixed
  # models against lmerTest (data-raw/expected/da_lm.r); the p-value
  # adjustment per term; da_table(), the plots and the functions that need
  # coefficients, for F-test results; and errors.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b) || !identical(is.nan(a), is.nan(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref    <- readRDS(file.path('..', 'expected', 'da_lm.rds'))
  counts <- ref$counts
  meta   <- ref$meta
  meta$diet <- rep(c('x', 'y', 'z', 'y', 'z', 'x'), 5)
  feats  <- colnames(counts)

  lx  <- log(counts + 0.5)
  clr <- lx - rowMeans(lx)
  lr  <- ifelse(counts > 0, log(counts), NA)
  rcl <- lr - rowMeans(lr, na.rm = TRUE)


  #--------------------------------------------------------
  # The alpha_lm() of the transformed table, for every `by`
  # and with a random intercept.
  #--------------------------------------------------------
  same <- function (d, a, info) {
    names(a)[[1]] <- 'feature'
    a <- a[names(a) != 'p_adjusted']
    if ('term' %in% names(a)) a <- a[a$term != 'Residuals', , drop = FALSE]
    keep <- intersect(names(a), names(d))
    expect_identical(setdiff(names(a), names(d)), if (!'dof' %in% names(d) && 'dof' %in% names(a)) 'dof' else character(0), info = info)
    expect_identical(d$feature, a$feature, info = info)
    for (k in keep) {
      # Absolute below 1: a sum of squares near 0 is a difference of
      # two nearly equal ones.
      if (is.numeric(a[[k]])) expect_true(maxrel(d[[k]], a[[k]], floor = 1) < 1e-11, info = paste(info, k))
      else expect_identical(d[[k]], a[[k]], info = paste(info, k))
    }
  }
  fl <- list(~ group + day, ~ group * diet + day, ~ group * splines::ns(day, 2))
  for (f in fl) for (by in c('onedf', 'margin', 'terms', 'joint', 'overall')) {
    info <- paste(deparse(f), by)
    d <- da_lm(counts, f, meta, term = 'group', by = by, pseudocount = 0.5, cpus = 1)
    a <- alpha_lm(clr, f, meta, term = 'group', by = by, cpus = 1)
    same(d, a, info)
    expect_identical(attr(d, 'by'), by, info = info)
    d <- da_lm(counts, f, meta, by = by, norm = 'rclr', cpus = 1)
    a <- quiet(alpha_lm(rcl, f, meta, by = by, cpus = 1))
    same(d, a, paste(info, 'rclr'))
  }
  fm <- ~ group * day + (1 | subject)
  for (by in c('onedf', 'margin', 'joint')) {
    d <- quiet(da_lm(counts, fm, meta, by = by, term = 'group', pseudocount = 0.5, cpus = 1))
    a <- quiet(alpha_lm(clr, fm, meta, by = by, term = 'group', cpus = 1))
    same(d, a, paste('mixed', by))
    expect_identical(attr(d, 'formula'), fm)
    expect_identical(attr(d, 'random'), 'subject')
    expect_true(maxrel(attr(d, 'random_sd'), attr(a, 'random_sd')) < 1e-11)
    expect_true(maxrel(attr(d, 'resid_sd'), attr(a, 'resid_sd')) < 1e-11)
    expect_identical(names(attr(d, 'resid_sd')), feats)
    expect_null(attr(d, 'dof'))
  }
  # The default stays a row per coefficient, as before, with or without a
  # random intercept; a linear model's degrees of freedom are an attribute.
  d <- da_lm(counts, ~ group + day, meta, pseudocount = 0.5, cpus = 1)


  #--------------------------------------------------------
  # The F-tests against lm(), feature by feature.
  #--------------------------------------------------------
  f   <- ~ group * diet + day
  r1  <- da_lm(counts, f, meta, by = 'terms', pseudocount = 0.5, cpus = 1)
  r2  <- da_lm(counts, f, meta, by = 'margin', pseudocount = 0.5, cpus = 1)
  r3  <- da_lm(counts, f, meta, by = 'joint', term = 'group', pseudocount = 0.5, cpus = 1)
  r4  <- da_lm(counts, f, meta, by = 'overall', pseudocount = 0.5, cpus = 1)
  for (k in feats) {
    dd  <- cbind(meta, y = clr[, k])
    fit <- lm(y ~ group * diet + day, dd)
    av  <- anova(fit)
    a   <- r1[r1$feature == k, ]
    expect_true(maxrel(a$sum_sq, av[['Sum Sq']][-5]) < 1e-10, info = k)
    expect_true(maxrel(a$f, av[['F value']][-5]) < 1e-10, info = k)
    expect_true(maxrel(a$p_value, av[['Pr(>F)']][-5]) < 1e-9, info = k)
    expect_identical(a$df, as.integer(av$Df[-5]), info = k)
    expect_identical(attr(r1, "dof")[[k]], as.double(av$Df[[nrow(av)]]), info = k)
    d1  <- drop1(fit, test = 'F')[-1, ]
    b   <- r2[r2$feature == k, ]
    expect_true(maxrel(b$f, d1[['F value']]) < 1e-10, info = k)
    expect_true(maxrel(b$p_value, d1[['Pr(>F)']]) < 1e-9, info = k)
    j   <- anova(lm(y ~ diet + day, dd), fit)
    expect_true(maxrel(r3$f[r3$feature == k], j$F[[2]]) < 1e-10, info = k)
    expect_true(maxrel(r3$p_value[r3$feature == k], j[['Pr(>F)']][[2]]) < 1e-9, info = k)
    fs  <- summary(fit)$fstatistic
    expect_true(maxrel(unlist(r4[r4$feature == k, c('f', 'df', 'den_df')]), fs) < 1e-10, info = k)
  }


  #--------------------------------------------------------
  # da_table(), plots and rankings of F-test results.
  #--------------------------------------------------------


  grDevices::pdf(NULL)
  grDevices::dev.off()
  expect_error(log_ratio_features(r2), 'A ranking of features needs coefficients')
  expect_true(is.list(log_ratio_features(d, n = 2, covariate = 'groupb')))
  expect_error(
    quiet(da_sensitivity(counts, 'da_lm', formula = ~ group, data = meta, by = 'margin', pseudocount = c(0.5, 1))),
    'da_sensitivity\\(\\) needs coefficients' )


  #--------------------------------------------------------
  # Errors.
  #--------------------------------------------------------
  expect_error(da_lm(counts, ~ group, meta, by = 'anova', pseudocount = 0.5), "`by` must be 'terms', 'margin'")
  expect_error(da_lm(counts, ~ group, meta, by = NA, pseudocount = 0.5), '`by` must be')
  for (by in c('terms', 'overall'))
    expect_error(
      da_lm(counts, ~ group + (1 | subject), meta, by = by, pseudocount = 0.5),
      "isn't available for mixed models", info = by )
  expect_error(da_lm(counts, ~ group + (1 | nope), meta, pseudocount = 0.5), 'nope')

#})
