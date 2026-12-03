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
  cols  <- function (r) { attributes(r) <- list(names = names(r), row.names = seq_len(nrow(r)), class = 'data.frame'); r }

  ref    <- readRDS(file.path('expected', 'da_lm.rds'))
  counts <- ref$counts
  meta   <- ref$meta
  meta$diet <- rep(c('x', 'y', 'z', 'y', 'z', 'x'), 5)
  D      <- ncol(counts)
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
  expect_identical(attr(d, 'by'), 'onedf')
  expect_identical(names(d), c('feature', 'covariate', 'estimate', 'se', 't', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(attr(d, 'dof'), stats::setNames(rep(27, D), feats))
  dm <- quiet(da_lm(counts, ~ group + day + (1 | subject), meta, pseudocount = 0.5, cpus = 1))
  expect_identical(attr(dm, 'by'), 'onedf')
  expect_identical(names(dm), c('feature', 'covariate', 'estimate', 'se', 't', 'dof', 'ci_lower', 'ci_upper', 'p_value', 'p_adjusted', 'reject'))


  #--------------------------------------------------------
  # The F-tests against lm(), feature by feature.
  #--------------------------------------------------------
  f   <- ~ group * diet + day
  r1  <- da_lm(counts, f, meta, by = 'terms', pseudocount = 0.5, cpus = 1)
  r2  <- da_lm(counts, f, meta, by = 'margin', pseudocount = 0.5, cpus = 1)
  r3  <- da_lm(counts, f, meta, by = 'joint', term = 'group', pseudocount = 0.5, cpus = 1)
  r4  <- da_lm(counts, f, meta, by = 'overall', pseudocount = 0.5, cpus = 1)
  expect_identical(names(r1), c('feature', 'term', 'df', 'sum_sq', 'mean_sq', 'f', 'den_df', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(names(r4), c('feature', 'df', 'den_df', 'f', 'p_value', 'p_adjusted', 'reject'))
  expect_false('Residuals' %in% r1$term)
  expect_identical(unique(r1$term), c('group', 'diet', 'day', 'group:diet'))
  expect_identical(unique(r2$term), c('day', 'group:diet'))
  expect_identical(unique(r3$term), 'group + group:diet')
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
  # p-values adjusted over the features, for each term.
  for (r in list(r1, r2)) for (t in unique(r$term)) {
    i <- r$term == t
    expect_equal(r$p_adjusted[i], p.adjust(r$p_value[i], 'BH'), tolerance = 1e-15)
    expect_identical(r$reject[i], r$p_adjusted[i] <= 0.05)
  }
  expect_equal(r4$p_adjusted, p.adjust(r4$p_value, 'BH'), tolerance = 1e-15)
  r5 <- da_lm(counts, f, meta, by = 'margin', pseudocount = 0.5, p_adjust = 'holm', alpha = 0.2, cpus = 1)
  for (t in unique(r5$term)) {
    i <- r5$term == t
    expect_equal(r5$p_adjusted[i], p.adjust(r5$p_value[i], 'holm'), tolerance = 1e-15)
    expect_identical(r5$reject[i], r5$p_adjusted[i] <= 0.2)
  }


  #--------------------------------------------------------
  # Mixed models against lmerTest (fixtures). lme4 stops
  # short of the optimum, so about 1e-6; lmerTest's degrees
  # of freedom come from a numerical Hessian (17.99998 for
  # a balanced design's exact 18), so 1e-5.
  #--------------------------------------------------------
  for (norm in c('clr', 'rclr')) for (mod in c('add', 'int')) {
    fm <- if (mod == 'add') ~ group + day + (1 | subject) else ~ group * day + (1 | subject)
    pc <- if (norm == 'clr') 0.5
    o  <- quiet(da_lm(counts, fm, meta, norm = norm, pseudocount = pc, cpus = 1))
    m  <- quiet(da_lm(counts, fm, meta, by = 'margin', norm = norm, pseudocount = pc, cpus = 1))
    j  <- if (mod == 'int') quiet(da_lm(counts, fm, meta, by = 'joint', term = 'group', norm = norm, pseudocount = pc, cpus = 1))
    for (i in seq_len(D)) {
      k    <- feats[[i]]
      e    <- ref[[norm]][[i]][[mod]]
      info <- paste(norm, mod, k)
      a    <- o[o$feature == k, ]
      expect_true(maxrel(attr(o, 'resid_sd')[[k]], e$sigma) < 1e-6, info = info)
      expect_true(abs(attr(o, 'random_sd')[[k]] - e$random_sd) < 1e-5, info = info)
      cf <- e$coef
      for (col in list(c('estimate', 'Estimate'), c('se', 'Std. Error'), c('t', 't value')))
        expect_true(maxrel(a[[col[[1]]]], cf[, col[[2]]]) < 1e-6, info = paste(info, col[[1]]))
      expect_true(maxrel(a$dof, cf[, 'df']) < 1e-5, info = info)
      expect_true(maxrel(a$p_value, cf[, 'Pr(>|t|)']) < 1e-5, info = info)
      b  <- m[m$feature == k, ]
      d1 <- e$drop1
      expect_identical(b$term, rownames(d1), info = info)
      expect_true(maxrel(b$f, d1[['F value']]) < 1e-6, info = info)
      expect_true(maxrel(b$den_df, d1$DenDF) < 1e-5, info = info)
      expect_true(maxrel(b$sum_sq, d1[['Sum Sq']]) < 1e-6, info = info)
      expect_true(maxrel(b$p_value, d1[['Pr(>F)']]) < 1e-5, info = info)
      if (mod == 'int') {
        jj <- j[j$feature == k, ]
        expect_identical(jj$term, 'group + group:day', info = info)
        expect_identical(jj$df, 2L, info = info)
        expect_true(maxrel(jj$f, e$joint[['F value']]) < 1e-6, info = info)
        expect_true(maxrel(jj$den_df, e$joint$DenDF) < 1e-5, info = info)
        expect_true(maxrel(jj$p_value, e$joint[['Pr(>F)']]) < 1e-5, info = info)
      }
    }
  }

  # A feature whose model can't be fitted: NaN, with a warning naming it.
  cz <- counts
  cz[-(1:2), 'f8'] <- 0L
  expect_warning(
    z <- da_lm(cz, ~ group + (1 | subject), meta, norm = 'rclr', cpus = 1),
    "could not be fitted to feature 'f8'" )
  expect_true(all(is.nan(z$estimate[z$feature == 'f8'])))
  expect_false(any(z$reject[z$feature == 'f8']))
  expect_true(all(is.finite(z$estimate[z$feature != 'f8'])))


  #--------------------------------------------------------
  # Threads, da_test(), missing metadata.
  #--------------------------------------------------------
  for (by in c('onedf', 'margin')) {
    a <- quiet(da_lm(counts, ~ group * day + (1 | subject), meta, by = by, pseudocount = 0.5, cpus = 1))
    b <- quiet(da_lm(counts, ~ group * day + (1 | subject), meta, by = by, pseudocount = 0.5, cpus = 3))
    expect_identical(a, b)
  }
  expect_identical(
    da_test(counts, 'da_lm', 'diet', meta, formula = ~ group + diet, by = 'margin', pseudocount = 0.5),
    da_lm(counts, ~ group + diet, meta, term = 'diet', by = 'margin', pseudocount = 0.5) )
  mn <- meta
  mn$subject[[4]] <- NA
  expect_warning(
    r <- da_lm(counts, ~ group + (1 | subject), mn, pseudocount = 0.5, cpus = 1),
    class = 'mieco_na_dropped' )
  expect_identical(attr(r, 'n_samples'), 29L)
  expect_identical(cols(r), cols(quiet(da_lm(counts[-4, ], ~ group + (1 | subject), meta[-4, ], pseudocount = 0.5, cpus = 1))))


  #--------------------------------------------------------
  # da_table(), plots and rankings of F-test results.
  #--------------------------------------------------------
  t2 <- da_table(r2)
  expect_identical(names(t2), c('feature', 'covariate', 'effect', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(t2$covariate, r2$term)
  expect_identical(t2$effect, r2$f)
  expect_identical(t2$p_adjusted, r2$p_adjusted)
  expect_identical(attr(t2, 'effect_name'), 'f')
  expect_identical(attr(t2, 'log_base'), NA_real_)
  t4 <- da_table(r4)
  expect_true(all(is.na(t4$covariate)))
  expect_identical(t4$effect, r4$f)
  t0 <- da_table(d)
  expect_identical(attr(t0, 'effect_name'), 'estimate')
  expect_identical(t0$effect, d$estimate[d$covariate != '(Intercept)'])

  grDevices::pdf(NULL)
  drawn <- function (expr) { force(expr); TRUE }
  expect_true(drawn(plot(r2)))
  expect_true(drawn(plot(r2, type = 'ma', covariate = 'day')))
  expect_true(drawn(plot(r1, covariate = 'diet')))
  expect_true(drawn(plot(r3)))
  expect_true(drawn(plot(r4, type = 'ma')))
  expect_true(drawn(plot(m)))
  expect_identical(get_mieco(r2, 'plots'), c('volcano', 'ma'))
  for (type in c('forest', 'effect', 'rank')) {
    expect_error(
      plot(r2, type = type),
      paste0('plot_', type, '() cannot draw a result of da_lm(), which has plot_volcano(), plot_ma().'),
      fixed = TRUE, class = 'mieco_input_error', info = type )
    expect_error(plot_mieco_da_lm(r2, type = type), "Fit it again with `by = 'onedf'`", info = type)
  }
  expect_error(plot(r2, covariate = 'group'), "must name a term: one of 'day', 'group:diet'")
  expect_error(plot(r4, covariate = 'group'), "tests none")
  grDevices::dev.off()
  expect_error(log_ratio_features(r2), 'A ranking of features needs coefficients')
  expect_true(is.list(log_ratio_features(d, n = 2, covariate = 'groupb')))
  expect_error(
    quiet(da_sensitivity(counts, 'da_lm', formula = ~ group, data = meta, by = 'margin', pseudocounts = c(0.5, 1))),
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
  expect_error(da_lm(counts, ~ group + (1 | group), meta, pseudocount = 0.5), 'confounded with the fixed effects')
  ms <- meta
  ms$one <- 'a'
  expect_error(da_lm(counts, ~ group + (1 | one), ms, pseudocount = 0.5), 'at least two values')

#})
