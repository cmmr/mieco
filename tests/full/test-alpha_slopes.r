#test_that("alpha_slopes", {

  # alpha_lm() and da_lm() with random slopes, `(day | subject)`, `(day ||
  # subject)` and `(ns(day, 2) | subject)`: the C kernel at lme4's theta
  # (its deviance, coefficients, Var(b) and Kenward-Roger's adjusted
  # Var(b)), Kenward-Roger's F-tests and degrees of freedom against
  # lmerTest and emmeans; its own fit against lme4's (as tight as lme4
  # goes: data-raw/expected/alpha_slopes.r); the random effects' table; da_lm()
  # as alpha_lm(); threads; errors.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)

  ref  <- readRDS(file.path('expected', 'alpha_slopes.rds'))
  x    <- ref$x
  meta <- ref$meta
  six  <- ref$six

  models <- list(
    lin   = list(f = ~ group * day + (day | subject),            fixed = ~ group * day,         z = function (d) cbind(1, d$day),                          diag = FALSE),
    diag  = list(f = ~ group * ns(day, 3) + (day || subject),    fixed = ~ group * ns(day, 3),  z = function (d) cbind(1, d$day),                          diag = TRUE),
    curve = list(f = ~ group * day + (ns(day, 2) | subject),     fixed = ~ group * day,         z = function (d) cbind(1, unname(splines::ns(d$day, 2))),  diag = FALSE),
    full  = list(f = ~ group * ns(day, 3) + (day | subject),     fixed = ~ group * ns(day, 3),  z = function (d) cbind(1, d$day),                          diag = FALSE),
    six   = list(f = ~ group * day + (day | subject),            fixed = ~ group * day,         z = function (d) cbind(1, d$day),                          diag = FALSE) )
  ns <- splines::ns


  #--------------------------------------------------------
  # The kernel at lme4's theta: to rounding.
  #--------------------------------------------------------
  for (mn in names(models)) for (k in colnames(x)) {
    r    <- ref$fits[[paste(mn, k, sep = '_')]]
    md   <- models[[mn]]
    d    <- meta[r$rows, ]
    info <- paste(mn, k)
    X    <- stats::model.matrix(md$fixed, d)
    expect_true(maxrel(X, r$X) < 1e-12, info = info)
    th   <- matrix(r$theta, 1)
    fit  <- .Call(C_alpha_lmm_slopes, unname(X) + 0, cbind(x[r$rows, k]), as.integer(factor(d$subject)),
                  md$z(d) + 0, md$diag, th, TRUE, 1L)
    expect_true(abs(fit$deviance - r$remlcrit) < 1e-9, info = paste(info, 'deviance'))
    expect_true(maxrel(fit$sigma, r$sigma) < 1e-10, info = paste(info, 'sigma'))
    expect_true(maxrel(fit$coef, r$fixef, floor = 1e-6) < 1e-9, info = paste(info, 'coef'))
    expect_true(maxrel(fit$vcov, r$vcov, floor = 1e-10) < 1e-9, info = paste(info, 'vcov'))
    expect_true(maxrel(fit$vcov_adj, r$vcov_adj, floor = 1e-10) < 1e-8, info = paste(info, 'vcov_adj'))
    expect_identical(fit$singular, r$singular, info = info)

    # Kenward-Roger: each coefficient's df, and the marginal F-tests.
    P   <- ncol(X)
    dof <- vapply(seq_len(P), function (j) lmm_kr_df(replace(numeric(P), j, 1), fit), numeric(1))
    expect_true(maxrel(dof, r$coef$dof) < 1e-8, info = paste(info, 'dof'))
    expect_true(maxrel(sqrt(diag(fit$vcov_adj[1, , ])), r$coef$se) < 1e-8, info = paste(info, 'se'))
    asg <- attr(X, 'assign')
    tl  <- attr(stats::terms(md$fixed), 'term.labels')
    for (i in seq_len(nrow(r$margin))) {
      L  <- diag(P)[asg == match(r$margin$term[[i]], tl), , drop = FALSE]
      ft <- lmm_ftest_kr(L, fit$coef[1, ], fit$vcov[1, , ], fit$vcov_adj[1, , ], fit$kr_p[1, , , ], fit$kr_w[1, , ])
      expect_true(maxrel(ft, c(r$margin$f[[i]], r$margin$den_df[[i]])) < 1e-8, info = paste(info, 'margin', i))
    }
    if (!is.null(r$joint_group)) {
      L  <- diag(P)[grepl('group', colnames(X)), , drop = FALSE]
      ft <- lmm_ftest_kr(L, fit$coef[1, ], fit$vcov[1, , ], fit$vcov_adj[1, , ], fit$kr_p[1, , , ], fit$kr_w[1, , ])
      expect_true(maxrel(ft, c(r$joint_group$f, r$joint_group$den_df)) < 1e-8, info = paste(info, 'joint'))
    }

    # Its own fit: at least as low a deviance as lme4's, which it reaches
    # from either start.
    own <- .Call(C_alpha_lmm_slopes, unname(X) + 0, cbind(x[r$rows, k]), as.integer(factor(d$subject)),
                 md$z(d) + 0, md$diag, NULL, TRUE, 1L)
    expect_true(own$deviance - r$remlcrit < 1e-9, info = paste(info, 'own deviance'))
    expect_true(r$remlcrit - own$deviance < 1e-7, info = paste(info, 'own deviance'))
  }


  #--------------------------------------------------------
  # alpha_lm(): its tables against lmerTest's and emmeans'
  # (to lme4's precision, about 1e-8 in theta).
  #--------------------------------------------------------
  tol  <- 1e-5
  cols <- c('estimate', 'se', 'dof', 't', 'ci_lower', 'ci_upper', 'p_value')
  for (mn in names(models)) {
    md   <- models[[mn]]
    rows <- if (mn == 'six') six else rep(TRUE, nrow(meta))
    xs   <- x[rows, ]
    ms   <- meta[rows, ]
    r1 <- alpha_lm(xs, md$f, ms, by = 'onedf', cpus = 1)
    r2 <- alpha_lm(xs, md$f, ms, by = 'margin', cpus = 1)
    r3 <- alpha_lm(xs, md$f, ms, term = 'group', pairwise = TRUE, at = list(day = c(7, 21)), cpus = 1)
    expect_identical(attr(r1, 'formula'), md$f, info = mn)
    expect_identical(attr(r1, 'random'), 'subject', info = mn)
    expect_null(attr(r1, 'random_sd'))
    re <- attr(r1, 'random_effects')
    expect_identical(names(re), c('metric', 'var1', 'var2', 'sd_cor', 'singular'), info = mn)
    if (mn == 'lin' || mn == 'six') {
      r4 <- alpha_lm(xs, md$f, ms, term = 'group', pairwise = TRUE, trend = 'day', cpus = 1)
    }
    for (k in colnames(x)) {
      r    <- ref$fits[[paste(mn, k, sep = '_')]]
      info <- paste(mn, k)
      o    <- r1[r1$metric == k, ]
      for (j in c('estimate', 'se', 'dof', 't', 'p_value'))
        expect_true(maxrel(o[[j]], r$coef[[j]], floor = 1e-4) < tol, info = paste(info, 'onedf', j))
      # by = 'margin' tests the terms that can be dropped (lmerTest's
      # marginal anova() has them all).
      o <- r2[r2$metric == k, ]
      e <- r$margin[match(o$term, r$margin$term), ]
      expect_false(anyNA(e$term), info = info)
      expect_identical(o$df, as.integer(e$df), info = info)
      for (j in c('f', 'den_df', 'p_value'))
        expect_true(maxrel(o[[j]], e[[j]], floor = 1e-4) < tol, info = paste(info, 'margin', j))
      expect_true(maxrel(attr(r1, 'resid_sd')[[k]], r$sigma) < tol, info = paste(info, 'sigma'))

      # The random effects: lme4's standard deviations and correlations.
      rk <- re[re$metric == k, ]
      expect_identical(rk$var1, r$varcorr$var1, info = info)
      expect_identical(rk$var2, r$varcorr$var2, info = info)
      expect_true(all(abs(rk$sd_cor - r$varcorr$sd_cor) < tol * pmax(1, abs(r$varcorr$sd_cor))), info = paste(info, 'sd_cor'))
      expect_identical(unique(rk$singular), r$singular, info = info)

      for (tb in c('means', 'pairwise')) {
        o <- attr(r3, tb)
        o <- o[o$metric == k, ]
        e <- r[[if (tb == 'means') 'means_at' else 'pairs_at']]
        expect_identical(nrow(o), nrow(e), info = info)
        # (Interval bounds near 0: absolute.)
        for (j in cols) expect_true(maxrel(o[[j]], e[[j]], floor = if (grepl('ci_', j)) 0.1 else 1e-4) < tol, info = paste(info, tb, j))
      }
      if (mn == 'lin' || mn == 'six')
        for (tb in c('means', 'pairwise')) {
          o <- attr(r4, tb)
          o <- o[o$metric == k, ]
          e <- r[[if (tb == 'means') 'trend' else 'tpairs']]
          for (j in cols) expect_true(maxrel(o[[j]], e[[j]], floor = if (grepl('ci_', j)) 0.1 else 1e-4) < tol, info = paste(info, 'trend', tb, j))
        }
    }
  }
  rj <- alpha_lm(x, models$full$f, meta, by = 'joint', term = 'group', cpus = 1)
  for (k in colnames(x)) {
    e <- ref$fits[[paste('full', k, sep = '_')]]$joint_group
    o <- rj[rj$metric == k, ]
    expect_identical(o$term, 'group + group:ns(day, 3)')
    for (j in c('f', 'den_df', 'p_value')) expect_true(maxrel(o[[j]], e[[j]], floor = 1e-4) < tol, info = paste(k, 'joint', j))
  }

  # `||`: no correlations; `(1 || subject)` is the random intercept.
  re <- attr(alpha_lm(x, models$diag$f, meta, cpus = 1), 'random_effects')
  expect_true(all(is.na(re$var2)))
  expect_identical(nrow(re), 6L)
  a <- alpha_lm(x, ~ group * day + (1 || subject), meta, cpus = 1)
  b <- alpha_lm(x, ~ group * day + (1 | subject), meta, cpus = 1)
  expect_identical(a[names(a)], b[names(b)])
  expect_identical(attr(a, 'random_sd'), attr(b, 'random_sd'))
  expect_null(attr(b, 'random_effects'))
  # `1 + day` is `day`; `splines::ns()` as `ns()`.
  a <- alpha_lm(x, ~ group * day + (1 + day | subject), meta, cpus = 1)
  b <- alpha_lm(x, ~ group * day + (day | subject), meta, cpus = 1)
  expect_identical(a[names(a)], b[names(b)])
  expect_identical(attr(a, 'random_effects'), attr(b, 'random_effects'))
  a <- alpha_lm(x, ~ group * day + (splines::ns(day, 2) | subject), meta, cpus = 1)
  b <- alpha_lm(x, models$curve$f, meta, cpus = 1)
  expect_identical(a[names(a)], b[names(b)])
  expect_identical(unique(attr(a, 'random_effects')$var1), c('(Intercept)', 'splines::ns(day, 2)1', 'splines::ns(day, 2)2'))

  # mu and alternative: t-tests of the coefficients as t.test()'s.
  a <- alpha_lm(x, models$lin$f, meta, by = 'onedf', cpus = 1)
  b <- alpha_lm(x, models$lin$f, meta, by = 'onedf', mu = 0.1, alternative = 'greater', cpus = 1)
  expect_identical(b$estimate, a$estimate)
  expect_true(maxrel(b$t, (a$estimate - 0.1) / a$se) < 1e-12)
  expect_true(maxrel(b$p_value, stats::pt(b$t, a$dof, lower.tail = FALSE)) < 1e-12)

  # The same for any number of threads.
  xx <- cbind(x, x + 0.01, x * 2, x - 0.3)
  colnames(xx) <- make.unique(rep(colnames(x), 4))
  a <- alpha_lm(xx, models$curve$f, meta, by = 'margin', cpus = 1)
  b <- alpha_lm(xx, models$curve$f, meta, by = 'margin', cpus = 3)
  expect_identical(a[names(a)], b[names(b)])
  expect_identical(attr(a, 'random_effects'), attr(b, 'random_effects'))

  # A sample with a missing value of the slopes' variable alone is left
  # out, as with any variable of the formula.
  mn <- meta
  mn$day2 <- mn$day
  mn$day2[c(3, 30)] <- NA
  expect_warning(a <- alpha_lm(x, ~ group + (day2 | subject), mn, cpus = 1), '2 samples')
  b <- alpha_lm(x[-c(3, 30), ], ~ group + (day2 | subject), mn[-c(3, 30), ], cpus = 1)
  expect_identical(a[names(a)], b[names(b)])

  # The plots.
  expect_silent(plot(r3, metric = 'm1'))
  expect_silent(plot(r3, metric = 'm1', type = 'forest'))
  expect_true(any(grepl('Linear Mixed Model', capture.output(print(r1)))))


  #--------------------------------------------------------
  # da_lm(): alpha_lm() of the transformed table.
  #--------------------------------------------------------
  dl     <- readRDS(file.path('expected', 'da_lm.rds'))
  counts <- dl$counts
  dmeta  <- dl$meta
  lx  <- log(counts + 0.5)
  clr <- lx - rowMeans(lx)
  for (by in c('onedf', 'margin')) {
    d <- quiet(da_lm(counts, ~ group * day + (day | subject), dmeta, by = by, pseudocount = 0.5, cpus = 1))
    a <- quiet(alpha_lm(clr, ~ group * day + (day | subject), dmeta, by = by, cpus = 1))
    for (j in intersect(names(d), names(a)[-1]))
      if (is.numeric(a[[j]])) expect_true(maxrel(d[[j]], a[[j]], floor = 1e-4) < 1e-6, info = paste(by, j))
      else expect_identical(d[[j]], a[[j]], info = paste(by, j))
    expect_identical(d$feature, a$metric)
    expect_identical(attr(d, 'formula'), ~ group * day + (day | subject))
    da <- attr(d, 'random_effects')
    aa <- attr(a, 'random_effects')
    expect_identical(names(da), c('feature', names(aa)[-1]))
    expect_identical(da$var1, aa$var1)
    expect_true(all(abs(da$sd_cor - aa$sd_cor) < 1e-6 * pmax(1, abs(aa$sd_cor)), na.rm = TRUE))
    expect_null(attr(d, 'random_sd'))
  }
  # As alpha_lm(), a sample with a missing value of the slopes' variable is
  # left out.
  dm <- dmeta
  dm$day[4] <- NA
  expect_warning(d <- da_lm(counts, ~ group + (day | subject), dm, pseudocount = 0.5, cpus = 1), '1 sample')
  e <- quiet(da_lm(counts[-4, ], ~ group + (day | subject), dmeta[-4, ], pseudocount = 0.5, cpus = 1))
  expect_identical(d[names(d)], e[names(e)])


  #--------------------------------------------------------
  # Errors.
  #--------------------------------------------------------
  expect_error(alpha_lm(x, ~ group + (0 + day | subject), meta), 'random intercept')
  expect_error(alpha_lm(x, ~ group + (day - 1 | subject), meta), 'random intercept')
  expect_error(alpha_lm(x, ~ group + (day + group | subject), meta), '2 variables')
  expect_error(alpha_lm(x, ~ day + (group | subject), meta), 'numeric variable')
  expect_error(alpha_lm(x, ~ group + (ns(day, 4) | subject), meta), 'at most 4')
  expect_error(alpha_lm(x, ~ group + (day | subject) + (1 | group), meta), 'one term')
  expect_error(alpha_lm(x, ~ group + (day | zzz), meta), 'zzz')
  expect_error(alpha_lm(x, ~ group + (zzz | subject), meta), 'zzz')
  two <- ave(seq_len(nrow(meta)), meta$subject, FUN = seq_along) <= 2
  expect_error(alpha_lm(x[two, ], ~ group + (day | subject), meta[two, ]), 'more samples than random effects')
  mc <- meta
  mc$const <- 1
  expect_error(alpha_lm(x, ~ group + (const | subject), mc), 'vary too little')
  expect_error(linda(counts, ~ group + (day | subject), dmeta), 'one random intercept')

#})
