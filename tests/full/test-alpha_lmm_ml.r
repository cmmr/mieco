#test_that("alpha_lmm_ml", {

  # alpha_lm() and da_lm() fitted by maximum likelihood (`reml = FALSE`) as
  # well as by REML; the likelihood of every fit (`log_lik`, `n_params`,
  # `aic`, `bic`); and likelihood-ratio tests of the random term (`by =
  # 'random'`), as lmerTest's ranova(). References: lme4 and lmerTest
  # (data-raw/expected/alpha_lmm_ml.r), their fits polished to about 1e-8.
  # lme4 stops near flat minima, so estimates are compared at 1e-6 and
  # degrees of freedom at 1e-5, as the REML tests do; the criterion
  # itself (mieco's exact optimum against the polished fit's) to 1e-7.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)
  ns    <- splines::ns

  ref <- readRDS(file.path('expected', 'alpha_lmm_ml.rds'))

  fixed <- list(
    int   = ~ group * day + diet,
    curve = ~ group * ns(day, 3),
    lin   = ~ group * day,
    diag  = ~ group + day,
    spl   = ~ group * day )
  full <- list(
    int   = ~ group * day + diet + (1 | subject),
    curve = ~ group * ns(day, 3) + (1 | subject),
    lin   = ~ group * day + (day | subject),
    diag  = ~ group + day + (day || subject),
    spl   = ~ group * day + (ns(day, 2) | subject) )
  zfun <- list(
    lin  = function (d) cbind(1, d$day),
    diag = function (d) cbind(1, d$day),
    spl  = function (d) cbind(1, unname(ns(d$day, 2))) )
  metrics_of <- function (sn, mn) {
    k <- colnames(ref$sets[[sn]]$x)
    if (mn == 'int') k else setdiff(k, 'm3')
  }
  crit_name <- function (reml) if (reml) 'reml' else 'ml'


  #--------------------------------------------------------
  # Random intercepts: coefficients, Satterthwaite's df,
  # F-tests, the likelihood and ranova(), by ML and REML.
  #--------------------------------------------------------
  for (sn in names(ref$sets)) for (mn in c('int', 'curve')) for (reml in c(FALSE, TRUE)) {
    st  <- ref$sets[[sn]]
    ks  <- metrics_of(sn, mn)
    x   <- st$x[, ks, drop = FALSE]
    fit <- quiet(alpha_lm(x, full[[mn]], st$meta, by = 'onedf', reml = reml, cpus = 1))
    mar <- quiet(alpha_lm(x, full[[mn]], st$meta, by = 'margin', reml = reml, cpus = 1))
    rnd <- quiet(alpha_lm(x, full[[mn]], st$meta, by = 'random', reml = reml, cpus = 1))
    expect_identical(attr(fit, 'reml'), reml)

    for (k in ks) {
      r    <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
      info <- paste(sn, mn, k, crit_name(reml))
      fk   <- fit[fit$metric == k, ]
      expect_true(maxrel(fk$estimate, r$coef$estimate, floor = 1e-3) < 1e-6, info = paste(info, 'estimate'))
      expect_true(maxrel(fk$se, r$coef$se) < 1e-6, info = paste(info, 'se'))
      expect_true(maxrel(fk$dof, r$coef$dof) < 1e-5, info = paste(info, 'dof'))
      expect_true(maxrel(fk$p_value, r$coef$p_value, floor = 1e-3) < 1e-5, info = paste(info, 'p'))
      expect_true(maxrel(attr(fit, 'resid_sd')[[k]], r$sigma) < 1e-6, info = paste(info, 'sigma'))
      expect_true(abs(attr(fit, 'random_sd')[[k]] - r$theta * r$sigma) < 1e-6 * max(1, r$sigma), info = paste(info, 'random_sd'))

      # The likelihood: mieco's criterion is the exact optimum, at least
      # as low as lme4's polished one.
      ll <- attr(fit, 'log_lik')[[k]]
      expect_true(ll - r$log_lik > -1e-9, info = paste(info, 'log_lik'))
      expect_true(ll - r$log_lik <  1e-7, info = paste(info, 'log_lik'))
      expect_identical(attr(fit, 'n_params')[[k]], as.integer(r$n_params), info = info)
      expect_equal(attr(fit, 'aic')[[k]], -2 * ll + 2 * r$n_params, tolerance = 1e-14, info = info)
      expect_equal(attr(fit, 'bic')[[k]], -2 * ll + log(r$nobs) * r$n_params, tolerance = 1e-14, info = info)
      expect_true(abs(attr(fit, 'aic')[[k]] - r$aic) < 2e-7, info = paste(info, 'aic'))
      expect_true(abs(attr(fit, 'bic')[[k]] - r$bic) < 2e-7, info = paste(info, 'bic'))
      expect_identical(attr(mar, 'log_lik')[[k]], ll, info = info)

      # drop1() of lmerTest (Satterthwaite).
      mk <- mar[mar$metric == k, ]
      expect_identical(mk$term, r$margin$term, info = info)
      expect_identical(mk$df, as.integer(r$margin$df), info = info)
      expect_true(maxrel(mk$f, r$margin$f, floor = 1e-3) < 1e-5, info = paste(info, 'f'))
      expect_true(maxrel(mk$den_df, r$margin$den_df) < 1e-5, info = paste(info, 'den_df'))
      expect_true(maxrel(mk$sum_sq, r$margin$sum_sq, floor = 1e-3) < 1e-5, info = paste(info, 'sum_sq'))
      expect_true(maxrel(mk$p_value, r$margin$p_value, floor = 1e-3) < 1e-5, info = paste(info, 'p'))

      # ranova(): (1 | subject) removed; the linear model's likelihood by
      # the same criterion.
      rk <- rnd[rnd$metric == k, ]
      expect_identical(rk$term, r$ranova$term, info = info)
      expect_identical(rk$n_params, as.integer(r$ranova$n_params), info = info)
      expect_identical(rk$df, c(NA, as.integer(r$ranova$df[-1])), info = info)
      expect_identical(rk$log_lik[1], ll, info = info)
      expect_true(abs(rk$log_lik[2] - r$reduced_log_lik) < 1e-9 * max(1, abs(r$reduced_log_lik)), info = paste(info, 'reduced'))
      expect_true(abs(rk$lrt[2] - 2 * (r$log_lik - r$reduced_log_lik)) < 2e-7, info = paste(info, 'lrt'))
      expect_true(abs(rk$p_value[2] - r$ranova$p_value[2]) < 1e-6, info = paste(info, 'ranova p'))
      expect_true(abs(rk$aic - r$ranova$aic)[2] < 1e-6, info = paste(info, 'ranova aic'))
      expect_true(is.nan(rk$lrt[1]) && is.nan(rk$p_value[1]))
    }

    if (mn == 'curve') {
      jt <- quiet(alpha_lm(x, full[[mn]], st$meta, term = 'group', by = 'joint', reml = reml, cpus = 1))
      for (k in ks) {
        r <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
        expect_true(maxrel(jt$f[jt$metric == k], r$joint_group$f) < 1e-5, info = paste(sn, k, 'joint f'))
        expect_true(maxrel(jt$den_df[jt$metric == k], r$joint_group$den_df) < 1e-5, info = paste(sn, k, 'joint ddf'))
      }
    }
  }

  # A singular ML fit (the balanced b2: no subject effect). As lmerTest:
  # Satterthwaite's df is n (the residual variance alone), and ranova's
  # likelihood ratio is 0, with p = 1 (no boundary correction).
  st  <- ref$sets$bal
  r   <- ref$fits$bal_int_b2_ml
  expect_true(r$singular)
  b2  <- alpha_lm(st$x[, 'b2'], full$int, st$meta, by = 'onedf', reml = FALSE, cpus = 1)
  expect_true(maxrel(b2$dof, rep(nrow(st$meta), nrow(b2))) < 1e-12)
  expect_identical(unname(attr(b2, 'random_sd')), 0)
  expect_true(maxrel(b2$dof, r$coef$dof) < 1e-9)
  b2r <- alpha_lm(st$x[, 'b2'], full$int, st$meta, by = 'random', reml = FALSE, cpus = 1)
  expect_identical(b2r$lrt[2], 0)
  expect_identical(b2r$p_value[2], 1)
  expect_identical(r$ranova$p_value[2], 1)
  # by REML, the singular fit's df are those of the linear model.
  b2s <- alpha_lm(st$x[, 'b2'], full$int, st$meta, by = 'onedf', reml = TRUE, cpus = 1)
  expect_true(maxrel(b2s$dof, rep(nrow(st$meta) - ncol(r$X), nrow(b2s))) < 1e-12)


  #--------------------------------------------------------
  # Random slopes: the kernel at lme4's theta, by ML and
  # REML; its own fit; the likelihood; ranova().
  #--------------------------------------------------------
  for (sn in names(ref$sets)) for (mn in c('lin', 'diag', 'spl')) for (reml in c(FALSE, TRUE)) {
    st  <- ref$sets[[sn]]
    ks  <- metrics_of(sn, mn)
    for (k in ks) {
      r    <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
      info <- paste(sn, mn, k, crit_name(reml))
      d    <- st$meta[r$rows, ]
      X    <- stats::model.matrix(fixed[[mn]], d)
      expect_true(maxrel(X, r$X) < 1e-12, info = info)
      y    <- cbind(st$x[r$rows, k])
      cd   <- as.integer(factor(d$subject))
      Z    <- zfun[[mn]](d) + 0
      dg   <- mn == 'diag'
      at   <- .Call(C_alpha_lmm_slopes, unname(X) + 0, y, cd, Z, dg, matrix(r$theta, 1), reml, 1L)
      expect_true(abs(at$deviance + 2 * r$log_lik) < 1e-9, info = paste(info, 'deviance'))
      expect_true(maxrel(at$sigma, r$sigma) < 1e-10, info = paste(info, 'sigma'))
      expect_true(maxrel(at$coef, r$fixef, floor = 1e-6) < 1e-9, info = paste(info, 'coef'))
      expect_true(maxrel(at$vcov, r$vcov, floor = max(abs(r$vcov))) < 1e-9, info = paste(info, 'vcov'))
      expect_identical(at$singular, r$singular, info = info)
      if (!reml) expect_true(all(is.nan(at$vcov_adj)) && all(is.nan(at$kr_w)), info = info)

      own <- .Call(C_alpha_lmm_slopes, unname(X) + 0, y, cd, Z, dg, NULL, reml, 1L)
      expect_true(own$deviance + 2 * r$log_lik < 1e-9, info = paste(info, 'own deviance'))
      expect_true(-2 * r$log_lik - own$deviance < 1e-6, info = paste(info, 'own deviance'))
    }

    x   <- st$x[, ks, drop = FALSE]
    rnd <- quiet(alpha_lm(x, full[[mn]], st$meta, by = 'random', reml = reml, cpus = 1))
    for (k in ks) {
      r    <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
      info <- paste(sn, mn, k, crit_name(reml), 'ranova')
      rk   <- rnd[rnd$metric == k, ]
      expect_identical(rk$term, r$ranova$term, info = info)
      expect_identical(rk$n_params, as.integer(r$ranova$n_params), info = info)
      expect_identical(rk$df, c(NA, as.integer(r$ranova$df[-1])), info = info)
      ll <- attr(rnd, 'log_lik')[[k]]
      expect_true(ll - r$log_lik > -1e-9 && ll - r$log_lik < 1e-6, info = paste(info, 'log_lik'))
      expect_true(all(rk$log_lik[-1] - r$reduced_log_lik > -1e-9), info = paste(info, 'reduced'))
      expect_true(all(rk$log_lik[-1] - r$reduced_log_lik < 1e-6), info = paste(info, 'reduced'))
      lrt <- 2 * (r$log_lik - r$reduced_log_lik)
      expect_true(maxrel(rk$lrt[-1], lrt, floor = 1) < 2e-6, info = paste(info, 'lrt'))
      expect_true(maxrel(rk$p_value[-1], stats::pchisq(lrt, rk$df[-1], lower.tail = FALSE), floor = 1e-3) < 1e-5, info = paste(info, 'p'))
      # ranova()'s own table, where lme4's default fit reached the optimum.
      if (abs(r$crit_default + 2 * r$log_lik) < 1e-7)
        expect_true(max(abs(rk$log_lik - r$ranova$log_lik)) < 1e-5, info = paste(info, 'ranova table'))
      expect_identical(attr(rnd, 'n_params')[[k]], as.integer(r$n_params), info = info)
      expect_equal(attr(rnd, 'bic')[[k]], -2 * ll + log(r$nobs) * r$n_params, tolerance = 1e-14, info = info)
    }
  }

  # With random slopes, an ML fit gives no F- or t-tests (Kenward-Roger's
  # are for REML fits only, as lmerTest says).
  st <- ref$sets$unbal
  for (b in c('margin', 'joint', 'onedf'))
    expect_error(alpha_lm(st$x[, 'm1'], full$lin, st$meta, by = b, reml = FALSE, cpus = 1), 'REML fits only', info = b)
  expect_error(alpha_lm(st$x[, 'm1'], full$lin, st$meta, reml = FALSE, cpus = 1), 'Kenward')
  expect_error(alpha_lm(st$x[, 'm1'], full$lin, st$meta, by = 'random', term = 'group', pairwise = TRUE, reml = FALSE, cpus = 1), 'REML fits only')
  expect_error(da_lm(abs(st$x[, 1:3]) + 1, full$lin, st$meta, reml = FALSE, cpus = 1), 'REML fits only')
  expect_error(
    alpha_lm(st$x[, 'm1'], ~ group + day + (ns(day, 2) || subject), st$meta, by = 'random', cpus = 1),
    "one variable's slope" )


  #--------------------------------------------------------
  # Linear models: logLik(), AIC(), BIC() of lm(); `reml`
  # changes nothing; no random effects to test.
  #--------------------------------------------------------
  for (sn in names(ref$sets)) for (mn in c('int', 'curve')) {
    st <- ref$sets[[sn]]
    ks <- metrics_of(sn, mn)
    lf <- quiet(alpha_lm(st$x[, ks, drop = FALSE], fixed[[mn]], st$meta, cpus = 1))
    for (k in ks) {
      r    <- ref$lm[[paste(sn, mn, k, sep = '_')]]
      info <- paste(sn, mn, k, 'lm')
      expect_equal(attr(lf, 'log_lik')[[k]], r$log_lik, tolerance = 1e-12, info = info)
      expect_identical(attr(lf, 'n_params')[[k]], as.integer(r$n_params), info = info)
      expect_equal(attr(lf, 'aic')[[k]], r$aic, tolerance = 1e-12, info = info)
      expect_equal(attr(lf, 'bic')[[k]], r$bic, tolerance = 1e-12, info = info)
    }
    expect_null(attr(lf, 'reml'))
    lf2 <- quiet(alpha_lm(st$x[, ks, drop = FALSE], fixed[[mn]], st$meta, reml = FALSE, cpus = 1))
    expect_identical(no_mieco(lf2), no_mieco(lf))
  }
  # ranova()'s reduced model for a REML fit: logLik(lm, REML = TRUE).
  r <- ref$fits$unbal_int_m1_reml
  expect_equal(r$reduced_log_lik, ref$lm$unbal_int_m1$log_lik_reml, tolerance = 1e-12)
  st <- ref$sets$unbal
  expect_error(alpha_lm(st$x[, 'm1'], fixed$int, st$meta, by = 'random', cpus = 1), "formula` has none")
  expect_error(da_lm(abs(st$x[, 1:3]) + 1, fixed$int, st$meta, by = 'random', cpus = 1), "formula` has none")
  expect_error(alpha_lm(st$x[, 'm1'], full$int, st$meta, reml = NA, cpus = 1), '`reml` must be TRUE or FALSE')
  expect_error(da_lm(abs(st$x[, 1:3]) + 1, full$int, st$meta, reml = 'no', cpus = 1), '`reml` must be TRUE or FALSE')
  expect_error(alpha_lm(st$x[, 'm1'], full$int, st$meta, by = 'terms', cpus = 1), "'random'")


  #--------------------------------------------------------
  # da_lm(): the same models of every feature, dense or
  # sparse, many features.
  #--------------------------------------------------------
  st <- ref$sets$bal
  set.seed(31)
  n  <- nrow(st$meta)
  k  <- match(st$meta$subject, unique(st$meta$subject))
  cnt <- matrix(rpois(n * 60, rep(rexp(60, 1 / 20), each = n) * exp(rnorm(10, 0, 0.4)[k])), n, 60,
                dimnames = list(rownames(st$meta), sprintf('F%02d', 1:60)))
  vals <- log(cnt + 1)
  for (reml in c(FALSE, TRUE)) for (f in list(full$int, full$curve, full$lin)) {
    slopes <- identical(f, full$lin)
    bys <- if (slopes && !reml) 'random' else c('random', 'onedf', 'margin')
    for (b in bys) {
      info <- paste(deparse(f), reml, b)
      da <- quiet(da_lm(vals, f, st$meta, by = b, norm = 'none', reml = reml, cpus = 1))
      al <- quiet(alpha_lm(vals, f, st$meta, by = b, reml = reml, cpus = 1))
      if (b == 'random') al <- al[al$term != '<none>', ]
      tol <- if (slopes) 1e-6 else 1e-11
      num <- intersect(c('estimate', 'se', 'dof', 'f', 'den_df', 'log_lik', 'lrt', 'p_value'), names(da))
      for (cl in num) expect_true(maxrel(da[[cl]], al[[cl]], floor = 1e-8) < tol, info = paste(info, cl))
      for (a in c('log_lik', 'aic', 'bic'))
        expect_true(maxrel(attr(da, a), attr(al, a)) < tol, info = paste(info, a))
      expect_identical(attr(da, 'n_params'), attr(al, 'n_params'), info = info)
      expect_identical(attr(da, 'reml'), reml, info = info)
      if (b == 'random') {
        expect_false('<none>' %in% da$term, info = info)
        pa <- unlist(lapply(split(da$p_value, factor(da$term, unique(da$term))), stats::p.adjust, method = 'BH'))
        expect_true(maxrel(sort(da$p_adjusted), sort(pa)) < 1e-14, info = info)
        tb <- da_table(da)
        expect_identical(attr(tb, 'effect_name'), 'lrt')
        expect_identical(tb$effect, da$lrt)
      }
    }
  }
  # Sparse and dense counts, with a transformation in C.
  sp <- Matrix::Matrix(cnt, sparse = TRUE)
  for (b in c('random', 'margin')) {
    a1 <- quiet(da_lm(cnt, full$int, st$meta, by = b, norm = 'log', pseudocount = 1, reml = FALSE, cpus = 1))
    a2 <- quiet(da_lm(sp,  full$int, st$meta, by = b, norm = 'log', pseudocount = 1, reml = FALSE, cpus = 1))
    expect_identical(no_mieco(a1), no_mieco(a2), info = b)
  }
  # rclr: each feature fitted to its own samples, with its own likelihood.
  rc <- quiet(da_lm(cnt, full$int, st$meta, by = 'random', norm = 'rclr', reml = FALSE, cpus = 1))
  expect_identical(is.finite(attr(rc, 'log_lik')), is.finite(attr(rc, 'resid_sd')))
  expect_true(sum(is.finite(attr(rc, 'log_lik'))) > 30)
  expect_identical(length(attr(rc, 'bic')), ncol(cnt))


  #--------------------------------------------------------
  # Threads.
  #--------------------------------------------------------
  st <- ref$sets$unbal
  for (f in list(full$int, full$curve, full$diag)) for (b in c('random', 'margin')) {
    if (identical(f, full$diag) && b == 'margin') next
    r1 <- quiet(alpha_lm(st$x, f, st$meta, by = b, reml = FALSE, cpus = 1))
    for (cp in c(2L, 4L)) {
      r2 <- quiet(alpha_lm(st$x, f, st$meta, by = b, reml = FALSE, cpus = cp))
      expect_identical(no_mieco(r1), no_mieco(r2), info = paste(deparse(f), b, cp))
    }
  }
  d1 <- quiet(da_lm(cnt, full$int, ref$sets$bal$meta, by = 'random', reml = FALSE, cpus = 1))
  d4 <- quiet(da_lm(cnt, full$int, ref$sets$bal$meta, by = 'random', reml = FALSE, cpus = 4))
  expect_identical(no_mieco(d1), no_mieco(d4))


  #--------------------------------------------------------
  # Pairs, means and slopes of an ML fit (random intercept):
  # emmeans' arithmetic on the ML fit's Var(b) and df.
  #--------------------------------------------------------
  st <- ref$sets$unbal
  pw <- quiet(alpha_lm(st$x[, 'm1'], full$int, st$meta, term = 'diet', pairwise = TRUE, reml = FALSE, cpus = 1))
  r  <- ref$fits$unbal_int_m1_ml
  b  <- r$fixef
  V  <- r$vcov
  cn <- colnames(stats::model.matrix(fixed$int, st$meta))
  l  <- numeric(length(b)); l[cn == 'dietlo'] <- 1; l[cn == 'dietmid'] <- -1
  p  <- attr(pw, 'pairwise')
  i  <- which(p$group1 == 'lo' & p$group2 == 'mid')
  expect_true(abs(p$estimate[i] - sum(l * b)) < 1e-6)
  expect_true(maxrel(p$se[i], sqrt(drop(l %*% V %*% l))) < 1e-6)


  #--------------------------------------------------------
  # Printing.
  #--------------------------------------------------------
  st  <- ref$sets$unbal
  out <- capture.output(print(alpha_lm(st$x, full$int, st$meta, by = 'random', reml = FALSE, cpus = 1)))
  expect_true(any(grepl('Linear Mixed Model (maximum likelihood): likelihood-ratio tests of the random effects', out, fixed = TRUE)))
  out <- capture.output(print(alpha_lm(st$x, full$int, st$meta, by = 'random', cpus = 1)))
  expect_true(any(grepl('Linear Mixed Model: likelihood-ratio tests', out, fixed = TRUE)))


  #--------------------------------------------------------
  # Plots: da_lm()'s volcano and MA plots of the likelihood
  # ratios; alpha_lm()'s box plots.
  #--------------------------------------------------------
  grDevices::pdf(NULL)
  expect_identical(attr(d1, '.mieco')$plots, c('volcano', 'ma'))
  expect_identical(suppressMessages(plot_volcano(d1)), d1)
  expect_identical(suppressMessages(plot_ma(d1)), d1)
  ar <- alpha_lm(st$x[, 'm1'], ~ diet + day + (1 | subject), st$meta, by = 'random', reml = FALSE, cpus = 1)
  expect_identical(suppressMessages(plot(ar)), ar)
  grDevices::dev.off()

#})
