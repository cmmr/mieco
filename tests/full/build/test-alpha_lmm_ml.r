# (Build tier. The validation tier's tests/full/validation/test-alpha_lmm_ml.r has the rest.)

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

  ref <- readRDS(file.path('..', 'expected', 'alpha_lmm_ml.rds'))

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


  #--------------------------------------------------------
  # Random intercepts: coefficients, Satterthwaite's df,
  # F-tests, the likelihood and ranova(), by ML and REML.
  #--------------------------------------------------------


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
