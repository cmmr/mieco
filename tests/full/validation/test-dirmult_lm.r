# (Validation tier. The build tier's tests/full/build/test-dirmult_lm.r has the rest.)

#test_that("dirmult_lm", {

  # dirmult_lm(): ALDEx3 1.4.0's aldex() on the same Dirichlet and scale
  # draws (linear models with classical, HC0 and HC3 standard errors, three
  # p.adjust methods; random intercepts with lme4 / lmerTest); ALDEx3 and
  # ALDEx2 with their own draws, by distribution
  # (data-raw/expected/dirmult_lm.r); the scale models; agreement with
  # dirmult_ttest(); threading, input types, da_test(), argument checks,
  # print and plot.

  ref  <- readRDS(file.path('..', 'expected', 'dirmult_lm.rds'))
  x    <- ref$counts
  meta <- ref$meta
  G    <- ref$gamma_draws
  S    <- ref$n_draws
  n    <- nrow(x)

  # Largest difference relative to each value, or to `floor` (a fraction
  # of the largest value) for values near 0.
  maxrel <- function (a, b, floor = 1e-3) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.nan(a), is.nan(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!any(ok)) return (0)
    f  <- floor * max(abs(b[ok]))
    max(abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), f))
  }

  # The result's column as a P x D matrix (ALDEx3's layout).
  pd <- function (res, k) matrix(res[[k]], nrow = length(unique(res$covariate)))

  run <- function (cs, ...) {
    args <- list(
      x, cs$formula, meta, n_draws = S, se_type = cs$se_type,
      p_adjust = cs$p_adjust, gamma_draws = G, cpus = 1L, ... )
    if (cs$scale == 'given')     args$scale_draws <- cs$ref$logScale
    else if (cs$scale == 'load') { args$load <- 'load'; args$load_sd <- 0.4 }
    else                         { args$scale_model <- cs$scale; args$scale_sd <- 0.5 }
    do.call(dirmult_lm_details, args)
  }


  # -----------------------------------------------------------------------
  # ALDEx3, on the same draws
  # -----------------------------------------------------------------------

  for (nm in names(ref$cases)) {
    cs <- ref$cases[[nm]]
    if (grepl('lme4', nm)) next
    e <- run(cs)
    r <- e$result
    expect_true(maxrel(pd(r, 'estimate'),   cs$ref$estimate)  < 1e-10, info = nm)
    expect_true(maxrel(pd(r, 'se'),         cs$ref$std.error) < 1e-10, info = nm)
    expect_true(maxrel(pd(r, 'p_value'),    cs$ref$p.val)     < 1e-10, info = nm)
    expect_true(maxrel(pd(r, 'p_adjusted'), cs$ref$p.val.adj) < 1e-10, info = nm)
    expect_identical(r$reject, as.vector(cs$ref$p.val.adj) <= 0.05, info = nm)
    expect_true(all(r$dof == n - ncol(attr(r, 'design'))), info = nm)

    if (!is.null(cs$ref$draw_estimate)) {
      expect_true(maxrel(e$draws$estimate, cs$ref$draw_estimate)  < 1e-10, info = nm)
      expect_true(maxrel(e$draws$se,       cs$ref$draw_std.error) < 1e-10, info = nm)
    }
  }


  # lm() with many design columns (more than the kernel keeps on the stack),
  # classical and HC3 standard errors, on given draws without a scale.
  set.seed(2)


  # -----------------------------------------------------------------------
  # The scale models' draws
  # -----------------------------------------------------------------------


  # The shifts: N(0, scale_sd^2), the same for any table (one stream per
  # draw, after the samples'), and none with scale_sd = 0.
  sh <- dirmult_lm_details(x, ~ grp + age, meta, n_draws = 4000L, scale_sd = 0.7, cpus = 1L)$draws$shift
  expect_true(suppressWarnings(stats::ks.test(as.vector(sh), 'pnorm', 0, 0.7)$p.value) > 1e-3)
  expect_true(abs(stats::cor(sh[2, ], sh[3, ])) < 0.1)
  sh2 <- dirmult_lm_details(x + 5L, ~ grp + age, meta, n_draws = 10L, scale_sd = 0.7, cpus = 1L)$draws$shift
  expect_identical(sh2, sh[, 1:10])


  # -----------------------------------------------------------------------
  # ALDEx3 and ALDEx2 with their own draws, by distribution
  # -----------------------------------------------------------------------

  own <- ref$aldex3_own
  e   <- dirmult_lm_details(ref$deep, ~ grp + age, meta, n_draws = 2000L, p_adjust = 'BH')
  r   <- e$result
  sdv <- apply(e$draws$estimate, c(1, 2), stats::sd)
  # Mean estimates: Monte Carlo error of the scale model's shifts (sd 0.5 /
  # sqrt(2000) each, per design column).
  expect_true(max(abs(pd(r, 'estimate') - own$estimate)) < 0.05)
  expect_true(max(abs(log(sdv / own$estimate_sd))) < 0.1)
  expect_true(max(abs(pd(r, 'se') / own$std.error - 1)) < 0.02)
  expect_true(stats::cor(-log10(r$p_value), -log10(as.vector(own$p.val))) > 0.95)

  if (!is.null(ref$aldex2_glm)) {
    g  <- ref$aldex2_glm
    r0 <- dirmult_lm(ref$deep, ~ grp + age, meta, scale_sd = 0, n_draws = 500L, se_type = 'classical')
    for (cv in c('grpb', 'grpc', 'age')) {
      i   <- r0$covariate == cv
      est <- r0$estimate[i]
      expect_true(stats::cor(est, g[, paste0(cv, ':Est')]) > 0.9999, info = cv)
      expect_true(max(abs(est - g[, paste0(cv, ':Est')])) < 0.01, info = cv)
      expect_true(max(abs(r0$se[i] / g[, paste0(cv, ':SE')] - 1)) < 0.01, info = cv)
      expect_true(stats::cor(-log10(r0$p_value[i]), -log10(g[, paste0(cv, ':pval')])) > 0.999, info = cv)
    }
  }


  # -----------------------------------------------------------------------
  # Threads, input types, da_test(), seeds
  # -----------------------------------------------------------------------

  r1 <- dirmult_lm(x, ~ grp + age, meta, n_draws = 40L, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(dirmult_lm(Matrix::Matrix(x, sparse = TRUE), ~ grp + age, meta, n_draws = 40L, cpus = 1L), r1)


  # -----------------------------------------------------------------------
  # Errors
  # -----------------------------------------------------------------------

  expect_warning(dirmult_lm(x, ~ grp, meta, load = c(NA, meta$load[-1]), load_sd = 0.3), class = 'mieco_na_dropped')
  m6 <- meta; m6$id[2] <- NA
  expect_warning(dirmult_lm(x, ~ grp + (1 | id), m6), class = 'mieco_na_dropped')

#})
