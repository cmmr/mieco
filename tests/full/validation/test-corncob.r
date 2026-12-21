# (Validation tier. The build tier's tests/full/build/test-corncob.r has the rest.)

#test_that("corncob", {

  # corncob(): corncob 0.4.2's bbdml() and differentialTest() (GPL, run for
  # their outputs only; data-raw/expected/corncob.r) on the cases described
  # there. corncob's trust-region optimizer stops at its own tolerance, so
  # estimates and standard errors agree to about 1e-6, the likelihood ratio
  # tests (differences of likelihoods) to about 1e-9.

  ref  <- readRDS(file.path('..', 'expected', 'corncob.rds'))
  a    <- ref$a_counts
  meta <- ref$a_meta
  ok   <- 1:21          # features 22-24: one sample, absent from b, zero

  rel <- function (x, y) max(abs(x - y) / pmax(abs(y), 1e-300))
  by_cov <- function (r, col, cov) r[[col]][r$covariate == cov]

  # A beta-binomial log-likelihood in R, for the fits' own consistency.
  bb_ll <- function (W, M, eta, zeta) {
    mu <- stats::plogis(eta); phi <- stats::plogis(zeta); tau <- 1 / phi - 1
    sum(lchoose(M, W) + lbeta(W + mu * tau, M - W + (1 - mu) * tau) - lbeta(mu * tau, (1 - mu) * tau))
  }


  # -----------------------------------------------------------------------
  # Regression: corncob's Wald tests of g, adjusted for x, with the
  # variability modelled by both.
  # -----------------------------------------------------------------------
  r <- corncob(a, ~ g + x, meta, cpus = 1)


  # -----------------------------------------------------------------------
  # Variability, likelihood ratio tests, phi_formula.
  # -----------------------------------------------------------------------
  v <- corncob(a, ~ g + x, meta, variability = TRUE, cpus = 1)
  for (nm in c('feature', 'covariate', 'estimate', 'se', 'statistic', 'p_value'))
    expect_identical(v[[nm]], r[[nm]], info = nm)


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # Non-negative least squares against every subset's least squares.
  set.seed(9)
  for (i in 1:30) {
    A  <- matrix(rnorm(15), 3, 5); b <- rnorm(3)
    bf <- min(sapply(0:31, function (m) {
      S <- which(bitwAnd(m, 2^(0:4)) > 0)
      if (!length(S)) return (sqrt(sum(b^2)))
      z <- qr.coef(qr(A[, S, drop = FALSE]), b)
      if (anyNA(z) || any(z < 0)) return (Inf)
      sqrt(sum((b - A[, S, drop = FALSE] %*% z)^2))
    }))
    expect_equal(corncob_nnls(A, b), bf, tolerance = 1e-8, info = i)
  }

  # Large totals and little over-dispersion, where the gamma ratios come
  # from asymptotic series: the likelihood is R's.
  set.seed(5)
  big <- sapply(1:3, function (j) rbinom(20, 2e5, rbeta(20, 2e-3 * 1e4, (1 - 2e-3) * 1e4)))
  big <- cbind(big, 2e6 - rowSums(big))
  gb  <- rep(c('a', 'b'), each = 10)
  rb  <- corncob(big, groups = gb, cpus = 1)
  for (j in 1:3) {
    X  <- cbind(1, gb == 'b')
    cp <- attr(rb, 'coef_phi')[j, ]
    bt <- c(NA, rb$estimate[j])
    fx <- function (b0) -bb_ll(big[, j], rowSums(big), drop(X %*% c(b0, bt[2])), drop(X %*% cp))
    b0 <- stats::optimize(fx, c(-10, 0), tol = 1e-12)$minimum
    expect_equal(attr(rb, 'loglik')[[j]], -fx(b0), tolerance = 1e-9, info = j)
  }

  # Missing metadata leaves samples out, with a warning.
  mm <- meta; mm$x[3] <- NA
  expect_warning(rm <- corncob(a[, 1:3], ~ g + x, mm, cpus = 1), class = 'mieco_na_dropped')
  expect_identical(no_mieco(rm), no_mieco(corncob(a[-3, 1:3], ~ g + x, meta[-3, ], cpus = 1)))

  # Names that are not syntactic.
  nm <- meta; names(nm) <- c('Body Site', 'Age (yr)')
  rn <- corncob(a[, 1:3], ~ `Body Site` + `Age (yr)`, nm, cpus = 1)
  expect_identical(unique(rn$covariate), c('`Body Site`b', '`Age (yr)`'))
  expect_equal(rn$p_value, corncob(a[, 1:3], ~ g + x, meta, cpus = 1)$p_value)


  # -----------------------------------------------------------------------
  # Invalid arguments.
  # -----------------------------------------------------------------------
  expect_error(corncob(a + 0.5, groups = 'g', data = meta), 'whole numbers')
  expect_error(corncob(-a, groups = 'g', data = meta), 'negative')
  z <- a; z[2, ] <- 0
  expect_error(corncob(z, groups = 'g', data = meta), 'S02.? has none')
  z[3, ] <- 0
  expect_error(corncob(unname(z), groups = meta$g), "'2', '3' have none|2, 3 have none|have none")
  na <- a; na[1, 1] <- NA
  expect_error(corncob(na, groups = 'g', data = meta), 'must not contain NA')
  expect_error(corncob(matrix(letters[1:60], 30), groups = meta$g), 'must be numeric|numeric')
  lg <- corncob(a[, 1:20] > 50, groups = meta$g, cpus = 1)
  expect_identical(lg$p_value, corncob((a[, 1:20] > 50) * 1, groups = meta$g, cpus = 1)$p_value)
  expect_error(corncob(a, groups = 'g', data = meta, lrt = NA), '`lrt` must be TRUE or FALSE')
  expect_error(corncob(a, groups = 'g', data = meta, variability = 1), '`variability` must be TRUE or FALSE')
  expect_error(corncob(a, groups = 'g', data = meta, n_draws = -1), '`n_draws` must be a single whole number of at least 0')
  expect_error(corncob(a, groups = 'g', data = meta, max_iters = 0), '`max_iters` must be')
  expect_error(corncob(a, groups = 'g', data = meta, tol = 0), '`tol` must be a single positive number')
  expect_error(corncob(a, groups = 'g', data = meta, alpha = 1), '`alpha` must be')
  expect_error(corncob(a, groups = 'g', data = meta, p_adjust = 'nope'), 'p_adjust')
  expect_error(corncob(a, ~ g + (1 | x), meta), 'fixed effects only')
  expect_error(corncob(a, ~ g, meta, phi_formula = ~ g + (1 | x)), 'fixed effects only')
  expect_error(corncob(a, ~ 1, meta), 'at least one term')
  expect_error(corncob(a, ~ g, meta, phi_formula = ~ 1, variability = TRUE), 'has none besides the intercept')
  meta2 <- meta; meta2$h <- meta2$g
  expect_error(corncob(a, ~ g + h, meta2), 'rank deficient')
  expect_error(corncob(a, ~ g, meta2, phi_formula = ~ g + h), '`phi_formula` is rank deficient')
  expect_error(corncob(a[c(1:2, 16:17), ], ~ g + x, meta[c(1:2, 16:17), ]), 'more samples than')
  expect_error(corncob(a, ~ g, meta, seed = 1.5), 'seed')

  # Plots.
  pdf(NULL)
  expect_silent(plot(v))
  for (tp in c('ma', 'forest', 'rank')) expect_silent(plot(v, type = tp))
  expect_silent(plot(v, model = 'variability', type = 'forest'))
  expect_error(plot(r, model = 'variability'), 'variability = TRUE')
  expect_error(plot(r, conf_level = 2), 'conf_level')
  dev.off()

  # da_sensitivity() reruns it without a variability model.
  s <- da_sensitivity(a[, 1:6], 'corncob', 'g', meta, cpus = 1)
  expect_identical(attr(s, 'runs')$phi_formula, c(NA, '~1'))
  expect_identical(no_mieco(attr(s, 'fits')[[2]]), no_mieco(corncob(a[, 1:6], groups = 'g', data = meta, phi_formula = '~1', cpus = 1)))



  # ---- validation ----

  # Every feature, every test, against corncob 0.4.2.
  r <- corncob(a, ~ g + x, meta, variability = TRUE, cpus = 1)
  expect_true(rel(by_cov(r, 'estimate', 'gb')[ok], ref$a_est[, 2]) < 1e-5)
  expect_true(rel(by_cov(r, 'estimate', 'x')[ok], ref$a_est[, 3]) < 1e-5)
  expect_true(max(abs(attr(r, 'coef_phi')[ok, ] - ref$a_est[, 4:6])) < 1e-5)
  expect_true(rel(cbind(by_cov(r, 'se', 'gb'), by_cov(r, 'se', 'x'))[ok, ], ref$a_se[, 2:3]) < 1e-5)
  expect_true(rel(attr(r, 'se_phi')[ok, ], ref$a_se[, 4:6]) < 1e-5)
  expect_true(rel(by_cov(r, 'p_value', 'x')[ok], ref$a_wald_x$p[ok]) < 1e-5)
  expect_true(rel(by_cov(r, 'phi_p_value', 'gb')[ok], ref$a_dv_wald$p[ok]) < 1e-5)
  expect_identical(colnames(a)[is.na(by_cov(r, 'p_value', 'gb'))], ref$a_wald_g$disc_da)
  expect_identical(colnames(a)[is.na(by_cov(r, 'phi_p_value', 'gb'))], ref$a_dv_wald$disc_dv)
  l <- corncob(a, ~ g + x, meta, lrt = TRUE, variability = TRUE, cpus = 1)
  expect_true(rel(by_cov(l, 'p_value', 'gb')[ok], ref$a_lrt_g$p[ok]) < 1e-7)
  expect_true(rel(by_cov(l, 'p_value', 'x')[ok], ref$a_lrt_x$p[ok]) < 1e-7)
  expect_true(rel(by_cov(l, 'phi_p_value', 'gb')[ok], ref$a_dv_lrt$p[ok]) < 1e-7)
  p1 <- corncob(a, ~ g + x, meta, phi_formula = ~ 1, lrt = TRUE, cpus = 1)
  expect_true(rel(by_cov(p1, 'estimate', 'gb')[ok], ref$a_est1[, 2]) < 1e-5)
  expect_true(rel(by_cov(p1, 'se', 'x')[ok], ref$a_se1[, 3]) < 1e-5)
  expect_true(max(abs(attr(p1, 'loglik')[ok] - ref$a_loglik1)) < 1e-8)
  expect_true(rel(by_cov(p1, 'p_value', 'gb')[ok], ref$a_phi1$p[ok]) < 1e-7)

  # Threads: 1, 2 and 4, with the bootstrap.
  b1 <- corncob(a, ~ g + x, meta, n_draws = 49L, lrt = TRUE, variability = TRUE, seed = 7L, cpus = 1)
  for (cpus in c(2L, 4L))
    expect_identical(no_mieco(corncob(a, ~ g + x, meta, n_draws = 49L, lrt = TRUE, variability = TRUE, seed = 7L, cpus = cpus)), no_mieco(b1), info = cpus)

  # The bootstrap's p-values are near the asymptotic ones on these data.
  bw <- corncob(a[, 1:12], ~ g, meta, n_draws = 399L, seed = 2L, cpus = 2)
  aw <- corncob(a[, 1:12], ~ g, meta, cpus = 1)
  expect_true(max(abs(bw$p_value - aw$p_value)) < 0.1)
  expect_true(stats::cor(bw$p_value, aw$p_value) > 0.95)

#})
