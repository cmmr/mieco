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


  # -----------------------------------------------------------------------
  # Invalid arguments.
  # -----------------------------------------------------------------------


  # Plots.
  pdf(NULL)
  dev.off()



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
