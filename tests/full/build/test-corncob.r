# (Build tier. The validation tier's tests/full/validation/test-corncob.r has the rest.)
source('../figure_parts.r', local = TRUE)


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
  expect_true(rel(by_cov(r, 'estimate', 'gb')[ok], ref$a_est[, 2]) < 1e-5)
  expect_true(rel(by_cov(r, 'se', 'gb')[ok], ref$a_se[, 2]) < 1e-5)
  expect_true(rel(by_cov(r, 'p_value', 'gb')[ok], ref$a_wald_g$p[ok]) < 1e-5)
  expect_true(rel(by_cov(r, 'p_adjusted', 'gb')[ok], ref$a_wald_g$p_fdr[ok]) < 1e-5)
  expect_true(max(abs(attr(r, 'loglik')[ok] - ref$a_loglik)) < 1e-8)


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------
  expect_true(is_mieco(r, 'corncob') && is_mieco(r, 'da') && is_mieco(r, 'features'))
  expect_identical(get_mieco(r, 'kind'), c('corncob', 'da', 'features'))
  expect_identical(names(r), c('feature', 'covariate', 'estimate', 'se', 'statistic',
                               'p_value', 'p_adjusted', 'reject', 'reason'))
  expect_identical(r$feature, rep(colnames(a), each = 2))
  expect_identical(r$covariate, rep(c('gb', 'x'), 24))
  expect_identical(attr(r, 'method'), 'corncob')
  expect_identical(attr(r, 'test'), 'wald')
  expect_identical(attr(r, 'term'), NULL)
  expect_identical(attr(r, 'log_base'), NA_real_)
  expect_identical(attr(r, 'p_adjust'), 'BH')
  expect_identical(colnames(attr(r, 'phi_design')), c('(Intercept)', 'gb', 'x'))
  expect_identical(names(attr(r, 'depth')), rownames(a))
  expect_equal(unname(attr(r, 'depth')), unname(rowSums(a)))
  expect_identical(attr(r, 'n_samples'), 30L)
  expect_identical(by_cov(r, 'reason', 'gb'), c(rep(NA, 21), 'separated', 'separated', 'zero'))
  expect_true(all(is.na(r$estimate[r$feature %in% c('F22', 'F23', 'F24')])))
  expect_true(all(is.na(attr(r, 'loglik')[22:24])))
  expect_identical(r$reject, !is.na(r$p_adjusted) & r$p_adjusted < 0.05)
  expect_equal(r$statistic, r$estimate / r$se)
  expect_identical(unname(attr(r, 'converged')), c(rep(TRUE, 21), FALSE, FALSE, FALSE))
  expect_equal(unname(attr(r, 'mean'))[1:3], unname(log10(colMeans(a / rowSums(a)))[1:3]))
  expect_true(is.nan(attr(r, 'mean')[[24]]))
  expect_identical(dim(attr(r, 'coef_phi')), c(24L, 3L))
  expect_identical(attr(r, 'n_draws_used'), NULL)

  # The log-likelihood is R's at the estimates, and the estimates are a
  # maximum.
  for (j in c(1L, 12L)) {
    th  <- c(by_cov(r, 'estimate', 'gb')[j], by_cov(r, 'estimate', 'x')[j])
    X   <- stats::model.matrix(~ g + x, meta)
    ph  <- attr(r, 'coef_phi')[j, ]
    b0  <- stats::coef(stats::lm(stats::qlogis((a[, j] + 0.5) / (rowSums(a) + 1)) ~ g + x, meta))[[1]]
    f   <- function (b) bb_ll(a[, j], rowSums(a), drop(X %*% b[1:3]), drop(X %*% b[4:6]))
    opt <- stats::optim(c(b0, th, ph), function (b) -f(b), method = 'BFGS', control = list(reltol = 1e-14, maxit = 1000))
    expect_equal(attr(r, 'loglik')[[j]], -opt$value, tolerance = 1e-7, info = j)
    expect_equal(unname(opt$par[2:3]), unname(th), tolerance = 1e-3, info = j)
  }

  # da_test() runs it, with `given` (formulas made elsewhere have other
  # environments).
  d <- da_test(a, 'corncob', 'g', meta, given = 'x', cpus = 1)
  expect_equal(no_mieco(d), no_mieco(corncob(a, ~ g + x, meta, term = 'g', cpus = 1)))
  expect_identical(get_mieco(d, 'fn'), 'corncob')
  expect_identical(attr(d, 'term'), 'g')
  expect_identical(match_da_test('bbdml')$id, 'corncob')
  expect_identical(match_da_test('Beta-binomial')$id, 'corncob')

  # groups as values; as the name of a column.
  r1 <- corncob(a[, 1:5], groups = meta$g, cpus = 1)
  r2 <- corncob(a[, 1:5], groups = 'g', data = meta, cpus = 1)
  expect_identical(r1$p_value, r2$p_value)
  expect_identical(r1$covariate, rep('groupb', 5))

  # Threads, input types and margins give identical results.
  r4 <- corncob(a, ~ g + x, meta, cpus = 2)
  expect_identical(no_mieco(r4), no_mieco(r))
  expect_identical(no_mieco(corncob(t(a), ~ g + x, meta, margin = 2L, cpus = 1)), no_mieco(r))
  expect_identical(no_mieco(corncob(Matrix::Matrix(a, sparse = TRUE), ~ g + x, meta, cpus = 1)), no_mieco(r))
  expect_identical(no_mieco(corncob(slam::as.simple_triplet_matrix(a), ~ g + x, meta, cpus = 1)), no_mieco(r))


  # -----------------------------------------------------------------------
  # Variability, likelihood ratio tests, phi_formula.
  # -----------------------------------------------------------------------
  v <- corncob(a, ~ g + x, meta, variability = TRUE, cpus = 1)
  expect_identical(names(v)[9:15], c('phi_estimate', 'phi_se', 'phi_statistic', 'phi_p_value',
                                     'phi_p_adjusted', 'phi_reject', 'reason'))
  for (nm in c('feature', 'covariate', 'estimate', 'se', 'statistic', 'p_value'))
    expect_identical(v[[nm]], r[[nm]], info = nm)
  expect_equal(by_cov(v, 'phi_estimate', 'gb'), unname(attr(r, 'coef_phi')[, 'gb']))
  expect_true(rel(by_cov(v, 'phi_p_value', 'gb')[ok], ref$a_dv_wald$p[ok]) < 1e-5)
  expect_identical(v$phi_reject, !is.na(v$phi_p_adjusted) & v$phi_p_adjusted < 0.05)

  # Likelihood ratio tests: the same fits, other statistics.
  l <- corncob(a, ~ g + x, meta, lrt = TRUE, variability = TRUE, cpus = 1)
  expect_identical(attr(l, 'test'), 'lrt')
  expect_identical(l$estimate, v$estimate)
  expect_true(rel(by_cov(l, 'p_value', 'gb')[ok], ref$a_lrt_g$p[ok]) < 1e-7)
  expect_true(rel(by_cov(l, 'phi_p_value', 'gb')[ok], ref$a_dv_lrt$p[ok]) < 1e-7)
  expect_equal(l$p_value, stats::pchisq(l$statistic, 1, lower.tail = FALSE))
  expect_true(all(l$statistic >= 0, na.rm = TRUE))

  # The variability the same in every sample.
  p1 <- corncob(a, ~ g + x, meta, phi_formula = ~ 1, lrt = TRUE, cpus = 1)
  expect_true(rel(by_cov(p1, 'p_value', 'gb')[ok], ref$a_phi1$p[ok]) < 1e-7)
  expect_identical(colnames(attr(p1, 'phi_design')), '(Intercept)')
  expect_equal(no_mieco(corncob(a, ~ g + x, meta, phi_formula = '~ 1', lrt = TRUE, cpus = 1)), no_mieco(p1))

  # A variability covariate the abundance model lacks gets a row of its own.
  w <- corncob(a[, 1:4], ~ g, meta, phi_formula = ~ g + x, variability = TRUE, cpus = 1)
  expect_identical(w$covariate, rep(c('gb', 'x'), 4))
  expect_true(all(is.na(w$estimate[w$covariate == 'x'])) && !w$reject[[2]])
  expect_false(anyNA(w$phi_p_value))


  # -----------------------------------------------------------------------
  # The parametric bootstrap.
  # -----------------------------------------------------------------------
  b <- corncob(a[, c(1, 10, 22)], ~ g, meta, n_draws = 19L, seed = 3L, cpus = 1)
  expect_true(all(b$p_value[1:2] >= 1 / 20 & b$p_value[1:2] <= 1))
  expect_true(all((b$p_value[1:2] * 20) %% 1 < 1e-9 | (b$p_value[1:2] * 20) %% 1 > 1 - 1e-9))
  expect_identical(dim(attr(b, 'n_draws_used')), c(3L, 1L))
  expect_identical(attr(b, 'n_draws'), 19L)
  expect_identical(no_mieco(corncob(a[, c(1, 10, 22)], ~ g, meta, n_draws = 19L, seed = 3L, cpus = 2)), no_mieco(b))
  bl <- corncob(a[, c(1, 10)], ~ g, meta, n_draws = 9L, lrt = TRUE, variability = TRUE, seed = 1L, cpus = 1)
  expect_identical(colnames(attr(bl, 'n_draws_used')), c('gb', 'phi:gb'))
  expect_true(all(attr(bl, 'n_draws_used') <= 9))
  expect_false(identical(
    corncob(a[, 1:3], ~ g, meta, n_draws = 19L, seed = 1L, cpus = 1)$p_value,
    corncob(a[, 1:3], ~ g, meta, n_draws = 19L, seed = 2L, cpus = 1)$p_value ))


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  # Separation: a feature absent from a group, or present in one sample; a
  # numeric covariate that does not separate a feature that is zero at
  # both ends.
  sep <- corncob_separated
  M   <- rep(100, 6)
  X1  <- cbind(1, c(0, 0, 0, 1, 1, 1))
  expect_true(sep(c(5, 4, 6, 0, 0, 0), M, X1, FALSE))
  expect_false(sep(c(5, 4, 6, 0, 3, 0), M, X1, FALSE))
  X2 <- cbind(1, c(-1, 0, 0, 0, 0, 1))
  expect_false(sep(c(0, 5, 4, 6, 7, 0), M, X2, FALSE))
  X3 <- cbind(1, c(0, 0, 1, 1, 2, 2))
  expect_true(sep(c(0, 0, 0, 0, 5, 7), M, X3, FALSE))
  # A feature that is the whole sample: the mean goes up there.
  expect_true(sep(c(100, 100, 100, 50, 40, 30), M, X1, FALSE))
  # The over-dispersion: zero in a group raises it there, a group whose
  # samples are all zero or all the sample.
  expect_true(sep(c(5, 4, 6, 0, 100, 0), M, X1, TRUE))
  expect_false(sep(c(5, 4, 6, 0, 100, 0), M, X1, FALSE))
  expect_identical(corncob_nnls(matrix(c(1, -1), 1), 0), 0)
  expect_equal(corncob_nnls(matrix(c(1, 1), 1), -2), 2)
  # No sample with 0 < W < M.
  expect_true(sep(c(100, 100, 100, 0, 0, 0), M, X1, FALSE))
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

  # A feature that is everything in a sample; a tiny table.
  e  <- cbind(f1 = c(10, 12, 0, 0, 9, 11, 13, 8), f2 = c(5, 6, 3, 4, 7, 6, 5, 4), f3 = c(0, 1, 0, 2, 0, 0, 3, 1))
  ge <- rep(c('a', 'b'), each = 4)
  re <- corncob(e, groups = ge, cpus = 1)
  expect_identical(nrow(re), 3L)
  expect_true(all(is.na(re$reason)) && all(attr(re, 'converged')))

  # No over-dispersion (the binomial limit): fits converge, and agree with
  # corncob's (which stops short of the limit) to about 1e-4.
  pl <- corncob(ref$p_counts, ~ g, ref$p_meta, lrt = TRUE, cpus = 1)
  expect_true(all(attr(pl, 'converged')))
  expect_true(rel(pl$p_value, ref$p_lrt) < 1e-3)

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
  e <- tryCatch(corncob(a, ~ g, meta, phi_formula = ~ 1, variability = TRUE), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'phi_formula'))
  expect_true(grepl('nothing to test in the model of variability', conditionMessage(e), fixed = TRUE))
  # (mieco_check() says so before the call, in the caller's words.)
  ask <- list(formula = '~ g', phi_formula = '~ 1', variability = TRUE)
  p   <- mieco_resolve('corncob', ask, meta, labels = list(phi_formula = 'Variability model', variability = 'Test variability'))$problems
  expect_identical(p[[1]][c('arg', 'message')], list(
    arg = 'phi_formula',
    message = 'Variability model can\'t be "~1" when Test variability is TRUE: the model of variability then has no term to test.' ))
  expect_true(mieco_resolve('corncob', list(formula = '~ g', variability = TRUE), meta)$ok)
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
  e <- tryCatch(plot(r, model = 'variability'), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'model'))
  expect_true(grepl('no tests of variability to plot', conditionMessage(e), fixed = TRUE))
  expect_error(plot(r, conf_level = 2), 'conf_level')
  dev.off()

  # One nearly flat fit doesn't squash the forest plot: its interval is cut
  # off, and the caption says whose.
  vw <- v
  vw$phi_se[which(!is.na(vw$phi_se) & vw$covariate == vw$covariate[[1]])[1]] <- 1e5
  bad  <- vw$feature[!is.na(vw$phi_se) & vw$phi_se == 1e5]
  span <- function (...) { plot_forest(..., model = 'variability'); diff(graphics::par('usr')[1:2]) }
  grDevices::pdf(NULL)
  expect_true(span(vw) < 3 * span(v))
  expect_true(span(vw, xlim = c(-1e6, 1e6)) > 1e6)
  grDevices::dev.off()
  few <- da_ttest(a[, 1:4], groups = rep_len(c('a', 'b'), nrow(a)), pseudocount = 1, cpus = 1)
  ax  <- function (est, half, given = NULL) {
    r <- few[seq_along(est), ]
    r$feature <- letters[seq_along(est)]; r$diff <- est; r$ci_lower <- est - half; r$ci_upper <- est + half; r$p_adjusted <- 0.01
    f <- if (is.null(given)) figure_of(r, 'forest') else figure_of(r, 'forest', xlim = given)
    w <- r$feature %in% unlist(lapply(figure_marks(f, 'interval', 'segments'), function (m) if (!is.null(m$head)) r$feature[order(est)][m$y]))
    n <- regmatches(k <- figure_marks(f, 'caption', 'text')[[1]]$label, regexpr('cut off at the arrows.*', k))
    list(xlim = f$panels[[1]]$x_limits, wide = w, note = if (length(n)) n)
  }
  a1 <- ax(c(1, -1, 2, 0), c(1, 1, 2, 1e5))
  expect_identical(a1$xlim, c(-2, 4))
  expect_identical(a1$wide, c(FALSE, FALSE, FALSE, TRUE))
  expect_identical(a1$note, "cut off at the arrows, more than 20 times as wide as most: 'd'")
  # Its estimate counts, unless it is far off; one of two can be wide.
  expect_identical(ax(c(1, -8), c(1, 1e5))$xlim, c(0, 2))
  expect_identical(ax(c(1, -3), c(1, 1e5))$xlim, c(-3, 2))
  # Nothing is cut off: similar bars, no bars, an axis that holds them.
  for (a0 in list(ax(c(1, 2, 3), c(1, 5, 19)), ax(c(1, 2), c(NA, NA)), ax(c(1, 2), c(0, 1)),
                  ax(c(1, 2, 3), c(1, 1, 500), c(-1e3, 1e3)))) {
    expect_false(any(a0$wide))
    expect_null(a0$note)
  }

  # da_sensitivity() reruns it without a variability model.
  s <- da_sensitivity(a[, 1:6], 'corncob', 'g', meta, cpus = 1)
  expect_identical(attr(s, 'runs')$phi_formula, c(NA, '~1'))
  expect_identical(no_mieco(attr(s, 'fits')[[2]]), no_mieco(corncob(a[, 1:6], groups = 'g', data = meta, phi_formula = '~1', cpus = 1)))

#})
