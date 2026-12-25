# What mieco's functions call in place of R's own statistics and linear algebra
# (R/core_stats.r, R/linalg.r): R's shape, names and special cases, and its
# values to their tolerance. tests/full/validation/test-core_switch.r has the
# sweeps, and test-core_math.r, test-core_stats.r and test-core_linalg.r the
# core's functions themselves.

source('../core_linalg.r')
source('../core_switch.r')
near <- function (x, y, tol = 1e-13, info = '') {
  d <- apart(x, y)
  expect_true(d <= tol, info = paste(info, 'off by', format(d)))
}
set.seed(4)


# Distributions: names and dims from the first of the longest arguments,
# recycling, missing values and no values.
z <- matrix(c(-2.5, 0, 0.3, NA, 1.2, 4), 2L, dimnames = list(c('a', 'b'), NULL))
p <- c(x = 0.01, y = 0.5, z = 0.975)
near(core_pnorm(z), stats::pnorm(z))
near(core_pnorm(z, lower.tail = FALSE), stats::pnorm(z, lower.tail = FALSE))
near(core_pt(z, 5), stats::pt(z, 5))
near(core_pt(z, c(5, 7), lower.tail = FALSE), stats::pt(z, c(5, 7), lower.tail = FALSE))
near(core_pt(1.5, c(u = 3, v = 30)), stats::pt(1.5, c(u = 3, v = 30)))
near(core_pf(abs(z), 2, 9, lower.tail = FALSE), stats::pf(abs(z), 2, 9, lower.tail = FALSE))
near(core_pchisq(abs(z), 3), stats::pchisq(abs(z), 3))
near(core_pbeta(p, 1, 2), stats::pbeta(p, 1, 2))
near(core_pcauchy(z, lower.tail = FALSE), stats::pcauchy(z, lower.tail = FALSE))
near(core_pbinom(0:4, 4, 1 / 3), stats::pbinom(0:4, 4, 1 / 3))
near(core_phyper(c(0, 2), c(5, 6), 7, 4, lower.tail = FALSE), stats::phyper(c(0, 2), c(5, 6), 7, 4, lower.tail = FALSE))
near(core_plogis(z), stats::plogis(z))
near(core_dnorm(z, sd = 2), stats::dnorm(z, sd = 2))
near(core_dchisq(abs(z) + 1, 3), stats::dchisq(abs(z) + 1, 3))
near(core_trigamma(c(0.5, 3)), trigamma(c(0.5, 3)))
near(core_qnorm(p), stats::qnorm(p))
near(core_qt(p, 4), stats::qt(p, 4))
near(core_qt(p, 4, lower.tail = FALSE), stats::qt(p, 4, lower.tail = FALSE))
near(core_qf(p, 2, 8), stats::qf(p, 2, 8))
near(core_qchisq(p, 2), stats::qchisq(p, 2))
expect_identical(core_pt(numeric(0), 3), numeric(0))
expect_identical(core_pt(z, numeric(0)), numeric(0))
expect_identical(core_pt(matrix(0, 0L, 3L), 3), matrix(0, 0L, 3L))
expect_identical(core_pbinom(numeric(0), 3, 0.5), numeric(0))

# p.adjust(): its names, and method names as it matches them.
q <- c(a = 0.01, b = NA, c = 0.04, d = 0.03)
# ('BY' has a sum: R's own, without a long double, may end a bit from the core's.)
for (m in stats::p.adjust.methods) expect_equal(core_p_adjust(q, m), stats::p.adjust(q, m), tolerance = if (m == 'BY') 1e-14 else 0, info = m)
expect_identical(core_p_adjust(q, 'bonf', n = 9), stats::p.adjust(q, 'bonf', n = 9))
expect_identical(core_p_adjust(numeric(0), 'BH'), numeric(0))
expect_error(core_p_adjust(q, 'none such'), 'should be one of')


# Statistics.
x <- matrix(stats::rnorm(40), 10L, dimnames = list(NULL, letters[1:4]))
near(core_col_means(x), unname(colMeans(x)), 1e-14)
near(core_col_sds(x), unname(apply(x, 2L, stats::sd)), 1e-14)
near(core_row_sds(x), apply(x, 1L, stats::sd), 1e-14)
near(core_cor_matrix(x), stats::cor(x))
near(core_cov_matrix(unname(x)), stats::cov(unname(x)))
near(core_cor(x[, 1L], x[, 2L]), stats::cor(x[, 1L], x[, 2L]))
near(core_var(x), stats::var(as.vector(x)), 1e-14)
near(core_mad(x), stats::mad(x), 1e-14)
near(core_bw_nrd0(x), stats::bw.nrd0(x), 1e-14)
near(core_mean_trim(x, 0.2), mean(x, trim = 0.2), 1e-13)
near(core_weighted_mean(c(1, NA, 3), 1:3), 2.5)
expect_identical(core_median(c(3L, 1L, NA, 7L), na.rm = TRUE), 3)
expect_identical(core_median(c(3, 1, NA, 7)), NA_real_)
for (s in c(TRUE, FALSE)) {
  y <- scale(x, scale = s)
  attributes(y) <- attributes(x)
  expect_true(max(abs(core_scale(x, scale = s) - y)) <= 1e-14 && identical(dimnames(core_scale(x, scale = s)), dimnames(x)))
}
expect_equal(as.vector(core_scale(matrix(c(1, NA, 3)))), as.vector(scale(c(1, NA, 3))), tolerance = 1e-15)


# Student's t tests from summaries: t.test()'s, and NaN where that stops.
summaries <- function (x) c(length(x), mean(x), if (length(x) > 1L) stats::var(x) else NA)
sides <- list(
  list(stats::rnorm(5), stats::rnorm(9, 1)), list(c(1, 2, 4), c(8, 9)), list(c(1, 2, 3), 5), list(4, 5),
  list(c(2, 2, 2), c(3, 3)), list(c(0, 0), c(0, 0, 0)), list(c(1e8, 1e8 + 1e-8), c(1e8, 1e8)) )
for (eq in c(FALSE, TRUE)) {
  got  <- core_t_tests(do.call(rbind, lapply(sides, function (s) c(summaries(s[[1L]]), summaries(s[[2L]])))), 0.9, eq)
  want <- vapply(sides, function (s) {
    t <- tryCatch(stats::t.test(s[[1L]], s[[2L]], var.equal = eq, conf.level = 0.9), error = function (e) NULL)
    if (is.null(t)) rep(NaN, 5L) else c(t$statistic, t$parameter, t$p.value, t$conf.int)
  }, numeric(5L))
  near(do.call(rbind, unname(got)), unname(want), 1e-12, paste('var_equal', eq))
}
one  <- list(c(1, 2, 4.5), c(3, 3, 3), 7, numeric(0), c(0, 0))
got  <- core_t_tests(do.call(rbind, lapply(one, summaries)), 0.95)
t    <- stats::t.test(one[[1L]])
near(vapply(got, `[[`, 0, 1L), c(t = t$statistic[[1L]], dof = 2, p = t$p.value, ci_lower = t$conf.int[[1L]], ci_upper = t$conf.int[[2L]]), 1e-12)
expect_true(all(is.nan(do.call(rbind, got[-2L])[, -1L])))
expect_identical(got$dof, c(2, NaN, NaN, NaN, 1))
near(core_t_greater(one[[1L]]), stats::t.test(one[[1L]], alternative = 'greater')$p.value)
expect_identical(core_t_greater(c(3, 3, 3)), NaN)

# The number of components: repeats' errors that differ by the same, or
# nearly the same (where t.test() stopped with an error).
expect_identical(splsda_choose_axes(cbind(c(0.5, 0.5, 0.5), c(0.3, 0.3, 0.3)), 0.01), 2L)
expect_identical(splsda_choose_axes(cbind(c(0.3, 0.3, 0.3), c(0.3, 0.3, 0.3)), 0.01), 1L)
expect_identical(splsda_choose_axes(cbind(c(0.3, 0.4, 0.5), c(0.3, 0.4, 0.5) - 0.1), 0.01), 2L)


# Linear algebra.
a <- crossprod(x)
b <- stats::rnorm(4L)
expect_true(la_same(la_solve(a, b), solve(a, b)) && is.null(dim(la_solve(a, b))))
expect_true(la_same(la_solve(a, cbind(b, 1)), solve(a, cbind(b, 1))) && identical(dim(la_solve(a, cbind(b, 1))), c(4L, 2L)))
expect_error(la_solve(matrix(0, 2L, 2L), 1:2), 'exactly singular')
expect_error(la_solve(matrix(c(1, 1, 1, 1 + 1e-16 * 3), 2L), 1:2), 'singular')
near(la_eigen(a)$values, eigen(a, symmetric = TRUE)$values, 1e-13)
near(la_svd(x)$d, svd(x)$d, 1e-13)
expect_true(abs(la_optimize(function (x) (x - 1)^2, 0, 3, 1e-9) - 1) < 1e-7)
expect_true(abs(la_optimize(function (x) -(x - 1)^2, 0, 3, 1e-9, maximum = TRUE) - 1) < 1e-7)


# The kernel of the linear models: lm()'s fit, whatever columns are aliased
# and rows missing.
n <- 14L
g <- rep(1:3, length.out = n)
X <- cbind(1, g == 2, g == 3, stats::rnorm(n)) + 0
Y <- matrix(stats::rnorm(3L * n), n)
Y[c(2, 5, 8), 2L] <- NA
Y[g == 3, 3L]     <- NA
for (d in list(X, cbind(X, X[, 2L] - X[, 4L]), cbind(g == 1, X) + 0, X[, 1L, drop = FALSE], cbind(0, X)))
  expect_true(all(v <- check_feature_lm(d, Y)), info = paste(names(v)[!v], collapse = ', '))
