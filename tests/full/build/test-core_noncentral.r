# The core's noncentral t, chi-squared, F and beta (src/core/dist_noncentral.c):
# exact values (data-raw/expected/core_noncentral.py, in ball arithmetic), R's
# special values, and grids against R's own functions, which are the less
# accurate: about 1e-9 for F and beta, 1e-12 for t, of the distribution
# function (not of a small tail). tests/full/validation/test-core_noncentral.r
# has more of each.

core_nc <- function (fn, args, lower = TRUE, log = FALSE) {
  args <- lapply(unname(args), rep_len, max(lengths(args)))
  .Call(C_core_dist, paste0(fn, '_nc'), lapply(args, as.double), lower, log)
}
z <- readRDS('../expected/core_noncentral.rds')

# 1. Exact values, to 1e-14, tails down to 1e-290 and logarithms among them.
d <- z$values
for (fn in unique(d$fn)) for (lower in 0:1) for (log in 0:1) {
  y <- d[d$fn == fn & d$lower == lower & d$log == log, ]
  a <- list(y$x, y$a, y$b, y$ncp)[c(TRUE, TRUE, !anyNA(y$b), TRUE)]
  e <- abs(core_nc(fn, a, lower == 1, log == 1) - y$value) / abs(y$value)
  i <- which.max(e)
  expect_true(e[[i]] < 1e-14, info = sprintf('%s(%.17g, %g, %g, ncp = %g), lower %d, log %d: off by %.2g',
                                             fn, y$x[[i]], y$a[[i]], y$b[[i]], y$ncp[[i]], lower, log, e[[i]]))
}

# 2. Missing, infinite, zero and negative arguments, as R has them. (Not
# where its pf() says NaN and the limit exists: an infinite df2, or an infinite
# df1 without noncentrality.)
for (s in z$special) {
  v    <- core_nc(s$fn, s$args, s$lower, s$log)
  keep <- if (s$fn != 'pf') TRUE else !is.nan(s$value) | !(s$args[[3L]] %in% Inf | (s$args[[2L]] %in% Inf & s$args[[4L]] %in% 0))
  same <- (is.na(v) & is.na(s$value)) | (!is.na(v) & !is.na(s$value) & (v == s$value | abs(v - s$value) < 1e-11 + 1e-8 * abs(s$value)))
  i    <- which(keep & !same)
  expect_identical(length(i), 0L, info = if (length(i)) sprintf(
    '%s(%s), lower %s, log %s: %g, not %g (%d of %d)', s$fn, paste(vapply(s$args, function (a) format(a[[i[[1L]]]]), ''), collapse = ', '),
    s$lower, s$log, v[[i[[1L]]]], s$value[[i[[1L]]]], length(i), length(v)))
}

# 3. Against R. (Its pt() is for |ncp| up to 37.6.)
cross <- function (...) unname(as.list(expand.grid(..., KEEP.OUT.ATTRS = FALSE)))
near  <- function (fn, args, tol) {
  r <- do.call(getExportedValue('stats', fn), args)
  e <- abs(core_nc(fn, args) - r)
  i <- which.max(e)
  expect_true(e[[i]] < tol, info = sprintf('%s(%s): off by %.2g', fn, paste(vapply(args, function (a) format(a[[i]]), ''), collapse = ', '), e[[i]]))
}
near('pt',     cross(c(-3, -0.5, 0, 0.7, 2, 5, 30), c(0.5, 1, 4, 20.5, 300), c(-6, -1, 0, 0.3, 2, 8)), 1e-11)
near('pchisq', cross(c(0.01, 1, 5, 20, 90), c(0.4, 1, 6, 30.5), c(0, 0.5, 10, 70)), 1e-11)
near('pf',     cross(c(0.01, 0.5, 1, 3, 20), c(1, 3, 10.5), c(1, 8, 60.5), c(0, 0.5, 10, 70)), 1e-8)
near('pbeta',  cross(c(0.01, 0.3, 0.6, 0.95), c(0.4, 2, 9), c(0.5, 3, 40), c(0, 0.5, 10, 70)), 1e-8)

# 4. Limits: no noncentrality left, one side infinite, and arguments far beyond
# those of (1).
expect_identical(core_nc('pt', list(1.3, 7, 0)), core_pt(1.3, 7))
expect_equal(core_nc('pt', list(1.3, c(1e20, 1e34, Inf), 2)), rep(stats::pnorm(-0.7), 3), tolerance = 1e-14)
expect_equal(core_nc('pt', list(1.3e13, 7, 1e13)), stats::pchisq(7 / 1.69, 7, lower.tail = FALSE), tolerance = 1e-13)
expect_equal(core_nc('pt', list(1.3e11, 7, 1e11)), stats::pchisq(7 / 1.69, 7, lower.tail = FALSE), tolerance = 1e-13)
expect_equal(core_nc('pt', list(c(1e99, 1e130), 0.02, 1.5), FALSE, TRUE),
             core_nc('pt', list(1e60, 0.02, 1.5), FALSE, TRUE) - 0.02 * log(10) * c(39, 70), tolerance = 1e-13)
expect_equal(core_nc('pf', list(1.3, 4, 1e40, 3)), core_nc('pchisq', list(5.2, 4, 3)), tolerance = 1e-14)
expect_equal(core_nc('pf', list(1.3e18, 4, 7, 4e18)), stats::pchisq(7 / 1.3, 7, lower.tail = FALSE), tolerance = 1e-13)
expect_equal(core_nc('pf', list(1.3e14, 4, 7, 4e14)), stats::pchisq(7 / 1.3, 7, lower.tail = FALSE), tolerance = 1e-12)
expect_equal(core_nc('pchisq', list(1e14 + c(-2e7, 0, 2e7), 3, 1e14)), stats::pnorm(c(-1, 0, 1)), tolerance = 1e-6)

# 5. alpha_power()'s closed forms are made of these.
expect_equal(alpha_power(effect_size = 0.6, sizes = matrix(c(20, 9), 1, dimnames = list(NULL, c('a', 'b'))), test = 'alpha_ttest')$power,
             stats::pt(stats::qt(0.975, 27), 27, 0.6 * sqrt(180 / 29), lower.tail = FALSE) +
             stats::pt(-stats::qt(0.975, 27), 27, 0.6 * sqrt(180 / 29)), tolerance = 1e-11)
expect_equal(alpha_power(effect_size = 0.4, sizes = matrix(12, 1, 4), test = 'alpha_lm')$power,
             stats::pf(stats::qf(0.95, 3, 44), 3, 44, 0.16 * 48, lower.tail = FALSE), tolerance = 1e-8)
