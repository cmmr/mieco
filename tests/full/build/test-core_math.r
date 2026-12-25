# The core's own versions of R's functions (src/core/dist.h, p_adjust.c,
# select.c), which every kernel calls, against R's: fast grids and every
# special case. tests/full/validation/test-core_math.r has the dense sweeps
# and the exact values; core_math(), off_by() and the rest are in
# core_math.r.

source('../core_math.r')

agrees <- function (fn, args, tol = 1e-12) {
  worst <- off_by(fn, args, tol)
  expect_identical(worst, character(0), info = paste(c(fn, worst), collapse = '\n'))
}
cross  <- function (...) unname(as.list(expand.grid(..., KEEP.OUT.ATTRS = FALSE)))


# Special functions.
agrees('lgamma',   list(c(0.01, 0.5, 1, 1.3, 2, 2.5, 3:60, 171, 1e3, 1e6, 1e15, -0.5, -1.5, -3.7, -20.1)))
agrees('digamma',  list(c(0.01, 0.5, 0.9, 1, 1.2, 1.7, 2:40, 1e3, 1e6, -0.4, -2.2, -7.9)))
agrees('trigamma', list(c(0.01, 0.5, 0.9, 1, 1.2, 1.7, 2:40, 1e3, 1e6, -0.4, -2.2, -7.9)))
agrees('choose',   cross(c(0:12, 40, 60, 200, 1000), c(0:6, 25, 29, 30, 31, 100)))
agrees('choose',   cross(c(-7, -2.5, -0.3, 0.4, 3.5, 50.25), c(0:8, 29, 30, 41)))
agrees('lchoose',  cross(c(0:12, 40, 60, 200, 1000, -7, -2.5, 3.5, 50.25), c(0:8, 29, 30, 41)))

# Distributions: the middle and both tails, plain and as logarithms.
q <- c(-40, -20, -6, -2, -0.7, -0.5, -1e-3, 0, 0.3, 0.6, 1, 1.96, 5, 9, 37)
agrees('pnorm',  cross(q, c(0, 1.5), c(1, 0.4)))
agrees('dnorm',  cross(q, c(0, 1.5), c(1, 0.4)))
agrees('plogis', cross(c(q, 300, -300), c(0, 1.5), c(1, 0.4)))
agrees('pt',     cross(c(q, 1e5, -1e5), c(0.5, 1, 2, 3, 7.5, 30, 99, 500, Inf)))
agrees('pgamma', cross(c(1e-6, 0.1, 0.9, 1.1, 3, 20, 59, 61, 90, 300), c(1e-3, 0.4, 1, 2.5, 30, 59, 61, 200), c(1, 2)))
agrees('pchisq', cross(c(1e-6, 0.1, 1, 4, 20, 100, 400), c(1, 2, 5, 40, 130)))
agrees('pbeta',  cross(c(1e-8, 0.02, 0.3, 0.5, 0.69, 0.71, 0.95), c(0.01, 0.5, 1, 3, 59, 61, 90), c(0.01, 0.5, 1, 3, 59, 61, 90)))
agrees('pf',     cross(c(1e-4, 0.2, 1, 1.4, 6, 50), c(1, 2, 7, 30, 130, Inf), c(1, 4, 25, 150, Inf)))
agrees('df',     cross(c(1e-4, 0.2, 1, 1.4, 6, 50), c(1, 2, 7, 30, 130, Inf), c(1, 4, 25, 150, Inf)), 2e-12)
agrees('pnbinom',    cross(c(0:3, 10, 50, 400), c(0.1, 1, 5.5, 60), c(0.02, 0.3, 0.9, 1)))
agrees('pnbinom_mu', cross(c(0:3, 10, 50, 200), c(0.1, 1, 5.5, 60, Inf), c(0.3, 5, 80)))
agrees('psignrank',  cross(c(0:30, 55, 100, 232, 233, 400), c(1:8, 15, 30, 60)))

# Quantiles, where R's are right to about that (elsewhere: the validation tier).
p <- c(1e-6, 1e-3, 0.025, 0.2, 0.4, 0.75, 0.99)
agrees('qnorm',  list(c(p, 0.5, 1e-300, 1e-20, 0.0750, 0.9250), 0, 1))
agrees('qnorm',  cross(p, 3, 0.2))
agrees('qgamma', cross(p, c(0.3, 1, 2.5, 30, 200), c(1, 2)))
agrees('qchisq', cross(p, c(1, 2, 5, 40)))
agrees('qt',     cross(p, c(1, 2, 3, 7.5, 30, 500, Inf)), 1e-11)
agrees('qbeta',  cross(p, c(0.5, 1, 3, 40), c(0.5, 1, 3, 40)))
agrees('qf',     cross(p[p > 0.01], c(4, 7, 30, Inf), c(4, 25, 150, Inf)), 1e-11)
agrees('qnbinom',    cross(p, c(0.1, 1, 5.5, 60), c(0.02, 0.3, 0.9, 1)), 0.1)
agrees('qnbinom_mu', cross(p, c(0.1, 1, 5.5, 60, Inf), c(0.3, 5, 80)), 0.1)

# The logarithm of a tail far too small for a double.
expect_equal(core_math('pnorm', list(-1e5, 0, 1), TRUE, TRUE),  stats::pnorm(-1e5, log.p = TRUE), tolerance = 1e-14)
expect_equal(core_math('qnorm', list(-5e9, 0, 1), TRUE, TRUE), -99999.999875681358, tolerance = 1e-14)
expect_equal(core_math('pgamma', list(1e6, 3, 1), FALSE, TRUE), stats::pgamma(1e6, 3, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-14)
expect_equal(core_math('pt', list(-1e200, 3), TRUE, TRUE), 3 * (stats::pt(-1e100, 3, log.p = TRUE) / 3 - 100 * log(10)), tolerance = 1e-14)
# (The far ends of quantiles: a shape near 0, a t with little df.)
expect_identical(core_math('qgamma', list(0.3, 1e-4, 1)), 0)
expect_equal(core_math('qt', list(0.3, 1e-3)), stats::qt(0.3, 1e-3), tolerance = 1e-9)
expect_identical(core_math('qt', list(0.3, 1e-5)), -Inf)
expect_equal(core_math('qgamma', list(1e-280, 0.9, 1), FALSE), 644.1, tolerance = 1e-3)
expect_equal(core_math('pgamma', list(core_math('qgamma', list(1e-280, 0.9, 1), FALSE), 0.9, 1), FALSE), 1e-280, tolerance = 1e-12)

# Shapes too large for the arithmetic have their limits.
expect_identical(core_math('pgamma', list(c(1, 3) * 1e40, 2e40, 1)), c(0, 1))
expect_identical(core_math('qgamma', list(0.3, 1e40, 2)), 2e40)
expect_equal(core_math('pbeta', list(1e-40, 3, 1e40)),     stats::pgamma(1, 3), tolerance = 1e-14)
expect_equal(core_math('pbeta', list(1 - 2^-53, 2^54, 3)), stats::pgamma(2, 3, lower.tail = FALSE), tolerance = 1e-14)
expect_identical(core_math('pbeta', list(c(0.4, 0.6, 0.9), c(1e40, 1e40, 1e40), c(1e40, 1e40, 3))), c(0, 1, 0))
expect_equal(core_math('qbeta', list(0.3, 3, 1e40)), stats::qgamma(0.3, 3) * 1e-40, tolerance = 1e-13)
expect_identical(core_math('qbeta', list(0.3, c(1e40, 1e40), c(3, 1e40))), c(1, 0.5))
expect_equal(core_math('pnbinom', list(3, 1e40, 1 - 2^-53)), 0)
expect_identical(core_math('pnbinom', list(c(3, Inf), 1e300, 1e-300)), c(0, 1))
expect_equal(core_math('qnbinom', list(0.5, 1e40, 0.5)), 1e40, tolerance = 1e-10)
expect_equal(core_math('pt', list(-1e10, 1e40), TRUE, TRUE), -5e19, tolerance = 1e-14)
expect_equal(core_math('pf', list(1e290, 5, 0.01), FALSE), core_math('pf', list(1e280, 5, 0.01), FALSE) * 1e-10^0.005, tolerance = 1e-13)


# Special values: every combination of missing, infinite, zero, negative and
# plain arguments, as R 4.3.3 has them (other versions of R differ in a few):
# expected/core_math.rds, from data-raw/expected/core_math.r, which says what
# is left out.
for (z in readRDS('../expected/core_math.rds')$special)
  expect_true(all(rel_diff(core_math(z$fn, z$args, z$lower, z$log), z$value) < 1e-10),
              info = paste(z$fn, z$lower, z$log))
# And what is left out there.
expect_identical(core_math('pgamma', list(c(3, Inf), Inf, 1)), c(0, 1))
expect_identical(core_math('df', list(Inf, 1, 3)), 0)
expect_identical(core_math('qt', list(0.5, c(0.3, 3, Inf))), c(0, 0, 0))
expect_identical(core_math('choose', list(c(Inf, -Inf, -Inf), c(2, 2, 3))), c(Inf, Inf, -Inf))
expect_identical(core_math('lchoose', list(-Inf, 2)), Inf)
# A missing argument is given back as it is: NA stays NA.
for (fn in setdiff(CORE_FNS, CORE_ONE)) {
  a <- c(list(NA_real_), rep(list(0.5), if (fn %in% CORE_TWO) 1 else 2))
  expect_true(is.na(core_math(fn, a)) && !is.nan(core_math(fn, a)), info = fn)
}

# The quantile of the negative binomial undoes its distribution function,
# for either tail and for logarithms.
k <- rep(0:60, 3); s <- rep(c(0.4, 3, 90), each = 61); m <- rep(c(2, 15, 22), each = 61)
for (f in core_flags('pnbinom')) {
  v <- core_math('pnbinom_mu', list(k, s, m), f[[1L]], f[[2L]])
  i <- if (f[[2L]]) v < -1e-9 else v < 1 - 1e-9
  expect_identical(core_math('qnbinom_mu', list(v[i], s[i], m[i]), f[[1L]], f[[2L]]), as.double(k[i]))
}

# The same bits however the arguments are recycled (no state is kept).
x <- seq(-4, 4, length.out = 50)
expect_identical(core_math('pt', list(x, 5)), vapply(x, function (v) core_math('pt', list(v, 5)), 0))
# (Arguments that come again are not evaluated again.)
q <- sample(c(0, -0, NA, NaN, Inf, (1:400) / 401), 3000, TRUE); d <- sample(c(1, 2.5, 7, NA), 3000, TRUE)
expect_identical(core_math('qt', list(q, d)), mapply(function (q, d) core_math('qt', list(q, d)), q, d))
# (Where a tail is 1 but for less than a double can tell, it is 1.)
expect_identical(core_math('pbeta', list(c(0.01, 0.125, 0.875), 90, 70), FALSE), c(1, 1, core_math('pbeta', list(0.125, 70, 90))))
expect_error(core_math('no_such', list(1)), 'no function')


# p.adjust(), bit for bit: ties, zeros, ones, missing values, few and none,
# and `n`. (R adds up BY's 1 + 1/2 + ... in long doubles, which on Arm are
# not x86's: there, to rounding.)
set.seed(1)
cases <- list(
  numeric(0), 0.3, c(0.02, 0.01), NA_real_, c(NA, 0.2), c(NaN, 0.01, NA, 0.03), rep(0.04, 5), c(0, 1, 0, 1),
  stats::runif(40)^3, round(stats::runif(40), 1), 10^-stats::runif(30, 0, 300),
  replace(stats::runif(25)^2, c(3, 9, 25), NA), sort(stats::runif(20)), rev(sort(stats::runif(20))) )
adjust <- function (p, method, n = 0) .Call(C_core_p_adjust, as.double(p), method, as.double(n))
x86 <- grepl('86', R.version$arch) && .Machine$sizeof.longdouble > 8
for (method in stats::p.adjust.methods) {
  same <- if (method == 'BY' && !x86) function (x, y, info) expect_equal(x, y, info = info, tolerance = 1e-14) else expect_identical
  same(lapply(cases, adjust, method), lapply(cases, stats::p.adjust, method), info = method)
  # (Not no p-values with a given `n`: R's 'hommel' then gives one.)
  same(lapply(cases[-1L], adjust, method, 60), lapply(cases[-1L], stats::p.adjust, method, 60), info = method)
}
expect_error(adjust(0.1, 'no_such'), 'Unknown')

# Sorting: as sort(), missing values last.
srt <- function (x) .Call(C_core_sort, as.double(x))
for (x in list(numeric(0), 2, c(2, 1), stats::rnorm(500), round(stats::rnorm(500)), 500:1, 1:500, rep(1, 100),
               c(Inf, -Inf, 0, 3)))
  expect_identical(srt(x), sort(as.double(x)))
x <- replace(stats::rnorm(60), c(1, 7, 60), NA)
expect_identical(srt(x), sort(x, na.last = TRUE))
