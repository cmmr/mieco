# The core's distribution and special functions (src/core/dist.h): exact
# values, and dense sweeps against R's functions over the whole range, tails
# included. (tests/full/build/test-core_math.r: fast grids, special values,
# p.adjust() and sorting. core_math.r: core_math(), off_by() and the rest.)

source('../core_math.r')

# 1. Values computed in ball arithmetic (data-raw/expected/core_math.py), to
# 2e-14: about 1,000, of every function, with probabilities down to 1e-290.
d <- readRDS('../expected/core_math.rds')$values
for (fn in unique(d$fn)) {
  z <- d[d$fn == fn, ]
  got <- vapply(seq_len(nrow(z)), FUN.VALUE = 0, function (i) {
    a <- unlist(z[i, c('x', 'a', 'b')])
    core_math(fn, as.list(a[!is.na(a)]), z$lower[[i]] == 1, z$log[[i]] == 1)
  })
  e <- rel_diff(got, z$value)
  i <- which.max(e)
  expect_true(e[[i]] <= 2e-14, info = sprintf(
    '%s(%.17g, %.17g, %.17g), lower.tail = %d, log = %d: %.17g, not %.17g (off by %.2g)',
    fn, z$x[[i]], z$a[[i]], z$b[[i]], z$lower[[i]], z$log[[i]], got[[i]], z$value[[i]], e[[i]] ))
}


# 2. Sweeps against R. The tolerances are R's: where the two differ by more
# than a few units in the last place, the core's is the right one by (1) and
# by the ball arithmetic (plans/core_library.md, "Distributions"). R's error
# grows with the shapes, and its pbeta(), pt() and pf() lose all their
# digits for some probabilities below about 1e-250, so these are left out.
agrees <- function (fn, args, tol, ...) {
  worst <- off_by(fn, args, tol, ...)
  expect_identical(worst, character(0), info = paste(c(fn, worst), collapse = '\n'))
}
# A probability above 1e-200, and so for its complement in a logarithm.
sound <- function (y, log) if (log) y > -460 & y < -1e-200 else y > 1e-200

set.seed(20261225)
n    <- 2e4
wide <- function (from, to) 10^stats::runif(n, from, to)

agrees('lgamma',   list(wide(-10, 10)), 1e-12)       # (R's: 2e-13 next to 1 and 2.)
agrees('lgamma',   list(-stats::runif(n, 0, 50)), 1e-10)
agrees('digamma',  list(c(wide(-5, 0), stats::runif(n, 1.6, 10), wide(1, 6))), 1e-13)
agrees('trigamma', list(wide(-5, 6)), 1e-14)
agrees('choose',   list(sample(0:300, n, TRUE), sample(0:150, n, TRUE)), 2e-13)
agrees('choose',   list(stats::runif(n, -50, 100), sample(0:60, n, TRUE)), 1e-12)
agrees('lchoose',  list(sample(0:2000, n, TRUE), sample(0:1000, n, TRUE)), 1e-14)

agrees('pnorm',  list(stats::rnorm(n, 0, 12), 0, 1), 2e-14, sound)
agrees('pnorm',  list(stats::rnorm(n, 0, 1e4), 0, 1), 2e-14, function (y, log) log & y < -1e-200)
agrees('dnorm',  list(stats::rnorm(n, 0, 12), 0, 1), 2e-14, function (y, log) log | sound(y, log))
agrees('qnorm',  list(c(stats::runif(n), wide(-300, 0)), 0, 1), 1e-14, function (y, log) abs(y) > 0.01)
agrees('plogis', list(stats::rnorm(n, 0, 200), 0, 1), 1e-15, sound)
agrees('psignrank', list(sample(0:900, n, TRUE), sample(1:60, n, TRUE)), 1e-13, sound)

for (top in c(2, 4)) {                                # Shapes up to 100, and to 10,000.
  tol <- if (top == 2) 1e-12 else 5e-12
  a <- wide(-3, top)
  agrees('pgamma', list(stats::rgamma(n, a) * wide(-1, 0.7), a, 1), tol, sound)
  agrees('qgamma', list(stats::runif(n, 1e-3, 1 - 1e-3), a, 1), 1e-11, sound)
  a <- wide(-2, top); b <- wide(-2, top)
  agrees('pbeta', list(pmin(1 - 1e-12, stats::rbeta(n, a, b) * wide(-1, 0.5)), a, b), tol, sound)
  v <- wide(-1, top)
  agrees('pt', list(stats::rnorm(n) * wide(-2, 2), v), tol, sound)
  agrees('pchisq', list(stats::rchisq(n, v) * wide(-1, 0.7), v), tol, sound)
  a <- wide(-0.7, top); b <- wide(-0.7, top)
  agrees('pf', list(wide(-2, 2), a, b), tol, sound)
  agrees('df', list(wide(-2, 2), a, b), 1e-11, function (y, log) if (log) abs(y) > 0.01 else sound(y, log))
  s <- wide(-2, top); m <- wide(-1, 4)
  k <- floor(stats::rgamma(n, s) * m / s * wide(-0.5, 0.7))
  agrees('pnbinom_mu', list(k, s, m), tol, sound)
  agrees('pnbinom', list(k, s, s / (s + m)), tol, sound)
  # (R 3.6's search can stop far too high for a small size: 29 where its own
  # pnbinom(0) is above the probability already. The build tier's checks of the
  # quantiles run there too. The numbers are drawn all the same.)
  u <- stats::runif(n); w <- stats::runif(n)
  if (getRversion() >= '4.2.0') {
    agrees('qnbinom_mu', list(u, s, m), 0)
    agrees('qnbinom', list(w, s, s / (s + m)), 0)
  }
}
# Very many degrees of freedom.
agrees('pt', list(stats::rnorm(n, 0, 6), wide(4, 12)), 1e-12, sound)

# Quantiles where R's are right (for few df, or far out, its qt(), qbeta()
# and qf() can be off in the first digit).
p <- stats::runif(n, 0.01, 0.99)
agrees('qt',    list(p, wide(0.5, 4)), 1e-11, function (y, log) abs(y) > 0.01)
agrees('qbeta', list(p, wide(0, 3), wide(0, 3)), 1e-12)
agrees('qf',    list(p, wide(0.7, 3), wide(0.7, 3)), 1e-10)


# 3. Quantiles everywhere: the distribution function at the quantile is the
# probability asked for, as closely as the quantile's own rounding allows:
# its slope there times a few units in the last place.
undoes <- function (q, p, args, slope) {
  prob <- c(stats::runif(n), 10^stats::runif(n, -280, 0), 1 - 10^stats::runif(n, -8, 0))
  args <- lapply(args, rep_len, 3 * n)
  for (lower in c(TRUE, FALSE)) {
    x <- core_math(q, c(list(prob), args), lower)
    k <- is.finite(x) & abs(x) > 1e-290 & x != 1 & prob > 0
    x <- x[k]; a <- lapply(args, `[`, k); want <- prob[k]
    e <- abs(core_math(p, c(list(x), a), lower) - want) / want
    i <- which.max(e / slope(x, a, want))
    expect_true(all(e <= 1e-14 * slope(x, a, want)), info = sprintf(
      '%s(%s): %.17g, whose probability is off by %.2g', q,
      paste(sprintf('%.17g', c(want[[i]], vapply(a, `[`, 0, i))), collapse = ', '), x[[i]], e[[i]] ))
  }
}
undoes('qnorm',  'pnorm',  list(0, 1), function (x, a, p) 1 + abs(x) * stats::dnorm(x) / p)
undoes('qgamma', 'pgamma', list(c(wide(-1, 0), wide(-1, 4)), 1),
       function (x, a, p) 1 + x * stats::dgamma(x, a[[1L]]) / p)
undoes('qt', 'pt', list(wide(-0.5, 5)), function (x, a, p) 1 + abs(x) * stats::dt(x, a[[1L]]) / p)
undoes('qf', 'pf', list(wide(0, 3), wide(0, 4)), function (x, a, p) 1 + x * core_math('df', c(list(x), a)) / p)
undoes('qbeta', 'pbeta', list(wide(-1, 3), wide(-1, 3)),
       function (x, a, p) 1 + x * exp(stats::dbeta(x, a[[1L]], a[[2L]], log = TRUE)) / p)


# 4. p.adjust(), bit for bit, on larger sets.
adjust <- function (p, method, n = 0) .Call(C_core_p_adjust, as.double(p), method, as.double(n))
x86    <- grepl('86', R.version$arch) && .Machine$sizeof.longdouble > 8   # (See the build tier's.)
for (i in seq_len(300)) {
  m <- sample(c(1:12, 50, 400), 1L)
  p <- switch(sample(5L, 1L), stats::runif(m), round(stats::runif(m), 1), stats::runif(m)^8,
              sample(c(0, 1, 0.5, 1e-300), m, TRUE), 10^-stats::runif(m, 0, 300))
  if (stats::runif(1L) < 0.4) p[sample(m, sample(m, 1L))] <- NA
  for (method in setdiff(stats::p.adjust.methods, if (!x86) 'BY')) {
    k <- sum(!is.na(p)) + sample(3L, 1L)
    if (!identical(adjust(p, method), stats::p.adjust(p, method)) ||
        !identical(adjust(p, method, k), stats::p.adjust(p, method, k)))
      expect_identical(adjust(p, method), stats::p.adjust(p, method), info = paste(method, 'case', i))
  }
}
p <- stats::runif(1e5)
for (method in setdiff(stats::p.adjust.methods, c('hommel', if (!x86) 'BY')))
  expect_identical(adjust(p, method), stats::p.adjust(p, method), info = method)
