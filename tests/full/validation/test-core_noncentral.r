# The core's noncentral distributions (src/core/dist_noncentral.c), on random
# arguments: against exact values in ball arithmetic
# (data-raw/expected/core_noncentral.py), and in dense sweeps against R's own
# functions, where those are good. (tests/full/build/test-core_noncentral.r:
# chosen and special values, limits.)

core_nc <- function (fn, args, lower = TRUE, log = FALSE)
  .Call(C_core_dist, paste0(fn, '_nc'), lapply(unname(args), as.double), lower, log)

# 1. To 3e-14 of themselves: 3,200, both tails, plain and as logarithms.
d <- readRDS('../expected/core_noncentral.rds')$random
for (fn in unique(d$fn)) for (lower in 0:1) for (log in 0:1) {
  y <- d[d$fn == fn & d$lower == lower & d$log == log, ]
  a <- list(y$x, y$a, y$b, y$ncp)[c(TRUE, TRUE, !anyNA(y$b), TRUE)]
  e <- abs(core_nc(fn, a, lower == 1, log == 1) - y$value) / abs(y$value)
  i <- which.max(e)
  expect_true(e[[i]] < 3e-14, info = sprintf('%s(%.17g, %g, %g, ncp = %g), lower %d, log %d: off by %.2g',
                                             fn, y$x[[i]], y$a[[i]], y$b[[i]], y$ncp[[i]], lower, log, e[[i]]))
}

# 2. Sweeps. The tolerances are R's: by the exact values its error is absolute,
# and up to 1e-9 for pf() and pbeta().
near <- function (fn, args, tol) {
  r <- suppressWarnings(do.call(getExportedValue('stats', fn), args))
  e <- abs(core_nc(fn, args) - r)
  i <- which.max(e)
  expect_true(e[[i]] < tol, info = sprintf('%s(%s): %.17g, not %.17g (off by %.2g)', fn,
    paste(vapply(args, function (a) sprintf('%.17g', a[[i]]), ''), collapse = ', '), core_nc(fn, lapply(args, `[`, i)), r[[i]], e[[i]]))
}
set.seed(20261225)
n    <- 2e4
wide <- function (from, to) 10^stats::runif(n, from, to)
v <- wide(0.7, 4); m <- stats::runif(n, -30, 30)   # (With few df, R is off by 1e-6.)
near('pt',     list((stats::rnorm(n) * wide(-1, 0.5) + m) / sqrt(stats::rchisq(n, v) / v), v, m), 1e-10)
v <- wide(-1, 3); m <- wide(-2, 3.5)
near('pchisq', list((v + m) * exp(stats::rnorm(n, 0, 2) / sqrt(1 + v + m)), v, m), 1e-10)
w <- wide(-0.5, 3.5); f <- exp(stats::rnorm(n, 0, 2) / sqrt(1 + pmin(v + m, w)))
near('pf',     list((v + m) / v * f, v, w, m), 2e-9)
f <- (v + m / 2) / w * f
near('pbeta',  list(f / (1 + f), v, w, m), 2e-9)

# 3. The two tails add up to 1, and grow and shrink with their arguments.
for (a in list(list('pt', stats::rnorm(n) * 5, v, stats::rnorm(n) * 3), list('pchisq', v + m, v, m), list('pf', 1 + m / v, v, w, m))) {
  p <- core_nc(a[[1L]], a[-1L]); q <- core_nc(a[[1L]], a[-1L], FALSE)
  expect_true(max(abs(p + q - 1)) < 1e-15)
  b <- a; b[[2L]] <- b[[2L]] + 0.01 * abs(b[[2L]])
  expect_true(all(core_nc(b[[1L]], b[-1L]) >= p))
  b <- a; b[[length(b)]] <- b[[length(b)]] + 0.01 * abs(b[[length(b)]])
  expect_true(all(core_nc(b[[1L]], b[-1L]) <= p))
}
