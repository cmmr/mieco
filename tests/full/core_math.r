# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What both tiers' test-core_math.r share: the core's distribution and
# special functions (src/core/dist.h), called by C_core_math(), beside R's.

# The core's function `fn` (R's name for it; "pnbinom_mu" and "qnbinom_mu"
# take the mean) at vectors of its arguments, in R's order (pgamma's and
# qgamma's third is the scale).
core_math <- function (fn, args, lower = TRUE, log = FALSE)
  .Call(C_core_math, fn, lapply(unname(args), as.double), lower, log)

# R's own.
r_math <- function (fn, args, lower = TRUE, log = FALSE) {
  a <- unname(args)
  suppressWarnings(switch(fn,
    lgamma     = lgamma(a[[1L]]),
    digamma    = digamma(a[[1L]]),
    trigamma   = trigamma(a[[1L]]),
    choose     = choose(a[[1L]], a[[2L]]),
    lchoose    = lchoose(a[[1L]], a[[2L]]),
    dnorm      = stats::dnorm(a[[1L]], a[[2L]], a[[3L]], log = log),
    df         = stats::df(a[[1L]], a[[2L]], a[[3L]], log = log),
    pgamma     = stats::pgamma(a[[1L]], a[[2L]], scale = a[[3L]], lower.tail = lower, log.p = log),
    qgamma     = stats::qgamma(a[[1L]], a[[2L]], scale = a[[3L]], lower.tail = lower, log.p = log),
    pnbinom_mu = stats::pnbinom(a[[1L]], a[[2L]], mu = a[[3L]], lower.tail = lower, log.p = log),
    qnbinom_mu = stats::qnbinom(a[[1L]], a[[2L]], mu = a[[3L]], lower.tail = lower, log.p = log),
    do.call(getExportedValue('stats', fn), c(a, list(lower.tail = lower, log.p = log))) ))
}

CORE_ONE <- c('lgamma', 'digamma', 'trigamma')
CORE_TWO <- c('choose', 'lchoose', 'pt', 'qt', 'pchisq', 'qchisq', 'psignrank')
CORE_FNS <- c(CORE_ONE, CORE_TWO, 'dnorm', 'df', 'pnorm', 'qnorm', 'plogis', 'pgamma', 'qgamma', 'pbeta',
              'qbeta', 'pf', 'qf', 'pnbinom', 'qnbinom', 'pnbinom_mu', 'qnbinom_mu')

# The combinations of lower.tail and log that `fn` takes.
core_flags <- function (fn) {
  if (fn %in% c(CORE_ONE, 'choose', 'lchoose')) return(list(c(TRUE, FALSE)))
  if (fn %in% c('dnorm', 'df')) return(list(c(TRUE, FALSE), c(TRUE, TRUE)))
  list(c(TRUE, FALSE), c(FALSE, FALSE), c(TRUE, TRUE), c(FALSE, TRUE))
}

# Relative difference of x from y; 0 where both are missing or equal (or
# both are too small for a double to hold with all its digits).
rel_diff <- function (x, y) {
  d <- abs(x - y) / abs(y)
  d[(is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & (x == y | (abs(x) < 1e-290 & abs(y) < 1e-290)))] <- 0
  d[is.na(d)] <- Inf
  d
}

# Where the core's `fn` is further than `tol` from R's, of the cases that
# keep(R's value, log) keeps: character(0), or the worst case in words, for
# each of core_flags().
off_by <- function (fn, args, tol, keep = function (y, log) TRUE) {
  worst <- character(0)
  args  <- lapply(args, rep_len, max(lengths(args)))
  for (f in core_flags(fn)) {
    a <- args
    if (startsWith(fn, 'q') && f[[2L]]) a[[1L]] <- log(a[[1L]])
    y <- r_math(fn, a, f[[1L]], f[[2L]])
    k <- !is.na(y) & keep(y, f[[2L]])
    a <- lapply(a, `[`, k)
    x <- core_math(fn, a, f[[1L]], f[[2L]])
    e <- rel_diff(x, y[k])
    if (any(e > tol)) {
      i     <- which.max(e)
      worst <- c(worst, sprintf(
        '%s(%s), lower.tail = %s, log = %s: %.17g, not %.17g (off by %.2g); %d of %d', fn,
        paste(vapply(a, function (v) sprintf('%.17g', v[[i]]), ''), collapse = ', '), f[[1L]], f[[2L]],
        x[[i]], y[k][[i]], e[[i]], sum(e > tol), length(e) ))
    }
  }
  worst
}
