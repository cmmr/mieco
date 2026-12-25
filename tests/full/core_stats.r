# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What both tiers' test-core_stats.r share: the core's versions of R's
# statistics (src/core/stats.h, dist_finite.c), called by C_core_stats(),
# C_core_test() and C_core_dist(), beside R's.

core_stat <- function (fn, x, y = NULL, opts = 0)
  .Call(C_core_stats, fn, x, y, as.double(opts))
core_dist <- function (fn, args, lower = TRUE, log = FALSE)
  .Call(C_core_dist, fn, lapply(unname(args), function (a) rep_len(as.double(a), max(lengths(args)))), lower, log)

ALTS <- c('two.sided', 'less', 'greater')
core_test <- function (fn, x, y, opts) .Call(C_core_test, fn, x, y, as.double(opts))
core_t <- function (x, y = NULL, alt = 'two.sided', conf = 0.95, mu = 0, paired = FALSE, var.equal = FALSE)
  core_test('t', x, y, c(match(alt, ALTS) - 1, conf, mu, paired, var.equal))
core_wilcox <- function (x, y = NULL, alt = 'two.sided', exact = 1, correct = TRUE, mu = 0, paired = FALSE)
  core_test('wilcox', x, y, c(match(alt, ALTS) - 1, exact, correct, mu, paired))
core_kruskal <- function (x, g, k = max(g, 0L, na.rm = TRUE) + 1L) core_test('kruskal', x, as.integer(g), k)
core_cor_test <- function (x, y, method, alt = 'two.sided', conf = 0.95, exact = TRUE)
  core_test(method, x, y, c(match(alt, ALTS) - 1, conf, exact))
core_fisher <- function (tab, alt = 'two.sided') core_test('fisher', as.double(tab), NULL, match(alt, ALTS) - 1)$p_value

# Relative difference of x from y; 0 where both are missing or equal.
rel_diff <- function (x, y) {
  d <- abs(x - y) / abs(y)
  d[(is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)] <- 0
  d[is.na(d)] <- Inf
  d
}

# Which of the cases f(case) and g(case) differ in, in a bit (NA and NaN
# apart too) or by more than `tol`: character(0), or the worst in words.
not_same <- function (what, cases, f, g, tol = 0) {
  worst <- 0; at <- 0L; bad <- 0L; text <- ''
  for (i in seq_along(cases)) {
    a <- f(cases[[i]]); b <- g(cases[[i]])
    if (identical(a, b)) next
    d <- if (length(a) != length(b)) Inf else rel_diff(as.vector(a), as.vector(b))
    if (tol > 0 && max(d) <= tol) next
    bad <- bad + 1L
    if (at == 0L || max(d) > worst) {
      worst <- max(d); at <- i; k <- which.max(d)
      text  <- sprintf('%.17g, not %.17g (off by %.2g)', as.vector(a)[k], as.vector(b)[k], max(d))
    }
  }
  if (!bad) character(0) else sprintf(
    '%s: case %d of %d: %s; %d cases differ. dput: %s', what, at, length(cases), text, bad,
    substr(paste(deparse(cases[[at]], control = 'digits17'), collapse = ''), 1L, 400L) )
}
# x to compare relative to s, not to itself (it may be near 0).
beside <- function (x, s) 3 + x / s
# The size of a covariance; of a scaled value, beside its rounding.
cov_size   <- function (x, y = x) (stats::sd(x) + (length(x) < 2L)) * stats::sd(y) + 1e-300
scale_size <- function (x) { s <- apply(x, 2L, stats::sd, na.rm = TRUE); rep(pmax(1, apply(abs(x), 2L, max, 0, na.rm = TRUE) / s), each = nrow(x)) }

# n vectors of 1 to `max` values, of kinds that round differently: normal,
# huge and tiny, tied, skewed, far from 0, whole.
random_vectors <- function (n, max, min = 1L) lapply(seq_len(n), function (i) {
  k <- sample(min:max, 1L)
  switch(sample(7L, 1L),
    stats::rnorm(k), stats::runif(k) * 10 ^ sample(-300:300, 1L), exp(stats::rnorm(k, sd = 6)),
    round(stats::rnorm(k), 1) + 100, stats::rgamma(k, 0.3), 1e8 + stats::runif(k), as.double(stats::rpois(k, 2)) )
})
