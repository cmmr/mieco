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
core_wilcox <- function (x, y = NULL, alt = 'two.sided', exact = TRUE, correct = TRUE, mu = 0, paired = FALSE)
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


# Wilcoxon's tests. mieco's definition is one of its own
# (plans/core_wilcoxon.md): no version of R has all of it, and each has it in
# places. So it is compared
#   - with exact distributions counted here, in whole numbers (hand_wilcox());
#   - with results stored from the versions of R that are right for the case
#     (tests/full/expected/core_wilcoxon.rds);
#   - with the running R's own where its definition is the same: plain samples,
#     and the normal approximation given ties but no zeros (r_wilcox()).

# How many ways to choose `m` of the scores (above 0; m NULL: any number of
# them) have each sum, 0 on. Exact while there are fewer than 2^53: up to 56
# scores, or 52 signs.
hand_counts <- function (score, m = NULL) {
  S <- sum(score)
  if (is.null(m)) {
    n <- c(1, numeric(S))
    for (a in score) n <- n + c(numeric(a), n)[seq_len(S + 1L)]
    return(n)
  }
  n <- matrix(0, S + 1L, m + 1L)
  n[1L, 1L] <- 1
  for (a in score) n[, -1L] <- n[, -1L] + rbind(matrix(0, a, m), n[, -(m + 1L), drop = FALSE])[seq_len(S + 1L), ]
  n[, m + 1L]
}

# The statistic, and the two-sided, "less" and "greater" p-values, of x and y
# as whole numbers (or whatever is without rounding): exact with fewer than 50
# values on every side (or differences other than 0), or the normal
# approximation.
hand_wilcox <- function (x, y = NULL, paired = FALSE, exact = TRUE, correct = TRUE) {
  if (!is.null(y) && !paired) {
    n1 <- length(x); n2 <- length(y); N <- n1 + n2
    r  <- as.integer(2 * rank(c(x, y))); at <- sum(r[seq_len(n1)]); stat <- (at - n1 * (n1 + 1)) / 2
    if (length(unique(c(x, y))) == 1L) return(c(stat, 1, 1, 1))     # One value: at any size.
    exact <- exact && max(n1, n2) < 50
    if (exact) {
      n <- hand_counts(r, n1)
    } else {
      e <- n1 * n2 / 2
      v <- n1 * n2 / (N * (N - 1)) * sum((r / 2 - (N + 1) / 2)^2)    # Of n1 ranks drawn from the N there are.
    }
  } else {
    d <- if (is.null(y)) x else x - y
    r <- as.integer(2 * rank(abs(d))); at <- sum(r[d > 0]); stat <- at / 2; r <- r[d != 0]
    if (!length(r)) return(c(0, 1, 1, 1))
    exact <- exact && length(r) < 50                                # Of those that differ, however many the zeros.
    if (exact) n <- hand_counts(r)
    else { e <- sum(r / 2) / 2; v <- sum((r / 2)^2) / 4 }
  }
  if (exact) {
    s <- seq_along(n) - 1
    le <- sum(n[s <= at]) / sum(n); ge <- sum(n[s >= at]) / sum(n)
    return(c(stat, min(1, 2 * min(le, ge)), le, ge))
  }
  h <- if (correct) 0.5 else 0
  c(stat, 2 * stats::pnorm(-abs(stat - e - h * sign(stat - e)) / sqrt(v)), stats::pnorm((stat - e + h) / sqrt(v)),
    stats::pnorm((stat - e - h) / sqrt(v), lower.tail = FALSE))
}
core_wilcox3 <- function (...) {
  t <- lapply(ALTS, function (alt) core_wilcox(..., alt = alt))
  c(t[[1L]]$statistic, vapply(t, `[[`, 0, 'p_value'))
}

# wilcox.test() where its definition is mieco's: c(statistic, p-value). A
# statistic above its mean is asked for the other way round: R 4.6.0 to 4.6.2
# take a normal p-value there from 1, which leaves nothing of a small one. From
# 4.7.0, values equal to 7 digits tie unless it is told otherwise.
WILCOX_DIGITS <- if (getRversion() >= '4.7.0') list(digits.rank = Inf, digits.zap = Inf)
r_wilcox <- function (x, y = NULL, alt = 'two.sided', exact = NULL, correct = TRUE, mu = 0, paired = FALSE) {
  f <- function (x, y, alt, mu) suppressWarnings(do.call(stats::wilcox.test, c(WILCOX_DIGITS, list(
    x = x, y = y, alternative = alt, mu = mu, paired = paired, exact = exact, correct = correct))))
  h <- f(x, y, alt, mu)
  W <- unname(h$statistic)
  n <- length(x)
  two <- !is.null(y) && !paired
  if (W > if (two) n * length(y) / 2 else n * (n + 1) / 4) {
    alt <- c(two.sided = 'two.sided', less = 'greater', greater = 'less')[[alt]]
    h   <- if (is.null(y)) f(-x, NULL, alt, -mu) else f(y, x, alt, -mu)
  }
  c(W, h$p.value)
}
# No ties; of differences, none within rounding of a tie or of 0.
untied <- function (x, y = NULL, mu = 0, paired = FALSE) {
  if (!is.null(y) && !paired) return(!anyDuplicated(c(x - mu, y)))
  d <- sort(abs(if (is.null(y)) x - mu else x - y - mu))
  all(diff(c(0, d)) > 1e-13 * max(abs(c(x, y, mu))))
}
