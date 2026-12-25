# Expected values for the core's own versions of R's statistics
# (src/core/stats.h, dist_finite.c), for src/core/tests/test_core.c, which
# runs without R, on every platform:
#
#   Rscript data-raw/expected/core_stats.r   # writes src/core/tests/stats_values.h
#
# The core's sums are compensated sums of doubles (src/core/sum.h), so they
# are written out here in R's own doubles, one operation at a time, and
# checked against R's sum(), var() and so on, whose last bit depends on the
# machine's long doubles. The rest are R's results (4.3.3 wrote the file).

csum <- function (x) {                       # The sum, and what it lost.
  s <- c <- 0
  for (v in x) { t <- s + v; z <- t - s; c <- c + ((s - (t - z)) + (v - z)); s <- t }
  c(s, c)
}
total <- function (x) sum_of(csum(x))
sum_of <- function (s) s[[1]] + s[[2]]
over <- function (s, n) {                    # Over n, rounded once.
  q <- sum_of(s) / n
  if (q == 0) return(q)
  half <- function (a) { t <- 134217729 * a; t - (t - a) }
  p <- q * n; qh <- half(q); nh <- half(n); ql <- q - qh; nl <- n - nh
  e <- ((qh * nh - p) + qh * nl + ql * nh) + ql * nl
  q + (((s[[1]] - p) - e) + s[[2]]) / n
}
avg   <- function (x) over(csum(x), length(x))
cross <- function (x, y) csum((x - avg(x)) * (y - avg(y)))
cov2  <- function (x, y) over(cross(x, y), length(x) - 1)
cor2  <- function (x, y) sum_of(cross(x, y)) / sqrt(sum_of(cross(x, x)) * sum_of(cross(y, y)))
near_r <- function (x, y) { stopifnot(abs(x - y) <= 2e-15 * abs(y)); x }

set.seed(7)
n <- 24L
V <- list(
  normal = stats::rnorm(n), wide = exp(stats::rnorm(n, sd = 8)), tied = round(stats::rnorm(n), 1),
  far = 1e8 + stats::runif(n), counts = as.double(stats::rpois(n, 3)) )
num <- function (x) ifelse(is.na(x), 'NAN', formatC(x, digits = 17, format = 'g', width = 1))

quiet <- suppressWarnings
exact <- function (x, y) c(
  near_r(
    c(sum = total(x), mean = avg(x), var = cov2(x, x), sd = sqrt(cov2(x, x)), cov = cov2(x, y), cor = cor2(x, y),
      cormat = cor2(x, y), pair = cor2(x, y), wmean = total(x * abs(y)) / total(abs(y)),
      scale = (x[[5]] - avg(x)) / sqrt(over(csum((x - avg(x))^2), length(x) - 1)), colmean = avg(x), cumsum = total(x[1:17]),
      spearman = cor2(rank(x), rank(y))),
    c(sum(x), mean(x), stats::var(x), stats::sd(x), stats::cov(x, y), stats::cor(x, y),
      stats::cor(cbind(x, y))[1, 2], stats::cor(cbind(x, y), use = 'pair')[1, 2],
      stats::weighted.mean(x, abs(y)), scale(x)[[5]], colMeans(cbind(x))[[1]], cumsum(x)[[17]],
      stats::cor(x, y, method = 'spearman'))),
  median = stats::median(x), mad = stats::mad(x), q10 = stats::quantile(x, 0.1, names = FALSE),
  q75 = stats::quantile(x, 0.75, names = FALSE), kendall = stats::cor(x, y, method = 'kendall'),
  kruskal = unname(stats::kruskal.test(x, rep(1:3, 8))$statistic),
  t = unname(stats::t.test(x, y)$statistic), bw = stats::bw.nrd0(x) )
near <- function (x, y) c(
  t_p = stats::t.test(x, y)$p.value, t_hi = stats::t.test(x, y)$conf.int[[2]], t1_p = stats::t.test(x[1:7], mu = 0.5)$p.value,
  w_p = quiet(stats::wilcox.test(x, y, exact = TRUE)$p.value), v_p = quiet(stats::wilcox.test(x, y, paired = TRUE, exact = TRUE)$p.value),
  k_p = stats::kruskal.test(x, rep(1:3, 8))$p.value, pearson_p = stats::cor.test(x, y)$p.value,
  pearson_lo = stats::cor.test(x, y)$conf.int[[1]], kendall_p = quiet(stats::cor.test(x, y, method = 'kendall')$p.value) )

rows <- list()
for (i in seq_along(V)) for (j in seq_along(V)) if (j == i %% 5L + 1L) {
  a <- exact(V[[i]], V[[j]]); b <- near(V[[i]], V[[j]])
  rows <- c(rows, sprintf('  { "%s", %d, %d, %d, %s },', c(names(a), names(b)), i - 1L, j - 1L,
                          rep(1:0, c(length(a), length(b))), num(c(a, b))))
}
D <- list(
  c('phyper', 3, 10, 7, 8), c('phyper', 20, 100, 900, 100), c('dhyper', 5, 100, 900, 100), c('pbinom', 7, 20, 0.3, 0),
  c('pwilcox', 30, 9, 12, 0), c('pwilcox', 900, 49, 49, 0), c('pcauchy', -3.5, 0, 1, 0), c('dchisq', 7, 9.5, 0, 0) )
drows <- vapply(D, FUN.VALUE = '', function (d) {
  a <- as.double(d[-1])
  v <- switch(d[[1]], phyper = stats::phyper(a[1], a[2], a[3], a[4]), dhyper = stats::dhyper(a[1], a[2], a[3], a[4]),
    pbinom = stats::pbinom(a[1], a[2], a[3]), pwilcox = stats::pwilcox(a[1], a[2], a[3]), pcauchy = stats::pcauchy(a[1]),
    dchisq = stats::dchisq(a[1], a[2]))
  sprintf('  { "%s", { %s }, %s },', d[[1]], paste(num(a), collapse = ', '), num(v))
})

writeLines(con = 'src/core/tests/stats_values.h', c(
  '// Copyright (c) 2026 mieco authors',
  '// Licensed under the MIT License: https://opensource.org/license/mit',
  '//',
  '// Written by data-raw/expected/core_stats.r: do not edit. Vectors, and what',
  '// is made of one (x), or two (y): `bits`, by compensated sums of doubles, of',
  '// which the same bits are expected on every platform; else by R 4.3.3, within',
  '// a few units in the last place.',
  '',
  sprintf('#define STATS_N %d', n),
  sprintf('static const double STATS_X[%d][STATS_N] = {', length(V)),
  vapply(V, function (v) paste0('  { ', paste(num(v), collapse = ', '), ' },'), ''),
  '};', '',
  'static const struct { const char *fn; int x, y, bits; double value; } STATS_VALUES[] = {', unlist(rows), '};', '',
  'static const struct { const char *fn; double a[4]; double value; } FINITE_VALUES[] = {', drows, '};' ))
