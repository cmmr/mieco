# The core's own versions of R's sums, orders, correlations and tests
# (src/core/stats.h, dist_finite.c), swept against R's over random inputs of
# every kind that rounds differently. (tests/full/build/test-core_stats.r:
# special cases, a few random ones. core_stats.r: core_stat(), same() and
# the rest.) A tolerance of 0 is bit for bit.

source('../core_stats.r')
# (Here, for tinytest to see its results.)
same <- function (...) {
  worst <- not_same(...)
  expect_identical(worst, character(0), info = worst)
}
set.seed(20261225)
# What is made of sums is asked for to a tolerance: the core adds in
# compensated doubles, R in long doubles, where those have more bits
# (elsewhere its own sums are the less accurate; src/core/tests/test_core.c
# has the core's bits, for every platform). Relative, 2e-15; where a sum
# cancels, relative to the size of what was added (`beside()`).
wide <- sum(c(1, 2^-60, -1)) != 0
same_sums <- function (what, cases, f, g, tol = 2e-15) if (wide) same(what, cases, f, g, tol)
# (Squares of doubles beyond 1e+-154 are not doubles.)
mid <- function (x) max(abs(x)) < 1e150 && max(abs(x)) > 1e-150
quiet <- suppressWarnings
X  <- random_vectors(6000L, 80L, 2L)
X  <- c(X, random_vectors(60L, 20000L, 5000L))
X  <- X[vapply(X, mid, NA)]
X2 <- lapply(X, function (x) list(x, rev(x) * sin(seq_along(x)) + x[[1L]]))


# Sums.
for (fn in c('sum', 'mean', 'var', 'sd', 'cumsum'))
  same_sums(fn, X, function (x) core_stat(fn, x), get(fn))
same_sums('weighted.mean', X2, function (x) core_stat('weighted.mean', x[[1L]], abs(x[[2L]])),
     function (x) stats::weighted.mean(x[[1L]], abs(x[[2L]])))
same_sums('cov(x, y)', X2, function (x) beside(core_stat('cov', x[[1L]], x[[2L]]), cov_size(x[[1L]], x[[2L]])),
          function (x) beside(stats::cov(x[[1L]], x[[2L]]), cov_size(x[[1L]], x[[2L]])))
# (Of two pairs R's can be off by 1e-11; the core's is -1 or 1.)
X3 <- X2[lengths(lapply(X2, `[[`, 1L)) > 2L]
same_sums('cor(x, y)', X3, function (x) beside(core_stat('cor', x[[1L]], x[[2L]]), 1), function (x) beside(quiet(stats::cor(x[[1L]], x[[2L]])), 1))
M <- lapply(X2, function (x) unname(cbind(x[[1L]], x[[2L]], sample(x[[1L]]))))
for (fn in c('colSums', 'colMeans', 'rowSums', 'rowMeans')) same_sums(fn, M, function (x) core_stat(fn, x), get(fn))
cov1 <- function (S) beside(S, tcrossprod(sqrt(diag(S))) + 1e-300)
same_sums('cov(x)', M, function (x) cov1(core_stat('cov_matrix', x)), function (x) cov1(stats::cov(x)), 4e-15)
M3 <- M[vapply(M, nrow, 0L) > 2L]
same_sums('cor(x)', M3, function (x) beside(core_stat('cor_matrix', x), 1), function (x) beside(quiet(stats::cor(x)), 1))
N <- lapply(M, function (x) { x[sample(length(x), length(x) %/% 5L)] <- NA; x })
same_sums('cor(x, use = "pair")', N[vapply(N, function (x) min(crossprod(!is.na(x))) > 2, NA)], function (x) beside(core_stat('cor_pairwise', x), 1),
     function (x) beside(quiet(stats::cor(x, use = 'pairwise.complete.obs')), 1))
same_sums('scale', c(M, N), function (x) beside(core_stat('scale', x, opts = c(1, 1))$x, scale_size(x)),
     function (x) beside(as.vector(scale(x)), scale_size(x)))

# Orders.
same_sums('median', X, function (x) core_stat('median', x), stats::median)
same_sums('mad',    X, function (x) core_stat('mad', x), stats::mad)
P <- c(0:20 / 20, 0.001, 0.025, 1 / 3, 0.975)
same('quantile', X, function (x) core_stat('quantile', x, c(P, (0:9) / (length(x) - 1)) %% 1),
     function (x) stats::quantile(x, c(P, (0:9) / (length(x) - 1)) %% 1, names = FALSE))
same_sums('bw.nrd0', X, function (x) core_stat('bw.nrd0', x), stats::bw.nrd0, 5e-16)
for (tr in c(0.001, 0.05, 0.2, 0.45))
  same_sums('mean(trim)', X, function (x) core_stat('mean_trim', x, opts = tr), function (x) mean(x, trim = tr), 1e-12)
same('rank',       X, function (x) core_stat('rank', x), function (x) as.double(rank(x)))
same('rank first', X, function (x) core_stat('rank', x, opts = 1), function (x) as.double(rank(x, ties.method = 'first')))
K <- lapply(X, function (x) list(round(x / max(abs(x), 1e-300) * 4), sample(c(letters[1:4], NA, 'B'), length(x), TRUE), x))
for (dec in c(FALSE, TRUE))
  same('order', K, function (x) core_stat('order', x, opts = rep(dec, 3L)), function (x) do.call(order, c(x, list(decreasing = dec, method = 'radix'))))


# Distributions.
sweep_of <- function (fn, args, tol, tails = TRUE) for (lower in if (tails) c(TRUE, FALSE) else TRUE) for (lg in c(FALSE, TRUE)) {
  y <- quiet(do.call(getExportedValue('stats', fn), c(unname(args), if (tails) list(lower.tail = lower, log.p = lg) else list(log = lg))))
  x <- core_dist(fn, args, lower, lg)
  keep <- if (lg) y > -460 else y > 1e-200 | y == 0
  keep[is.na(keep)] <- TRUE
  e <- rel_diff(x, y)
  if (lg) e[!is.na(e) & abs(y) < 1e-3] <- 0          # The complement's.
  e[!keep] <- 0
  i <- which.max(e)
  expect_true(e[[i]] <= tol, info = sprintf('%s(%s), %s, %s: %.17g, not %.17g (off by %.2g)', fn,
    paste(vapply(args, function (a) sprintf('%.17g', a[[i]]), ''), collapse = ', '), lower, lg, x[[i]], y[[i]], e[[i]]))
}
n <- 2e4
size <- function (top) floor(10^stats::runif(n, 0, log10(top)))
m <- size(1e4); b <- size(1e4); k <- floor(stats::runif(n) * (m + b + 1))
x <- pmax(0, round(k * m / (m + b) + stats::rnorm(n, sd = 3) * sqrt(k * m / (m + b) * (b / (m + b)) + 0.1)))
sweep_of('phyper', list(x, m, b, k), 1e-11)
sweep_of('dhyper', list(x, m, b, k), 1e-11, FALSE)
pr <- stats::runif(n)^3
sweep_of('pbinom', list(pmax(0, round(m * pr + stats::rnorm(n, sd = 3) * sqrt(m * pr + 0.1))), m, pr), 1e-11)
sweep_of('pcauchy', list(stats::rcauchy(n)^3, stats::rnorm(n), stats::rexp(n) + 1e-3), 1e-14)
v <- 10^stats::runif(n, -2, 4)
sweep_of('dchisq', list(v * exp(stats::rnorm(n, sd = 2 / sqrt(v + 1))), v), 1e-11, FALSE)
m <- sample(49L, 4000L, TRUE); b <- sample(49L, 4000L, TRUE)
if (getRversion() < '4.6.0') sweep_of('pwilcox', list(floor(stats::runif(4000L) * (m * b + 1)), m, b), 1e-12)


# Tests: statistic, df, p-value, interval.
as_r <- function (h) unname(c(h$statistic, if (is.null(h$parameter)) NaN else h$parameter, h$p.value))
ours <- function (t) c(t$statistic, t$df, t$p_value)
ci   <- function (h) if (is.null(h$conf.int)) c(NaN, NaN) else as.vector(h$conf.int)
T2 <- lapply(1:1500, function (i) {
  g <- switch(sample(3L, 1L), stats::rnorm, function (n) round(stats::rnorm(n), 1), function (n) stats::rexp(n)^2)
  # (Rounded again: 0.3 + 0.5 is not 0.8, and kruskal.test() counts two values
  # as tied that are equal to 15 digits, but doesn't rank them so.)
  list(g(sample(4:70, 1L)), round(g(sample(4:70, 1L)) + sample(c(0, 0.5, 2), 1L), 10L), ALTS[[sample(3L, 1L)]])
})
T2 <- T2[!vapply(T2, function (x) stats::sd(x[[1L]]) == 0 || stats::sd(x[[2L]]) == 0, NA)]
cut <- function (x) seq_len(min(length(x[[1L]]), length(x[[2L]])))
# R's own choice of an exact p-value, which from 4.6 on it makes given ties too.
old <- getRversion() < '4.6.0'
auto <- if (old) NULL else FALSE
same_sums('t statistic', T2, function (x) core_t(x[[1L]], x[[2L]])$statistic, function (x) unname(stats::t.test(x[[1L]], x[[2L]])$statistic))
same_sums('t df', T2, function (x) core_t(x[[1L]], x[[2L]])$df, function (x) unname(stats::t.test(x[[1L]], x[[2L]])$parameter), 1e-15)
for (ve in c(FALSE, TRUE)) {
  same_sums('t', T2, function (x) ours(core_t(x[[1L]], x[[2L]], x[[3L]], var.equal = ve)),
       function (x) as_r(stats::t.test(x[[1L]], x[[2L]], x[[3L]], var.equal = ve)), 1e-12)
  same_sums('t interval', T2, function (x) core_t(x[[1L]], x[[2L]], x[[3L]], var.equal = ve)$conf,
       function (x) ci(stats::t.test(x[[1L]], x[[2L]], x[[3L]], var.equal = ve)), 1e-9)
}
same_sums('t paired', T2, function (x) ours(core_t(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]], paired = TRUE)),
     function (x) as_r(stats::t.test(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]], paired = TRUE)), 1e-12)
same('wilcoxon', T2, function (x) ours(core_wilcox(x[[1L]], x[[2L]], x[[3L]], exact = old)),
     function (x) as_r(quiet(stats::wilcox.test(x[[1L]], x[[2L]], x[[3L]], exact = auto))), 1e-12)
same('signed rank', T2, function (x) ours(core_wilcox(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]], exact = old, paired = TRUE)),
     function (x) as_r(quiet(stats::wilcox.test(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]], exact = auto, paired = TRUE))), 1e-12)
same('W', T2, function (x) core_wilcox(x[[1L]], x[[2L]], exact = 0)$statistic,
     function (x) unname(stats::wilcox.test(x[[1L]], x[[2L]], exact = FALSE)$statistic))
same('V', T2, function (x) core_wilcox(x[[1L]], exact = 0)$statistic, function (x) unname(stats::wilcox.test(x[[1L]], exact = FALSE)$statistic))
same('kruskal', T2, function (x) ours(core_kruskal(unlist(x[1:2]), rep_len(c(0, 1, 2, 2, 1), sum(lengths(x[1:2]))))),
     function (x) as_r(stats::kruskal.test(unlist(x[1:2]), factor(rep_len(c(0, 1, 2, 2, 1), sum(lengths(x[1:2])))))), 1e-12)
same_sums('kruskal statistic', T2, function (x) core_kruskal(unlist(x[1:2]), rep_len(0:3, sum(lengths(x[1:2]))))$statistic,
     function (x) unname(stats::kruskal.test(unlist(x[1:2]), rep_len(0:3, sum(lengths(x[1:2]))))$statistic))
for (how in c('pearson', 'kendall', 'spearman')) {
  # (A rho within rounding of 1 has a p-value that is all rounding.)
  U <- if (how != 'spearman') T2 else T2[vapply(T2, function (x) abs(stats::cor(x[[1L]][cut(x)], x[[2L]][cut(x)], method = how)) < 1 - 1e-9, NA)]
  same_sums(how, U, function (x) ours(core_cor_test(x[[1L]][cut(x)], x[[2L]][cut(x)], how, x[[3L]], exact = how != 'spearman')),
       function (x) as_r(quiet(stats::cor.test(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]], method = how, exact = if (how == 'spearman') FALSE))), 1e-10)
  size <- if (how == 'spearman') function (x) length(cut(x))^3 / 6 else function (x) 1     # Of S at rho = 0.
  same_sums(paste(how, 'statistic'), T2, function (x) beside(core_cor_test(x[[1L]][cut(x)], x[[2L]][cut(x)], how, exact = how != 'spearman')$statistic, size(x)),
       function (x) beside(unname(quiet(stats::cor.test(x[[1L]][cut(x)], x[[2L]][cut(x)], method = how, exact = if (how == 'spearman') FALSE)$statistic)), size(x)),
       if (how == 'kendall') 1e-14 else 2e-14)
  same_sums(paste(how, 'estimate'), T2, function (x) beside(core_cor_test(x[[1L]][cut(x)], x[[2L]][cut(x)], how)$estimate[[1L]], 1),
       function (x) beside(stats::cor(x[[1L]][cut(x)], x[[2L]][cut(x)], method = how), 1))
}
same_sums('pearson interval', T2, function (x) core_cor_test(x[[1L]][cut(x)], x[[2L]][cut(x)], 'pearson', x[[3L]])$conf,
     function (x) ci(stats::cor.test(x[[1L]][cut(x)], x[[2L]][cut(x)], x[[3L]])), 1e-10)
F2 <- lapply(1:3000, function (i) list(stats::rpois(4L, stats::rexp(4L) * sample(c(2, 20, 300), 1L)), ALTS[[sample(3L, 1L)]]))
F2 <- F2[vapply(F2, function (x) sum(x[[1L]]) > 0, NA)]
same('fisher', F2, function (x) core_fisher(x[[1L]], x[[2L]]),
     function (x) stats::fisher.test(matrix(x[[1L]], 2L), alternative = x[[2L]])$p.value, 1e-9)

# Exact given ties, as mieco's own Wilcoxon tests have it (R's from 4.6 on).
for (i in 1:60) {
  k <- sample(3:30, 2L, TRUE)
  v <- round(stats::rnorm(sum(k)), sample(0:1, 1L)); g <- rep(c('a', 'b'), k)
  r <- alpha_wilcoxon(v, g)
  expect_equal(core_wilcox(v[g == 'a'], v[g == 'b'], exact = 2)$p_value, r$p_value, tolerance = 1e-12)
  k <- sample(5:40, 1L)
  v <- round(stats::rnorm(2 * k), 1); g <- rep(c('a', 'b'), each = k)
  r <- alpha_wilcoxon(v, g, subjects = rep(seq_len(k), 2L))
  expect_equal(core_wilcox(v[g == 'a'], v[g == 'b'], exact = 2, paired = TRUE)$p_value, r$p_value, tolerance = 1e-12)
}
