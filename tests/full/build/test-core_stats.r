# The core's own versions of R's sums, orders, correlations and tests
# (src/core/stats.h, dist_finite.c) against R's: every special case and a few
# random inputs. tests/full/validation/test-core_stats.r has the sweeps.
# "The same" is bit for bit; elsewhere the tolerance is relative.

source('../core_stats.r')
# (Here, for tinytest to see its results.)
same <- function (...) {
  worst <- not_same(...)
  expect_identical(worst, character(0), info = worst)
}
set.seed(1)
# What is made of sums is asked for to a tolerance: the core adds in
# compensated doubles, R in long doubles, where those have more bits
# (elsewhere its own sums are the less accurate; src/core/tests/test_core.c
# has the core's bits, for every platform). Relative, 2e-15; where a sum
# cancels, relative to the size of what was added (`beside()`).
wide <- sum(c(1, 2^-60, -1)) != 0
same_sums <- function (what, cases, f, g, tol = 2e-15) if (wide) same(what, cases, f, g, tol)
# (Squares of doubles beyond 1e+-154 are not doubles.)
mid <- function (x) max(abs(x)) < 1e150 && max(abs(x)) > 1e-150

X  <- random_vectors(60L, 40L)
X  <- X[vapply(X, mid, NA)]
X2 <- lapply(X[lengths(X) > 1L], function (x) list(x, rev(x) * sin(seq_along(x)) + x[[1L]]))


# Sums and means.
SPECIAL <- list(
  numeric(0), 1, c(-0, 0), -0, c(1, NA, 3), c(NaN, 1), c(1, Inf), c(Inf, -Inf), c(5e-324, 5e-324, 1e-310), rep(0.1, 7L), rep(1 / 3, 10L), c(2, 2 + 2^-52, 2 - 2^-52), NA_real_ )
for (fn in c('sum', 'mean', 'var', 'sd')) {
  f <- get(fn)
  same_sums(fn, c(X, SPECIAL), function (x) core_stat(fn, x), function (x) f(x))
  same_sums(paste(fn, 'na.rm'), c(X, SPECIAL, list(c(NA, 2, NaN, 5, 9), c(NA, NaN))),
       function (x) core_stat(fn, x, opts = 1), function (x) f(x, na.rm = TRUE))
}
same_sums('cumsum', c(X, SPECIAL), function (x) core_stat('cumsum', x), cumsum)
expect_identical(core_stat('sum', c(1e308, 1e308, -1e308)), Inf)   # As any sum in doubles.
W <- c(X2, list(list(c(1, NA, 3), c(1, 0, 3)), list(c(Inf, 2), c(0, 1)), list(c(1, 2), c(0, 0)), list(c(1, 2), c(NA, 1))))
for (rm in c(FALSE, TRUE))
  same_sums('weighted.mean', W, function (x) core_stat('weighted.mean', x[[1L]], abs(x[[2L]]), rm),
       function (x) stats::weighted.mean(x[[1L]], abs(x[[2L]]), na.rm = rm))

# Matrices.
M <- lapply(1:12, function (i) matrix(sample(unlist(X), 4L * i), ncol = 4L))
M <- c(M, list(cbind(c(1, NA, 3), c(NaN, 2, 4), c(NA, NA, NA)), matrix(0, 0L, 3L), matrix(0, 2L, 0L)))
for (fn in c('colSums', 'colMeans', 'rowSums', 'rowMeans')) for (rm in c(FALSE, TRUE))
  same_sums(fn, M, function (x) core_stat(fn, x, opts = rm), function (x) get(fn)(x, na.rm = rm))
C <- c(lapply(c(2:9, 30), function (n) matrix(stats::rnorm(4 * n), n)),
       list(cbind(1, 1:3, c(2, 5, 1)), cbind(c(1, NA, 3, 4), c(1, 2, 3, 2), 1), matrix(1:3 + 0, 1L), cbind(c(1, Inf, 2), c(3, 1, 1))))
quiet <- suppressWarnings
same_sums('cov(x)', C, function (x) beside(core_stat('cov_matrix', x), 1), function (x) beside(stats::cov(x), 1))
same_sums('cor(x)', C, function (x) beside(core_stat('cor_matrix', x), 1), function (x) beside(quiet(stats::cor(x)), 1))
same_sums('cor(x, use = "pair")', C, function (x) beside(core_stat('cor_pairwise', x), 1),
     function (x) beside(quiet(stats::cor(x, use = 'pairwise.complete.obs')), 1))
expect_identical(core_stat('cor', c(1e8, 1e8 + 1e-3), c(3, 9.1)), 1)   # (R's own is off by 1e-11.)
C2 <- c(X2, list(list(c(1, 1), c(1, 2)), list(1, 2), list(c(1, NA, 2), c(1, 2, 3)), list(c(1, Inf, 2), c(1, 2, 3))))
same_sums('cov(x, y)', C2, function (x) beside(core_stat('cov', x[[1L]], x[[2L]]), cov_size(x[[1L]], x[[2L]])),
          function (x) beside(stats::cov(x[[1L]], x[[2L]]), cov_size(x[[1L]], x[[2L]])))
same_sums('cor(x, y)', C2[lengths(lapply(C2, `[[`, 1L)) != 2L], function (x) beside(core_stat('cor', x[[1L]], x[[2L]]), 1),
          function (x) beside(quiet(stats::cor(x[[1L]], x[[2L]])), 1))
for (ce in 0:1) for (sc in 0:1)
  same_sums('scale', C, function (x) core_stat('scale', x, opts = c(ce, sc))$x,
       function (x) { z <- scale(x, ce == 1, sc == 1); attributes(z) <- list(dim = dim(z)); z })
z <- scale(C[[3L]])
expect_equal(core_stat('scale', C[[3L]], opts = c(1, 1))[-1L],
             list(center = attr(z, 'scaled:center'), scale = attr(z, 'scaled:scale')), tolerance = 1e-15)
same('dist', C[1:9], function (x) .Call(C_coord_dist, x), function (x) as.vector(stats::dist(x)), 4e-16)


# Orders.
O <- c(X, list(c(3, 1, 2, 2), c(-Inf, 1, Inf, 2), c(-Inf, Inf), 7, c(1, NA), rep(4, 9L)))
same_sums('median', c(O, list(numeric(0))), function (x) core_stat('median', x), function (x) stats::median(x) + 0)
same('median na.rm', list(c(3, NA, 1, NaN), c(NA, NaN)), function (x) core_stat('median', x, opts = 1), function (x) stats::median(x, na.rm = TRUE))
same_sums('mad', O, function (x) core_stat('mad', x), stats::mad)
P <- c(0, 0.05, 0.1, 0.25, 1 / 3, 0.5, 0.7, 0.75, 0.9, 0.95, 1)
same('quantile', O[!vapply(O, anyNA, NA)], function (x) core_stat('quantile', x, P), function (x) stats::quantile(x, P, names = FALSE))
for (n in c(2:12, 50, 99, 131))    # At and beside whole positions.
  same('quantile', list(sort(stats::rnorm(n))), function (x) core_stat('quantile', x, (0:(n - 1)) / (n - 1)),
       function (x) stats::quantile(x, (0:(n - 1)) / (n - 1), names = FALSE))
expect_identical(core_stat('quantile', c(1, NA), 0.5), NA_real_)
for (tr in c(0, 0.001, 0.2, 0.5))
  same_sums('mean(trim)', c(X, list(c(1, NA), numeric(0))), function (x) core_stat('mean_trim', x, opts = tr), function (x) mean(x, trim = tr), 1e-15)
same_sums('bw.nrd0', c(X2, list(list(c(1, 1)), list(c(0, 0, 0)), list(c(1, 1, 1, 1, 1, 9)))),
     function (x) core_stat('bw.nrd0', x[[1L]]), function (x) stats::bw.nrd0(x[[1L]]), 5e-16)
expect_identical(core_stat('bw.nrd0', 1), NaN)

O <- c(O, list(c(NA, 3, NaN, 1, 1, -0, 0), numeric(0)))
same('rank',       O, function (x) core_stat('rank', x), function (x) as.double(rank(x)))
same('rank first', O, function (x) core_stat('rank', x, opts = 1), function (x) as.double(rank(x, ties.method = 'first')))
S <- c('b', 'a', NA, 'B', '\u00e9', 'a', '', 'ab', 'Z')
K <- c(lapply(O[lengths(O) > 0L], list),
       list(list(c(1, 2, 1, 2, NA), c(5, 4, 3, NA, 1)), list(S), list(c(1, 1, 2, 2, 1, 2, 1, 1, 1), S)))
for (dec in c(FALSE, TRUE))
  same('order', K, function (x) core_stat('order', x, opts = rep(dec, length(x))),
       function (x) do.call(order, c(x, list(decreasing = dec, method = 'radix'))))
expect_identical(core_stat('order', K[[length(K)]], opts = c(1, 0)), order(-K[[length(K)]][[1L]], S, method = 'radix'))
for (n in c(3L, 5L))
  same('tabulate', list(c(1L, 3L, 3L, NA, 0L, -2L, 9L), integer(0)), function (x) core_stat('tabulate', x, opts = n), function (x) tabulate(x, n))
same('rowsum', M[1:12], function (x) core_stat('rowsum', x, rep_len(c(1L, 0L, 1L), nrow(x)), min(2L, nrow(x) + 0L + (nrow(x) == 1L))),
     function (x) { g <- factor(rep_len(c(1L, 0L, 1L), nrow(x)), 0:1); r <- matrix(0, 2L, ncol(x)); s <- rowsum(x, as.integer(g)); r[as.integer(rownames(s)), ] <- s; r })
at <- c(-1, 0, 0.5, 1, 1.5, 2, 3, 3.5, NA, Inf)
for (lo in 0:1) for (rc in 0:1) for (ai in 0:1)
  same('findInterval', list(c(0, 1, 1, 2, 3), c(1, 2)), function (b) core_stat('findInterval', at, b, c(lo, rc, ai)),
       function (b) findInterval(at, b, left.open = lo == 1, rightmost.closed = rc == 1, all.inside = ai == 1))


# Distributions.
d_same <- function (fn, args, tol = 1e-12) for (lower in if (fn %in% c('dhyper', 'dchisq')) TRUE else c(TRUE, FALSE)) for (lg in c(FALSE, TRUE)) {
  opts <- if (fn %in% c('dhyper', 'dchisq')) list(log = lg) else list(lower.tail = lower, log.p = lg)
  y    <- quiet(do.call(getExportedValue('stats', fn), c(unname(args), opts)))
  same(paste(fn, lower, lg), list(1), function (i) core_dist(fn, args, lower, lg), function (i) y, tol)
}
grid <- function (...) unname(as.list(expand.grid(..., KEEP.OUT.ATTRS = FALSE)))
d_same('pbinom',  grid(c(-1, 0:4, 9.99999999, 10, 30), c(0, 1, 10, 30, 2.5), c(0, 0.01, 1 / 3, 0.9, 1, 2)))
d_same('dhyper',  grid(-1:8, c(0, 3, 7), c(0, 4, 20), c(0, 1, 5, 12, 40)))
d_same('phyper',  grid(-1:8, c(0, 3, 7), c(0, 4, 20), c(0, 1, 5, 12, 40)))
d_same('phyper',  grid(c(0, 10, 45, 50, 55, 80), 100, c(100, 900), c(30, 100)))
d_same('pcauchy', grid(c(-Inf, -1e10, -2, -1, -0.3, 0, 0.7, 1, 5, 1e20, Inf), c(0, 1), c(1, 3)))
d_same('dchisq',  grid(c(-1, 0, 1e-5, 0.4, 3, 40, 900, Inf), c(0, 1, 2, 5, 60, 800)))
# (R 4.6's own pwilcox() is wrong where one call has several sizes, with
# chances below 0 among them: plans/core_wilcoxon.md. The core gives 41/66
# here everywhere, as R before and after does.)
if (getRversion() < '4.6.0' || getRversion() >= '4.7.0') d_same('pwilcox', grid(c(-1, 0:12, 24, 25, 200), c(1, 2, 5, 11), c(1, 4, 10, 30)))
expect_equal(core_dist('pwilcox', list(11, 2, 10)), 41 / 66, tolerance = 1e-14)
expect_equal(core_dist('pspearman', list(0:42, 5)) , {
  s <- apply(expand.grid(1:5, 1:5, 1:5, 1:5, 1:5), 1, function (r) if (anyDuplicated(r)) NA else sum((r - 1:5)^2))
  vapply(0:42, function (q) mean(s[!is.na(s)] <= q), 0) }, tolerance = 1e-15)
expect_identical(core_dist('pspearman', list(c(NA, 3, 3), c(5, 1, 10))), rep(NaN, 3L))
expect_identical(core_dist('pwilcox', list(c(NaN, 1, 1), c(2, 0, 1e5), c(2, 3, 1e5))), rep(NaN, 3L))
expect_identical(core_dist('phyper', list(1, 3, 4, 9)), NaN)
expect_identical(core_dist('pkendall', list(c(NA, 1), c(5, 1))), c(NaN, NaN))


# Tests. The statistic has R's bits; the p-value and the interval, the
# accuracy of the distributions.
as_r <- function (h, conf = TRUE) {
  s <- unname(c(h$statistic, if (is.null(h$parameter)) NaN else h$parameter, h$p.value))
  if (conf) c(s, if (is.null(h$conf.int)) c(NaN, NaN) else h$conf.int) else s
}
ours <- function (t, conf = TRUE) c(t$statistic, t$df, t$p_value, if (conf) t$conf)
Y <- lapply(X2[lengths(lapply(X2, `[[`, 1L)) > 3L], function (x) list(x[[1L]], x[[2L]][-1L]))
Y <- Y[!vapply(Y, function (x) any(vapply(x, function (v) max(abs(v)) > 1e70 || max(abs(v)) < 1e-70 || stats::sd(v) == 0, NA)), NA)]
expect_true(length(Y) > 20L)
for (alt in ALTS) {
  same_sums(paste('t one', alt), Y, function (x) ours(core_t(x[[1L]], alt = alt, mu = 0.2, conf = 0.9)),
       function (x) as_r(stats::t.test(x[[1L]], alternative = alt, mu = 0.2, conf.level = 0.9)), 1e-11)
  for (ve in c(FALSE, TRUE))
    same_sums(paste('t two', alt, ve), Y, function (x) ours(core_t(x[[1L]], x[[2L]], alt, var.equal = ve)),
         function (x) as_r(stats::t.test(x[[1L]], x[[2L]], alternative = alt, var.equal = ve)), 1e-11)
  same_sums(paste('t paired', alt), Y, function (x) ours(core_t(x[[1L]][-1L], x[[2L]], alt, paired = TRUE)),
       function (x) as_r(stats::t.test(x[[1L]][-1L], x[[2L]], alternative = alt, paired = TRUE)), 1e-11)
  # (R 4.6 changed wilcox.test(): its p-values with and without `exact`, and
  # in R-devel its statistics where values tie closely. The core's are those
  # of R up to 4.5, which the tests on GitHub showed: plans/core_stats.md.)
  for (ex in c(FALSE, TRUE)) {
    same(paste('ranksum', alt, ex), Y, function (x) ours(core_wilcox(x[[1L]], x[[2L]], alt, ex), FALSE)[-2L],
         function (x) as_r(quiet(stats::wilcox.test(x[[1L]], x[[2L]], alternative = alt, exact = ex)), FALSE)[-2L],
         if (getRversion() < '4.6.0') 1e-12 else Inf)
    same(paste('signrank', alt, ex), Y, function (x) ours(core_wilcox(x[[1L]], alt = alt, mu = x[[2L]][[1L]], exact = ex, correct = ex), FALSE)[-2L],
         function (x) as_r(quiet(stats::wilcox.test(x[[1L]], mu = x[[2L]][[1L]], alternative = alt, exact = ex, correct = ex)), FALSE)[-2L],
         if (getRversion() < '4.6.0') 1e-12 else Inf)
  }
  same_sums(paste('pearson', alt), Y, function (x) ours(core_cor_test(x[[1L]][-1L], x[[2L]], 'pearson', alt, 0.8)),
       function (x) as_r(quiet(stats::cor.test(x[[1L]][-1L], x[[2L]], alternative = alt, conf.level = 0.8))), 1e-11)
  same(paste('kendall', alt), Y, function (x) ours(core_cor_test(x[[1L]][-1L], x[[2L]], 'kendall', alt), FALSE)[-2L],
       function (x) as_r(quiet(stats::cor.test(x[[1L]][-1L], x[[2L]], alternative = alt, method = 'kendall')), FALSE)[-2L], 1e-12)
  same(paste('spearman', alt), Y, function (x) ours(core_cor_test(x[[1L]][-1L], x[[2L]], 'spearman', alt, exact = FALSE), FALSE)[-2L],
       function (x) as_r(quiet(stats::cor.test(x[[1L]][-1L], x[[2L]], alternative = alt, method = 'spearman', exact = FALSE)), FALSE)[-2L], 1e-11)
  same(paste('spearman exact', alt), lapply(c(4:9, 9, 9), function (n) list(stats::rnorm(n), stats::rnorm(n))),
       function (x) ours(core_cor_test(x[[1L]], x[[2L]], 'spearman', alt), FALSE)[-2L],
       function (x) as_r(stats::cor.test(x[[1L]], x[[2L]], alternative = alt, method = 'spearman'), FALSE)[-2L], 1e-12)
  same(paste('fisher', alt), list(c(3, 1, 1, 3), c(10, 2, 3, 15), c(0, 5, 5, 0), c(0, 0, 3, 4), c(1, 0, 0, 1), c(12, 5, 30, 200), c(7, 7, 7, 7)),
       function (x) core_fisher(x, alt), function (x) stats::fisher.test(matrix(x, 2L), alternative = alt)$p.value, 1e-11)
}
G <- lapply(Y, function (x) list(unlist(x), rep_len(c(0L, 1L, 2L, 1L), sum(lengths(x)))))
same('kruskal', G, function (x) ours(core_kruskal(x[[1L]], x[[2L]]), FALSE),
     function (x) as.double(as_r(stats::kruskal.test(x[[1L]], factor(x[[2L]])), FALSE)), 1e-12)

# Given ties and zeros: the exact distribution, as R from 4.6 has it. By
# listing every choice.
x <- c(1, 2, 2, 5); y <- c(2, 3, 3, 5, 7)
r <- rank(c(x, y)); w <- apply(utils::combn(9L, 4L), 2L, function (i) sum(r[i])); o <- sum(r[1:4])
expect_equal(core_wilcox(x, y, exact = 2)$p_value, min(1, 2 * min(mean(w <= o), mean(w >= o))), tolerance = 1e-14)
expect_equal(core_wilcox(x, y, 'less', exact = 2)$p_value, mean(w <= o), tolerance = 1e-14)
expect_equal(core_wilcox(y, x, 'less', exact = 2)$p_value, mean(w >= o), tolerance = 1e-14)
d <- c(0, 0, 1, -1, 2, 3, 3); r <- rank(abs(d)); r[d == 0] <- 0
v <- as.matrix(expand.grid(rep(list(0:1), 7L))) %*% r; o <- sum(r[d > 0])
expect_equal(core_wilcox(d, exact = 2)$p_value, min(1, 2 * min(mean(v <= o), mean(v >= o))), tolerance = 1e-14)
expect_equal(core_wilcox(d, alt = 'greater', exact = 2)$p_value, mean(v >= o), tolerance = 1e-14)
expect_identical(core_wilcox(c(0, 0), exact = 2)$p_value, 1)
expect_true(core_wilcox(d, exact = 2)$exact)
expect_false(core_wilcox(d, exact = 1)$exact)

# Where R stops.
expect_identical(core_t(1)$status, 1L)
expect_identical(core_t(c(5, 5, 5))$status, 2L)
expect_identical(core_t(c(5, 5), c(6, 6))$status, 2L)
expect_identical(core_t(c(5, 6), 6)$status, 1L)
expect_identical(core_t(5, 6, var.equal = TRUE)$status, 1L)
expect_equal(core_t(c(5, 6), 7, var.equal = TRUE)$p_value, stats::t.test(c(5, 6), 7, var.equal = TRUE)$p.value, tolerance = 1e-13)
expect_identical(core_wilcox(c(0, 0))$status, 1L)
expect_identical(core_wilcox(NA_real_, 1)$status, 1L)
expect_identical(core_wilcox(NA_real_)$status, 1L)
expect_identical(core_kruskal(c(1, 2), c(0L, 0L))$status, 1L)
expect_identical(core_cor_test(1:2 + 0, 2:3 + 0, 'pearson')$status, 1L)
expect_identical(core_cor_test(c(1, 1, 1, 1), 1:4 + 0, 'kendall')$p_value, NaN)
expect_identical(core_cor_test(c(1, 1, 1, 1), 1:4 + 0, 'spearman')$p_value, NaN)
expect_true(is.na(core_fisher(c(-1, 2, 3, 4))))


# As mieco's functions call them.
expect_identical(core_mean(c(1L, 2L, 4L)), 7 / 3)
same_sums('core_sd', X, core_sd, stats::sd)
expect_identical(core_median(c(TRUE, FALSE, TRUE)), 1)
expect_identical(core_quantile(1:4, c(0.1, 0.5)), stats::quantile(1:4, c(0.1, 0.5), names = FALSE))
expect_identical(core_col_means(matrix(1:6, 3L)), c(2, 5))
expect_identical(core_col_sds(matrix(1:6, 3L)),   c(1, 1))
