# Expected values for mieco's Wilcoxon tests, from the versions of R whose
# definition is mieco's and whose arithmetic is right (plans/core_wilcoxon.md):
#
#   Rscript data-raw/expected/core_wilcoxon.r /opt/R/4.5.3/bin/Rscript /opt/R/devel/bin/Rscript
#
# writes tests/full/expected/core_wilcoxon.rds, read by both tiers'
# test-core_stats.r. No one version will do:
#   R 4.5.3   where no values tie, and for the normal approximation given ties
#             (but not zeros, which it drops). R 4.6.0 to 4.6.2 lose the small
#             p-values of that approximation where W or V is above its mean.
#   R-devel   (r91149, 2026-12-23) for exact p-values given ties and zeros, and
#             the normal approximation with zeros ranked; with digits.rank =
#             digits.zap = Inf, as mieco's ties are not R-devel's 7 digits.
# Where both should be right they are compared here, to 1e-12.
# R's source was not read; it is only run.

rscripts <- commandArgs(TRUE)
stopifnot(length(rscripts) == 2L)

set.seed(20261225)
count <- function (n, m) as.double(stats::rpois(n, m))
S <- list()
add <- function (from, x, y = NULL, paired = FALSE, mu = 0, exact = NULL, correct = TRUE)
  S[[length(S) + 1L]] <<- list(from = from, x = x, y = y, paired = paired, mu = mu, exact = exact, correct = correct)

# No ties, no zeros: exact, on both sides of the 50th value, and normal.
for (k in list(c(1, 1), c(3, 4), c(6, 5), c(12, 9), c(25, 40), c(49, 49), c(49, 50), c(1, 60), c(60, 60), c(30, 200)))
  for (shift in c(0, 1)) {
    x <- stats::rnorm(k[[1L]], shift); y <- stats::rnorm(k[[2L]])
    add('4.5', x, y)
    if (shift) add('4.5', x, y, exact = FALSE, correct = FALSE) else add('4.5', x, y, mu = 0.3)
  }
for (k in c(1, 2, 6, 20, 49, 50, 80, 200)) for (shift in c(0, 0.6)) {
  x <- stats::rnorm(k, shift)
  add('4.5', x)
  add('4.5', x, stats::rnorm(k), paired = TRUE, mu = shift)
  if (shift) add('4.5', x, exact = FALSE, correct = FALSE)
}
# Ties, normal.
for (k in list(c(55, 58), c(49, 50), c(120, 60))) add('4.5', count(k[[1L]], 4), count(k[[2L]], 3))
for (k in c(50, 90)) add('4.5', count(k, 9) + 1, count(k, 9) / 2 + 0.25, paired = TRUE)
# The tails that R 4.6 loses.
for (shift in c(1.5, 2.5, 4)) {
  x <- stats::rnorm(60, shift); y <- stats::rnorm(60)
  add('4.5', x, y); add('4.5', y, x); add('4.5', x); add('4.5', -x)
}
# Ties, and zeros, exact; zeros, normal.
for (k in list(c(4, 5), c(9, 6), c(20, 20), c(49, 30), c(49, 49))) for (m in c(1, 3))
  add('devel', count(k[[1L]], m), count(k[[2L]], m + 1))
for (k in c(5, 12, 30, 49, 50, 75, 160)) for (m in c(0.5, 2)) {
  add('devel', count(k, m), count(k, m + 0.5), paired = TRUE)
  add('devel', count(k, m) - 1)
}

runner <- tempfile(fileext = '.r')
writeLines(con = runner, c(
  "a <- commandArgs(TRUE); S <- readRDS(a[[1]])",
  "digits <- if (a[[3]] == 'devel') list(digits.rank = Inf, digits.zap = Inf)",
  "R <- lapply(S, function (s) vapply(c('two.sided', 'less', 'greater'), FUN.VALUE = c(0, 0), function (alt) {",
  "  h <- suppressWarnings(do.call(stats::wilcox.test, c(list(x = s$x, y = s$y, alternative = alt, mu = s$mu,",
  "    paired = s$paired, exact = s$exact, correct = s$correct), digits)))",
  "  c(h$statistic, h$p.value) }))",
  "saveRDS(list(version = R.version.string, results = R), a[[2]], version = 2)" ))
samples <- tempfile(); saveRDS(S, samples, version = 2)
R <- lapply(1:2, function (i) {
  out <- tempfile()
  stopifnot(system2(rscripts[[i]], shQuote(c(runner, samples, out, c('4.5', 'devel')[[i]]))) == 0L)
  readRDS(out)
})
for (i in seq_along(S)) {
  old <- S[[i]]$from == '4.5'
  a   <- R[[if (old) 1L else 2L]]$results[[i]]
  if (old) {
    b <- R[[2L]]$results[[i]]
    stopifnot(a[1L, ] == b[1L, ], abs(a[2L, ] - b[2L, ]) <= 1e-12 * a[2L, ])
  }
  S[[i]]$statistic <- a[[1L, 1L]]
  S[[i]]$p         <- a[2L, ]
}
print(c(R[[1L]]$version, R[[2L]]$version))
print(table(vapply(S, `[[`, '', 'from')))
saveRDS(list(versions = c(R[[1L]]$version, R[[2L]]$version), tests = S),
        file.path('tests', 'full', 'expected', 'core_wilcoxon.rds'), version = 2, compress = 'xz')
