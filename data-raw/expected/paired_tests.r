# Writes tests/full/expected/paired_tests.rds: base R's paired tests,
# wilcox.test(a, b, paired = TRUE, conf.int = TRUE) and t.test(a, b,
# paired = TRUE), for the samples that test-paired_tests.r compares
# alpha_wilcoxon(), alpha_ttest(), da_wilcoxon() and da_ttest() with
# `subjects` against, as R 4.6.2 gives them, with the samples themselves.
#
# Why stored rather than called by the test: R 4.6.0 changed wilcox.test()
# (exact p-values given ties and zeros, from the ranks with the zeros;
# (-Inf, Inf) when no interval reaches the level), and R < 4.6 has
# neither; mieco gives R 4.6.2's results on every R. The samples are
# stored too, as for alpha_wilcox.rds (rnorm() can differ in the last bit
# between platforms).
#
# Run from the package root with R >= 4.6.2 on x86-64:
#
#     Rscript data-raw/expected/paired_tests.r
#
# Contents: x (a 40 x 3 table of metrics: 13 subjects in groups a, b and
# c, and a 14th subject in a only), g (the groups), subj (the subjects),
# and `tests`, a list of list(a, b, conf.level, exact, wt, tt): wt is
# wilcox.test()'s "htest" object for unname(a) against unname(b), paired,
# and tt t.test()'s (NULL where t.test() stops).

stopifnot(getRversion() >= '4.6.2')

set.seed(98)
S    <- 13L
subj <- c(sprintf('P%02d', c(1:S, 14L)), sprintf('P%02d', S:1), sprintf('P%02d', 1:S))
g    <- rep(c('a', 'b', 'c'), c(S + 1L, S, S))
n    <- length(g)
base <- rnorm(S + 1L, 3, 0.5)
eff  <- c(a = 0, b = 0.4, c = -0.2)
si   <- as.integer(substring(subj, 2))
x <- cbind(
  shannon  = base[si] + eff[g] + rnorm(n, 0, 0.3),
  observed = rpois(S + 1L, 30)[si] + round(rnorm(n, 0, 2)) + 3L * (g == 'b'),
  pielou   = runif(n) )
x[c(3, 20), 'pielou'] <- NA
rownames(x) <- sprintf('S%02d', seq_len(n))


tests <- list()
pt <- function (a, b, conf.level = 0.95, exact = NULL) {
  a <- unname(a); b <- unname(b)
  wt <- suppressWarnings(wilcox.test(
    a, b, paired = TRUE, conf.int = TRUE, conf.level = conf.level, exact = exact ))
  tt <- tryCatch(t.test(a, b, paired = TRUE, conf.level = conf.level), error = function (e) NULL)
  tests[[length(tests) + 1L]] <<- list(
    a = a, b = b, conf.level = conf.level, exact = exact, wt = wt, tt = tt )
}

# Every pair of groups, every metric, the subjects in their sorted order
# (complete pairs only, as alpha_wilcoxon() with `subjects` pairs them).
pairs <- list(c('a', 'b'), c('a', 'c'), c('b', 'c'))
for (k in colnames(x)) for (p in pairs) {
  s1 <- subj[g == p[[1]]]; s2 <- subj[g == p[[2]]]
  s  <- sort(intersect(s1, s2))
  a  <- x[g == p[[1]], k][match(s, s1)]
  b  <- x[g == p[[2]], k][match(s, s2)]
  ok <- !is.na(a) & !is.na(b)
  pt(a[ok], b[ok])
}

# Exact without ties: 6 pairs at three levels; 3 pairs, where no interval
# reaches 0.95; 1 and 2 pairs.
set.seed(3)
v <- rnorm(12)
for (cl in c(0.8, 0.95, 0.99)) pt(v[1:6], v[7:12], conf.level = cl)
pt(v[1:3], v[7:9])
pt(v[1], v[7])
pt(v[1:2], v[7:8])

# Ties, zeros, and both; all differences zero; ties of opposite sign.
pt(c(5, 7, 8, 8, 9, 12, 4), c(3, 5, 6, 6, 9, 13, 4))
pt(c(5, 7, 8, 9, 12, 4, 6), c(5, 5, 8, 6, 10, 4, 7))
pt(c(1, 2, 3, 4), c(1, 2, 3, 4))
pt(c(3, 1, 5, 2, 6), c(1, 3, 2, 5, 4))
pt(c(2.5, 4, 1, 7, 3, 3), c(1, 4, 2, 5, 3, 1))

# The normal approximation: 60 pairs; 55 pairs with ties and zeros.
set.seed(5)
big <- rnorm(120)
for (cl in c(0.9, 0.95)) pt(big[1:60], big[61:120] - 0.2, conf.level = cl)
set.seed(6)
tb <- c(sample(1:12, 55, TRUE), sample(2:13, 55, TRUE))
pt(tb[1:55], tb[56:110])


ref <- list(
  r_version = R.version.string, x = x, g = g, subj = subj, v = v, big = big,
  tb = tb, tests = tests )
saveRDS(ref, file.path('tests', 'full', 'expected', 'paired_tests.rds'), version = 2)
