# (Build tier. The validation tier's tests/full/validation/test-nestedness.r has the rest.)

# nodf(), weighted_nodf() and nodf_test(): NODF and WNODF, and their null
# models.
#
# References (data-raw/expected/nestedness.r and nestedness.py, folded into
# expected/nestedness.rds):
#   * vegan's nestednodf() on seven tables, both orders, NODF and WNODF
#     (with and without wbinary);
#   * FALCON's NODF() and WNODF() (the table's order), and
#     nestedness_calculator's NODF / 100 (order-free);
#   * oecosimu()'s null tables for every named null model, with its z,
#     means and p for each alternative, given to mieco through the
#     internal hook; and its null means and sds over 999 tables.

E <- readRDS(file.path('..', 'expected', 'nestedness.rds'))

rel  <- function (a, b) {
  a <- unname(a); b <- unname(b)
  if (!identical(is.na(a), is.na(b))) return (Inf)
  if (all(is.na(a))) return (0)
  max(abs(a - b) / pmax(abs(b), 1), na.rm = TRUE)
}
A    <- function (x, nm) attr(x, nm, exact = TRUE)
core <- mieco:::nodf_test_core
ntab <- mieco:::nodf_null_tables
qw   <- function (expr) suppressWarnings(expr)
vec  <- function (x) { v <- unclass(x); attributes(v) <- NULL; stats::setNames(v, names(x)) }
BIN  <- c('r00', 'r0', 'r1', 'r2', 'c0', 'curveball', 'quasiswap', 'independent_swap', 'trial_swap')

# Plain-R NODF / WNODF by a double loop over pairs, in the table's order
# (order = TRUE: sorted by fill first).
ref_nodf <- function (x, weighted = FALSE, order = TRUE, wbinary = FALSE) {
  one <- function (m) {
    f <- rowSums(m > 0)
    if (order) { o <- order(-f); m <- m[o, , drop = FALSE]; f <- f[o] }
    n <- nrow(m); s <- 0
    if (n > 1) for (a in 1:(n - 1)) for (b in (a + 1):n) if (f[a] > f[b] && f[b] > 0) {
      k <- if (!weighted) sum(m[a, ] > 0 & m[b, ] > 0)
           else if (wbinary) sum(m[b, ] > 0 & m[a, ] >= m[b, ])
           else sum(m[b, ] > 0 & m[a, ] > m[b, ])
      s <- s + 100 * k / f[b]
    }
    c(s, n * (n - 1) / 2)
  }
  r <- one(x); cc <- one(t(x))
  c(nodf = (r[1] + cc[1]) / (r[2] + cc[2]), nodf_samples = r[1] / r[2],
    nodf_features = cc[1] / cc[2])
}


#--------------------------------------------------
# vegan, FALCON, nestedness_calculator.
#--------------------------------------------------

for (nm in rownames(E$falcon)[is.finite(E$falcon[, 1])]) {
  x <- E$tables[[nm]]
  expect_true(rel(nodf(x, order = FALSE)[[1]], E$falcon[nm, 'nodf']) < 1e-12, info = nm)
  expect_true(rel(weighted_nodf(x, order = FALSE)[[1]], E$falcon[nm, 'wnodf']) < 1e-12, info = nm)
}
for (nm in names(E$nestedness_calculator))
  expect_true(abs(nodf(E$tables[[nm]])[[1]] / 100 - E$nestedness_calculator[[nm]]) < 1e-14, info = nm)

expect_equal(nodf(E$tables$nested)[[1]], 100)
expect_equal(vec(nodf(E$tables$equal)), c(nodf = 0, nodf_samples = 0, nodf_features = 0))


#--------------------------------------------------
# A plain-R double loop, on tables whose lines take
# every counting path (short and long lines, ties).
#--------------------------------------------------
set.seed(5)
for (it in 1:12) {
  n <- sample(c(3, 30, 45), 1); D <- sample(c(4, 40, 70), 1)
  x <- matrix(rpois(n * D, 2) * (runif(n * D) < runif(1, 0.2, 0.9)), n, D)
  if (it %% 2) x[x > 0] <- sample(1:3, sum(x > 0), TRUE)
  for (o in c(TRUE, FALSE)) {
    expect_true(rel(vec(nodf(x, order = o)), ref_nodf(x, order = o)) < 1e-12)
    expect_true(rel(vec(weighted_nodf(x, order = o)), ref_nodf(x, TRUE, o)) < 1e-12)
    expect_true(rel(vec(weighted_nodf(x, order = o, wbinary = TRUE)), ref_nodf(x, TRUE, o, TRUE)) < 1e-12)
  }
}

# order = TRUE doesn't depend on the table's order; margin = 2 reads it
# transposed; sparse and slam tables give the same; logical tables work.
x <- E$tables$dune
p <- x[sample(nrow(x)), sample(ncol(x))]
expect_identical(vec(nodf(t(x), margin = 2L)), vec(nodf(x)))
expect_identical(no_mieco(nodf(t(x), margin = 2L)), no_mieco(nodf(x)))
if (requireNamespace('slam', quietly = TRUE)) {
  expect_identical(weighted_nodf(slam::as.simple_triplet_matrix(x), order = FALSE),
                   weighted_nodf(x, order = FALSE))
  expect_identical(nodf_test(slam::as.simple_triplet_matrix(x), weighted = TRUE, n_draws = 20),
                   nodf_test(x, weighted = TRUE, n_draws = 20))
}
expect_identical(vec(nodf(x > 0)), vec(nodf(x)))


#--------------------------------------------------
# The result.
#--------------------------------------------------
r <- nodf(x)
expect_true(is_mieco(r, 'nodf'))
expect_identical(class(r), 'mieco')
expect_identical(A(r, '.mieco')$plots, 'heatmap')
expect_identical(A(r, '.mieco')$fn, 'nodf')
expect_identical(A(weighted_nodf(x, wbinary = TRUE), '.mieco')$history[[1]]$args, list(wbinary = TRUE))
expect_identical(names(r), c('nodf', 'nodf_samples', 'nodf_features'))
expect_identical(A(r, 'method'), 'nodf')
expect_true(A(r, 'order'))
expect_null(A(r, 'wbinary'))
expect_identical(A(weighted_nodf(x), 'method'), 'weighted_nodf')
expect_false(A(weighted_nodf(x), 'wbinary'))
expect_true(A(weighted_nodf(x, wbinary = TRUE), 'wbinary'))
expect_false(A(nodf(x, order = FALSE), 'order'))

# The plotted order: by decreasing fill (then total for WNODF), ties in the
# table's order; the cells by their positions in it.
f <- rowSums(x > 0)
expect_identical(A(r, 'samples'), rownames(x)[order(-f)])
expect_identical(A(r, 'features'), colnames(x)[order(-colSums(x > 0))])
w <- weighted_nodf(x)
expect_identical(A(w, 'samples'), rownames(x)[order(-f, -rowSums(x))])
cl <- A(w, 'cells')
expect_identical(colnames(cl), c('sample', 'feature', 'value'))
expect_equal(nrow(cl), sum(x > 0))
rebuilt <- matrix(0, nrow(x), ncol(x), dimnames = list(A(w, 'samples'), A(w, 'features')))
rebuilt[cl[, 1:2]] <- cl[, 3]
expect_identical(rebuilt[rownames(x), colnames(x)], x)
expect_true(all(A(r, 'cells')[, 'value'] == 1))
expect_identical(A(nodf(x, order = FALSE), 'samples'), rownames(x))
expect_identical(A(nodf(unname(x)), 'features'), as.character(order(-colSums(x > 0))))

expect_stdout(print(r), 'Nestedness \\(NODF\\)')
expect_stdout(print(w), 'Weighted Nestedness \\(WNODF\\)')
expect_stdout(print(nodf(x, order = FALSE)), 'in the order given')
expect_stdout(print(new_mieco(c(nodf = 1, nodf_samples = 2, nodf_features = 3), 'nodf')), 'Nestedness')
expect_false(any(grepl('mieco', capture.output(print(r)))))

grDevices::pdf(NULL)
expect_identical(plot(r), r)
expect_identical(plot(w, main = 'Mine', col = 'red'), w)
big <- matrix(rpois(150 * 100, 0.5), 150, 100)
expect_silent(plot(nodf(big)))
expect_error(plot(new_mieco(c(nodf = 1), 'nodf')), 'no table to plot')
expect_identical(plot_heatmap(r), r)
expect_error(plot_null(r), 'cannot draw')
r2 <- r
attr(r2, 'method') <- NULL
expect_identical(plot(r2), r2)
grDevices::dev.off()


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------

expect_error(nodf(matrix(letters[1:4], 2)), 'numeric')
expect_error(weighted_nodf(x, wbinary = 'yes'), '`wbinary` must be TRUE or FALSE')


#--------------------------------------------------
# Null models: what each keeps.
#--------------------------------------------------
sp <- E$tables$sipoo

# WNODF's values: dealt freely, within rows or within columns.
du <- E$tables$dune
srt <- function (v) unname(sort(v[v > 0]))
for (m in BIN) {
  for (t in ntab(du, m, n_draws = 3, weighted = TRUE, seed = 2)) {
    expect_equal(srt(t), srt(du), info = m)
    if (m %in% c('r0', 'r1', 'r2'))
      for (i in seq_len(nrow(du))) expect_equal(srt(t[i, ]), srt(du[i, ]), info = m)
    if (m == 'c0')
      for (j in seq_len(ncol(du))) expect_equal(srt(t[, j]), srt(du[, j]), info = m)
  }
}

# curveball and the trial swap draw every table with the margins equally
# often (the independent swap doesn't: Miklos & Podani 2004); quasiswap with
# its own law (each table's chance of being where the quasiswaps stop,
# computed exactly from the r2dtable start in the fixture script).
tiny <- matrix(c(1, 1, 0, 1, 0, 1, 0, 1, 0), 3)   # 5 tables have its margins
key  <- function (tb) table(vapply(tb, paste, '', collapse = ''))
for (m in c('curveball', 'trial_swap')) {
  k <- key(ntab(tiny, m, n_draws = 5000, n_swaps = if (m == 'trial_swap') 50 else 10))
  expect_equal(length(k), 5L, info = m)
  expect_true(stats::chisq.test(as.vector(k))$p.value > 1e-4, info = m)
}


#--------------------------------------------------
# Given vegan's null tables: oecosimu()'s z, means
# and p.
#--------------------------------------------------

check_hook <- function (h, x, info, ...) {
  for (alt in c('greater', 'less', 'two.sided')) {
    res <- core(x, null_tables = h$tables, alternative = alt, ...)
    got <- list(res, res$nodf_samples, res$nodf_features)
    for (k in 1:3) {
      j  <- c(3L, 2L, 1L)[[k]]   # vegan's order: N.columns, N.rows, NODF
      g  <- got[[k]]
      expect_true(rel(g$statistic[[1]], h$statistic[[j]]) < 1e-12, info = info)
      expect_true(rel(g$null_mean, h$means[[j]]) < 1e-12, info = info)
      expect_true(rel(g$z, h$z[[j]]) < 1e-12, info = info)
      expect_equal(g$p_value, h$pval[[alt]][[j]], tolerance = 1e-14, info = paste(info, alt, j))
    }
    expect_equal(A(res, 'nodf_perm'), unname(h$simulated[3, ]), tolerance = 1e-12)
    expect_equal(unname(A(res, 'parts_perm')), unname(t(h$simulated[2:1, ])), tolerance = 1e-12)
  }
}
check_hook(E$hook$given, sp, 'given', order = FALSE, null_model = 'r0')
expect_error(core(sp, null_tables = list(matrix(0, 2, 2))), 'Each null table must be a numeric 18 x 50 matrix')


#--------------------------------------------------
# The test's result.
#--------------------------------------------------
res <- nodf_test(sp, n_draws = 99)
expect_identical(A(res, '.mieco')$plots, 'null')
expect_identical(nodf_test(sp, n_draws = 2, n_swaps = 7)$n_swaps, 7L)
expect_identical(A(res, '.mieco')$title, 'Nestedness (NODF)')
expect_identical(A(nodf_test(du, weighted = TRUE, n_draws = 9), '.mieco')$title, 'Weighted Nestedness (WNODF)')
expect_stdout(print(nodf_test(sp, order = FALSE, null_model = 'c0', n_draws = 9)), 'in the order given')

grDevices::pdf(NULL)
expect_identical(plot(res), res)
expect_identical(plot(nodf_test(du, weighted = TRUE, n_draws = 9), xlab = 'x', breaks = 5), plot(nodf_test(du, weighted = TRUE, n_draws = 9)))
expect_error(plot(res, type = 'groups'))
expect_identical(plot_null(res), res)
expect_error(plot_heatmap(res), 'cannot draw')
grDevices::dev.off()

# A table with only one table of its margins: a warning, and the observed
# table every time.
nest <- rbind(c(1, 1, 1, 1), c(1, 1, 1, 0), c(1, 1, 0, 0))
for (m in c('curveball', 'quasiswap', 'independent_swap', 'trial_swap')) {
  expect_warning(r <- nodf_test(nest, null_model = m, n_draws = 5), 'No other table', info = m)
  expect_true(all(A(r, 'nodf_perm') == r$statistic), info = m)
  expect_true(is.na(r$z), info = m)
  expect_equal(r$p_value, 1, info = m)
}
r11 <- qw(nodf_test(matrix(1, 1, 1), n_draws = 5))
expect_stdout(print(r11), 'Samples: NA \\(null NA')
expect_error(nodf_test(sp, n_draws = 0), '`n_draws`')
expect_error(nodf_test(sp, n_swaps = -1), '`n_swaps`')
expect_error(nodf_test(sp, weighted = NA), '`weighted`')
