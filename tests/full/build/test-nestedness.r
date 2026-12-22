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


# Plain-R NODF / WNODF by a double loop over pairs (as the validation
# tier's), for the long lines' counting path (24 entries or more), with
# ties, every order and weighting.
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

set.seed(5)
xl <- matrix(rpois(30 * 40, 2) * (runif(30 * 40) < 0.6), 30, 40)
xl[xl > 0] <- sample(1:3, sum(xl > 0), TRUE)
for (o in c(TRUE, FALSE)) {
  expect_true(rel(vec(weighted_nodf(xl, order = o)), ref_nodf(xl, TRUE, o)) < 1e-12, info = o)
  expect_true(rel(vec(weighted_nodf(xl, order = o, wbinary = TRUE)), ref_nodf(xl, TRUE, o, TRUE)) < 1e-12, info = o)
  expect_true(rel(vec(nodf(xl, order = o)), ref_nodf(xl, order = o)) < 1e-12, info = o)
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

# order = TRUE doesn't depend on the table's order; margin = 2 reads it
# transposed; sparse and slam tables give the same; logical tables work.
x <- E$tables$dune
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
one <- matrix(c(1, 0, 2, 3), 1)
expect_equal(vec(nodf(one)), c(nodf = 0, nodf_samples = NA, nodf_features = 0))
expect_equal(nodf(t(one))[['nodf_features']], NA_real_)
expect_equal(nodf(matrix(c(3, 0, 0, 1), 2))[['nodf']], 0)
expect_equal(vec(nodf(matrix(5, 1, 1))), c(nodf = NA_real_, nodf_samples = NA_real_, nodf_features = NA_real_))
expect_equal(vec(nodf(matrix(0, 3, 4))), c(nodf = 0, nodf_samples = 0, nodf_features = 0))
expect_equal(nodf(rbind(c(1, 1, 1), c(1, 1, 0), c(1, 0, 0)))[['nodf']], 100)
expect_error(nodf(matrix(c(1, NA, 2, 3), 2)), 'NA')
expect_error(nodf(matrix(c(1, -1, 2, 3), 2)), 'negative')
expect_error(nodf(matrix(letters[1:4], 2)), 'numeric')
expect_error(nodf(x, order = NA), '`order` must be TRUE or FALSE')
expect_error(weighted_nodf(x, wbinary = 'yes'), '`wbinary` must be TRUE or FALSE')


#--------------------------------------------------
# Null models: what each keeps.
#--------------------------------------------------
sp <- E$tables$sipoo

# quasiswap's greedy steps (forced from the start by the internal `stall`):
# still both margins, 0/1; none needed on sipoo.
tb <- ntab(sp, 'quasiswap', n_draws = 20, stall = 1)
expect_true(attr(tb, 'greedy') > 0)
expect_identical(attr(ntab(sp, 'quasiswap', n_draws = 20), 'greedy'), 0L)
expect_identical(nodf_test(sp, null_model = 'quasiswap', n_draws = 20)$n_greedy, 0L)
expect_null(nodf_test(sp, n_draws = 2)$n_greedy)

# WNODF's values: dealt freely, within rows or within columns.
du <- E$tables$dune

# r1 and r2: each feature's mean frequency, against vegan's over 4,000
# tables (and the expectation for r0: richness spread evenly).
for (m in c('r1', 'r2')) {
  fr <- vapply(ntab(sp, m, n_draws = 4000, seed = 9), colSums, numeric(ncol(sp)))
  ref <- E[[paste0(m, '_freq')]]
  se  <- sqrt(ref['sd', ]^2 / 4000 + apply(fr, 1, stats::var) / 4000)
  z   <- (rowMeans(fr) - ref['mean', ]) / pmax(se, 1e-9)
  expect_true(max(abs(z)) < 4.5, info = m)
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
expect_identical(core(sp, null_tables = E$hook$r0$tables)$null_model, 'supplied')
expect_null(core(sp, null_model = 'curveball', null_tables = E$hook$r0$tables)$n_swaps)
expect_error(core(sp, null_tables = list(matrix(0, 2, 2))), 'Each null table must be a numeric 18 x 50 matrix')


#--------------------------------------------------
# With mieco's own draws: null means within 4.5
# Monte Carlo SE of vegan's (999 tables each).
#--------------------------------------------------
dz <- function (res, d, info) {
  got <- list(res, res$nodf_samples, res$nodf_features)
  for (k in 1:3) {
    j  <- c(3L, 2L, 1L)[[k]]   # vegan's order: N.columns, N.rows, NODF
    se <- sqrt(d['sd', j]^2 / 999 + got[[k]]$null_sd^2 / 999)
    if (se > 1e-9) expect_true(abs(got[[k]]$null_mean - d['mean', j]) < 4.5 * se, info = paste(info, j))
    expect_true(abs(got[[k]]$null_sd / d['sd', j] - 1) < 0.2, info = paste(info, j))
  }
}
for (m in c('r00_samp', 'r0_samp', 'c0_samp', 'swsh_samp'))
  dz(nodf_test(du, weighted = TRUE, null_model = m, n_draws = 999, seed = 1), E$dist[[m]], m)


#--------------------------------------------------
# Determinism: any cpus, the seed.
#--------------------------------------------------

expect_identical(nodf_test(du, n_draws = 30, seed = 7), nodf_test(du, n_draws = 30, seed = 7))
expect_identical(
  core(du, null_tables = ntab(du, 'r0', n_draws = 25, seed = 5, weighted = TRUE), weighted = TRUE)[c('statistic', 'null_mean', 'null_sd', 'z')],
  nodf_test(du, null_model = 'r0', n_draws = 25, seed = 5, weighted = TRUE)[c('statistic', 'null_mean', 'null_sd', 'z')] )


#--------------------------------------------------
# The test's result.
#--------------------------------------------------
res <- nodf_test(sp, n_draws = 99)
expect_true(is_mieco(res, 'test') && is_mieco(res, 'nodf_test'))
expect_identical(A(res, '.mieco')$kind, c('nodf_test', 'test'))
expect_identical(A(res, '.mieco')$plots, 'null')
expect_identical(A(res, '.mieco')$fn, 'nodf_test')
expect_identical(names(attributes(res))[length(attributes(res))], '.mieco')
expect_identical(names(res$statistic), 'nodf')
expect_equal(res$statistic[[1]], nodf(sp)[[1]])
expect_equal(res$nodf_samples$statistic, nodf(sp)[[2]])
expect_identical(res$n_perm, 99L)
expect_identical(res$null_model, 'curveball')
expect_identical(res$n_swaps, 1000L)   # 20 n = 360, at least 1000
expect_identical(nodf_test(sp, null_model = 'swap', n_draws = 2)$n_swaps, as.integer(10 * sum(sp)))
expect_identical(nodf_test(sp, null_model = 'tswap', n_draws = 2)$n_swaps, as.integer(1000 * sum(sp)))
expect_null(nodf_test(sp, null_model = 'r0', n_draws = 2)$n_swaps)
expect_identical(nodf_test(sp, n_draws = 2, n_swaps = 7)$n_swaps, 7L)
expect_identical(res$alternative, 'greater')
expect_false(res$weighted)
expect_equal(res$fill, A(nodf(sp), 'fill'))
expect_equal(length(A(res, 'nodf_perm')), 99L)
expect_identical(dim(A(res, 'parts_perm')), c(99L, 2L))
expect_identical(A(res, '.mieco')$title, 'Nestedness (NODF)')
expect_identical(A(nodf_test(du, weighted = TRUE, n_draws = 9), '.mieco')$title, 'Weighted Nestedness (WNODF)')
expect_true(res$p_value > 0 && res$p_value <= 1)
expect_equal(nodf_test(sp, null_model = 'r0', n_draws = 99)$p_value, 0.01)
expect_stdout(print(res), 'Samples: ')
expect_stdout(print(res), 'Null model: curveball \\(1000 steps per table\\)')
expect_stdout(print(nodf_test(sp, order = FALSE, null_model = 'c0', n_draws = 9)), 'in the order given')
expect_identical(as.data.frame(res)$test, 'nodf_test')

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
expect_silent(nodf_test(nest, null_model = 'r0', n_draws = 5))
r11 <- qw(nodf_test(matrix(1, 1, 1), n_draws = 5))
expect_true(is.na(r11$p_value))
expect_stdout(print(r11), 'Samples: NA \\(null NA')
r1 <- nodf_test(matrix(c(1, 0, 1, 1, 1, 0), 1), null_model = 'r00', n_draws = 5)
expect_true(is.na(r1$nodf_samples$statistic) && is.na(r1$nodf_samples$p_value))
expect_true(is.na(nodf_test(sp, n_draws = 1)$z))

# Argument checks.
expect_error(nodf_test(sp, null_model = 'nope'), '`null_model` must be one of "r00", .*"trial_swap", not .nope.')
expect_error(nodf_test(sp, alternative = 'up'), '`alternative` must be one of')
expect_error(nodf_test(sp, n_draws = 0), '`n_draws`')
expect_error(nodf_test(sp, n_draws = 1.5), '`n_draws`')
expect_error(nodf_test(sp, n_swaps = -1), '`n_swaps`')
expect_error(nodf_test(sp, weighted = NA), '`weighted`')
expect_error(nodf_test(sp, seed = 'a'), 'seed')
expect_error(nodf_test(sp, cpus = 0), 'cpus')
expect_identical(nodf_test(sp, null_model = 'Independent.Swap', n_draws = 3)$null_model, 'independent_swap')
expect_identical(nodf_test(sp, null_model = 'swsh_samp', n_draws = 3)$null_model, 'quasiswap')
