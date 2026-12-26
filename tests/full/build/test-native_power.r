# alpha_power() and permanova_power() as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test").

expect_true(all(c('alpha_power', 'permanova_power') %in% native_functions()))
agree <- function (args, ..., info = NULL, fn = 'alpha_power') {
  more  <- list(...)
  if (is.null(names(args))) names(args) <- seq_along(args)
  cases <- lapply(args, function (a) c(list(fn), a, more[setdiff(names(more), names(a))]))
  expect_identical(native_differ(cases), character(0), info = info)
}

n    <- 24L
X    <- cbind(shannon = ((1:n * 7919L) %% 101L) / 17, observed = (1:n * 31L) %% 9L, mine = sqrt(1:n) - (1:n %% 5))
rownames(X) <- sprintf('S%02d', seq_len(n))
meta <- data.frame(row.names = rownames(X), two = rep(c('skin', 'gut'), n / 2), three = rep(c('b', 'a', 'c'), n / 3), block = rep(c('p', 'q', 'r'), each = n / 3),
                   gap = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA), same = 'all', each = letters[1:n], stringsAsFactors = FALSE)
holed <- replace(X, c(3, 30, 31, 50, 70), c(NA, NaN, Inf, -Inf, NA))
sized <- function (..., names = NULL) matrix(c(...), 2L, dimnames = if (!is.null(names)) list(NULL, names))


# With no pilot ==============================================================

agree(list(
  medium = list(effect_size = 0.5), power = list(effect_size = 0.5, power = 0.8), int = list(effect_size = 1L), named = list(effect_size = c(a = 0.5), power = 0.9), none = list(effect_size = 0),
  none_power = list(effect_size = 0, power = 0.8), tiny = list(effect_size = 1e-6), tiny_power = list(effect_size = 1e-3, power = 0.8), huge = list(effect_size = 50), huge_power = list(effect_size = 50, power = 0.5),
  three = list(effect_size = 0.25, groups = 3), three_power = list(effect_size = 0.25, groups = 3L, power = 0.8), ten = list(effect_size = 0.25, groups = 10, power = 0.99), grid = list(effect_size = 0.25, groups = 3, sizes = c(10, 20, 40, 60)),
  matrix = list(effect_size = 0.5, sizes = sized(5, 10, 6, 7)), columns = list(effect_size = 0.5, sizes = sized(5, 10, 6, 7, names = c('a', 'b'))), more = list(effect_size = 0.5, sizes = sized(5, 10, 6, 7, 1, 2)),
  twice = list(effect_size = 0.5, sizes = sized(5, 10, 6, 7, names = c('a', 'a'))), row = list(effect_size = 0.5, sizes = matrix(5:6, 1L, dimnames = list(NULL, c('a', 'b')))), one = list(effect_size = 0.5, sizes = 5L),
  named_sizes = list(effect_size = 0.5, sizes = c(a = 5, b = 6)), few = list(effect_size = 0.5, sizes = 1), few_f = list(effect_size = 0.5, groups = 5, sizes = c(2, 1)), large = list(effect_size = 0.001, sizes = c(50000, 1e6)),
  unsorted = list(effect_size = 0.5, sizes = c(9, 3, 9)), alpha = list(effect_size = 0.5, alpha = 0.001), level = list(effect_size = 0.5, conf_level = 0.8), lm = list(effect_size = 0.5, test = 'alpha_lm'),
  ttest = list(effect_size = 0.5, test = 'ttest'), three_ttest = list(effect_size = 0.5, groups = 3, test = 'welch'), no_effect = list(), groups = list(effect_size = 0.5, groups = 1), text = list(effect_size = 0.5, groups = 'two'),
  part = list(effect_size = 0.5, groups = 2.5), no_sizes = list(effect_size = 0.5, sizes = numeric(0)), array = list(effect_size = 0.5, sizes = array(4:7, 4L)), data = list(effect_size = 0.5, data = meta),
  resample = list(effect_size = 0.5, analytic = FALSE), kruskal = list(effect_size = 0.5, test = 'kruskal'), yes = list(effect_size = 0.5, test = 'wilcoxon', analytic = TRUE), named_flag = list(effect_size = 0.5, analytic = c(a = TRUE)) ))


# From a pilot ===============================================================

pilots <- list(
  matrix = list(), one = list(x = X[, 1L]), frame = list(x = as.data.frame(X)), holed = list(x = holed), empty = list(x = replace(X, 1:24, NA)), flat = list(x = X * 0 + 1), lone = list(x = replace(X, 1:22, NA)),
  side = list(x = replace(X, seq(1L, 23L, 2L), NA)), three = list(groups = 'three'), gap = list(groups = 'gap'), values = list(groups = meta$two, data = NULL), same = list(groups = 'same'), each = list(groups = 'each'),
  other = list(groups = 'nothing'), no_groups = list(groups = NULL), text = list(x = 'a'), int = list(x = X[, 2L, drop = FALSE] + 0L), effect = list(effect_size = 1L), effect_3 = list(effect_size = 0.4, groups = 'three') )
for (more in list(list(), list(power = 0.8), list(sizes = c(4, 8, 100)), list(test = 'alpha_lm', power = 0.5), list(sizes = sized(5, 10, 6, 7, names = c('skin', 'gut'))), list(sizes = sized(5, 10, 6, 7, names = c('skin', 'b')))))
  expect_identical(native_differ(lapply(pilots, function (a) c(list('alpha_power'), a, c(list(x = X, groups = 'two', data = meta), more)[setdiff(names(c(list(x = X, groups = 'two', data = meta), more)), names(a))]))),
                   character(0), info = paste(names(more), more))
some_values <- X[, 1L]
expect_identical(suppressMessages(native_call('alpha_power', x = shannon(big_mtx), groups = rep(1:2, 52), sizes = 5)), suppressMessages(alpha_power(shannon(big_mtx), rep(1:2, 52), sizes = 5)))
agree(list(block = list(split = 'block'), three = list(split = 'block', groups = 'three'), power = list(split = 'block', power = 0.8), one = list(split = 'block', x = X[, 1L], sizes = 5), gap = list(split = 'gap'),
           itself = list(split = 'two'), lone = list(split = replace(meta$block, 24L, 'z')), none = list(split = 'block', x = NULL, effect_size = 1), fails = list(split = 'block', groups = 'same'),
           mixed = list(split = 'block', groups = replace(meta$two, 1:8, 'gut'))), x = X, groups = 'two', data = meta)
expect_identical(suppressMessages(native_call('alpha_power', x = some_values, groups = 'two', data = meta, split = 'block')), suppressMessages(alpha_power(some_values, 'two', meta, split = 'block')))


# The other arguments, and what is refused ===================================

bad <- list(null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, half = 0.5, zero = 0, one = 1, whole = 7L, inf = Inf, minus = -1,
            list = list(1), factor = factor('a'), named = c(a = 0.5), auto = 'auto', formula = y ~ x, large = 3e9, date = as.Date('2024-01-01'))
for (a in c('test', 'effect_size', 'sizes', 'power', 'alpha', 'analytic', 'n_draws', 'conf_level', 'seed', 'cpus')) {
  agree(lapply(bad, function (v) stats::setNames(list(v), a)), groups = 3, effect_size = 0.4, info = a)
  agree(lapply(bad, function (v) stats::setNames(list(v), a)), x = X, groups = 'two', data = meta, info = paste(a, 'pilot'))
}
# Every name of a test, and of what is none.
tests <- unique(c(ALPHA_TESTS$id, names(exact_names('ALPHA_TESTS')), substr(names(exact_names('ALPHA_TESTS')), 1L, 3L), names(exact_names('DIST_TESTS')), names(exact_names('DA_TESTS')), names(exact_names('COUNT_ORDS')),
                  names(exact_names('ORDINATIONS')), names(exact_names('METRICS')), 'T-Test', '9', '', 'nothing', 'alpha'))
agree(lapply(stats::setNames(nm = tests), function (t) list(test = t)), effect_size = 0.5)


# Resampling =================================================================

draws <- list(
  plain = list(), one = list(x = X[, 1L]), holed = list(x = holed), three = list(groups = 'three'), grid = list(sizes = c(2, 5, 11)), matrix = list(sizes = sized(5, 10, 6, 7)), columns = list(sizes = sized(5, 10, 6, 7, names = c('skin', 'gut'))), over = list(sizes = 13), few = list(sizes = 1),
  lone = list(x = replace(X, 1:22, NA)), side = list(x = replace(X, seq(1L, 23L, 2L), NA)), tiny = list(x = X[1:4, ], data = meta[1:4, ]), flat = list(x = X * 0 + 1), seed = list(seed = 9, n_draws = 40), loose = list(alpha = 0.5, conf_level = 0.8), split = list(split = 'block'), split_sizes = list(split = 'block', sizes = 3),
  each = list(groups = 'each'), power = list(power = 0.8), effect = list(effect_size = 1), none = list(x = NULL, effect_size = 1), default = list(n_draws = 1000L), zero = list(n_draws = 0), lots = list(n_draws = 1e8), text = list(n_draws = 'a') )
for (test in c('kruskal', 'wilcoxon', 'ttest', 'lm')) agree(draws, x = X, groups = 'two', data = meta, test = test, analytic = FALSE, n_draws = 12, info = test)
agree(list(kruskal = list(test = 'kruskal'), wilcoxon = list(test = 'wilcoxon'), auto = list(analytic = FALSE), auto_three = list(analytic = FALSE, groups = 'three')), x = X, groups = 'two', data = meta, n_draws = 20L)


# permanova_power() ==========================================================

Y  <- matrix((1:(6L * n) * 104729L) %% 97L, n, 6L, dimnames = list(rownames(X), NULL)) + 30 * (meta$two == 'gut')
dm <- euclidean(Y)
part <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
agree(fn = 'permanova_power', list(
  plain = list(), matrix = list(dm = as.matrix(dm)), base = list(dm = stats::dist(Y)), frame = list(dm = as.data.frame(as.matrix(dm))), bare = list(dm = `attr<-`(dm, 'Labels', NULL), groups = meta$two, data = NULL), three = list(groups = 'three'), factor = list(groups = part), logical = list(groups = meta$two == 'gut'),
  values = list(groups = stats::setNames(rev(meta$two), rev(rownames(meta)))), gap = list(groups = 'gap'), same = list(groups = 'same'), each = list(groups = 'each'), number = list(groups = 1:n), date = list(groups = as.Date('2024-01-01') + rep(1:2, 12)), lost = list(groups = 'nothing'), no_groups = list(groups = NULL),
  zero = list(dm = dm * 0), two = list(dm = as.matrix(dm)[1:2, 1:2], data = meta[1:2, ]), four = list(dm = as.matrix(dm)[1:4, 1:4], data = meta[1:4, ]), text = list(dm = 'a'), replace = list(replace = TRUE), replace_more = list(replace = TRUE, sizes = 30), over = list(sizes = 30), grid = list(sizes = c(2, 5, 11)), columns = list(sizes = sized(5, 10, 6, 7, names = c('skin', 'gut'))),
  few = list(sizes = 1), seed = list(seed = 5L), low = list(permutations = 9), matrix_perms = list(permutations = matrix(1:n, 1L)), half = list(permutations = 9.5), split = list(split = 'block'), split_vector = list(split = meta$block, sizes = 3), split_gap = list(split = 'gap'), itself = list(split = 'two') ),
  dm = dm, groups = 'two', data = meta, n_draws = 10, permutations = 19L, alpha = 0.2)
for (a in c('sizes', 'n_draws', 'alpha', 'permutations', 'replace', 'conf_level', 'seed', 'cpus'))
  agree(fn = 'permanova_power', lapply(bad, function (v) c(stats::setNames(list(v), a), list(n_draws = 5, permutations = 29)[setdiff(c('n_draws', 'permutations'), a)])), dm = dm, groups = 'two', data = meta, info = a)
