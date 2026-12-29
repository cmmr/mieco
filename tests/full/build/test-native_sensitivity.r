# da_sensitivity(), as the C core runs it by name, against the R function
# (plans/core_remaining.md).
source('../native_forms.r', local = TRUE)
expect_true('da_sensitivity' %in% native_functions())
agree <- function (cases, info = NULL) {
  if (is.null(names(cases))) names(cases) <- seq_along(cases)
  expect_identical(native_differ(cases), character(0), info = info)
}
n <- 16L; D <- 8L
X <- matrix((1:(D * n) * 7919L) %% 53L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
X[X < 9L] <- 0L
X[1:8, 1:2] <- X[1:8, 1:2] * 6L + 5L
X[9:16, 3]  <- X[9:16, 3] * 5L + 3L
meta <- data.frame(row.names = rownames(X), g = rep(c('b', 'a'), each = n / 2), three = rep_len(c('z', 'x', 'y'), n), age = 20 + (1:n * 37) %% 41, gap = replace(rep(c('b', 'a'), n / 2), 3L, NA), site = rep(c('gut', 'skin'), n / 2), stringsAsFactors = FALSE)
s <- function (...) c(list('da_sensitivity'), list(...))
ids <- DA_TESTS$id

# Every method: its defaults, TRUE for each setting, and values.
for (id in ids) {
  extra <- if (id %in% c('dirmult_ttest', 'dirmult_lm')) list(n_draws = 30) else if (id == 'maaslin3') list(n_draws = 50) else list()
  call  <- function (...) c(s(counts = X, test = id, groups = 'g', data = meta), extra, list(...))
  sets  <- DA_SETTINGS$setting[DA_SETTINGS$id == id]
  agree(c(list(default = call(), crossed = call(crossed = TRUE)), lapply(stats::setNames(nm = sets), function (k) c(call(), stats::setNames(list(TRUE), k)))), info = id)
  agree(lapply(stats::setNames(nm = unique(DA_SETTINGS$setting)), function (k) {
    i <- match(k, DA_SETTINGS$setting)
    v <- DA_SETTINGS$values[[i]]
    c(call(), stats::setNames(list(if (is.numeric(v)) c(v[[1L]], 0.3) else v[seq_len(min(2L, length(v)))]), k))
  }), info = id)
}

# The forms of a grid, and what one can't be.
grids <- list(
  one = 0.5, two = c(0.5, 1), base = c(0.5, NA, 1), nas = c(NA, NA), true = TRUE, false = FALSE, again = c(1, 1), zero = c(0, 1), minus = c(-1, 1), inf = c(1, Inf), text = c('a', 'b'), auto = 'auto', autos = c('auto', 'mult'), null = NULL, list = list(1, 2), ints = 1:3, named = c(a = 1, b = 2), flags = c(TRUE, FALSE), na = NA,
  mults = c('mult', 'gbm'), names = c('multRepl', 'Laplace', NA), whole = c('multiplicative', 'MULT'), none = c('mult', 'zz'), factor = factor(c('mult', 'gbm')), clr = c('clr', 'log'), upper = c('CLR', 'log'), percent = c('percent', 'log'), many = c(0.1, 0.5, 1, NA, 2, NA))
for (k in c('pseudocount', 'zeros', 'norm')) {
  agree(lapply(grids, function (v) { a <- s(counts = X, test = 'da_ttest', groups = 'g', data = meta); a[k] <- list(v); a }), info = k)
  agree(lapply(grids[c('two', 'base', 'mults', 'names', 'clr', 'true', 'one', 'many')], function (v) { a <- s(counts = X, test = 'da_lm', formula = ~ g + age, data = meta, crossed = TRUE); a[k] <- list(v); a }), info = k)
}
both <- list(list(pseudocount = c(0.5, 1), zeros = c('mult', 'gbm')), list(pseudocount = c(0.5, NA), zeros = c('mult', NA)), list(zeros = TRUE, norm = TRUE), list(zeros = TRUE, pseudocount = TRUE, norm = TRUE), list(norm = c('clr', 'rclr'), pseudocount = 1), list(pseudocount = 1), list(pseudocount = 1, zeros = c('mult', 'sq')), list(zeros = 'mult', pseudocount = c(1, 2)),
             list(norm = 'percent', pseudocount = c(1, 2)), list(norm = 'percent'), list(norm = c('percent', 'none'), pseudocount = c(1, 2)), list(norm = 'log'), list(zeros = 'gbm'))
for (x in c(FALSE, TRUE)) for (id in c('da_ttest', 'da_wilcoxon', 'limma')) agree(lapply(both, function (b) c(s(counts = X, test = id, groups = 'g', data = meta, crossed = x), b)), info = paste(id, x))
agree(list(ss = s(counts = X, test = 'ancombc2', groups = 'g', data = meta, pseudocount = c(0.1, 0.7), sensitivity = c(0.1, 1)), off = s(counts = X, test = 'ancombc', groups = 'g', data = meta, sensitivity = FALSE), three = s(counts = X, test = 'ancombc2', groups = 'three', data = meta), ss_zeros = s(counts = X, test = 'ancombc2', groups = 'g', data = meta, zeros = TRUE),
           imput = s(counts = X, test = 'linda', groups = 'g', data = meta, zero_handling = 'imp', pseudocount = c(0.1, 1)), imputes = s(counts = X, test = 'linda', groups = 'g', data = meta, zero_handling = 'imputation'), handles = s(counts = X, test = 'linda', groups = 'g', data = meta, zero_handling = 'pseudocount', pseudocount = TRUE)))

# Tables, designs, and what goes wrong.
tables <- native_tables(X)
# (Before the test itself could refuse these, R's function rounded their values, with
# base R's errors.)
tables <- tables[!names(tables) %in% c('missing', 'text', 'list')]
agree(lapply(c(tables, native_objects(X, meta)), function (x) s(counts = x, test = 'da_ttest', groups = 'g', data = meta)))
agree(lapply(c(tables, native_objects(X, meta)), function (x) s(counts = x, test = 'fastancom', groups = meta$g, pseudocount = c(0.5, 2))))
agree(lapply(native_objects(X, meta), function (x) s(counts = x, test = 'edger', groups = 'g')))
agree(lapply(native_turned(tables), function (x) s(counts = x, test = 'limma', groups = 'g', data = meta, margin = 2L)))
agree(native_cases('da_sensitivity', list(counts = X, groups = 'g', data = meta), 'test', c(NATIVE_BAD[names(NATIVE_BAD) != 'null'], as.list(c('ttest', 'wilcoxon', 'ANCOM-BC', 'maaslin', 'permanova', 'bray', 'deseq', 'lm', 'pca')))))
agree(native_cases('da_sensitivity', list(counts = X, test = 'da_ttest', groups = 'g', data = meta), 'crossed'))
agree(list(
  none = s(), test = s(counts = X), counts_grid = s(test = 'da_ttest', groups = 'g', pseudocount = c(1, 2)), split = s(counts = X, test = 'da_ttest', groups = 'g', data = meta, split = 'site'), split_adjust = s(counts = X, test = 'da_ttest', groups = 'g', data = meta, split_adjust = 'level'), split_null = s(counts = X, test = 'da_ttest', groups = 'g', data = meta, split = NULL),
  no_groups = s(counts = X, test = 'da_ttest'), bad_group = s(counts = X, test = 'da_ttest', groups = 'zz', data = meta), unknown = s(counts = X, test = 'da_ttest', groups = 'g', data = meta, nothing = 1), gap = s(counts = X, test = 'da_ttest', groups = 'gap', data = meta), model = s(counts = X, test = 'da_lm', formula = ~ three * age, data = meta), term = s(counts = X, test = 'da_lm', groups = 'age', given = 'three', data = meta),
  terms = s(counts = X, test = 'da_lm', formula = ~ three, data = meta, by = 'terms'), overall = s(counts = X, test = 'da_lm', formula = ~ three, data = meta, by = 'overall'), random = s(counts = X, test = 'da_lm', formula = '~ g + (1 | site)', data = meta), contrast = s(counts = X, test = 'da_wilcoxon', groups = 'three', data = meta, contrast = c('x', 'y')), alpha = s(counts = X, test = 'da_ttest', groups = 'g', data = meta, alpha = 0.5),
  parts = s(counts = X / 7, test = 'da_ttest', groups = 'g', data = meta), parts_edger = s(counts = X / 7, test = 'edger', groups = 'g', data = meta), no_zeros = s(counts = X + 1L, test = 'da_ttest', groups = 'g', data = meta), absent = s(counts = replace(X, col(X) == 4L, 0L), test = 'da_lm', groups = 'g', data = meta), absent_bl = s(counts = replace(X, col(X) == 4L, 0L), test = 'maaslin2', groups = 'g', data = meta, crossed = TRUE),
  given_bad = s(counts = X, test = 'maaslin2', groups = 'g', data = meta, transform = c('log', 'zz')), all_bad = s(counts = X, test = 'maaslin2', groups = 'g', data = meta, transform = c('yy', 'zz')), fit_types = s(counts = X, test = 'deseq2', groups = 'g', data = meta, fit_type = TRUE), sizes = s(counts = X, test = 'deseq2', groups = 'g', data = meta, norm = rep(1:2, 8) / 2), corn = s(counts = X, test = 'corncob', formula = ~ g, data = meta, phi_formula = c('~1', '~g')), corn_f = s(counts = X, test = 'corncob', formula = ~ g, phi_formula = ~ g, data = meta),
  meta_all = s(counts = X, test = 'metagenomeseq_zig', groups = 'g', data = meta), indic = s(counts = X, test = 'indicator_species', groups = 'g', data = meta), rade = s(counts = X, test = 'rademu', formula = ~ g, data = meta, constraint_param = c(0.1, 0.2), test_features = 1:2) ))
