# random_forest(), elastic_net(), coda_lasso() and coda_lasso_pairwise() as the C core
# runs them (native_call(), R/native_call.r) against the R functions: the same object, the
# same errors, warnings and messages (plans/core_call.md, "Parity is the test"). Random
# calls are in the validation tier's file of this name.

LASSO <- c('elastic_net', 'coda_lasso', 'coda_lasso_pairwise')
expect_true(all(c('random_forest', LASSO) %in% native_functions()))

agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list(fn), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))
drop <- function (x, nms) x[!names(x) %in% nms]

n <- 24L
X <- matrix((1:(8L * n) * 104729L) %% 97L, n, 8L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:8))) * rep(c(1L, 4L, 20L, 2L), each = n)
X[X %% 5L == 0L] <- 0L
X[, 1:2] <- X[, 1:2] + 40L * (seq_len(n) %% 2L)
meta <- data.frame(
  row.names = rownames(X),
  two = rep(c('skin', 'gut'), n / 2), three = rep(c('b', 'a', 'c'), n / 3), one = 'x', num = X[, 1L] / 7 + (seq_len(n) %% 3L), int = seq_len(n), bin = rep(0:1, n / 2), used = rep(c(TRUE, FALSE), n / 2), when = as.Date('2024-02-28') + rep(c(2, 0), n / 2),
  gap = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA), numgap = replace(X[, 1L] + 0, 3, NA), fold = rep(1:4, each = n / 4), folds = rep(c('p', 'q', 'r'), n / 3), site = rep(c('u', 'v'), each = n / 2), same = 3, rare = rep(c('z', 'y'), c(3, 21)), stringsAsFactors = FALSE )
meta$`Body Site` <- meta$two
meta$fac <- factor(meta$two, levels = c('skin', 'none', 'gut'))
meta$ord <- factor(meta$three, levels = c('c', 'b', 'a'), ordered = TRUE)

# Tables and the outcome ======================================================
tables <- list(
  ints = X, doubles = X + 0, flags = X > 9, bare = unname(X), no_rows = `rownames<-`(X, NULL), no_cols = `colnames<-`(X, NULL), na_rows = `rownames<-`(X, replace(rownames(X), 3L, NA)), one_col = X[, 1L, drop = FALSE], two_cols = X[, 1:2], one_row = X[1L, , drop = FALSE], two_rows = X[1:2, ], constant = X * 0 + 3, zeros = X * 0,
  empty = replace(X, row(X) %in% c(5L, 7L), 0L), frame = as.data.frame(X), missing = replace(X, 3L, NA), infinite = replace(X + 0, 3L, Inf), negative = replace(X, 3L, -1L), parts = X / 7, no_zeros = X + 1L, none = X[, 0L], text = matrix('a', n, 2L), null = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) { tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X)); tables$dge <- Matrix::Matrix(X + 0, sparse = FALSE) }
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
ys <- c(
  each('y', c(stats::setNames(nm = c('two', 'three', 'one', 'num', 'int', 'bin', 'used', 'when', 'gap', 'numgap', 'same', 'rare', 'Body Site', 'fac', 'ord', 'lost')), list(values = meta$two, numbers = meta$num, short = meta$two[-1], named = stats::setNames(rev(meta$two), rev(rownames(X))), named_num = stats::setNames(meta$num, rownames(X)), y_null = NULL, y_na = NA, inf = replace(meta$num, 2, Inf), list = as.list(meta$two)))),
  list(none = list(data = meta), bare = list(y = meta$two, data = NULL), bare_named = list(y = stats::setNames(meta$two, rownames(X)), data = NULL), no_data = list(y = 'two', data = NULL), text = list(y = 'two', data = as.matrix(meta[c('two', 'three')])), vector = list(y = meta$two, data = meta$two), few = list(y = 'two', data = meta[-(1:4), ]),
       turned = list(y = 'two', counts = t(X), margin = 2L), margin = list(y = 'two', margin = 2L), no_margin = list(y = 'two', margin = 3), cpus = list(y = 'two', cpus = 2L), no_cpus = list(y = 'two', cpus = 0)) )
norms  <- c(each('norm', stats::setNames(nm = c(NORM_NAMES, 'zz'))), list(pseudo = list(norm = 'clr', pseudocount = 2), pseudo_none = list(norm = 'none', pseudocount = 1), pseudo_no = list(norm = 'log', pseudocount = 0), norm_na = list(norm = NA)))
bad    <- list(null = NULL, na = NA, zero = 0, less = -1, half = 0.5, more = 1.5, text = 'a', two = c(1, 2), inf = Inf, big = 1e10)
folds  <- c(each('folds', list(f_col = 'fold', f_text = 'folds', f_values = meta$fold, f_gap = 'gap', f_one = 'one', f_fac = 'fac', f_lost = 'lost', f_two = 'two', f_factor = factor(meta$folds), f_short = 1:3)), each('n_folds', list(k_auto = 'auto', k_null = NULL, k_two = 2, k_five = 5L, k_none = 0, k_one = 1, k_all = 24, k_more = 25, k_ten = 10, k_less = -1, k_half = 2.5, k_text = 'a')),
            each('seed', list(s_two = 2, s_less = -3, s_na = NA, s_text = 'a')))

# random_forest() ============================================================
agree('random_forest', each('counts', tables), y = meta$two, n_trees = 9)
agree('random_forest', each('counts', tables), y = meta$num, n_trees = 9, importance = 'both')
for (i in c('impurity', 'both')) agree('random_forest', ys, counts = X, data = meta, n_trees = 9, importance = i)
agree('random_forest', c(norms, folds), counts = X, y = 'two', data = meta, n_trees = 9)
agree('random_forest', folds, counts = X, y = 'num', data = meta, n_trees = 9)
own <- c(
  each('max_features', list(m_auto = 'auto', m_null = NULL, m_sqrt = 'sqrt', m_log = 'log2', m_all = 'all', m_two = 2, m_half = 0.5, m_tiny = 0.01, m_text = '3', m_frac = ' 0.4 ', m_many = c(1, 0.5, 4), m_words = c('sqrt', 'all', '2'), m_zero = 0, m_less = -1, m_more = 9, m_part = 1.5, m_no = 'x', m_na = NA, m_none = numeric(0), m_inf = Inf, m_factor = factor('all'), m_big = 1e10, m_list = list(1))),
  each('min_samples_leaf', c(list(l_two = 2, l_many = c(1, 5, 5), l_int = 3L), stats::setNames(bad, paste0('l_', names(bad))))), each('min_samples_split', c(list(s_five = 5), stats::setNames(bad, paste0('s_', names(bad))))), each('max_depth', c(list(d_two = 2), stats::setNames(bad, paste0('d_', names(bad))))), each('n_trees', c(list(t_one = 1, t_three = 3), stats::setNames(drop(bad, 'big'), paste0('t_', names(drop(bad, 'big')))))),
  each('criterion', list(c_gini = 'gini', c_ent = 'entropy', c_mse = 'mse', c_sq = 'squared_error', c_no = 'x', c_two = c('gini', 'entropy'), c_na = NA_character_, c_null = NULL, c_num = 1)), each('class_weight', list(w_bal = 'balanced', w_sub = 'balanced_subsample', w_no = 'x', w_named = c(skin = 2, gut = 1), w_one = c(gut = 3L), w_bare = c(1, 2), w_other = c(skin = 1, x = 2), w_zero = c(skin = 0), w_na = c(skin = NA), w_list = list(skin = 1))),
  each('max_samples', c(list(x_ten = 10, x_part = 0.6), stats::setNames(bad, paste0('x_', names(bad))))), each('importance', list(i_perm = 'permutation', i_part = 'p', i_both = 'both')), each('keep_forest', list(k_no = FALSE, k_na = NA, k_one = 1, k_null = NULL)),
  list(grid = list(max_features = c(1, 4), min_samples_leaf = c(1, 3)), grid_none = list(max_features = c(1, 4), n_folds = 0), plain = list(n_folds = 0), once = list(n_trees = 1, n_folds = 0), few_seen = list(n_trees = 2, max_samples = 20)) )
for (y in c('two', 'three', 'num')) agree('random_forest', own, counts = X, y = y, data = meta, n_trees = 7, info = y)
agree('random_forest', list(site = list(split = 'site'), values = list(split = meta$site), num = list(split = 'site', y = 'num'), three = list(split = 'site', y = 'three', importance = 'both'), gap = list(split = 'gap'), lost = list(split = 'lost'), named = list(split = 'site', y = stats::setNames(meta$num, rownames(X))), one = list(split = 'two')), counts = X, y = 'two', data = meta, n_trees = 7)
if (requireNamespace('Matrix', quietly = TRUE)) agree('random_forest', c(norms, own['grid']), counts = tables$dgC, y = 'two', data = meta, n_trees = 7)

# The penalized regressions ==================================================
given <- c(
  each('given', list(g_col = 'three', g_cols = c('three', 'int'), g_twice = c('int', 'int'), g_formula = ~ three + int, g_log = ~ log(int), g_poly = ~ poly(int, 2), g_scale = ~ scale(num) * two, g_two_sided = y ~ int, g_none = ~ 1, g_dot = ~ ., g_lost = 'x', g_losts = c('x', 'int', 'z'), g_lost_f = ~ x, g_gap = 'gap', g_gap_f = ~ gap, g_same = 'same', g_alias = c('two', 'bin'), g_site = 'Body Site', g_site_f = ~ `Body Site`, g_frame = meta[c('int', 'three')], g_frame_rev = meta[n:1, 'num', drop = FALSE], g_frame_few = meta[1:4, 'num', drop = FALSE],
    g_matrix = cbind(a = 1:n, b = (1:n)^2), g_bare = cbind(1:n, (1:n) %% 5), g_numbers = 1:n, g_factor = factor('int'), g_empty = character(0), g_na = NA_character_, g_list = list(1), g_ord = 'ord', g_used = 'used')),
  list(g_no_data = list(given = 'int', data = NULL, y = meta$two), g_no_data_f = list(given = ~ int, data = NULL, y = meta$two), g_own = list(given = meta['int'], data = NULL, y = meta$two)) )
path <- c(
  each('family', list(f_g = 'gaussian', f_b = 'binomial', f_part = 'b', f_null = NULL)), each('l1_ratio', c(list(l_all = 1, l_mix = 0.3), stats::setNames(bad, paste0('l_', names(bad))))), each('lambda', list(la_one = 0.05, la_many = c(0.01, 0.2, 0.05), la_same = c(0.1, 0.1), la_zero = 0, la_less = -1, la_na = NA, la_text = 'a', la_none = numeric(0))), each('n_lambdas', c(list(nl_one = 1, nl_two = 2, nl_five = 5L), stats::setNames(drop(bad, 'big'), paste0('nl_', names(drop(bad, 'big')))))),
  each('lambda_min_ratio', c(list(r_auto = 'auto', r_tenth = 0.1), stats::setNames(bad, paste0('r_', names(bad))))), each('standardize', list(st_yes = TRUE, st_no = FALSE, st_na = NA, st_one = 1)), each('select', list(se_min = 'min', se_1se = '1se', se_part = 'm', se_null = NULL)), each('tol', c(list(t_big = 0.01), stats::setNames(bad, paste0('t_', names(bad))))), each('max_iters', c(list(i_three = 3, i_thirty = 30), stats::setNames(bad, paste0('i_', names(bad))))),
  each('pseudocount', list(p_auto = 'auto', p_two = 2, p_zero = 0, p_na = NA)), list(one = list(lambda = 0.05, n_folds = 0), one_many = list(lambda = c(0.05, 0.1), n_folds = 0), no_folds = list(n_folds = 0)) )
for (fn in LASSO) {
  agree(fn, each('counts', tables), y = meta$two, n_lambdas = 8, n_folds = 3, info = fn)
  agree(fn, each('counts', tables), y = meta$num, n_lambdas = 8, n_folds = 3, info = fn)
  agree(fn, c(ys, each('y', list(zero_one = 'bin'))), counts = X, data = meta, n_lambdas = 8, n_folds = 3, info = fn)
  agree(fn, ys, counts = X, data = meta, n_lambdas = 8, n_folds = 3, family = 'binomial', info = fn)
  for (y in c('two', 'num')) {
    agree(fn, folds, counts = X, y = y, data = meta, n_lambdas = 8, info = paste(fn, y))
    agree(fn, given, counts = X, y = y, data = meta, n_lambdas = 8, n_folds = 3, info = paste(fn, y))
    agree(fn, path,  counts = X, y = y, data = meta, n_lambdas = 8, n_folds = 3, info = paste(fn, y))
  }
}
agree('elastic_net', norms, counts = X, y = 'two', data = meta, n_lambdas = 8, n_folds = 3)
agree('elastic_net', list(default = list(), wide = list(counts = cbind(X, X * 2L, X %% 7L), given = 'three'), num = list(y = 'num')), counts = X, y = 'two', data = meta)
moxi <- moxi_object(X, data = meta)
for (fn in LASSO) agree(fn, list(object = list(y = 'two'), given = list(y = 'num', given = c('three', 'int'))), counts = moxi, n_lambdas = 8, n_folds = 3)
agree('random_forest', list(object = list(y = 'two'), split = list(y = 'num', split = 'site')), counts = moxi, n_trees = 7)

# What sizes memory has an upper bound, before anything is allocated.
agree('random_forest', each('n_trees', list(a = 1e6 + 1, b = 1e10)), counts = X, y = meta$two)
for (fn in LASSO) agree(fn, each('n_lambdas', list(a = 10001, b = 1e10)), counts = X, y = meta$two)
expect_error(random_forest(X, meta$two, n_trees = 1e10), '`n_trees` must be at most 1,000,000.', fixed = TRUE)
