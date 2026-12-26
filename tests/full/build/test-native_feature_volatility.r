# feature_volatility() as the C core runs it (native_call(), R/native_call.r) against
# the R function: the same object, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). Random calls are in the validation
# tier's file of this name.

expect_true('feature_volatility' %in% native_functions())

n <- 24L
X <- matrix((1:(9L * n) * 104729L) %% 97L, n, 9L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:9)))
X[X %% 5L == 0L] <- 0L
day <- rep(c(0, 3, 7, 14), n / 4)
X[, 2L] <- X[, 2L] + as.integer(10 * day)
X[, 5L] <- X[, 5L] + as.integer(200 - 9 * day)
meta <- data.frame(row.names = rownames(X), who = rep(letters[1:6], each = 4), day = day, arm = rep(c('x', 'y'), each = n / 2), one = 'x', own = rownames(X), whole = as.integer(day), gap = replace(day, 5, NA), arm_gap = replace(rep(c('x', 'y'), n / 2), c(2, 9), NA), stringsAsFactors = FALSE)
meta$fac <- factor(meta$arm, levels = c('y', 'none', 'x'))
meta$date <- as.Date('2024-02-28') + day

agree <- function (args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list('feature_volatility'), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))
base <- function (args, ...) agree(args, ..., counts = X, subjects = 'who', states = 'day', data = meta, n_trees = 6L, n_bootstraps = 20L)

# Tables =====================================================================
tables <- list(
  ints = X, doubles = X + 0, flags = X > 9, bare = unname(X), no_rows = `rownames<-`(X, NULL), no_cols = `colnames<-`(X, NULL), na_rows = `rownames<-`(X, replace(rownames(X), 3L, NA)), same = `rownames<-`(X, replace(rownames(X), 3L, 'S01')), one_col = X[, 1L, drop = FALSE],
  two_rows = X[1:2, ], one_row = X[1L, , drop = FALSE], zeros = X * 0, constant = X * 0 + 3, empty_row = replace(X, row(X) == 4L, 0L), empty_col = replace(X, col(X) == 4L, 0L), missing = replace(X, 3L, NA), negative = replace(X, 3L, -1L), frame = as.data.frame(X), vector = X[, 1L], text = matrix('a', n, 2L), null = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
agree(each('counts', tables), subjects = meta$who, states = meta$day, n_trees = 6L, n_bootstraps = 20L)
agree(each('counts', tables[names(tables) %in% c('ints', 'dgC', 'slam')]), subjects = meta$who, states = meta$day, n_trees = 6L, n_bootstraps = 20L, rfe = TRUE, rfe_step = 2)
base(list(turned = list(counts = t(X), margin = 2L), margin = list(margin = 3), object = list(counts = moxi_object(X, data = meta), data = NULL)))

# The samples' subjects, states and groups ===================================
agree(list(
  names = list(subjects = 'who', states = 'day'), values = list(subjects = meta$who, states = meta$day, data = NULL), whole = list(subjects = 'who', states = 'whole'), no_subjects = list(states = 'day'), null_subjects = list(subjects = NULL, states = 'day'), no_states = list(subjects = 'who'), null_states = list(subjects = 'who', states = NULL), neither = list(),
  groups = list(subjects = 'who', states = 'day', groups = 'arm'), factor = list(subjects = 'who', states = 'day', groups = 'fac'), dates = list(subjects = 'date', states = 'day', groups = 'date'), values_groups = list(subjects = meta$who, states = meta$day, groups = meta$arm, data = NULL), own = list(subjects = 'own', states = 'day', groups = 'own'),
  gap = list(subjects = 'who', states = 'gap'), arm_gap = list(subjects = 'who', states = 'day', groups = 'arm_gap'), subject_gap = list(subjects = replace(meta$who, 1:3, NA), states = meta$day), same = list(subjects = 'day', states = 'day'), text = list(subjects = 'who', states = 'arm'), one = list(subjects = 'who', states = rep(3, n)), inf = list(subjects = 'who', states = replace(meta$day, 2, Inf)),
  lost = list(subjects = 'who', states = 'nothing'), short = list(subjects = 'who', states = day[-1]), named = list(subjects = stats::setNames(rev(meta$who), rev(rownames(X))), states = stats::setNames(rev(meta$day), rev(rownames(X))), data = NULL), named_groups = list(subjects = meta$who, states = 'day', groups = stats::setNames(meta$arm, rownames(X))),
  rows = list(subjects = 'who', states = 'day', data = `rownames<-`(meta, NULL)), matrix = list(states = 'whole', data = as.matrix(meta['whole'])), numbers = list(states = 'whole', data = data.matrix(meta[c('day', 'whole')])) ), counts = X, data = meta, n_trees = 6L, n_bootstraps = 20L)

# Settings ===================================================================
odd <- list(half = 0.5, one = 1, two = 2L, three = 3, many = 3e9, none = 0, less = -1, na = NA, nan = NaN, inf = Inf, text = 'a', null = NULL, both = c(1, 2), list = list(1), named = c(a = 2), flag = TRUE)
odd_of <- function (nm, but = character(0)) each(nm, stats::setNames(odd[!names(odd) %in% but], paste(nm, setdiff(names(odd), but))))
base(c(odd_of('n_features'), odd_of('test_size'), each('test_size', list(tiny = 0.01, most = 0.9, nearly = 0.95)), odd_of('conf_level'), odd_of('n_bootstraps'), odd_of('n_trees'), odd_of('seed'), odd_of('rfe'),
       each('importance', list(i_perm = 'permutation', i_part = 'perm', i_both = 'both', i_na = NA, i_null = NULL, i_two = c('impurity', 'permutation'))),
       each('norm', stats::setNames(nm = c(NORM_NAMES, 'zz'))), list(pseudo = list(norm = 'clr', pseudocount = 2), pseudo_no = list(norm = 'clr', pseudocount = 0), cpus = list(cpus = 2L), cpus_no = list(cpus = 0), all = list(groups = 'arm', importance = 'permutation', n_features = 3, seed = 4L, test_size = 0.3))))
base(c(odd_of('rfe_step'), odd_of('rfe_folds'), each('rfe_folds', list(auto = 'auto', eight = 8, most = 64)), list(perm = list(importance = 'permutation', norm = 'clr'), all = list(test_size = 0), few = list(test_size = 0.8), tiny = list(test_size = 0.88), step = list(rfe_step = 0.3, norm = 'none'), big = list(rfe_step = 50, n_features = 2),
       few_features = list(max_features = 2), too_many = list(max_features = 5), grid = list(max_features = c(2, 3)), sqrt = list(max_features = 'sqrt'), chosen = list(max_features = 'auto'))), rfe = TRUE)
base(list(
  features = list(max_features = 'sqrt'), auto = list(max_features = 'auto', criterion = 'auto'), leaf = list(min_samples_leaf = 3), grid = list(min_samples_leaf = 1:3, max_features = c(2, 5)), split = list(min_samples_split = 5), depth = list(max_depth = 2), depth_null = list(max_depth = NULL), mse = list(criterion = 'mse'), gini = list(criterion = 'gini'), samples = list(max_samples = 0.5),
  folds = list(n_folds = 3), folds_auto = list(n_folds = 'auto'), dropped = list(keep_forest = FALSE), several = list(max_depth = 3, n_folds = 2, keep_forest = FALSE), unknown = list(nothing = 1), two_unknown = list(nothing = 1, class_weight = 'balanced'), folds_given = list(folds = 1:3) ))
