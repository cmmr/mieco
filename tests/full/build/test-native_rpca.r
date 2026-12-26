# Robust Aitchison PCA, rpca(), rpca_phylo(), rpca_joint() and ctf(), as the C core
# runs them (native_call(), R/native_call.r) against the R functions: the same object,
# the same errors, warnings and messages (plans/core_call.md, "Parity is the test").
# Random calls are in the validation tier's file of this name.

expect_true(all(c('rpca', 'rpca_phylo', 'rpca_joint', 'ctf') %in% native_functions()))

n <- 16L
X <- matrix((1:(12L * n) * 104729L) %% 97L, n, 12L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:12))) * rep(c(1L, 4L, 40L), each = n)
X[X %% 5L == 0L] <- 0L
X[, 1:3] <- X[, 1:3] + 60L * (seq_len(n) %% 3L)
meta <- data.frame(
  row.names = rownames(X),
  who = rep(c('b', 'a', 'd', 'c'), each = 4), day = rep(c(10, 0, 2.5, 7), 4), two = rep(c('x', 'y'), n / 2), one = 'x', own = rownames(X), used = rep(c(TRUE, FALSE), each = n / 2),
  date = rep(as.Date('2024-02-28') + c(2, 0, 9, 4), 4), gap = replace(rep(1:4, 4), c(2, 5), NA), part = replace(rep('train', n), c(3, 8), 'test'), bad = rep(c('train', 'other'), n / 2), again = rep(c('p', 'q'), c(9, 7)), stringsAsFactors = FALSE )
meta$fac <- factor(meta$who, levels = c('d', 'none', 'c', 'b', 'a'))
meta$ord <- factor(meta$day, levels = c(10, 7, 2.5, 0), ordered = TRUE)

agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list(fn), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each  <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))
takes <- function (fn, args) Filter(function (a) all(names(a) %in% names(formals(fn))), args)

# A tree of the features, with a tip that the table lacks, and others of it.
set.seed(7)
tree <- list(edge = cbind(c(14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21, 22, 22, 23, 23, 24, 24, 25, 25),
                          c(15, 16, 17, 18, 19, 20, 21, 1, 22, 2, 23, 3, 24, 4, 25, 5, 6, 7, 8, 9, 10, 11, 12, 13)),
             edge.length = round(stats::runif(24), 2) + 0.01, Nnode = 12L, tip.label = c(paste0('f', c(5, 2, 9, 12, 1, 7, 3, 4, 6, 8, 11, 10)), 'gone'))
storage.mode(tree$edge) <- 'integer'
class(tree) <- 'phylo'
of_tree <- function (...) { t <- tree; more <- list(...); for (nm in names(more)) t[[nm]] <- more[[nm]]; t }

# Tables and the arguments that all have ====================================
tables <- list(
  ints = X, doubles = X + 0, flags = X > 9, bare = unname(X), no_rows = `rownames<-`(X, NULL), no_cols = `colnames<-`(X, NULL), na_rows = `rownames<-`(X, replace(rownames(X), 3L, NA)), same = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  one_col = X[, 1L, drop = FALSE], two_cols = X[, 1:2], one_row = X[1L, , drop = FALSE], two_rows = X[1:2, ], three_rows = X[1:3, ], constant = X * 0 + 3, zeros = X * 0, twins = cbind(X, k = X[, 1L]), singles = replace(X, row(X) %in% c(4L, 9L) & col(X) != 5L, 0L),
  many_singles = replace(X, row(X) %in% 2:9 & col(X) != 5L, 0L), frame = as.data.frame(X), missing = replace(X, 3L, NA), infinite = replace(X + 0, 3L, Inf), negative = replace(X, 3L, -1L), parts = X / 7, clr = suppressMessages(normalize(X, 'clr')), percent = normalize(X, 'percent'),
  empty = replace(X, row(X) %in% c(5L, 7L), 0L), rank_one = outer(1:16, c(1, 2, 4, 8)), vector = X[, 1L], none = X[, 0L], no_row = X[0L, ], text = matrix('a', n, 2L), list = as.list(X[, 1L]), null = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) {
  tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
  tables$dgT <- methods::as(tables$dgC, 'TsparseMatrix')
}
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
numbers <- list(one = 1, two = 2L, ten = 10, eleven = 11, many = 3e9, none = 0, less = -1, half = 1.5, na = NA, nan = NaN, inf = Inf, text = 'a', null = NULL, both = c(1, 2), list = list(1), named = c(a = 2), flag = TRUE, factor = factor(1))
common <- c(
  unlist(lapply(c('n_axes', 'max_iters', 'tol', 'min_sample_count', 'min_feature_count', 'min_feature_frequency'), function (nm) each(nm, stats::setNames(numbers, paste(nm, names(numbers))))), recursive = FALSE),
  each('min_sample_count', list(s_some = 900, s_most = 2000, s_all = 1e6)), each('min_feature_count', list(f_some = 700, f_all = 1e7)), each('min_feature_frequency', list(p_some = 80, p_most = 95, p_all = 100)),
  each('distances', list(d_yes = TRUE, d_na = NA, d_one = 1, d_named = c(a = TRUE))), each('cpus', list(c_two = 2L, c_no = 0)), each('margin', list(m_two = 2, m_no = 3)),
  list(turned = list(counts = t(X), margin = 2L), counts_only = list(), tol_iters = list(tol = 0, max_iters = 40)) )

for (fn in c('rpca', 'rpca_phylo')) {
  more <- if (fn == 'rpca_phylo') list(tree = tree) else list()
  do.call(agree, c(list(fn, each('counts', tables), info = paste(fn, 'tables')), more))
  do.call(agree, c(list(fn, each('counts', tables[c('ints', 'singles', 'dgC', 'no_rows')]), distances = TRUE, info = paste(fn, 'distances')), more))
  do.call(agree, c(list(fn, common, counts = X, info = paste(fn, 'arguments')), more))
  do.call(agree, c(list(fn, list(
    site = list(split = 'two'), values = list(split = meta$again), again = list(split = 'again', n_axes = 2, distances = TRUE), gap = list(split = 'gap'), own = list(split = 'own'), lost = list(split = 'lost'), iters = list(split = 'two', max_iters = 'a')),
    counts = X, data = meta, info = paste(fn, 'split')), more))
}
agree('rpca', list(object = list(counts = moxi_object(X, data = meta)), split = list(counts = moxi_object(X, data = meta), split = 'two')))

# rpca_phylo() ===============================================================
agree('rpca_phylo', c(
  each('tree', list(
    none = NULL, root = of_tree(root.edge = 0.3), root_int = of_tree(root.edge = 1L), root_none = of_tree(root.edge = 0), root_less = of_tree(root.edge = -1), root_na = of_tree(root.edge = NA_real_), root_two = of_tree(root.edge = c(0.1, 5)), root_empty = of_tree(root.edge = numeric(0)),
    zero = of_tree(edge.length = rep(0, 24)), some_zero = of_tree(edge.length = replace(tree$edge.length, c(3, 9), 0)), less = of_tree(edge.length = replace(tree$edge.length, 3, -1)), na = of_tree(edge.length = replace(tree$edge.length, 3, NA)), ints = of_tree(edge.length = rep(1L, 24)), no_length = { t <- tree; t$edge.length <- NULL; t },
    labels = of_tree(node.label = LETTERS[1:12]), other = of_tree(tip.label = letters[1:13]), text = 'a', list = list(1),
    unrooted = structure(list(edge = rbind(c(5L, 1L), c(5L, 2L), c(5L, 6L), c(6L, 3L), c(6L, 4L)), edge.length = c(1, 2, 0.5, 1, 1), Nnode = 2L, tip.label = paste0('f', 1:4)), class = 'phylo') )),
  each('min_depth', stats::setNames(c(numbers, list(three = 3, five = 5)), paste('depth', c(names(numbers), 'three', 'five')))), each('node_counts', list(nc = TRUE, nc_na = NA, nc_text = 'a')),
  list(nc_dist = list(node_counts = TRUE, distances = TRUE, min_feature_frequency = 50), nc_root = list(tree = of_tree(root.edge = 0.3), node_counts = TRUE), four = list(counts = X[, 1:4]))), counts = X, tree = tree)
agree('rpca_phylo', list(four = list(tree = structure(list(edge = rbind(c(5L, 1L), c(5L, 2L), c(5L, 6L), c(6L, 3L), c(6L, 4L)), edge.length = c(1, 2, 0.5, 1, 1), Nnode = 2L, tip.label = paste0('f', 1:4)), class = 'phylo')),
  chain = list(tree = structure(list(edge = rbind(c(5L, 6L), c(6L, 1L), c(6L, 7L), c(7L, 2L), c(7L, 8L), c(8L, 3L), c(8L, 4L)), edge.length = c(1, 2, 0.5, 1, 1, 0.3, 0.2), root.edge = 0.4, Nnode = 4L, tip.label = paste0('f', 1:4)), class = 'phylo'))), counts = X[, 1:4], n_axes = 2)

# rpca_joint() ===============================================================
A <- X[, 1:7]
B <- `colnames<-`(X[, 12:4] * 3L + 1L, paste0('m', 1:9)) %% 50L
two <- list(genes = A, metab = B)
moxi <- moxi_object(A, data = meta)
sets <- list(
  two = two, three = list(genes = A, metab = B, 'x y' = `colnames<-`(X[, 5:8], letters[1:4])), one = list(A = A), bare = unname(two), some = list(genes = A, B), twice = list(a = A, a = B), turned = list(a = A, b = B[n:1, ]), no_rows = list(a = A, b = `rownames<-`(B, NULL)), none_rows = lapply(two, `rownames<-`, NULL),
  fewer = list(a = A, b = B[-(1:2), ]), fewer_bare = list(a = unname(A), b = unname(B)[-1, ]), others = list(a = A, b = `rownames<-`(B, LETTERS[1:16])), same = list(a = A, b = `rownames<-`(B, rownames(B)[c(1, 1:15)])), na_rows = list(a = `rownames<-`(A, replace(rownames(A), 2, NA)), b = `rownames<-`(B, replace(rownames(A), 2, NA))),
  shared = list(a = A, b = X[, 5:9]), shared_all = list(a = A, b = A), repeated = list(a = cbind(A, f1 = 3L), b = B), no_cols = lapply(two, `colnames<-`, NULL), na_cols = list(a = `colnames<-`(A, replace(colnames(A), 2:3, NA)), b = B), frame = list(a = as.data.frame(A), b = B), text = list(a = A, b = matrix('a', n, 2)), null = list(a = A, b = NULL),
  missing = list(a = A, b = replace(B, 3, NA)), infinite = list(a = A, b = replace(B + 0, 3, Inf)), zeros = list(a = A, b = B * 0), constant = list(a = A * 0 + 1, b = B), one_col = list(a = A, b = B[, 1, drop = FALSE]), two_cols = list(a = A, b = B[, 1:2]), one_row = list(a = A[1, , drop = FALSE], b = B[1, , drop = FALSE]), negative = list(a = A, b = -B),
  singles = list(a = replace(A, row(A) == 4L & col(A) != 5L, 0L), b = replace(B, row(B) %in% c(4L, 9L) & col(B) != 5L, 0L)), empty_rows = list(a = replace(A, row(A) == 4L, 0L), b = replace(B, row(B) == 9L, 0L)), flags = list(a = A > 9, b = B), clr = list(a = suppressMessages(normalize(A, 'clr')), b = B), object = list(a = moxi, b = B),
  matrix = A, frames = as.data.frame(A), empty = list(), nothing = NULL, vector = 1:3, results = list(a = normalize(A, 'percent'), b = B) )
if (requireNamespace('Matrix', quietly = TRUE)) sets$sparse <- list(a = Matrix::Matrix(A, sparse = TRUE), b = B)
if (requireNamespace('slam', quietly = TRUE))   sets$slam   <- list(a = slam::as.simple_triplet_matrix(A), b = B)
for (norm in c('rclr', 'none')) {
  agree('rpca_joint', each('counts', sets), norm = norm, n_test_samples = 3, info = norm)
  agree('rpca_joint', each('counts', sets[c('two', 'shared', 'shared_all', 'repeated', 'no_cols', 'na_cols', 'fewer', 'none_rows')]), norm = norm, n_test_samples = 3, shared_names = 'suffix', distances = TRUE, info = norm)
}
agree('rpca_joint', takes('rpca_joint', common[names(common) != 'turned']), counts = two, n_test_samples = 3)
agree('rpca_joint', list(turned = list(counts = lapply(two, t), margin = 2L), moxi_turned = list(counts = list(a = moxi, b = t(B)), margin = 2L), gaps = list(counts = list(a = replace(A, 1:9, NA), b = replace(B + 0, c(4, 40), NA)), norm = 'none'),
  signs = list(counts = list(a = A - 50, b = log(B + 1)), norm = 'none', distances = TRUE)), n_test_samples = 4)
agree('rpca_joint', c(
  each('n_test_samples', list(none = 0, one = 1, two = 2, ten = 10, most = 14, more = 15, all = 16, over = 17, huge = 3e9, less = -1, half = 1.5, na = NA, text = 'a', null = NULL)),
  each('test_samples', list(col = 'part', bad = 'bad', num = 'day', lost = 'nothing', names = c('S02', 'S09'), factor = factor(c('S02', 'S09')), one_name = 'S03', unknown = c('S02', 'zz', 'yy'), na = c('S02', NA), flags = rep(c(TRUE, FALSE, FALSE, FALSE), 4), flags_all = rep(TRUE, 16), flags_none = rep(FALSE, 16), flags_na = c(NA, rep(FALSE, 15)),
    flags_short = TRUE, flags_named = stats::setNames(rep(c(TRUE, FALSE), 8), rownames(A)), numbers = 1:3, list = list('S02'), most = rownames(A)[-1], twice = c('S02', 'S02'), empty = character(0))),
  each('norm', list(n_none = 'none', n_no = 'clr', n_two = c('rclr', 'none'), n_na = NA, n_null = NULL)), each('shared_names', list(s_no = 'a', s_na = NA_character_, s_two = c('error', 'suffix')))), counts = two, data = meta)
agree('rpca_joint', list(no_data = list(test_samples = 'part'), one_name = list(test_samples = 'S03'), gone = list(counts = list(a = A[-3, ], b = B), test_samples = c('S03', 'S05')), all_gone = list(counts = list(a = A[-3, ], b = B), test_samples = 'S03'), bare = list(data = `rownames<-`(meta, NULL), test_samples = 'part'),
  bare_fewer = list(data = `rownames<-`(meta, NULL), test_samples = 'part', counts = list(a = A, b = B[-(1:2), ])), bare_short = list(data = `rownames<-`(meta, NULL)[1:5, ], test_samples = 'part'), data_short = list(data = meta[1:5, ], test_samples = 'part'), data_matrix = list(data = as.matrix(meta['part']), test_samples = 'part'),
  no_names = list(counts = lapply(two, `rownames<-`, NULL), test_samples = c('2', '5')), sample = list(data = cbind(.sample = rownames(meta), `rownames<-`(meta['part'], NULL), stringsAsFactors = FALSE), test_samples = 'part')), counts = two)

# ctf() ======================================================================
who <- list(
  names = list(subjects = 'who', states = 'day'), values = list(subjects = meta$who, states = meta$day, data = NULL), dates = list(subjects = 'who', states = 'date'), factors = list(subjects = 'fac', states = 'ord'), flags = list(subjects = 'used', states = 'day'), numbers = list(subjects = 'day', states = 'who'), own = list(subjects = 'own', states = 'day'),
  same = list(subjects = 'who', states = 'who'), one = list(subjects = 'one', states = 'day'), one_state = list(subjects = 'who', states = 'one'), gap = list(subjects = 'who', states = 'gap'), gap_values = list(subjects = replace(meta$who, 3, NA), states = meta$day), lost = list(subjects = 'who', states = 'zz'), no_states = list(subjects = 'who'), no_subjects = list(states = 'day'), neither = list(),
  null = list(subjects = NULL, states = 'day'), null_states = list(subjects = 'who', states = NULL), short = list(subjects = 'who', states = meta$day[-1]), named = list(subjects = stats::setNames(rev(meta$who), rev(rownames(X))), states = stats::setNames(meta$day, rownames(X)), data = NULL), named_one = list(subjects = meta$who, states = stats::setNames(meta$day, rownames(X)), data = NULL),
  named_other = list(subjects = stats::setNames(meta$who, letters[1:16]), states = meta$day, counts = unname(X), data = NULL), repeated = list(subjects = meta$who, states = rep(c(0, 0, 7, 7), 4)), few_repeated = list(subjects = meta$who, states = replace(meta$day, 2, 10)), list = list(subjects = as.list(meta$who), states = 'day'), matrix = list(subjects = as.matrix(meta['who']), states = 'day'),
  near = list(subjects = meta$who, states = rep(c(0.3, 0.1 + 0.2, 1, 2), 4)), no_data = list(subjects = 'who', states = 'day', data = NULL), data_text = list(subjects = 'who', states = 'day', data = as.matrix(meta[c('who', 'day')])), data_vector = list(subjects = 'who', states = 'day', data = meta$who), rows = list(subjects = 'who', states = 'day', data = `rownames<-`(meta, NULL)),
  rows_short = list(subjects = 'who', states = 'day', data = `rownames<-`(meta, NULL)[-1, ]), turned_rows = list(subjects = 'who', states = 'day', data = meta[n:1, ]) )
agree('ctf', who, counts = X, data = meta)
agree('ctf', each('counts', tables), subjects = meta$who, states = meta$day)
agree('ctf', takes('ctf', common), counts = X, subjects = 'who', states = 'day', data = meta)
agree('ctf', c(each('max_power_iters', stats::setNames(numbers[names(numbers) != 'many'], paste('power', setdiff(names(numbers), 'many')))), each('n_starts', stats::setNames(numbers, paste('starts', names(numbers)))), each('n_axes', list(five = 5, seven = 7)),
  list(full = list(counts = X + 1L), object = list(counts = moxi_object(X, data = meta), data = NULL), few = list(counts = X[, 1:3], n_axes = 5), big_text = list(counts = `colnames<-`(X, c('b', 'A', 'a', 'B', 5:9, '10', '_', 'Z'))))), counts = X, subjects = 'who', states = 'day', data = meta)
twins <- X; twins[, 2] <- twins[, 5]; twins[, 7] <- twins[, 5]
agree('ctf', list(twins = list(counts = twins)), subjects = meta$who, states = meta$day)

# count_ord(), whose methods are now all the core's.
agree('count_ord', list(rpca = list(method = 'rpca'), name = list(method = 'Robust Aitchison PCA', n_axes = 2, distances = TRUE), phylo = list(method = 'rpca_phylo', tree = tree), gemelli = list(method = 'deicode', max_iters = 9), groups = list(method = 'rpca', groups = 'two', data = meta), split = list(method = 'rpca', split = 'two', data = meta)), counts = X)
