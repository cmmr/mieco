# The functions that learn groups from a table, as the C core runs them
# (native_call(), R/native_call.r) against the R functions: the same object, the same
# errors, warnings and messages (plans/core_call.md, "Parity is the test").
# Random calls are in the validation tier's file of this name.

FNS <- c('lda', 'plsda', 'oplsda', 'splsda', 'splsda_tune')
expect_true(all(FNS %in% native_functions()))

n <- 24L
X <- matrix((1:(12L * n) * 104729L) %% 97L, n, 12L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:12))) * rep(c(1L, 4L, 40L), each = n)
X[X %% 5L == 0L] <- 0L
X[, 1:3] <- X[, 1:3] + 60L * (seq_len(n) %% 3L)
meta <- data.frame(
  row.names = rownames(X),
  two  = rep(c('skin', 'gut'), n / 2), three = rep(c('b', 'a', 'c'), n / 3), site = rep(c('gut', 'skin'), each = n / 2), day = rep(1:3, each = n / 3) / 3, one = 'x', own = rownames(X),
  used = rep(c(TRUE, FALSE), n / 2), when = as.Date('2024-02-28') + rep(c(2, 0), n / 2), gap = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA), fold = rep(1:4, n / 4), again = rep(c('p', 'q'), c(10, 14)), stringsAsFactors = FALSE )
meta$`Body Site` <- meta$site
meta$fac   <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord   <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level <- addNA(factor(meta$gap))

agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list(fn), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))
quick <- function (fn) if (fn == 'splsda_tune') list(n_features = c(2, 5), n_repeats = 2L, n_axes = 2L) else list()

# Tables, groups and the arguments that all have ============================
tables <- list(
  ints = X, doubles = X + 0, flags = X > 9, bare = unname(X), no_rows = `rownames<-`(X, NULL), no_cols = `colnames<-`(X, NULL), na_rows = `rownames<-`(X, replace(rownames(X), 3L, NA)), same = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  one_col = X[, 1L, drop = FALSE], two_cols = X[, 1:2], one_row = X[1L, , drop = FALSE], two_rows = X[1:2, ], three_rows = X[1:3, ], constant = X * 0 + 3, zeros = X * 0, some_constant = cbind(X, k = 7), twins = cbind(X, k = X[, 1L]), wide = cbind(X, `colnames<-`(X %% 7L, paste0('g', 1:12))),
  by_group = cbind(X[, 1:3], k = match(meta$three, letters)), frame = as.data.frame(X), missing = replace(X, 3L, NA), infinite = replace(X + 0, 3L, Inf), negative = replace(X, 3L, -1L), parts = X / 7, clr = suppressMessages(normalize(X, 'clr')), empty = replace(X, row(X) %in% c(5L, 7L), 0L),
  vector = X[, 1L], none = X[, 0L], no_row = X[0L, ], text = matrix('a', n, 2L), list = as.list(X[, 1L]), null = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
groups <- c(
  each('groups', c(stats::setNames(nm = c('two', 'three', 'site', 'day', 'one', 'own', 'used', 'when', 'gap', 'Body Site', 'fac', 'ord', 'level', 'lost')), list(values = meta$two, numbers = meta$day, factor = meta$fac, short = meta$two[-1], named = stats::setNames(rev(meta$three), rev(rownames(X))), null = NULL, na = NA, list = as.list(meta$two), matrix = as.matrix(meta$two)))),
  list(none = list(), bare = list(groups = meta$two, data = NULL), no_data = list(groups = 'two', data = NULL), text = list(groups = 'two', data = as.matrix(meta[c('two', 'three')])), vector = list(groups = meta$two, data = meta$two), turned = list(groups = 'two', counts = t(X), margin = 2L), margin = list(groups = 'two', margin = 2L), no_margin = list(groups = 'two', margin = 3), fewer = list(groups = 'two', data = meta[-(1:4), ]), more = list(groups = 'two', counts = X[-3L, ])) )
norms <- c(each('norm', stats::setNames(nm = c(NORM_NAMES, 'tss', 'zz', 'c'))), list(
  pseudo = list(norm = 'clr', pseudocount = 2), pseudo_int = list(norm = 'log', pseudocount = 1L), pseudo_none = list(pseudocount = 1), pseudo_zero = list(norm = 'clr', pseudocount = 0), pseudo_text = list(norm = 'clr', pseudocount = 'a'), norm_na = list(norm = NA), norms = list(norm = c('none', 'clr')) ))
common <- c(each('cpus', list(cpus_no = 0, cpus_two = 2L)), each('scale', list(scale_no = FALSE, scale_na = NA, scale_one = 1)), each('n_axes', list(axes_one = 1, axes_many = 20, axes_no = 0, axes_half = 1.5, axes_null = NULL, axes_text = 'a', axes_inf = Inf)))
takes <- function (fn, args) Filter(function (a) all(names(a) %in% names(formals(fn))), args)
for (fn in FNS) {
  do.call(agree, c(list(fn, each('counts', tables[!names(tables) %in% c('one_row', 'two_rows', 'three_rows', 'no_row')]), groups = meta$two, info = fn), quick(fn)))
  do.call(agree, c(list(fn, takes(fn, groups), counts = X, data = meta, info = fn), quick(fn)))
  do.call(agree, c(list(fn, takes(fn, c(norms, common)), counts = X, groups = 'two', data = meta, info = fn), quick(fn)))
}
moxi <- moxi_object(X, data = meta)
for (fn in FNS) do.call(agree, c(list(fn, list(object = list(groups = 'two')), counts = moxi, info = fn), quick(fn)))

# `split`.
for (fn in setdiff(FNS, 'splsda_tune')) agree(fn, takes(fn, list(
  site = list(split = 'site'), values = list(split = meta$again), again = list(split = 'again', groups = 'site'), gap = list(split = 'gap'), own = list(split = 'own'), three = list(split = 'three'), lost = list(split = 'lost'), norm = list(split = 'site', norm = 'clr'), axes = list(split = 'site', n_axes = 1))),
  counts = X[, 1:4], groups = 'two', data = meta, info = fn)

# lda() ======================================================================
agree('lda', each('prior', list(
  even = c(0.5, 0.5), uneven = c(0.2, 0.8), whole = c(1, 1), one = 1, three = c(0.3, 0.3, 0.4), named = c(skin = 0.3, gut = 0.7), wrong = c(skin = 0.3, x = 0.7), twice = c(gut = 0.3, gut = 0.7), na = c(NA, 0.5), zero = c(0, 1), near = c(0.5, 0.500005), text = c('a', 'b'), matrix = matrix(c(0.5, 0.5), 1), null = NULL)),
  counts = X, groups = 'two', data = meta)
agree('lda', list(few = list(counts = X[1:14, ]), fewer = list(counts = X[1:3, 1:2], groups = c('a', 'b', 'a'), data = NULL), all_own = list(groups = 'own'), same_means = list(counts = rbind(X[1:12, 1:4], unname(X[1:12, 1:4]) + 0), groups = rep(c('a', 'b'), each = 12), data = NULL)), counts = X, groups = 'two', data = meta)

# oplsda() ===================================================================
agree('oplsda', each('n_orthogonal', list(none = 0, two = 2L, many = 50, half = 0.5, less = -1, na = NA, text = 'a', null = NULL)), counts = X, groups = 'two', data = meta)
agree('oplsda', list(two_cols = list(counts = X[, 1:2], n_orthogonal = 3), rank = list(counts = cbind(X[, 1:2], X[, 1:2] * 2L), n_orthogonal = 3)), groups = meta$two)

# splsda() ===================================================================
agree('splsda', c(
  each('n_features', list(one = 1, two = c(3, 5), three = c(3, 5, 2), many = 100, huge = 1e10, half = 1.5, none = 0, less = -1, na = NA, inf = Inf, text = 'a', empty = integer(0), null = NULL, list = list(1), factor = factor(1))),
  list(axes = list(n_features = 4, n_axes = 3), both = list(n_features = c(4, 3), n_axes = 2), not_both = list(n_features = c(4, 3), n_axes = 3)),
  each('max_iters', list(it_one = 1, it_two = 2L, it_none = 0, it_half = 1.5, it_na = NA, it_text = 'a')), each('tol', list(tol_big = 0.5, tol_none = 0, tol_na = NA, tol_text = 'a', tol_two = c(1, 2)))),
  counts = X, groups = 'three', data = meta)

# splsda_tune() ==============================================================
agree('splsda_tune', c(
  each('prediction', list(p_max = 'max', p_cen = 'centroids', p_mah = 'mahalanobis', p_part = 'Cent', p_m = 'm', p_no = 'x', p_empty = '', p_na = NA_character_, p_two = c('max', 'centroids'), p_null = NULL, p_factor = factor('max'))),
  each('measure', list(m_ber = 'ber', m_all = 'overall', m_o = 'O', m_no = 'x', m_na = NA)),
  each('n_features', list(one = 1, list_one = list(1:3), list_two = list(c(5, 1, 5), 2), list_three = list(1, 2, 3), list_none = list(), list_text = list('a'), none = 0, unsorted = c(9, 2, 100))),
  each('n_axes', list(ax_null = NULL, ax_one = 1, ax_three = 3, ax_no = 0, ax_text = 'a')), each('alpha', list(a_half = 0.5, a_none = 0, a_one = 1, a_na = NA, a_text = 'a', a_named = c(x = 0.2))),
  each('n_folds', list(k_auto = 'auto', k_null = NULL, k_two = 2, k_three = 3L, k_most = 24, k_more = 25, k_ten = 10, k_nine = 9, k_one = 1, k_text = 'a')),
  each('n_repeats', list(r_one = 1, r_four = 4, r_none = 0, r_text = 'a')), each('seed', list(s_one = 1, s_less = -5, s_null = NULL, s_text = 'a', s_half = 1.5)),
  each('folds', list(f_col = 'fold', f_values = meta$three, f_when = 'when', f_gap = 'gap', f_one = 'one', f_own = 'own', f_lost = 'lost', f_factor = 'fac', f_matrix = cbind(meta$fold, rev(meta$fold), rep(1:2, 12)), f_text = cbind(meta$three, meta$two), f_frame = data.frame(a = meta$fold, b = meta$used), f_mixed = data.frame(a = meta$fold, b = meta$three),
    f_factors = data.frame(a = meta$fac), f_short = cbind(1:3), f_empty = matrix(0, n, 0), f_na = cbind(replace(meta$fold, 3, NA)), f_uneven = rep(1:2, c(23, 1)))),
  each('max_iters', list(it_one = 1, it_none = 0)), each('tol', list(tol_big = 0.5, tol_none = 0)) ),
  counts = X, groups = 'three', data = meta, n_features = c(2, 5), n_repeats = 2L)
agree('splsda_tune', list(small = list(counts = X[1:8, ], groups = 'two'), tiny = list(counts = X[1:4, ], groups = 'two'), rare = list(groups = replace(meta$two, 1:3, 'z')), four = list(n_repeats = 4, n_axes = 3, groups = 'three', prediction = 'mahalanobis')), counts = X, data = meta, n_features = 2, n_repeats = 1)

# diablo(), diablo_tune() ====================================================
expect_true(all(c('diablo', 'diablo_tune') %in% native_functions()))
A <- X[, 1:7]
B <- `colnames<-`(X[, 12:4] * 3L + 1L, paste0('m', 1:9)) %% 50L
C <- `rownames<-`((X[, 2:6] * 7L) %% 11L, NULL)
bl <- list(genes = A, metab = B)
blocks <- list(
  two = bl, three = list(genes = A, metab = B, 'x y' = X[, 5:8] / 3), one = list(A = A), bare = unname(bl), some = list(genes = A, B), twice = list(a = A, a = B), y = list(a = A, Y = B), turned_rows = list(a = A, b = B[n:1, ]), no_rows = list(a = A, b = C), none_rows = list(C, C + 1), fewer = list(a = A, b = B[-1, ]), fewer_bare = list(a = unname(A), b = unname(B)[-1, ]),
  others = list(a = A, b = `rownames<-`(B, rev(LETTERS)[1:24])), same = list(a = A, b = `rownames<-`(B, rownames(B)[c(1, 1:23)])), same_first = list(a = `rownames<-`(A, rownames(A)[c(1, 1:23)]), b = B), frame = list(a = as.data.frame(A), b = B), text = list(a = A, b = matrix('a', n, 2)), null = list(a = A, b = NULL), missing = list(a = A, b = replace(B, 3, NA)),
  infinite = list(a = A, b = replace(B + 0, 3, Inf)), zeros = list(a = A, b = B * 0), constant = list(a = A * 0 + 1, b = B * 0), some_constant = list(a = cbind(A, k = 1), b = B), one_col = list(a = A, b = B[, 1, drop = FALSE]), one_row = list(a = A[1, , drop = FALSE], b = B[1, , drop = FALSE]), negative = list(a = A, b = -B),
  matrix = A, frames = as.data.frame(A), empty = list(), nothing = NULL, vector = 1:3, clr = list(a = suppressMessages(normalize(A, 'clr')), b = B), object = list(a = moxi_object(A), b = B) )
if (requireNamespace('Matrix', quietly = TRUE)) blocks$sparse <- list(a = Matrix::Matrix(A, sparse = TRUE), b = B)
if (requireNamespace('slam', quietly = TRUE)) blocks$slam <- list(a = slam::as.simple_triplet_matrix(A), b = B)
settings <- c(
  each('norm', list(n_one = 'clr', n_two = c('clr', 'none'), n_list = list('log', 'percent'), n_named = c(metab = 'chord', genes = 'clr'), n_wrong = c(genes = 'clr', x = 'none'), n_three = rep('none', 3), n_no = 'zz', n_na = NA, n_null = NULL, n_list_null = list(NULL, 'clr'), n_tmm = 'tmm', n_number = 1)),
  each('scale', list(s_no = FALSE, s_two = c(TRUE, FALSE), s_list = list(FALSE, NULL), s_na = NA, s_text = 'a')), each('margin', list(m_two = c(1, 1), m_no = 3, m_list = list(1L, 1), m_other = 2)),
  list(pc = list(norm = 'clr', pseudocount = 2), pcs = list(norm = 'clr', pseudocount = c(1, 0.5)), pc_auto = list(norm = 'clr', pseudocount = list('auto', 3)), pc_auto2 = list(norm = 'log', pseudocount = c('auto', 'auto')), pc_no = list(norm = 'clr', pseudocount = 0), turned = list(counts = list(genes = t(A), metab = B), margin = c(2, 1)), turned_both = list(counts = list(genes = t(A), metab = t(B)), margin = 2),
       parts = list(counts = list(a = A / 800, b = (B + 0) / 7e4), norm = 'log'), wide = list(counts = list(a = A * 1000, b = B / 1e4), norm = 'log')),
  each('design', list(d_full = 'full', d_null = 'null', d_part = 'F', d_no = 'x', d_one = 1, d_none = 0, d_more = 2, d_na = NA_real_, d_lgl = NA, d_matrix = matrix(c(0, 0.5, 0.5, 0), 2), d_named = matrix(c(0, 0.5, 0.5, 1), 2, dimnames = list(c('metab', 'genes'), c('metab', 'genes'))), d_names = matrix(0.5, 2, 2, dimnames = list(1:2, 1:2)), d_half = matrix(0.5, 2, 2, dimnames = list(1:2, NULL)), d_skew = matrix(c(0, 0.5, 0.4, 0), 2),
    d_near = matrix(c(0, 0.5, 0.5 + 1e-9, 0), 2), d_big = matrix(2, 2, 2), d_inf = matrix(Inf, 2, 2), d_three = matrix(0, 3, 3), d_vector = c(0, 1), d_int = matrix(1L, 2, 2), d_frame = data.frame(a = 0:1, b = 1:0), d_null_value = NULL)) )
short <- list(diablo = list(), diablo_tune = list(n_features = c(2, 5), n_repeats = 2L, n_axes = 2L))
for (fn in names(short)) {
  do.call(agree, c(list(fn, each('counts', blocks), groups = meta$two, info = fn), short[[fn]]))
  do.call(agree, c(list(fn, settings, counts = bl, groups = 'two', data = meta, info = fn), short[[fn]]))
  do.call(agree, c(list(fn, takes(fn, groups[!names(groups) %in% c('turned', 'margin', 'no_margin', 'more')]), counts = bl, data = meta, info = fn), short[[fn]]))
}
counts_of <- list(one = 3, vector = c(3, 5), list = list(3, 5), lists = list(c(3, 2), 5), named = list(metab = 3, genes = 5), some = list(NULL, 4), wrong = list(a = 3, b = 5), three = list(1, 2, 3), three_axes = c(3, 2, 1), uneven = list(c(3, 2), c(4, 3, 2)), null = NULL, zero = 0, text = 'a', many = 100)
agree('diablo', each('n_features', counts_of), counts = bl, groups = 'three', data = meta)
agree('diablo', each('n_features', counts_of), counts = bl, groups = 'three', data = meta, n_axes = 2)
agree('diablo', c(each('n_axes', list(a_one = 1, a_many = 50, a_no = 0)), each('max_iters', list(i_one = 1, i_two = 2, i_no = 0)), each('tol', list(t_big = 0.5, t_no = 0)), list(cpus = list(cpus = 2L), few = list(counts = list(a = A[1:3, ], b = B[1:3, ]), groups = c('a', 'b', 'a'), data = NULL))), counts = bl, groups = 'three', data = meta)
agree('diablo_tune', c(
  each('n_features', c(counts_of, list(grids = list(list(1:2, 3), 2), grids_both = list(list(1:2, 3), list(5, 4)), grids_uneven = list(list(1:2, 3), list(5, 4, 3))))),
  each('prediction', list(p_max = 'max', p_cen = 'centroids', p_mah = 'mahalanobis', p_m = 'm')), each('vote', list(v_major = 'majority', v_w = 'W', v_no = 'x')), each('measure', list(m_all = 'overall', m_no = 1)),
  each('alpha', list(a_half = 0.5, a_no = 1)), each('n_repeats', list(r_one = 1, r_four = 4)), each('n_folds', list(k_two = 2, k_most = 24, k_many = 25)), each('seed', list(s_two = 2, s_no = 'a')), each('folds', list(f_col = 'fold', f_gap = 'gap', f_matrix = cbind(meta$fold, rep(1:2, 12)), f_one = 'one')), each('n_axes', list(x_one = 1, x_null = NULL)) ),
  counts = bl, groups = 'three', data = meta, n_repeats = 1L)

# What sizes memory has an upper bound, before anything is allocated.
agree('splsda_tune', list(axes = list(n_axes = 2e6), repeats = list(n_repeats = 1e10)), counts = X, groups = meta$two, n_features = 2)
agree('diablo_tune', list(axes = list(n_axes = 2e6), repeats = list(n_repeats = 2e6), combos = list(counts = `names<-`(rep(list(A), 8), letters[1:8]), n_features = 1:7, n_axes = 1L)), counts = bl, groups = meta$two, n_features = 2)
expect_error(diablo_tune(`names<-`(rep(list(A), 8), letters[1:8]), meta$two, n_features = 1:7, n_axes = 1L), 'more than 1,000,000 combinations')
