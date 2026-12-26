# Community types and source tracking as the C core runs them (native_call(),
# R/native_call.r) against the R functions: the same object, the same errors, warnings
# and messages (plans/core_call.md, "Parity is the test"). Random calls are in the
# validation tier's file of this name.

expect_true(all(c('dmm', 'enterotype', 'valencia', 'sourcetracker', 'feast') %in% native_functions()))

agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  cases <- lapply(stats::setNames(nm = names(args)), function (nm) { a <- args[[nm]]; c(list(fn), a, more[setdiff(names(more), names(a))]) })
  expect_identical(native_differ(cases), character(0), info = info)
}
each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))

n <- 18L
X <- matrix((1:(9L * n) * 104729L) %% 29L, n, 9L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:9))) * rep(c(0L, 1L, 4L), length.out = n)
X <- X + outer(seq_len(n) %% 3L, 1:9, function (a, b) (a * b) %% 5L) * 9L
X[X %% 7L == 0L] <- 0L
X[c(1, 4), ] <- X[c(1, 4), ] + 5L
tables <- list(
  ints = X, doubles = X + 0, flags = X > 9, bare = unname(X), no_rows = `rownames<-`(X, NULL), no_cols = `colnames<-`(X, NULL), na_rows = `rownames<-`(X, replace(rownames(X), 3L, NA)), same = `rownames<-`(X, replace(rownames(X), 3L, 'S01')), empty_name = `rownames<-`(X, replace(rownames(X), 3L, '')),
  same_cols = `colnames<-`(X, replace(colnames(X), 3L, 'f1')), na_cols = `colnames<-`(X, replace(colnames(X), 3L, NA)), one_col = X[, 1L, drop = FALSE], two_cols = X[, 1:2], one_row = X[1L, , drop = FALSE], two_rows = X[1:2, ], three_rows = X[1:3, ], constant = X * 0 + 3, zeros = X * 0, zero_row = replace(X, row(X) %in% c(5L, 8L), 0L),
  twins = X[rep(1:2, 9), ], frame = as.data.frame(X), missing = replace(X, 3L, NA), infinite = replace(X + 0, 3L, Inf), negative = replace(X, 3L, -1L), parts = X / 7, percent = normalize(X + 1, 'percent'), clr = suppressMessages(normalize(X, 'clr')), none = X[, 0L], no_row = X[0L, ], text = matrix('a', n, 2L), list = as.list(X[, 1L]), vector = X[, 1L], named = X[1L, ], null = NULL,
  object = moxi_object(X), huge = X * 2^30 )
if (requireNamespace('Matrix', quietly = TRUE)) { tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X)); tables$dgT <- methods::as(tables$dgC, 'TsparseMatrix') }
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
bad <- list(null = NULL, na = NA, zero = 0, less = -1, half = 1.5, text = 'a', two = c(1, 2), inf = Inf, big = 1e10)
tidy <- function (x, drop) x[!names(x) %in% drop]
turned <- list(turned = list(counts = t(X), margin = 2L), margin = list(margin = 2L), no_margin = list(margin = 3), cpus = list(cpus = 2L), no_cpus = list(cpus = 0))

# dmm() ======================================================================
agree('dmm', each('counts', tables), n_types = 1:2, max_iters = 50)
agree('dmm', c(
  turned, each('n_types', list(auto = 'auto', null = NULL, one = 1, more = c(4, 2, 2, 1), all = 18, over = 19, none = 0, half = 1.5, na = NA, text = 'a', empty = integer(0), inf = Inf, big = 1e10, named = c(a = 2), factor = factor(2))), each('criterion', list(bic = 'bic', aic = 'a', both = c('bic', 'aic'), all = c('laplace', 'aic', 'bic'), c_null = NULL)),
  each('n_starts', c(list(n_two = 2, n_five = 5L), bad)), each('max_iters', tidy(bad, 'null')), each('tol', c(list(t_big = 0.1), tidy(bad, 'zero'), list(t_zero = 0))), each('eta', c(list(e_one = 1), bad)), each('nu', c(list(n_one = 1), bad)), each('seed', list(s_one = 1, s_na = NA, s_null = NULL, s_text = 'a')), list(none = list(counts = NULL)) ),
  counts = X, n_types = 1:3, max_iters = 60, n_starts = 1)
agree('dmm', list(default = list(), few = list(counts = X[1:5, ]), apart = list(n_types = 6, n_starts = 3, counts = X[rep(1:4, 4), ])), counts = X, max_iters = 100)

# enterotype() ===============================================================
D <- bray(X)
agree('enterotype', each('x', tables), n_types = 2:3)
agree('enterotype', c(
  turned[c('cpus', 'no_cpus', 'no_margin')], each('n_types', list(auto = 'auto', null = NULL, two = 2, more = c(4, 2, 2), all = 17, over = 18, one = 1, half = 2.5, na = NA, text = 'a', empty = integer(0), inf = Inf)), each('ch', list(cen = 'centroids', part = 'm', both = c('centroids', 'medoids'), c_null = NULL)) ), x = X)
agree('enterotype', c(
  each('counts', c(tidy(tables, 'null'), list(turned = X[n:1, ], fewer = X[-1, ], others = `rownames<-`(X, letters[1:18])))), list(plain = list(), matrix = list(x = as.matrix(D)), no_names = list(x = stats::dist(unname(X)), counts = X), titled = list(x = stats::dist(X)), small = list(x = bray(X[1:3, ])), two = list(x = bray(X[1:2, ])), ordered = list(x = bray(X, clust = 'average'), counts = X),
    margin = list(counts = t(X), margin = 2), zero = list(x = bray(X) * 0))), x = D, n_types = 2:4)
agree('enterotype', list(turned = list(x = t(X), margin = 2L), auto = list(x = X[1:6, ]), three = list(x = X[1:3, ]), counts = list(x = X, counts = X), none = list()))

# valencia() =================================================================
V  <- mieco::valencia_centroids
xv <- matrix((1:(12 * 15) * 7919L) %% 31L * ((1:180) %% 3L), 12, 15, dimnames = list(paste0('w', 1:12), c(colnames(V)[c(1:9, 20, 40)], paste0('x', 1:4))))
xv[3, ] <- 0L; xv[7, 1:11] <- 0L; xv[7, 12:15] <- 5L
for (i in 1:2) agree('valencia', lapply(tables, function (x) { cn <- colnames(x); if (i == 2 && is.matrix(x) && ncol(x) > 3 && !is.null(cn)) colnames(x) <- replace(cn, 1:4, colnames(V)[1:4]); list(counts = x) }))
C2 <- V[c(3, 1, 9), 1:20]
agree('valencia', c(
  list(plain = list(), turned = list(counts = t(xv), margin = 2), one = list(counts = xv[1, ]), vector = list(counts = unname(xv[1, ])), cpus = list(cpus = 2), all = list(counts = xv[, 12:15])),
  each('centroids', list(few = C2, own = `rownames<-`(C2, c('a', 'II', 'b')), one = C2[1, , drop = FALSE], frame = as.data.frame(C2), csv = data.frame(sub_CST = rownames(C2), C2, stringsAsFactors = FALSE), csv_factor = data.frame(C2, sub_CST = factor(rownames(C2))), frame_bare = data.frame(C2, row.names = NULL), ints = round(C2 * 100) * 1L, zero = rbind(C2, z = 0),
    no_rows = unname(C2), no_cols = `colnames<-`(C2, NULL), same = C2[c(1, 1), ], same_cols = C2[, c(1, 1)], negative = -C2, na = replace(C2, 2, NA), text = matrix('a', 2, 2, dimnames = list(1:2, 3:4)), none = C2[0, ], c_null = NULL, vector = 1:3, list = list(1), flags = C2 > 0.1)),
  each('totals', list(same_t = rowSums(xv), more = rowSums(xv) + 5L, named = rev(rowSums(xv)), some = rowSums(xv)[-1], less = rowSums(xv) - 1 * (rowSums(xv) > 0), zeros_t = rowSums(xv) * 0, below = -rowSums(xv), t_na = replace(rowSums(xv), 1, NA), short = 1:3, t_text = letters[1:12], t_matrix = as.matrix(rowSums(xv)), wrong = stats::setNames(1:12 * 1000, letters[1:12]), bare = unname(rowSums(xv)) + 10, t_null = NULL)) ),
  counts = xv)

# sourcetracker(), feast() ===================================================
meta <- data.frame(row.names = rownames(X), env = rep(c('soil', 'gut', NA), n / 3), two = rep(c('soil', NA), n / 2), three = rep(c('b', 'a', 'c'), n / 3), num = rep(c(10, 9, NA), n / 3), flag = rep(c(TRUE, FALSE, NA), n / 3), same = rep(c('Unknown', NA), n / 2), none = NA, site = rep(c('x', 'y'), each = n / 2),
                   gap = replace(rep(c('x', 'y'), each = n / 2), c(2, 9), NA), when = as.Date(c('2024-01-02', '2023-02-01', NA)), stringsAsFactors = FALSE)
meta$fac   <- factor(meta$env, levels = c('soil', 'none', 'gut'))
meta$level <- addNA(meta$fac)
sources <- c(
  each('sources', c(stats::setNames(nm = c('env', 'two', 'three', 'num', 'flag', 'same', 'none', 'when', 'fac', 'lost')), list(values = meta$env, factor = meta$fac, named = stats::setNames(rev(meta$env), rev(rownames(X))), short = meta$env[-1], s_null = NULL, s_na = NA, list = as.list(meta$env), matrix = as.matrix(meta$env)))),
  list(none = list(data = meta), bare = list(sources = meta$env, data = NULL), no_data = list(sources = 'env', data = NULL), text = list(sources = 'env', data = as.matrix(meta[c('env', 'two')])), vector = list(data = meta$env), few = list(data = meta[-(1:4), ]), turned = list(counts = t(X), margin = 2L), margin = list(margin = 2L), no_margin = list(margin = 3), cpus = list(cpus = 2), no_cpus = list(cpus = 0)),
  each('seed', list(seed_one = 1, seed_less = -4, seed_na = NA, seed_text = 'a')), each('split', list(split = 'site', split_values = meta$site, split_gap = 'gap', split_three = 'three', split_lost = 'lost')) )
quick <- list(n_restarts = 2L, n_burnin = 3L, depth = 20L)
for (loo in c(FALSE, TRUE)) do.call(agree, c(list('sourcetracker', each('counts', tables), sources = rep(c('b', 'a', NA), n / 3), loo = loo), quick))
do.call(agree, c(list('sourcetracker', sources, counts = X, sources = 'env', data = meta), quick))
do.call(agree, c(list('sourcetracker', sources, counts = X, sources = 'env', data = meta, loo = TRUE, features = TRUE), quick))
do.call(agree, c(list('sourcetracker', c(
  each('depth', c(list(d_null = NULL, d_more = 1e5, d_mid = 400), tidy(bad, 'null'))), each('sink_depth', c(list(s_null = NULL, s_more = 1e5, s_mid = 60, s_as = 20, s_1000 = 1000), tidy(bad, 'null'))), each('alpha1', c(list(a_two = 0.5), bad)), each('alpha2', bad), each('beta', bad), each('n_restarts', bad), each('n_draws', c(list(n_three = 3), bad[names(bad) != 'big'])), each('n_draws', bad['big']),
  each('n_burnin', bad), each('thin', c(list(thin_three = 3), bad)), each('loo', bad), each('features', c(list(f_true = TRUE), bad)), list(thinned = list(n_draws = 3, thin = 2, n_burnin = 0, features = TRUE), no_alpha = list(alpha1 = 0, depth = NULL), zero_source = list(counts = replace(X, row(X) %% 3L == 1L, 0L), depth = NULL), zero_alpha = list(counts = replace(X, row(X) %% 3L == 1L, 0L), depth = NULL, alpha1 = 0), many = list(n_restarts = 1e6, n_draws = 1e4)) ),
  counts = X, sources = 'env', data = meta), quick))
agree('sourcetracker', list(default = list(depth = NULL), full = list(depth = 50, sink_depth = NULL, n_restarts = 3)), counts = X, sources = 'env', data = meta)
agree('feast', each('counts', tables), sources = rep(c('b', 'a', NA), n / 3))
agree('feast', sources, counts = X, sources = 'env', data = meta)
agree('feast', sources, counts = X, sources = 'env', data = meta, environments = TRUE, depth = 30)
agree('feast', c(each('depth', c(list(d_mid = 60, d_more = 1e5), bad)), each('environments', c(list(e_true = TRUE), bad)), each('max_iters', c(list(i_five = 5), tidy(bad, 'big'))), each('tol', c(list(t_big = 0.5), bad)),
  list(zero_sinks = list(counts = replace(X, row(X) %in% c(3L, 6L), 0L)), all_sinks = list(counts = replace(X, row(X) %% 3L == 0L, 0L)), zero_source = list(counts = replace(X, row(X) == 4L, 0L)), sinks_depth = list(depth = 150), unknown = list(counts = `rownames<-`(X, replace(rownames(X), 1, 'Unknown')), data = NULL, sources = meta$env))), counts = X, sources = 'env', data = meta)
moxi <- moxi_object(X, data = meta)
agree('sourcetracker', list(object = list(), split = list(split = 'site')), counts = moxi, sources = 'env', depth = 20, n_restarts = 2)
agree('feast', list(object = list(), split = list(split = 'site'), depth = list(depth = 20)), counts = moxi, sources = 'env')

# What sizes memory has an upper bound, before anything is allocated.
agree('dmm', each('n_starts', list(a = 2e6, b = 1e6 + 1)), counts = X, n_types = 1)
agree('sourcetracker', list(passes = list(n_burnin = 2e8), thin = list(n_draws = 2000, thin = 1e6), draws = list(n_restarts = 1e4, n_draws = 1e5), cells = list(n_restarts = 1e4, n_draws = 5000)), counts = X, sources = rep(c('a', 'b', NA), n / 3), depth = NULL)
