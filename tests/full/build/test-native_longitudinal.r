# Samples of subjects over time, and dysbiosis scores, as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Family B7, as built").
source('../native_forms.r', local = TRUE)
expect_true(all(c('first_differences', 'first_distances', 'volatility', 'nmit', 'dysbiosis_score') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 6 subjects at 4 days, 5 features.
n <- 24L; D <- 5L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
meta <- data.frame(
  row.names = rownames(X), day = rep(c(1, 3, 7, 20), 6), id = rep(paste0('p', 6:1), each = 4), arm = rep(c('b', 'a'), each = 12), sex = rep(c('m', 'f', 'm'), each = 8), v = ((1:n * 37) %% 53) / 4,
  gap = replace(((1:n * 17) %% 23) / 2, 5L, NA), hole = replace(rep(paste0('p', 1:6), each = 4), 7L, NA), days = rep(1:4, 6), same = 2, few = rep(c(1, 1, 2, 3), 6), stringsAsFactors = FALSE )
meta$fac  <- factor(meta$id, levels = c('p3', 'none', paste0('p', c(1, 2, 6, 5, 4))))
meta$num  <- rep(c(10, 9, 2.5, 1, 0, -1), each = 4)
meta$when <- as.Date('2024-02-01') + meta$day
meta$lost <- replace(meta$day, 3L, NA)
dm   <- bray(X)
v    <- stats::setNames(meta$v, rownames(X))
turned <- function (x) x[rev(seq_len(nrow(x))), , drop = FALSE]

xs <- c(native_tables(X), native_objects(X, meta), list(
  column = 'v', gaps = 'gap', words = 'id', factor = 'fac', none = 'z', na = NA_character_, two = c('v', 'gap'), values = unname(v), named = rev(v), twice = stats::setNames(v, rep('a', n)), blank = stats::setNames(v, replace(names(v), 2L, '')),
  shannon = shannon(X), ints = 1:n, na_values = rep(NA_real_, n), one_na = replace(v, 1L, NA), few = v[1:5], empty = numeric(0), date = meta$when, inf = replace(v, 2L, Inf), flags = v > 5 ))
vars <- c(as.list(stats::setNames(nm = names(meta))), list(
  values = meta$id, numbers = meta$num, named = stats::setNames(meta$id, rev(rownames(X))), factor = meta$fac, few = meta$id[1:3], lost = 'z', null = NULL, na = NA, list = list(1), dates = meta$when, flags = meta$arm == 'a', day_values = meta$day, one = 3, all_na = rep(NA, n) ))
datas <- list(meta = meta, turned = turned(meta), bare = `rownames<-`(meta, NULL), few = meta[-1L, ], more = rbind(meta, extra = meta[1L, ]), matrix = as.matrix(meta[c('day', 'num', 'v')]), list = as.list(meta), null = NULL, text = 'a',
              sample = cbind(.sample = rownames(meta), `rownames<-`(meta, NULL)))

for (fn in c('first_differences', 'volatility')) {
  boots <- if (fn == 'volatility') list(n_bootstraps = 20)
  with  <- function (...) c(list(fn), list(...), boots)
  agree(lapply(xs, function (x) with(x = x, subjects = 'id', states = 'day', data = meta)), info = fn)
  agree(lapply(xs, function (x) with(x = x, subjects = meta$id, states = meta$day)), info = fn)
  for (a in c('subjects', 'states')) for (x in list('v', X, v)) if (fn != 'volatility' || is.null(dim(x)))
    agree(native_cases(fn, c(list(x = x, subjects = 'id', states = 'day', data = meta), boots), a, vars), info = paste(fn, a))
  agree(native_cases(fn, c(list(x = v, subjects = meta$id, states = meta$day), boots), 'subjects', vars), info = fn)
  agree(lapply(datas, function (d) with(x = 'v', subjects = 'num', states = 'day', data = d)), info = fn)
  agree(lapply(datas, function (d) with(x = v, subjects = 'num', states = 'day', data = d)), info = fn)
  agree(lapply(c(vars[!names(vars) %in% c('list', 'one')], list(many = 1:n)), function (s) with(x = 'v', subjects = 'id', states = 'day', data = meta, split = s)), info = fn)
  agree(lapply(list(arm = 'arm', gap = 'hole', sex = meta$sex), function (s) with(x = v, subjects = meta$id, states = meta$day, split = if (length(s) == 1L) meta[[s]] else s)), info = fn)
  agree(lapply(list(arm = 'arm', sex = 'sex', hole = 'hole'), function (s) with(x = v, subjects = 'hole', states = 'lost', data = meta, split = s)), info = fn)
  agree(list(none = list(fn), x = list(fn, x = v), subjects = list(fn, x = v, states = meta$day), states = list(fn, x = v, subjects = meta$id), same = with(x = 'v', subjects = 'day', states = 'day', data = meta)), info = fn)
  agree(native_cases(fn, c(list(x = 'v', subjects = 'id', states = 'day', data = meta), boots), 'seed'), info = fn)
}
tables <- native_tables(X)
agree(lapply(native_turned(tables), function (x) list('first_differences', x = x, subjects = 'id', states = 'day', data = meta, margin = 2L, norm = 'percent')))
agree(lapply(stats::setNames(nm = c(NORMS$id, 'x', 'cl')), function (m) list('first_differences', x = X, subjects = 'id', states = 'day', data = meta, norm = m)))
agree(lapply(list(arm = 'arm', hole = 'hole'), function (s) list('first_differences', x = t(X), margin = 2L, subjects = 'id', states = 'day', data = meta, split = s, norm = 'clr')))
for (a in c('baseline', 'replicates', 'margin', 'pseudocount')) agree(native_cases('first_differences', list(x = X, subjects = 'id', states = 'day', data = meta, norm = 'log'), a), info = a)
agree(unlist(lapply(list(1, 20, 7L, 2, c(a = 3)), function (b) list(x = list('first_differences', x = v, subjects = 'id', states = 'day', data = meta, baseline = b), dm = list('first_distances', dm = dm, subjects = 'id', states = 'day', data = meta, baseline = b))), recursive = FALSE))
for (r in c('error', 'drop', 'random', 'rand', 'DROP', 'x', 'r')) agree(list(
  table = list('first_differences', x = X, subjects = 'id', states = 'few', data = meta, replicates = r, seed = 7L), gap = list('first_differences', x = 'gap', subjects = 'id', states = 'few', data = meta, replicates = r),
  arms = list('first_differences', x = X, subjects = 'arm', states = 'day', data = meta, replicates = r, seed = 2), dm = list('first_distances', dm = dm, subjects = 'sex', states = 'day', data = meta, replicates = r, seed = 3, baseline = 3)), info = r)
agree(list(duplicate = list('first_differences', x = `colnames<-`(X, c('sample', 'state', 'a', 'a', 'b')), subjects = 'id', states = 'day', data = meta)))

# volatility() ----------------------------------------------------------------
agree(native_cases('volatility', list(x = 'v', subjects = 'id', states = 'day', data = meta, n_bootstraps = 10), 'groups', vars))
agree(native_cases('volatility', list(x = 'gap', subjects = NULL, states = 'day', data = meta, n_bootstraps = 10, split = 'sex'), 'groups', vars[c('arm', 'id', 'hole', 'null', 'fac')]))
for (a in c('conf_level', 'n_bootstraps')) agree(native_cases('volatility', list(x = 'gap', subjects = 'id', states = 'day', groups = 'arm', data = meta, n_bootstraps = 9), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), 'numbers')]), info = a)

# first_distances() and dysbiosis_score() ------------------------------------
dms <- list(bray = dm, bare = bray(unname(X)), matrix = as.matrix(dm), square = unname(as.matrix(dm)), clustered = bray(X, clust = 'average'), euclid = stats::dist(X), frame = as.data.frame(as.matrix(dm)), one = stats::dist(1), two = stats::dist(X[1:2, ]),
            nan = replace(dm, 3L, NaN), na = replace(dm, 1:4, NA), table = X, null = NULL, text = 'a', vector = 1:4)
agree(lapply(dms, function (d) list('first_distances', dm = d, subjects = 'id', states = 'day', data = meta)))
agree(lapply(dms, function (d) list('first_distances', dm = d, subjects = meta$id, states = meta$day)))
for (a in c('subjects', 'states')) agree(native_cases('first_distances', list(dm = dm, subjects = 'id', states = 'day', data = meta), a, vars), info = a)
agree(lapply(vars[c('arm', 'sex', 'hole', 'id', 'fac', 'null', 'lost', 'all_na')], function (s) list('first_distances', dm = dm, subjects = 'id', states = 'day', data = meta, split = s)))
agree(list(none = list('first_distances'), dm = list('first_distances', dm = dm), seed = list('first_distances', dm = dm, seed = 'a')))

score <- function (...) c(list('dysbiosis_score'), list(...))
agree(lapply(dms, function (d) score(dm = d, groups = 'arm', control = 'a', data = meta)))
agree(lapply(dms, function (d) score(dm = d, groups = meta$arm, control = 'b', subjects = meta$id)))
agree(lapply(vars, function (g) score(dm = dm, groups = g, control = 'p3', data = meta)))
agree(lapply(vars, function (g) score(dm = dm, groups = 'arm', control = 'a', data = meta, subjects = g)))
agree(lapply(list(name = 'p1', named = c(x = 'p2'), factor = factor('p3', levels = c('q', 'p3')), number = 1, na = NA, two = c('p1', 'p2'), none = character(0), null = NULL, list = list('p1'), empty = 'none', lost = 'p9'), function (k) score(dm = dm, groups = 'fac', control = k, data = meta)))
agree(lapply(list(ten = 10, text = '10', whole = 10L, low = 2.5, minus = -1), function (k) score(dm = dm, groups = 'num', control = k, data = meta, average = 'mean')))
for (a in c('quantile', 'average')) agree(native_cases('dysbiosis_score', list(dm = dm, groups = 'arm', control = 'a', data = meta), a, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (a == 'quantile') 'numbers')]), info = a)
agree(c(lapply(vars[c('sex', 'hole', 'id', 'null', 'arm', 'lost')], function (s) score(dm = dm, groups = 'arm', control = 'a', data = meta, split = s)),
        list(days = score(dm = dm, groups = 'arm', control = 'a', data = meta, subjects = 'id', split = 'days'), fac = score(dm = dm, groups = 'fac', control = 'p3', data = meta, split = 'days'), bare = score(dm = dms$square, groups = meta$arm, control = 'a', split = meta$days),
             none = score(), groups = score(dm = dm), control = score(dm = dm, groups = 'arm'), alone = score(dm = dm, groups = c('a', rep('b', n - 1)), control = 'a'), own = score(dm = dm, groups = 'id', control = 'p1', subjects = 'id', data = meta))))

# nmit() ----------------------------------------------------------------------
agree(lapply(c(tables, native_objects(X, meta)), function (x) list('nmit', counts = x, subjects = meta$id)))
agree(lapply(native_turned(tables), function (x) list('nmit', counts = x, subjects = 'id', data = meta, margin = 2L, clust = 'average')))
agree(native_cases('nmit', list(counts = X, data = meta), 'subjects', vars))
for (a in setdiff(names(formals(nmit)), c('counts', 'subjects', 'data'))) agree(native_cases('nmit', list(counts = X, subjects = 'id', data = meta), a), info = a)
agree(unlist(lapply(c('kendall', 'pearson', 'spearman', 'k', 'P'), function (m) list(f = list('nmit', counts = X, subjects = 'arm', data = meta, method = m), n = list('nmit', counts = X, subjects = 'fac', data = meta, method = m, matrix_norm = 'nuc', norm = 'clr'))), recursive = FALSE))
