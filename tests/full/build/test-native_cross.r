# The correlations between two tables, cross_assoc() and halla(), as the C core runs
# them by name (native_call(), R/native_call.r) against the R functions: the same
# object, its attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Family B7, as built"). test-native_assoc.r has
# assoc_spearman() and assoc_pearson(), of one table.
source('../native_forms.r', local = TRUE)
fns <- c('cross_assoc', 'halla')
expect_true(all(fns %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

n <- 24L
X <- matrix((1:(7L * n) * 7919L) %% 31L, n, 7L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:7)))
X[X < 6L] <- 0L
X[, 2L]   <- X[, 1L] + 1:3
meta <- data.frame(
  row.names = rownames(X), a = (1:n * 37) %% 11, b = replace((1:n * 17) %% 7, 4L, NA), whole = rep(1:4, 6), flag = rep(c(TRUE, FALSE), 12), same = 2, text = rep(c('u', 'v', 'w'), 8),
  gap = replace(rep(c('p', 'q'), 12), 6L, NA), stringsAsFactors = FALSE )
meta$when <- as.Date('2024-02-01') + 1:n
meta$fac  <- factor(meta$text, levels = c('w', 'none', 'v', 'u'))
Y      <- as.matrix(meta[c('a', 'whole', 'same')])
turned <- function (x) x[rev(seq_len(nrow(x))), , drop = FALSE]
tables <- native_tables(X)

for (fn in fns) {
  agree(lapply(tables, function (x) list(fn, x = x, y = Y)), info = fn)
  agree(lapply(native_turned(tables), function (x) list(fn, x = x, y = Y, margin = 2L, norm = 'none')), info = fn)
  agree(lapply(native_objects(X, meta), function (x) list(fn, x = x, y = 'a', data = meta)), info = fn)
  agree(lapply(stats::setNames(nm = NORMS$id), function (v) list(fn, x = X, y = Y, norm = v)), info = fn)
  agree(lapply(stats::setNames(nm = NORMS$id), function (v) list(fn, x = X, y = Y[, 1:2] + 1, y_norm = v)), info = fn)
  bad <- cbind(as.data.frame(X), words = 'a')
  agree(list(words = list(fn, x = bad, y = Y), two = list(fn, x = cbind(bad, more = 'b'), y = Y), flags = list(fn, x = as.data.frame(X > 9), y = Y), done = list(fn, x = normalize(X, 'percent'), y = Y, norm = 'clr'),
             minus = list(fn, x = -X, y = Y, norm = 'log'), none = list(fn, y = Y), no_y = list(fn, x = X)), info = fn)

  # `y` and `data`.
  ys <- c(native_tables(X[, 1:4]), native_objects(X, meta), list(
    name = 'a', names = c('a', 'b'), twice = c('a', 'a', 'a'), lost = 'z', losts = c('z', 'a', 'y'), word = 'text', na = NA_character_, none = character(0), frame = meta[c('a', 'b', 'flag')], turned = turned(Y),
    others = rbind(Y, extra = 1), few = Y[-1L, ], numbers = unname(Y[, 1]), named = turned(Y)[, 1L], factor = meta$fac, dates = meta$when, words = as.matrix(meta['text']), inf = replace(Y, 2L, Inf), nan = replace(Y, 2L, NaN),
    gone = replace(Y, 1:n, NA), one = cbind(a = c(1, rep(NA, n - 1))), few_left = cbind(a = c(1, 3, 2, rep(NA, n - 3)), b = 1:n), again = `rownames<-`(Y, rep('a', n)), unknown = `rownames<-`(Y, paste0('x', 1:n)),
    bare = `rownames<-`(meta, NULL)[c('a', 'whole')], empty = meta[0L], dist = stats::dist(1:7), flags = X > 9, list = list(1), number = 5, matrix_in = data.frame(a = I(Y))))
  # (An S4 table with nothing above zero, or cells given twice, as `y`: as.matrix()'s.)
  agree(native_cases(fn, list(x = X, data = meta), 'y', ys), info = fn)
  agree(native_cases(fn, list(x = unname(X)), 'y', ys), info = fn)
  datas <- list(meta = meta, turned = turned(meta), bare = `rownames<-`(meta, NULL), few = meta[-1L, ], more = rbind(meta, extra = meta[1L, ]), matrix = Y, list = as.list(meta), null = NULL, sample = cbind(.sample = rownames(meta), `rownames<-`(meta, NULL)),
                numbers = `rownames<-`(meta, 101:124), text = 'a')
  agree(native_cases(fn, list(x = X, y = 'a'), 'data', datas), info = fn)
  agree(native_cases(fn, list(x = unname(X), y = 'a'), 'data', datas), info = fn)
  for (arg in setdiff(names(formals(fn)), c('x', 'y', 'data', 'given', 'strata')))
    agree(native_cases(fn, list(x = X, y = c('a', 'b'), data = meta), arg, NATIVE_BAD[setdiff(names(NATIVE_BAD), if (arg %in% c('alpha', 'fnr', 'max_freq', 'gini_tolerance')) 'numbers')]), info = paste(fn, arg))
  for (p in stats::p.adjust.methods) agree(list(p = list(fn, x = X, y = Y, p_adjust = p)), info = p)
}

agree(list(method = list('cross_assoc', x = X, y = Y, method = c(a = 'Pearson')), adjust = list('halla', x = X, y = Y, p_adjust = c(a = 'BY'), rank_by = c(b = 'average'), linkage = c(d = 'single'), method = c(e = 'pearson')),
           numbers = list('halla', x = X, y = Y, alpha = c(a = 0.1), fnr = c(b = 0.3)), limits = list('cross_assoc', x = X, y = Y, alpha = c(a = 0.1), min_samples = c(b = 4))))

# cross_assoc(): covariates, strata and permutations --------------------------
given <- list(
  name = 'whole', names = c('whole', 'text'), twice = c('whole', 'whole'), gaps = c('b', 'gap'), lost = c('z', 'y'), formula = ~ whole + text, inter = ~ whole * flag, dot = ~ ., two_sided = a ~ whole, text = '~ whole', none = ~ 1, basis = ~ log(whole), left = ~ nothing,
  same = 'same', values = (1:n)^2, named = stats::setNames((1:n)^2, rev(rownames(X))), matrix = Y[, 2, drop = FALSE], bare = unname(Y[, 1:2]), frame = turned(meta)[c('b', 'text')], factor = meta$fac, flags = meta$flag, few = 1:3, all = rep(NA_real_, n), list = list(1), number = 5,
  many = matrix((1:(n * 23) * 7919) %% 101, n), dates = 'when', empty = meta[0L], null = NULL )
for (m in c('spearman', 'pearson')) {
  agree(native_cases('cross_assoc', list(x = X, y = c('a', 'b'), data = meta, method = m), 'given', given), info = m)
  agree(native_cases('cross_assoc', list(x = X, y = Y, method = m), 'given', given), info = m)
}
agree(native_cases('cross_assoc', list(x = X, y = Y, method = 'kendall'), 'given', given[c('name', 'null')]))
strata <- list(name = 'text', gaps = 'gap', lost = 'z', values = meta$text, named = stats::setNames(meta$text, rev(rownames(X))), factor = meta$fac, dates = meta$when, na = rep(NA, n), few = 1:3, list = list(1), null = NULL, one = 'a')
perms  <- rbind(n:1, 1:n, c(2:n, 1L))
for (m in c('spearman', 'pearson', 'kendall')) for (p in list(0, 9, perms)) {
  agree(native_cases('cross_assoc', list(x = X, y = c('a', 'b'), data = meta, method = m, permutations = p), 'strata', strata), info = paste(m, length(p)))
  if (m != 'kendall') agree(native_cases('cross_assoc', list(x = X, y = 'a', data = meta, method = m, permutations = p, given = ~ b), 'strata', strata[c('null', 'gaps')]), info = m)
}
agree(list(rows = list('cross_assoc', x = X, y = Y, permutations = perms[, -1L]), again = list('cross_assoc', x = X, y = Y, permutations = perms * 0 + 1), sizes = list('cross_assoc', x = X, y = c('a', 'b'), data = meta, min_samples = 24)))

# halla() ---------------------------------------------------------------------
wide <- cbind(X, X + 1:2, X[, 1:3] * 2L)
colnames(wide) <- paste0('w', seq_len(ncol(wide)))
for (l in c('average', 'complete', 'single', 'weighted')) agree(list(
  best = list('halla', x = X, y = wide, linkage = l), mean = list('halla', x = X, y = wide, linkage = l, rank_by = 'average', norm = 'none', method = 'pearson'), gaps = list('halla', x = X, y = replace(wide, c(5, 40, 90), NA), linkage = l, fnr = 0.5),
  freq = list('halla', x = X, y = wide, linkage = l, max_freq = 0.2), one = list('halla', x = X[, 1L, drop = FALSE], y = wide, linkage = l, norm = 'none'), all = list('halla', x = X, y = wide, linkage = l, alpha = 0.99, gini_tolerance = 0, fnr = 0)), info = l)
