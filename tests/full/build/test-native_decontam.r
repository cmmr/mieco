# decontam(), decontam_not() and size_factors(), as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Family B7, as built").
source('../native_forms.r', local = TRUE)
expect_true(all(c('decontam', 'decontam_not', 'size_factors') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 24 samples, 8 features.
n <- 24L; D <- 8L
X    <- matrix((1:(D * n) * 7919L) %% 31L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
X[X > 20L] <- 0L; X[, 3L] <- 5L; X[, 4L] <- 0L; X[, 5L] <- c(3L, rep(0L, n - 1L)); X[1:6, 6L] <- 40:45
meta <- data.frame(
  row.names = rownames(X), neg = rep(c(TRUE, FALSE, FALSE), 8), conc = ((1:n * 37) %% 53 + 1) / 4, run = rep(c('b', 'a', 'c'), each = 8), small = rep(c('x', 'y'), c(4, 20)), one = rep(c('x', 'y'), c(1, 23)),
  unknown = replace(rep(c(TRUE, FALSE), 12), 5L, NA), zero = replace(1:n / 2, 3:4, c(0, NA)), hole = replace(rep(c('b', 'a'), each = 12), 7L, NA), all = TRUE, num = rep(c(10, 9, 2.5), each = 8), stringsAsFactors = FALSE )
meta$fac <- factor(meta$run, levels = c('c', 'none', 'a', 'b'))
gone  <- X; gone[c(2L, 5L), ] <- 0L
vars  <- c(as.list(stats::setNames(nm = names(meta))), list(
  flags = meta$neg, values = meta$conc, words = meta$run, named = stats::setNames(meta$neg, rev(rownames(X))), named_conc = stats::setNames(meta$conc, rev(rownames(X))), factor = meta$fac, few = c(TRUE, FALSE), lost = 'z', null = NULL,
  na = NA, all_na = rep(NA, n), list = list(1), whole = 1:n, inf = replace(meta$conc, 2L, Inf) ))
tables <- c(native_tables(X), native_objects(X, meta))

for (fn in c('decontam', 'decontam_not')) {
  agree(lapply(tables, function (x) list(fn, counts = x, neg = meta$neg)), info = fn)
  agree(lapply(native_turned(native_tables(X)), function (x) list(fn, counts = x, neg = 'neg', data = meta, margin = 2L, norm = 'none')), info = fn)
  agree(native_cases(fn, list(counts = gone, data = meta), 'neg', vars), info = fn)
  agree(native_cases(fn, list(counts = unname(X)), 'neg', vars), info = fn)
  for (a in c('margin', 'norm', 'cpus')) agree(native_cases(fn, list(counts = X, neg = 'neg', data = meta), a), info = paste(fn, a))
  agree(native_cases(fn, list(counts = X, neg = 'neg', data = meta), 'threshold', c(NATIVE_BAD, list(two = c(0.1, 0.5), three = c(0.1, 0.5, 0.2)))), info = fn)
  agree(lapply(list(turned = meta[n:1, ], bare = `rownames<-`(meta, NULL), few = meta[-1L, ], matrix = as.matrix(meta[c('neg', 'all')]), list = as.list(meta), text = 'a'), function (d) list(fn, counts = X, neg = 'neg', data = d)), info = fn)
  agree(lapply(stats::setNames(nm = c('Percent', 'NONE', 'per', 'clr')), function (m) list(fn, counts = X, neg = meta$neg, norm = m)), info = fn)
  agree(list(none = list(fn), counts = list(fn, counts = X), empty = list(fn, counts = X * 0, neg = meta$neg), again = list(fn, counts = normalize(X, 'clr') + 5, neg = meta$neg), scaled = list(fn, counts = normalize(X, 'percent'), neg = meta$neg), hell = list(fn, counts = normalize(X, 'hellinger'), neg = meta$neg)), info = fn)
}
methods <- c('auto', 'frequency', 'prevalence', 'combined', 'minimum', 'either', 'both')
for (m in methods) for (batch in list(NULL, 'run')) for (how in c('minimum', 'product', 'fisher'))
  agree(list(both = list('decontam', counts = X, conc = 'conc', neg = 'neg', batch = batch, data = meta, method = m, batch_combine = how), unknown = list('decontam', counts = gone, conc = 'conc', neg = 'unknown', batch = batch, data = meta, method = m, batch_combine = how, threshold = 0.4)), info = paste(m, how))
agree(lapply(stats::setNames(nm = methods), function (m) list('decontam', counts = X, conc = 'conc', data = meta, method = m)))
agree(lapply(stats::setNames(nm = methods), function (m) list('decontam', counts = X, neg = 'neg', data = meta, method = m, threshold = c(a = 0.1, b = 0.9))))
for (x in list(X, gone, unname(gone))) {
  agree(native_cases('decontam', list(counts = x, data = if (!is.null(rownames(x))) meta), 'conc', vars), info = 'conc')
  agree(native_cases('decontam', list(counts = x, data = if (!is.null(rownames(x))) meta, neg = meta$neg), 'batch', vars), info = 'batch')
}
agree(c(native_cases('decontam', list(counts = X, neg = meta$neg), 'method', c(NATIVE_BAD, list(all = methods, some = methods[1:2], upper = 'PREV', c = 'c', m = 'm', empty = ''))),
        native_cases('decontam', list(counts = X, neg = meta$neg, batch = meta$run), 'batch_combine', c(NATIVE_BAD, list(all = c('minimum', 'product', 'fisher'), p = 'P')))))

# size_factors() --------------------------------------------------------------
norms <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent', 'none', 'clr', 'chisq', 'log', 'x', 'rl', 'P')
for (m in norms) {
  agree(lapply(list(plain = X, gone = gone, bare = unname(gone), one = X[1L, , drop = FALSE], minus = X - 1L, na = replace(X, 2L, NA), few = X[, 4:5], quoted = `rownames<-`(gone, sub('S', "o'", rownames(X))), one_name = `colnames<-`(X, NULL)), function (x) list('size_factors', counts = x, norm = m)), info = m)
  agree(lapply(native_turned(native_tables(X[, 1:3])), function (x) list('size_factors', counts = x, norm = m, margin = 2L)), info = m)
}
agree(lapply(tables, function (x) list('size_factors', counts = x, norm = 'tmm')))
for (a in c('norm', 'margin', 'cpus')) agree(native_cases('size_factors', list(counts = X, norm = 'css'), a), info = a)
agree(list(none = list('size_factors'), norm = list('size_factors', counts = X), counts = list('size_factors', norm = 'css'), again = list('size_factors', counts = normalize(X, 'clr'), norm = 'css')))
