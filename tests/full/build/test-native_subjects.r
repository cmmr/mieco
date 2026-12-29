# subject_summary(), as the C core runs it by name, against the R function
# (plans/core_remaining.md).
source('../native_forms.r', local = TRUE)
expect_true('subject_summary' %in% native_functions())
agree <- function (cases, info = NULL) {
  if (is.null(names(cases))) names(cases) <- seq_along(cases)
  expect_identical(native_differ(cases), character(0), info = info)
}
n    <- 24L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
ids  <- sprintf('S%02d', seq_len(n))
meta <- data.frame(
  row.names = ids, id = rep(paste0('p', 6:1), each = 4), day = rep(c(1, 3, 7, 20), 6), arm = rep(c('b', 'a'), each = 12), sex = rep(c('m', 'f', 'm'), each = 8), v = wave(37), vary = wave(5), visit = rep(1:4, 6), few = rep(c(1, 1, 2, 3), 6),
  gap = replace(wave(17), 5L, NA), hole = replace(rep(paste0('p', 1:6), each = 4), 7L, NA), lost = replace(rep(c(1, 3, 7, 20), 6), 3L, NA), same = 2, none = NA, part = rep(c(NA, 'x'), each = 12), mixed = replace(rep('u', n), 3L, NA), subject = 'who', n_samples = 9, stringsAsFactors = FALSE )
meta$fac  <- factor(meta$id, levels = c('p3', 'none', paste0('p', c(1, 2, 6, 5, 4))))
meta$ord  <- factor(meta$id, ordered = TRUE)
meta$num  <- rep(c(10, 9, 2.5, 1, 0, -1), each = 4)
meta$born <- as.Date('2000-02-01') + rep(1:6 * 100, each = 4)
meta$flag <- rep(c(TRUE, FALSE), each = 12)
meta$armf <- factor(meta$arm, levels = c('b', 'z', 'a'))
meta$list <- I(as.list(1:n))
meta$nan  <- rep(c(NaN, 1), each = 12)
turned <- function (x) x[rev(seq_len(nrow(x))), , drop = FALSE]
v <- stats::setNames(meta$v, ids)
Y <- cbind(shannon = meta$v, richness = 10 * wave(29), gaps = replace(wave(11), c(1:4, 9, 10, 17:19), NA))
rownames(Y) <- ids
xs <- list(named = v, bare = unname(v), back = rev(v), table = Y, bare_table = unname(Y), frame = as.data.frame(Y), turned = turned(Y), ints = 1:n, flags = v > 0.5, text = meta$id, column = 'v', na = replace(v, 1:4, NA), inf = replace(v, c(2, 5), c(Inf, NaN)), all_na = v * NA, one = 1, two = c(1, 2), none = numeric(0), null = NULL,
           shannon = shannon(matrix((1:(5 * n) * 7919L) %% 31L, n, 5L, dimnames = list(ids, NULL))), twice = stats::setNames(v, rep('a', n)), other = stats::setNames(v, paste0('x', 1:n)), list = as.list(v), subject = cbind(subject = v), counted = cbind(n_samples = v), ids = cbind(id = v), again = cbind(a = v, a = v), blank = cbind(v, b = v), no_col = Y[, 0L], one_col = Y[, 1L, drop = FALSE], big = v * 1e300, few = v[1:5],
           few_table = Y[1:9, ], numbered = data.frame(a = v, row.names = NULL), arm = cbind(arm = v))
# (A list has base R's error of unique()'s there, and the core's own here.)
vars <- c(as.list(stats::setNames(nm = setdiff(names(meta), 'list'))), list(values = meta$id, numbers = meta$num, named = stats::setNames(meta$id, rev(ids)), factor = meta$fac, few_values = meta$id[1:3], not = 'z', null = NULL, na = NA, list = list(1), dates = meta$born, flags = meta$flag, days = meta$day, alone = ids, three = 3, all_na = rep(NA, n), text = 'a', two = c('id', 'arm')))
datas <- list(meta = meta, turned = turned(meta), bare = `rownames<-`(meta, NULL), few = meta[-1L, ], more = rbind(meta, extra = meta[1L, ]), matrix = as.matrix(meta[c('id', 'day', 'arm')]), numbers = as.matrix(meta[c('num', 'day', 'v')]), list = as.list(meta), null = NULL, text = 'a', vector = meta$id,
              sample = cbind(.sample = ids, `rownames<-`(meta, NULL)), twice = cbind(meta[c('id', 'day', 'arm')], arm = 1:n), named_cols = within(meta[c('id', 'day')], arm <- stats::setNames(meta$arm, letters[1:24])))
ss <- function (...) c(list('subject_summary'), list(...))
for (m in c('mean', 'slope', 'auc', 'change')) {
  agree(lapply(xs, function (x) ss(x = x, subjects = 'id', states = 'day', data = meta, measure = m)), info = m)
  agree(lapply(xs, function (x) ss(x = x, subjects = meta$id, states = meta$day, measure = m)), info = m)
  agree(lapply(vars, function (s) ss(x = Y, subjects = s, states = 'day', data = meta, measure = m)), info = m)
  agree(lapply(vars, function (s) ss(x = v, subjects = 'id', states = s, data = meta, measure = m)), info = m)
  agree(lapply(vars, function (s) ss(x = unname(v), subjects = s, states = meta$few, measure = m)), info = m)
  agree(lapply(datas, function (d) ss(x = v, subjects = 'id', states = 'day', data = d, measure = m)), info = m)
  agree(lapply(datas, function (d) ss(x = unname(Y), subjects = 'id', states = 'day', data = d, measure = m)), info = m)
  agree(lapply(datas, function (d) ss(x = Y, subjects = meta$fac, states = meta$few, data = d, measure = m)), info = m)
  agree(lapply(list(1, 3, 7L, 20, 2, c(a = 3), 'a', NA, NULL, Inf, 1:2, TRUE), function (b) ss(x = Y, subjects = 'id', states = 'day', data = meta, measure = m, baseline = b)), info = m)
}
agree(lapply(vars, function (s) ss(x = v, subjects = s, data = meta)))
agree(native_cases('subject_summary', list(x = v, subjects = 'id', states = 'day', data = meta), 'measure', c(NATIVE_BAD, list(s = 's', S = 'SLOPE', c = 'c', ch = 'Ch', m = 'mea', two = c('mean', 'slope')))))
agree(list(none = ss(), x = ss(x = v), subjects = ss(subjects = 'id', data = meta), states = ss(x = v, subjects = 'day', states = 'day', data = meta), base = ss(x = v, subjects = 'id', baseline = 1, data = meta), odd = ss(x = v, subjects = 'hole', states = 'lost', data = meta, measure = 'auc')))
