# beta_partition() and beta_partition_multi(), as the C core runs them by name, against
# the R functions (plans/core_remaining.md).
source('../native_forms.r', local = TRUE)
expect_true(all(c('beta_partition', 'beta_partition_multi') %in% native_functions()))
agree <- function (cases, info = NULL) {
  if (is.null(names(cases))) names(cases) <- seq_along(cases)
  expect_identical(native_differ(cases), character(0), info = info)
}

n <- 12L; D <- 6L
X    <- matrix((1:(D * n) * 7919L) %% 23L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:D)))
X[X < 6L] <- 0L
meta <- data.frame(row.names = rownames(X), site = rep(c('gut', 'skin', 'ear'), n / 3), arm = rep(c('b', 'a'), each = n / 2), gap = replace(rep(c('u', 'v'), n / 2), 3L, NA), num = rep(c(10, 2), n / 2),
                   lone = c('z', rep('y', n - 1L)), pair = rep(c('p', 'q'), c(2L, n - 2L)), many = seq_len(n), day = as.Date('2024-01-01') + rep(0:1, n / 2), stringsAsFactors = FALSE)
meta$fac <- factor(meta$site, levels = c('skin', 'none', 'gut', 'ear'))
tables   <- native_tables(X)
objects  <- native_objects(X, meta)
turned   <- function (x) x[rev(seq_len(nrow(x))), , drop = FALSE]
splits   <- list(site = 'site', arm = 'arm', gap = 'gap', num = 'num', lone = 'lone', pair = 'pair', many = 'many', day = 'day', fac = 'fac', values = meta$arm, named = stats::setNames(meta$site, rev(rownames(X))), short = meta$arm[1:3], none = 'zz', na = NA, all_na = rep(NA, n), two = c('site', 'arm'), list = list(1), flags = X[, 1L] > 5, matrix = matrix(meta$arm), empty = character(0))

for (fn in c('beta_partition', 'beta_partition_multi')) {
  call <- function (...) c(list(fn), list(...), if (fn == 'beta_partition_multi') list(n_sites = 3, n_draws = 5))
  for (i in c('sorensen', 'jaccard', 'bray', 'ruzicka')) {
    agree(lapply(c(tables, objects), function (x) call(counts = x, index = i)), info = paste(fn, i))
    agree(lapply(native_turned(tables), function (x) call(counts = x, index = i, margin = 2L)), info = paste(fn, i))
    agree(lapply(stats::setNames(nm = c(NORMS$id, 'x', 'cl', 'NONE', 'Per', 'n', 't', 'ran')), function (m) call(counts = X, index = i, norm = m)), info = paste(fn, i))
    agree(lapply(splits, function (s) call(counts = X, index = i, data = meta, split = s)), info = paste(fn, i))
  }
  agree(lapply(c(tables, objects), function (x) call(counts = x, index = 'bray', norm = 'percent', split = 'arm', data = meta)), info = fn)
  agree(lapply(c(tables, objects), function (x) call(counts = x, split = 'site', data = meta)), info = fn)
  agree(lapply(objects, function (x) call(counts = x, split = 'site')), info = fn)
  agree(lapply(native_turned(tables), function (x) call(counts = x, index = 'jaccard', margin = 2L, split = 'arm', data = turned(meta))), info = fn)
  agree(lapply(splits, function (s) call(counts = unname(X), data = `rownames<-`(meta, NULL), split = s)), info = fn)
  agree(lapply(splits, function (s) call(counts = X, split = s)), info = fn)
  agree(native_cases(fn, list(counts = X), 'index', c(NATIVE_BAD, list(upper = 'BRAY', mixed = 'Soergel', soergel = 'soergel', start = 'sor', two = c('bray', 'jaccard'), named = c(a = 'bray')))), info = fn)
  for (a in setdiff(names(formals(fn)), c('counts', 'index', 'split', 'data'))) {
    # (Of a formula as `pairs`, R warns of its own is.na().)
    NATIVE_BAD <- if (a == 'pairs') NATIVE_BAD[names(NATIVE_BAD) != 'formula'] else NATIVE_BAD
    agree(native_cases(fn, list(counts = X, index = 'bray', n_sites = 3)[c(TRUE, TRUE, fn == 'beta_partition_multi' && a != 'n_sites')], a, NATIVE_BAD), info = paste(fn, a))
    agree(native_cases(fn, list(counts = X, split = 'arm', data = meta), a, NATIVE_BAD), info = paste(fn, a))
  }
  agree(lapply(list(meta = meta, few = meta[1:4, ], null = NULL, text = 'a', list = as.list(meta), bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[2:3]), vector = meta$arm), function (d) call(counts = X, data = d, split = 'arm')), info = fn)
  agree(lapply(list(meta = meta, text = 'a', list = as.list(meta)), function (d) call(counts = X, data = d)), info = fn)
  agree(list(none = list(fn), index = list(fn, index = 'x'), norm = call(counts = X, norm = 'percent'), both = call(counts = -X, norm = 'clr', index = 'bray'), two = call(counts = X[1:2, ]), cpus = call(counts = X, cpus = 2L), rare = call(counts = suppressWarnings(rarefy(X, 20)), index = 'bray')), info = fn)
}
clusts <- c('average', 'ward.D2', 'single', 'complete', 'pcoa', 'none', 'mcquitty', 'x', 'av')
agree(unlist(lapply(clusts, function (k) lapply(list(names = X, bare = unname(X), three = X[1:3, ], two = X[1:2, ], one = X[1L, , drop = FALSE], empty = replace(X, row(X) == 5L, 0L)), function (x) list('beta_partition', counts = x, clust = k, index = 'bray'))), recursive = FALSE))
agree(lapply(clusts, function (k) list('beta_partition', counts = X, clust = k, split = 'site', data = meta)))
pairs <- list(one = 3, some = c(1, 5, 9), all = 1:66, none = integer(0), again = c(2, 2), beyond = 67, zero = 0, flags = rep(c(TRUE, FALSE), 33), fn = function (i, j) j == i + 1L, bad_fn = function (i, j) stop('no'), text = 'a', half = 1.5)
agree(lapply(pairs, function (p) list('beta_partition', counts = X, pairs = p, index = 'ruzicka')))
agree(lapply(pairs, function (p) list('beta_partition', counts = X, pairs = p, clust = 'average')))
agree(lapply(pairs[c('one', 'fn')], function (p) list('beta_partition', counts = X, pairs = p, split = 'arm', data = meta)))
sites <- list(two = 2, all = 12L, more = 13, one = 1, half = 2.5, text = '3', na = NA, null = NULL, inf = Inf)
agree(unlist(lapply(c('sorensen', 'bray'), function (i) lapply(sites, function (s) list('beta_partition_multi', counts = X, n_sites = s, index = i, seed = 7))), recursive = FALSE))
agree(lapply(sites, function (s) list('beta_partition_multi', counts = X, n_sites = s, split = 'lone', data = meta)))
agree(lapply(sites, function (s) list('beta_partition_multi', counts = X, n_sites = s, split = 'pair', data = meta)))
agree(lapply(list(1, 2, 1000, 0, 1e7, 2^31, 2.5, NA, '3', NULL, Inf, 1:2), function (d) list('beta_partition_multi', counts = X, n_draws = d, n_sites = 4)))
agree(lapply(list(1, 0, 1e7, 2^31, NA, NULL), function (d) list('beta_partition_multi', counts = X, n_draws = d)))
