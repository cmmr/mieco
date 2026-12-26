# The functions that take a count table and return one, as the C core runs them by
# name (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). native_differ() is in helper.r. The
# validation tier has random calls.

fns <- c('normalize', 'rarefy', 'qmp_scale', 'qmp_rarefy', 'count_rollup', 'filter_features', 'percentile_norm', 'alr', 'ilr', 'philr',
         'replace_zeros', 'replace_zeros_mult', 'replace_zeros_czm', 'replace_zeros_gbm', 'replace_zeros_sq', 'replace_zeros_bl')
expect_true(all(fns %in% native_functions()))

# `args`: a list of lists of arguments; `...`, more for each (those that the
# function takes).
agree <- function (fn, args, ..., info = NULL) {
  more  <- list(...)
  if (is.null(names(args))) names(args) <- seq_along(args)
  cases <- lapply(args, function (a) c(list(fn), a, more[setdiff(names(more), names(a))]))
  expect_identical(native_differ(cases), character(0), info = paste(fn, info))
}
each <- function (arg, values) lapply(values, function (v) stats::setNames(list(v), arg))


# Fixed numbers, not R's generator: 12 samples, 7 features.
n <- 12L
X <- matrix((1:(7L * n) * 7919L) %% 31L, n, 7L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:7)))
X[X < 8L] <- 0L
X[1:9, 2L] <- 0L
X[, 7L]    <- 4L
meta <- data.frame(row.names = rownames(X), load = 1000 + 1:n * 37, two = rep(c('skin', 'gut'), n / 2), plate = rep(c('p', 'q'), each = n / 2), hole = c(1:5, NA, 7:12),
                   stringsAsFactors = FALSE)
newick <- '(((f1:0.5,f2:0.25)A:0.125,f3:1.1)B:0.3,((f4:0.7,f5:0.2)C:0.4,(f6:0.6,f7:0.9)D:0.35)E:0.45)F;'
tree   <- read_tree(newick)

tables <- list(
  ints     = X,
  doubles  = X + 0,
  flags    = X > 9,
  bare     = unname(X),
  no_rows  = `rownames<-`(X, NULL),
  no_cols  = `colnames<-`(X, NULL),
  twice    = `colnames<-`(X, c('a', 'a', 'b', 'c', 'b', 'd', 'e')),
  na_cols  = `colnames<-`(X, c('a', NA, 'b', 'c', NA, 'd', 'e')),
  other    = `colnames<-`(X, c('Other', 'a', 'b', 'c', 'd', 'e', 'f')),
  axes     = `names<-`(dimnames(X), c('samples', 'features')),
  one      = X[, 7L, drop = FALSE],
  one_row  = X[1L, , drop = FALSE],
  no_zeros = X + 1L,
  constant = X * 0 + 3,
  zeros    = X * 0,
  empty    = replace(X, row(X) == 5L, 0L),
  frame    = as.data.frame(X),
  mixed    = data.frame(a = c(1L, 0L, 3L), b = c(1.5, 2, 0), c = c(TRUE, FALSE, TRUE)),
  missing  = replace(X, 3L, NA),
  nan      = replace(X + 0, 3L, NaN),
  infinite = replace(X + 0, 3L, Inf),
  negative = replace(X, 3L, -1L),
  parts    = X / 7,
  relative = X / rowSums(X),
  percent  = normalize(X, 'percent'),
  chord    = normalize(normalize(X, 'hellinger'), 'chord'),
  binary   = normalize(X, 'binary'),
  clr      = suppressMessages(normalize(X, 'clr')),
  rarefied = rarefy(X, depth = 30),
  filled   = replace_zeros(X[, -2L], 'gbm'),
  extra    = structure(X, tree = tree, note = 'kept'),
  classed  = structure(X, class = c('mine', 'matrix')),
  vector   = X[, 1L],
  short    = c(a = 3, b = 0, c = 5),
  none     = X[, 0L],
  no_row   = X[0L, ],
  text     = matrix('a', n, 2L),
  array    = array(1, c(2, 2, 2)),
  list     = as.list(X[, 1L]),
  null     = NULL )
tables$axes <- `dimnames<-`(X, tables$axes)
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgT <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
  tables$dgC     <- dgT
  tables$treed   <- `attr<-`(dgT, 'tree', tree)
  tables$dgC_one <- normalize(dgT, 'percent')
  tables$dge     <- Matrix::Matrix(X + 0, sparse = FALSE)
  tables$bare_dge <- Matrix::Matrix(unname(X) + 0, sparse = FALSE)
  dgT        <- methods::as(dgT, 'TsparseMatrix')
  tables$dgT <- dgT
  k <- 1:3   # Repeated cells: summed, and one of the sums is 0.
  dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], 1)
  tables$repeats  <- dgT
  tables$bare_dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X))
  tables$stored   <- `attr<-`(tables$dgC, 'x', replace(tables$dgC@x, 2:3, 0))
  tables$holes    <- `attr<-`(tables$dgC, 'x', replace(tables$dgC@x, 2:3, NA))
}
if (requireNamespace('slam', quietly = TRUE)) {
  tables$slam      <- structure(slam::as.simple_triplet_matrix(X), tree = tree)
  tables$bare_slam <- slam::as.simple_triplet_matrix(unname(X))
  tables$slam_dbl  <- slam::as.simple_triplet_matrix(X / 7)
  tables$slam_less <- tables$bare_slam
  tables$slam_less$dimnames <- NULL
}
cases  <- each('counts', tables)
turned <- each('counts', lapply(tables[lengths(lapply(tables, dim)) == 2L & !names(tables) %in% c('percent', 'chord', 'binary', 'clr', 'rarefied', 'filled', 'dgC_one')],
  function (x) if (inherits(x, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(x))) else if (isS4(x)) Matrix::t(x) else t(x)))

objs <- each('counts', list(
  rbiom    = structure(list(counts = t(X + 0), metadata = cbind(.sample = rownames(meta), meta), taxonomy = data.frame(.otu = colnames(X), Phylum = rep(c('B', 'a'), length.out = 7), stringsAsFactors = FALSE), tree = tree), class = 'rbiom'),
  no_meta  = structure(list(counts = t(X)), class = 'rbiom'),
  moxi     = moxi_object(X, data = meta), flipped = moxi_object(t(X), data = meta, flip = TRUE),
  rarefied = moxi_object(rarefy(X, depth = 30), data = meta) ))
if (requireNamespace('Matrix', quietly = TRUE)) objs$sparse <- list(counts = structure(list(counts = Matrix::t(tables$dgC), tree = tree), class = 'rbiom'))
if (requireNamespace('slam', quietly = TRUE)) objs$slam <- list(counts = structure(list(counts = slam::as.simple_triplet_matrix(t(X)), tree = tree), class = 'rbiom'))

# What each function needs beside a table, and more of its arguments.
need <- list(
  normalize = list(norm = 'percent'), rarefy = list(depth = 30), qmp_scale = list(load = 1:n * 10), qmp_rarefy = list(load = 1:n + 100, seed = 3), count_rollup = list(feature_groups = c('x', 'y', 'Z', 'x', NA, 'y', 'z')),
  filter_features = list(prevalence = 5, other = TRUE), percentile_norm = list(groups = rep(c('skin', 'gut'), n / 2), control = 'gut', min_controls = 3), alr = list(denominator = 7), ilr = list(),
  philr = list(tree = tree), replace_zeros = list(method = 'czm'), replace_zeros_mult = list(), replace_zeros_czm = list(), replace_zeros_gbm = list(), replace_zeros_sq = list(), replace_zeros_bl = list() )
for (fn in fns) {
  use <- function (cases, ..., info) do.call(agree, c(list(fn, cases), need[[fn]], list(...), list(info = info)))
  use(cases, info = 'tables')
  use(turned, margin = 2L, info = 'turned')
  use(cases[intersect(c('ints', 'dgC', 'slam', 'vector', 'short', 'frame'), names(cases))], margin = 2, info = 'margin 2 of rows')
  use(objs, info = 'objects')
  # Errors of the arguments that all have, and their order.
  use(each('margin', list(0, 3, NA, 'a', 1:2, NULL, 1.5, TRUE)), counts = X, info = 'margin')
  if ('cpus' %in% names(formals(fn))) use(each('cpus', list(0, 1, 2, 1.5, NA, 'a', 1:2, NULL)), counts = X, info = 'cpus')
  if ('seed' %in% names(formals(fn))) use(each('seed', list(0L, 1, -5, 2^31 - 1, -2^31, -2^31 + 1, 0.5, NA, 'a', 1:2, NULL, Inf)), counts = X, info = 'seed')
  agree(fn, list(nothing = if (fn != 'filter_features') list() else list(counts = NULL), table = list(counts = X), bad = list(counts = 'a', margin = 3)), info = 'required')
}


# normalize() and the pseudocounts ===========================================

norms <- c(NORMS$id, 'PERCENT', 'hell', 'c', 'rle_', '', 'nope')
for (x in c('ints', 'negative', 'zeros', 'constant', 'no_zeros', 'empty', 'percent', 'chord', 'binary', 'clr', 'rarefied', 'filled', 'dgC', 'dgC_one', 'dge', 'repeats', 'slam', 'treed')[c('ints', 'negative', 'zeros', 'constant', 'no_zeros', 'empty', 'percent', 'chord', 'binary', 'clr', 'rarefied', 'filled', 'dgC', 'dgC_one', 'dge', 'repeats', 'slam', 'treed') %in% names(tables)])
  agree('normalize', each('norm', stats::setNames(norms, norms)), counts = tables[[x]], info = x)
agree('normalize', each('norm', list(NULL, NA, NA_character_, 1, c('clr', 'log'), factor('clr'), list('clr'))), counts = X)
pcs <- each('pseudocount', list('auto', NULL, 1, 0.5, 1L, 0, -1, NA, Inf, 'a', 1:2, c(a = 1), TRUE))
agree('normalize', pcs, counts = X, norm = 'clr')
agree('normalize', pcs, counts = X, norm = 'percent')
for (fn in c('alr', 'ilr', 'philr')) for (x in list(X, X + 1L)) do.call(agree, c(list(fn, pcs), need[[fn]], list(counts = x)))


# rarefy() ===================================================================

named <- stats::setNames(c(20L, 30, 40, 200, 25, 50, 60, 70, 30, 20, 10, 90), rownames(X))
depths <- each('depth', list(auto = 'auto', null = NULL, low = 1, all = 41, most = 100, none = 1e6, int = 50L, named = c(a = 30), each = unname(named), names = rev(named), few = named[1:3],
                             more = c(named, z = 5), other = stats::setNames(named, letters[1:12]), twice = stats::setNames(named, rep('a', 12)), zero = 0, part = 1.5, na = NA, text = 'a', bad = c(1, NA),
                             flag = TRUE, matrix = matrix(30), infinite = Inf, large = 2^31, empty = integer(0)))
# (Before Matrix 1.6 a table left without samples has names, none of them.)
old   <- requireNamespace('Matrix', quietly = TRUE) && utils::packageVersion('Matrix') < '1.6'
kinds <- intersect(c('ints', 'no_rows', 'extra', 'classed', 'empty', 'dgC', 'treed', 'dgT', 'repeats', 'stored', 'dge', 'slam', 'bare_slam', 'slam_less', 'short', 'zeros', 'one_row', 'flags'), names(tables))
some <- c('auto', 'all', 'none', 'names')
for (x in kinds) for (warn in c(FALSE, TRUE)) for (drop in c(FALSE, TRUE)) {
  at <- if (x == 'ints' || warn == drop) names(depths) else some
  if (old && isS4(tables[[x]])) at <- setdiff(at, 'none')
  agree('rarefy', depths[at], counts = tables[[x]], warn = warn, drop = drop, info = paste(x, warn, drop))
}
for (x in intersect(names(turned), kinds)) agree('rarefy', depths[if (old) setdiff(some, 'none') else some], counts = turned[[x]][[1L]], margin = 2L, warn = TRUE, info = x)
agree('rarefy', each('coverage', list(0.5, 0.9, 0.99, 1, 0, 1.1, NA, 'a', 1:2, NULL, matrix(0.5))), counts = X, warn = TRUE)
agree('rarefy', each('coverage', list(0.5, NULL)), counts = X, depth = 10)
agree('rarefy', each('coverage', list(0.9)), counts = tables$negative)
agree('rarefy', depths[some], counts = tables$negative)
agree('qmp_rarefy', each('counts', list(X * 1e8, unname(X) * 1e8)), load = 1:n)
# A library larger than an integer: an error, whatever the depth.
huge <- list(all = X * 1e8, one = replace(X + 0, 3L, 2^31), bare = unname(X) * 1e8, most = replace(X * 0 + 1, 3L, 2^31 - 7), turned = t(X) * 1e8)
if (!is.null(tables$dgC)) huge$dgC <- tables$dgC * 1e8
for (more in list(list(), list(depth = 30), list(depth = 30, times = 2), list(coverage = 0.5), list(margin = 2L)))
  agree('rarefy', lapply(each('counts', huge[setdiff(names(huge), if (is.null(more$depth)) 'most')]), c, more), info = names(more))
expect_error(rarefy(huge$all, 30), "A sample of more than 2147483647 observations can't be rarefied: ", class = 'mieco_input_error')
expect_error(rarefy(tables$negative, 30), '`counts` must not contain negative values.', class = 'mieco_input_error')
agree('rarefy', each('coverage', list(0.5, 0.99)), counts = X[1L, , drop = FALSE], warn = TRUE)
agree('rarefy', each('times', list(1, 3L, 0, 1.5, NA, 'a', NULL, 1:2, Inf)), counts = X)
for (seed in c(2^31 - 1, 2^31 - 2, -7)) agree('rarefy', each('counts', tables[intersect(c('ints', 'dgC', 'dgT', 'slam', 'extra'), names(tables))]), seed = seed, times = 3, depth = 40)
agree('rarefy', objs, times = 2)
for (arg in c('drop', 'warn')) agree('rarefy', each(arg, list(TRUE, FALSE, NA, 1, NULL, 'a', c(TRUE, FALSE), c(a = TRUE))), counts = X)
for (cpus in 1:4) agree('rarefy', each('counts', tables[intersect(c('ints', 'dgC', 'dgT', 'slam'), names(tables))]), cpus = cpus, depth = 35)


# qmp_scale() and qmp_rarefy() ===============================================

load  <- stats::setNames(meta$load, rownames(meta))
loads <- each('load', list(name = 'load', gap = 'hole', none = 'nope', text = 'two', values = meta$load, turned = rev(load), few = load[-1L], more = c(load, z = 1), zero = replace(load, 2:3, 0),
                           negative = -load, na = replace(load, c(2, 5), NA), infinite = replace(load, 1L, Inf), null = NULL, factor = factor(meta$two), flags = rep(TRUE, n), matrix = matrix(load), small = replace(load, 3L, 1e-9),
                           two_small = replace(load, 3:4, 1e-9), one = 5, words = meta$two))
for (fn in c('qmp_scale', 'qmp_rarefy')) {
  for (data in list(NULL, meta, meta[n:1, ], `rownames<-`(meta, NULL), meta[-1L, ], as.matrix(meta[c('load', 'hole')]), 1:n, 'a')) agree(fn, loads, counts = X, data = data)
  agree(fn, loads, counts = unname(X), data = meta)
  agree(fn, objs, load = 'load')
  agree(fn, turned, load = load, margin = 2L, info = 'turned by name')
}
agree('qmp_rarefy', each('load', list(rep(1, n), rowSums(X), rowSums(X) / 3, 1 / rowSums(X))), counts = X)


# count_rollup() =============================================================

groups <- stats::setNames(c('x', 'y', 'Z', 'x', NA, 'y', 'z'), colnames(X))
groups <- each('feature_groups', list(
  text = unname(groups), names = rev(groups), more = c(groups, f8 = 'q'), few = groups[-1L], short = unname(groups)[-1L], factor = factor(groups, levels = c('z', 'none', 'x', 'y', 'Z')),
  addna = addNA(factor(groups)), numbers = c(2, 10, 1, 2, NA, 10, 1), near = c(1 / 3, 1 / 3 + 1e-16, 0.1 + 0.2, 0.3, 1, 1, 2), ints = c(3L, 1L, 2L, 3L, 1L, 2L, 3L), flags = c(TRUE, FALSE, NA, TRUE, TRUE, FALSE, FALSE),
  dates = as.Date('2024-01-31') + c(3, 1, 2, 3, 1, 2, 3), own = c('Unassigned', NA, 'a', 'b', 'a', 'b', 'c'), all_na = rep(NA, 7), one = rep('a', 7), rank = 'Phylum', lower = 'phylum', none = 'Genus', null = NULL,
  list = as.list(1:7), matrix = matrix(1:7), empty = character(0), twice = stats::setNames(1:7, rep('f1', 7)) ))
for (x in intersect(c('ints', 'missing', 'no_cols', 'twice', 'dgC', 'treed', 'dgT', 'repeats', 'dge', 'slam', 'slam_less', 'percent', 'clr', 'extra'), names(tables))) agree('count_rollup', groups, counts = tables[[x]], info = x)
for (x in intersect(names(turned), c('ints', 'dgC', 'dgT', 'slam', 'dge'))) agree('count_rollup', groups, counts = turned[[x]][[1L]], margin = 2L, info = x)
for (o in names(objs)) agree('count_rollup', groups, counts = objs[[o]][[1L]], info = o)
agree('count_rollup', each('cpus', list(0)), counts = objs$rbiom[[1L]], feature_groups = 'Genus')


# filter_features() ==========================================================

for (x in names(tables)) for (margin in 1:2) {
  y <- if (margin == 1L) tables[[x]] else turned[[x]][[1L]]
  if (margin == 2L && is.null(y)) next
  if (margin == 2L && is.data.frame(tables[[x]])) y <- as.data.frame(y)
  agree('filter_features', list(
    none = list(), all = list(prevalence = 0), some = list(prevalence = 6), half = list(prevalence = 0.5), every = list(prevalence = Inf), above = list(detection = 10, prevalence = 0.25), share = list(detection = 0.1), total = list(total = 50),
    part = list(total = 0.1, prevalence = 0), both = list(total = 0.1, detection = 0.05, prevalence = 0.3, other = TRUE), other = list(prevalence = 6, other = TRUE), nothing = list(detection = 1e6), left = list(detection = 1e6, other = TRUE),
    logical = list(value = 'logical', prevalence = 6), names = list(value = 'names', prevalence = 6), no_names = list(value = 'n', detection = 1e6) ), counts = y, margin = margin, info = paste(x, margin))
}
for (arg in c('detection', 'prevalence', 'total')) agree('filter_features', each(arg, list(0, 1, 1L, 2.5, 0.07, 1e-5, 100000, Inf, -1, NA, NaN, 'a', NULL, 1:2, c(a = 0.5), matrix(1), TRUE, 1 / 3)), counts = X)
agree('filter_features', each('value', list('TABLE', 'tab', 'l', 'names', '', 'x', NA, 1, NULL, c('table', 'names'))), counts = X)
agree('filter_features', each('other', list(TRUE, FALSE, NA, 1, NULL, c(a = TRUE), c(TRUE, TRUE))), counts = X, prevalence = 6)
own <- as.data.frame(X)
bare <- `rownames<-`(own, NULL)
frames <- each('counts', list(frame = structure(own, tree = tree, note = 1), rows = own[c(3, 1, 5), ], unnamed = bare, noted = structure(bare, note = 1), head = utils::head(bare), picked = bare[c(3, 1, 5, 6), ], twice = stats::setNames(own, c('a', 'b', 'a', 'a.1', 'a', 'b', 'c'))))
for (margin in 1:2) for (k in c(0, 2, 3, 6, 50)) for (other in c(TRUE, FALSE)) agree('filter_features', frames, prevalence = k, margin = margin, other = other, info = paste('frames', margin, k, other))
agree('filter_features', objs, prevalence = 6, other = TRUE)
agree('filter_features', objs, value = 'names')


# percentile_norm() ==========================================================

agree('percentile_norm', each('groups', list('two', 'nope', 'hole', meta$two, factor(meta$two, levels = c('skin', 'gut', 'none')), rep(1:2, n / 2), rep(c(0.5, 2), n / 2), rep(c(TRUE, FALSE), n / 2), NULL,
  replace(meta$two, 3, NA), stats::setNames(rev(meta$two), rownames(X)), rep('gut', n), meta$two[-1L], factor(stats::setNames(meta$two, rownames(X))))), counts = X, data = meta, control = 'gut', min_controls = 2)
agree('percentile_norm', each('control', list('gut', 'skin', 'none', NA, NULL, 1, factor('gut'), c('gut', 'skin'), list('gut'), c(a = 'gut'))), counts = X, groups = meta$two, min_controls = 2)
agree('percentile_norm', each('control', list(1, 2L, '1', TRUE)), counts = X, groups = rep(1:2, n / 2), min_controls = 2)
agree('percentile_norm', each('batch', list('plate', 'hole', 'nope', meta$plate, factor(meta$plate, levels = c('q', 'none', 'p')), rep(c(10, 2), each = n / 2), 1:n, rep(1L, n), replace(meta$plate, 1:7, NA),
  factor(meta$plate, levels = c('q', 'p'), ordered = TRUE), as.Date('2024-01-01') + rep(0:1, each = n / 2), meta$plate[-1L])), counts = X, data = meta, groups = 'two', control = 'gut', min_controls = 2)
agree('percentile_norm', each('min_prevalence', list(0, 0.5, 1, 1.1, -1, NA, 'a', NULL)), counts = X, groups = meta$two, control = 'gut', min_controls = 1)
agree('percentile_norm', each('min_controls', list(1, 6L, 7, 0, 1.5, NA, Inf, 'a', NULL)), counts = X, groups = meta$two, control = 'gut')
agree('percentile_norm', each('data', list(meta, meta[n:1, ], 1:3, 'a', meta[-1L, ])), counts = X, groups = 'two', control = 'gut', min_controls = 2, batch = 'plate')
agree('percentile_norm', turned, groups = 'two', data = meta, control = 'gut', min_controls = 2, batch = 'plate', margin = 2L)
agree('percentile_norm', objs, groups = 'two', control = 'gut', min_controls = 2, batch = 'plate')
agree('percentile_norm', each('counts', list(X[, 2L, drop = FALSE], X * 0)), groups = meta$two, control = 'gut', min_controls = 2)


# alr() and ilr() ============================================================

dens <- each('denominator', list(1, 7L, 'f3', 'nope', factor('f2'), colnames(X) == 'f4', rep(TRUE, 7), TRUE, 0, 8, 2.5, NA, Inf, NULL, 1:2, c('f1', 'f2'), NA_character_, 1e5, list(1)))
for (x in intersect(c('ints', 'no_cols', 'no_zeros', 'dgC', 'slam', 'percent', 'clr'), names(tables))) agree('alr', dens, counts = tables[[x]], info = x)
agree('alr', dens, counts = t(X), margin = 2L)

sbp <- matrix(0, 6L, 7L, dimnames = list(paste0('b', 1:6), colnames(X)))
for (k in 1:6) { sbp[k, k] <- 1; sbp[k, (k + 1L):7L] <- -1 }
psi <- attr(ilr(X + 1L, sbp), 'basis')
bases <- each('basis', list(
  null = NULL, sbp = sbp, ints = `storage.mode<-`(sbp, 'integer'), bare = unname(sbp), moved = sbp[, 7:1], rows = sbp[6:1, ], frame = as.data.frame(sbp), unnamed = `rownames<-`(as.data.frame(sbp), NULL), psi = psi,
  off = psi * 1.001, near = psi * (1 + 1e-6), turned = t(sbp), small = sbp[-1L, ], shifted = psi + 1e-3, no_pos = replace(sbp, 3L, 0), no_neg = pmax(sbp, 0), crossed = replace(sbp, cbind(2, 1), 1), twice = `colnames<-`(sbp, c('f1', 'f1', 'f3', 'f4', 'f5', 'f6', 'f7')),
  others = `colnames<-`(sbp, c('f1', letters[1:6])), one_other = `colnames<-`(sbp, c(paste0('f', 1:6), 'z')), missing = replace(sbp, 1L, NA), text = 'helmert', words = matrix('a', 6, 7), vector = 1:42, flags = sbp > 0, named = `names<-`(sbp, NULL) ))
if (requireNamespace('Matrix', quietly = TRUE)) bases$sparse <- list(basis = Matrix::Matrix(sbp, sparse = TRUE))
for (x in intersect(c('ints', 'no_cols', 'no_zeros', 'twice', 'dgC', 'slam', 'percent'), names(tables))) agree('ilr', bases, counts = tables[[x]], info = x)
agree('ilr', bases, counts = t(X), margin = 2L)
wide <- matrix(1:2004, 2, 1002)
agree('ilr', list(large = list(counts = wide)))


# philr() ====================================================================

parts <- each('part_weights', c(as.list(stats::setNames(nm = c(PHILR_PART_WEIGHTS, 'enorm_x_gm_counts', 'nope', 'ENORM'))), list(
  numbers = 1:7 / 7, names = stats::setNames(7:1, rev(colnames(X))), more = stats::setNames(1:8, c(colnames(X), 'z')), few = stats::setNames(1:3, colnames(X)[1:3]), one_off = stats::setNames(1:6, colnames(X)[-1L]), short = 1:3, zero = 0:6,
  twice = stats::setNames(c(1:7, 1), c(colnames(X), 'f1')), na = c(NA, 1:6), null = NULL, flag = TRUE )))
ilrs  <- each('ilr_weights', c(as.list(stats::setNames(nm = c(PHILR_ILR_WEIGHTS, 'blw_sqrt', 'nope'))), list(numbers = 1:6, zero = c(0, 1:5), names = stats::setNames(1:6, c('F', 'B', 'A', 'E', 'C', 'D')), default = stats::setNames(1:6, paste0('n', 1:6)), short = 1, negative = -1:4)))
trees <- list(
  named = tree, plain = read_tree(gsub('[A-F]', '', newick)), some = read_tree(gsub('[A-C]', '', newick)), same = read_tree(gsub('[A-F]', 'n', newick)), bare = read_tree(gsub(':[0-9.]+', '', newick)),
  star = read_tree('(f1:1,f2:2,f3:3,f4:4,f5:5,f6:6,f7:7)R;'), more = read_tree(sub('f7:0.9', '(f7:0.5,x:1)G:0.4', newick, fixed = TRUE)), multi = read_tree('((f1:1,f2:2,f3:3)P:1,(f4:4,f5:5,f6:6,f7:7)Q:2)R;'),
  zero = read_tree(gsub(':[0-9.]+', ':0', newick)), other = read_tree('((a:1,b:1):1,c:2);'), missing = { t2 <- tree; t2$edge.length[3L] <- NA; t2 }, doubles = { t2 <- tree; t2$edge <- t2$edge + 0; t2 }, null = NULL, text = 'a' )
for (tr in names(trees)) {
  agree('philr', parts, counts = X, tree = trees[[tr]], info = tr)
  agree('philr', ilrs,  counts = X, tree = trees[[tr]], info = tr)
}
agree('philr', cases[setdiff(names(cases), 'extra')], tree = trees$multi, part_weights = 'anorm.x.gm.counts', ilr_weights = 'blw')
agree('philr', cases['extra'])
agree('philr', each('tree', trees), counts = unname(X))
agree('philr_distance', each('tree', trees), counts = X)


# replace_zeros() ============================================================

methods <- each('method', list('mult', 'czm', 'gbm', 'sq', 'bl', 'multiplicative', 'geom', 'b', 's', 'nope', '1', '', NA_character_, 1, NULL, c('mult', 'czm')))
solid   <- X[, -2L]
for (x in list(X, solid, solid / 7, X[1L, , drop = FALSE])) agree('replace_zeros', methods, counts = x)
agree('replace_zeros', methods[1:5], counts = t(solid), margin = 2L)
agree('replace_zeros', methods[2:3], counts = solid, frac = 0.3, adjust = FALSE)
agree('replace_zeros_mult', each('delta', list(NULL, 0.01, c(a = 0.01), rep(0.01, n), stats::setNames(1:n / 1000, rev(rownames(X))), 0.5, 0.2, 0, 1, NA, 'a', 1:2 / 10, Inf, matrix(0.01), numeric(0), TRUE)), counts = X)
for (fn in paste0('replace_zeros_', c('czm', 'gbm', 'sq', 'bl'))) {
  agree(fn, each('frac', list(0.1, 0.99, 0, 1, NA, 'a', NULL, 1:2)), counts = solid)
  agree(fn, each('adjust', list(TRUE, FALSE, NA, 1, NULL, c(a = TRUE))), counts = solid)
  if (fn == 'replace_zeros_czm') agree(fn, each('threshold', list(0.1, 1, 0, 2, NA, 'a', NULL)), counts = X, frac = 0.99)
}
agree('replace_zeros_czm', each('counts', list(matrix(c(1, rep(0, 8), 1, 2, 3), 2, byrow = TRUE))), frac = 0.99, threshold = 1)


# What can't be the same =====================================================

# An argument that the method lacks: R's evaluator says so in words of its own.
expect_error(native_call('replace_zeros', counts = X, method = 'mult', frac = 0.5), '`replace_zeros_mult()` has no argument `frac`.', fixed = TRUE)
# A missing `counts`, where the R function looks at it before any check: R's own words, of a class
# that depends on its version.
expect_error(filter_features(), 'argument "counts" is missing, with no default', fixed = TRUE)
expect_error(native_call('filter_features'), 'argument "counts" is missing, with no default', fixed = TRUE)
