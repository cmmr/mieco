# The ordinations as the C core runs them by name (native_call(), R/native_call.r)
# against the R functions: the same object, its attributes in the same order, the
# same errors, warnings and messages (plans/core_call.md, "Parity is the test").
# native_differ() is in helper.r; test-native_alpha_tests.r and
# test-native_da_tests.r have more of the metadata and of the tables' forms. The
# validation tier's file of this name has random calls.

plain  <- c('ca', 'dca', 'pca', 'dpcoa')                 # Of a count table,
model  <- c('rda', 'cca')                                # with a model;
dists  <- c('pcoa', 'nmds', 'mds')                       # of distances,
models <- c('dbrda', 'capscale', 'capda')                # with a model.
pairs  <- c('procrustes', 'procrustes_test', 'coinertia')
expect_true(all(c(plain, model, dists, models, pairs, 'ord_biplot') %in% native_functions()))

agree <- function (args, of, ..., info = NULL) {
  more  <- list(...)
  cases <- list()
  for (fn in of) for (nm in names(args)) {
    a <- args[[nm]]
    a <- c(a, more[setdiff(names(more), names(a))])
    cases[[paste(fn, nm)]] <- c(list(fn), a[names(a) %in% names(formals(fn))])
  }
  expect_identical(native_differ(cases), character(0), info = info)
}


# Fixed numbers, not R's generator: 24 samples of 9 features, half of them 0.
n <- 24L
X <- matrix((seq_len(9L * n) * 7919L) %% 31L, n, 9L, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('f', 1:9)))
X[X < 12L] <- 0L
X[, 1L]    <- X[, 1L] + 1L
X[, 9L]    <- 4L
meta <- data.frame(
  row.names   = rownames(X),
  two         = rep(c('skin', 'gut'), n / 2),
  three       = rep(c('b', 'a', 'c'), n / 3),
  dose        = rep(c(10, 2.5, 3, 7), n / 4) + seq_len(n) / 16,
  day         = rep(c(3L, 1L), each = n / 2),
  used        = rep(c(TRUE, FALSE), n / 2),
  when        = as.Date('2024-02-28') + rep(c(2, 0), n / 2),
  block       = rep(c('p', 'q', 'r'), each = n / 3),
  `Body Site` = rep(c('x y', 'z'), c(10, 14)),
  gap         = replace(rep(c('x', 'y'), n / 2), c(2, 5), NA),
  same        = 'all',
  own         = rownames(X),
  check.names = FALSE, stringsAsFactors = FALSE )
meta$again <- meta$two
meta$fac   <- factor(meta$three, levels = c('c', 'none', 'b', 'a'))
meta$ord   <- factor(meta$two, levels = c('skin', 'gut'), ordered = TRUE)
meta$level <- addNA(factor(meta$gap))
D <- bray(X)
tree <- structure(list(
  edge = cbind(c(10L, 11L, 11L, 10L, 12L, 13L, 13L, 12L, 14L, 14L, 10L, 15L, 16L, 16L, 15L), c(11L, 1L, 2L, 12L, 13L, 3L, 4L, 14L, 5L, 6L, 15L, 16L, 7L, 8L, 9L)),
  edge.length = c(1, .5, .25, 2, 1, .5, .75, 1.5, 1, 2, .5, .25, 1, 1, 3), tip.label = colnames(X), Nnode = 7L), class = 'phylo')
taxa <- structure(sqrt(stats::dist(matrix((1:27 * 13) %% 17, 9))), Labels = colnames(X))


# Count tables, in every form ================================================
tables <- list(
  ints     = X,
  doubles  = X + 0,
  flags    = X > 9,
  bare     = unname(X),
  no_rows  = `rownames<-`(X, NULL),
  no_cols  = `colnames<-`(X, NULL),
  na_rows  = `rownames<-`(X, replace(rownames(X), 3L, NA)),
  same     = `rownames<-`(X, replace(rownames(X), 3L, 'S01')),
  one_col  = X[, 1L, drop = FALSE],
  two_cols = X[, 1:2],
  one_row  = X[1L, , drop = FALSE],
  two_rows = X[1:2, ],
  constant = X * 0 + 3,
  zeros    = X * 0,
  one_zero = X[1L, , drop = FALSE] * 0,
  empty    = replace(X, row(X) %in% c(5L, 7L), 0L),
  many     = replace(X, row(X) > 9L, 0L),
  twins    = X[rep(1:3, 8), ],
  frame    = as.data.frame(X),
  missing  = replace(X, 3L, NA),
  infinite = replace(X + 0, 3L, Inf),
  negative = replace(X, 3L, -1L),
  parts    = X / 7,
  percent  = normalize(X, 'percent'),
  clr      = suppressMessages(normalize(X, 'clr')),
  vector   = X[, 1L],
  none     = X[, 0L],
  no_row   = X[0L, ],
  text     = matrix('a', n, 2L),
  one_text = matrix('a', 1L, 2L),
  list     = as.list(X[, 1L]),
  null     = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) {
  at <- X > 0
  tables$dgC <- Matrix::sparseMatrix(row(X)[at], col(X)[at], x = X[at] + 0, dims = dim(X), dimnames = dimnames(X))
  tables$dge <- Matrix::Matrix(X + 0, sparse = FALSE)
  tables$dgT <- methods::as(tables$dgC, 'TsparseMatrix')
  tables$bare_dgC <- Matrix::sparseMatrix(row(X)[at], col(X)[at], x = X[at] + 0, dims = dim(X))
}
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(X)
cases <- lapply(tables, function (x) list(counts = x))

agree(cases, plain, taxa_dm = taxa)
agree(cases, 'dpcoa', tree = tree)
agree(cases, 'pca', norm = 'clr', scale = TRUE, n_axes = 20)
agree(cases, model, formula = ~ three + dose, data = meta)
agree(cases[!names(cases) %in% c('one_row', 'two_rows')], model, groups = meta$two, permutations = 19)
agree(cases[c('ints', 'no_rows', 'dgC', 'one_row', 'one_zero', 'empty', 'percent')], model)
agree(cases, plain, split = meta$block, taxa_dm = taxa)
agree(cases, model, formula = ~ dose, data = meta, split = 'block', permutations = 9)

# Samples in columns, and a table that a binding turned.
turned <- lapply(tables[lengths(lapply(tables, dim)) == 2L & !names(tables) %in% c('percent', 'clr', 'frame')], function (x)
  list(counts = if (inherits(x, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(x))) else if (isS4(x)) Matrix::t(x) else t(x)))
agree(turned, c(plain, model), margin = 2L, taxa_dm = taxa, data = meta, formula = ~ two, permutations = 5)
agree(turned, c(plain, model), margin = 2, split = 'day', data = meta, tree = tree, n_axes = 2, permutations = 5)
for (m in 1:2) for (split in list(NULL, 'block')) for (fn in c('pca', 'cca')) {
  args <- list(data = meta, margin = m, split = split)
  mine <- if (m == 1L) X else t(X)
  expect_identical(do.call(native_call, c(list(fn, counts = structure(t(mine), .margin = 3L - m)), args)), do.call(fn, c(list(mine), args)), info = paste(m, split, fn))
}

# An object's table, tree and metadata.
objs <- list(
  rbiom = structure(list(counts = t(X + 0), metadata = cbind(.sample = rownames(meta), meta), tree = tree), class = 'rbiom'),
  moxi  = moxi_object(X, data = meta), flipped = moxi_object(t(X), data = meta, flip = TRUE) )
objs <- lapply(objs, function (o) list(counts = o))
agree(objs, c(plain[1:3], model), norm = 'percent', permutations = 5)
agree(objs, 'dpcoa')
agree(objs, model, formula = ~ two + Condition(block), permutations = 5)
agree(objs, model, groups = 'two', split = 'block', permutations = 5)
agree(objs, plain, split = 'block')


# Distances, in every form ===================================================
m   <- as.matrix(D)
dms <- list(
  dist     = D,
  matrix   = m,
  bare     = unname(m),
  frame    = as.data.frame(m),
  stats    = stats::dist(X),
  tens     = stats::dist(X) * 10,
  tiny     = stats::dist(X) * 1e-80,
  huge     = stats::dist(X) * 1e80,
  power    = structure(D / max(D) * 1024 * (1 + 2^-52)),
  power2   = structure(D / max(D) * 1024),
  clust    = bray(X, clust = 'average'),
  bare_cl  = bray(unname(X), clust = 'average'),
  numbers  = structure(stats::dist(X), Labels = 1:24),
  few_labs = structure(stats::dist(X), Labels = letters[1:5]),
  integers = structure(round(stats::dist(X))),
  zeros    = stats::dist(X * 0),
  twins    = stats::dist(X[rep(1:2, 12), ]),
  line     = stats::dist(1:24),
  one      = stats::dist(X[1L, , drop = FALSE]),
  two      = stats::dist(X[1:2, ]),
  three    = stats::dist(X[1:3, ]),
  empty    = structure(numeric(0), Size = 0L, class = 'dist'),
  missing  = replace(stats::dist(X), 5L, NA),
  infinite = replace(stats::dist(X), 5L, Inf),
  negative = replace(stats::dist(X), 5L, -1),
  rounding = replace(stats::dist(X), 5L, -1e-16),
  large    = stats::dist(X) * 1e150,
  wrong    = structure(1:4, Size = 24L, class = 'dist'),
  uneven   = m[, -1L],
  askew    = replace(m, 2L, 5),
  text     = 'a',
  formula  = ~ two,
  null     = NULL )
if (requireNamespace('Matrix', quietly = TRUE)) dms$dgC <- Matrix::Matrix(m, sparse = TRUE)
cases <- lapply(dms, function (x) list(dm = x))
agree(cases, dists, n_starts = 1, max_iters = 30)
agree(cases, dists, n_starts = 0, max_iters = 5, n_axes = 40, correction = 'cailliez', ties = 'secondary')
agree(cases, 'pcoa', correction = 'ling', n_axes = 40)
# (Fewer labels than samples: R's own words, of where that is found first, differ.)
cases <- cases[names(cases) != 'few_labs']
agree(cases, c('dbrda', 'capscale'), formula = ~ three + dose, data = `rownames<-`(meta, NULL))
agree(cases, c('dbrda', 'capscale'), groups = meta$two, n_axes = 30)
agree(cases, 'capda', groups = meta$two, permutations = 9)
agree(cases, c(dists, models[1:2]), split = 'block', data = meta, groups = 'two', n_starts = 1, max_iters = 9)
agree(cases[c('dist', 'matrix', 'clust', 'zeros', 'missing')], 'capda', groups = 'two', split = 'day', data = meta, permutations = 9)


# The models =================================================================
forms <- list(
  ~ two, ~ three + dose, ~ dose, ~ used, ~ fac, ~ ord, ~ level, ~ two * dose, ~ two:three, ~ log(dose), ~ poly(dose, 2), ~ factor(day), ~ factor(used), ~ I(dose^2) + dose,
  ~ `Body Site`, ~ `Body Site` + Condition(two), ~ Condition(two), ~ Condition(two + dose), ~ two + Condition(again), ~ two + again, ~ again + two + three, ~ .,
  ~ 1, ~ 0, ~ two - 1, ~ same, ~ own, ~ gap, ~ gap + Condition(two), ~ when, ~ lost, ~ sin(dose), ~ log(-dose), ~ (1 | block), ~ Condition(two):dose, ~ offset(dose), two ~ three,
  '~ two + dose', 'two ~ dose', '~ two +', '~ Body Site', '~ lost', 'two', 'lost', 'Body Site', c('two', 'three'), meta$two, meta$dose, meta$fac, meta$used, meta$when, meta$gap,
  meta$level, stats::setNames(rev(meta$two), rev(rownames(meta))), meta$two[-1L], NULL, NA, 5, TRUE, as.list(meta$two), meta, matrix(1, 24, 2), as.name('two') )
names(forms) <- paste(seq_along(forms), vapply(forms, function (v) substr(paste(deparse(v), collapse = ''), 1L, 30L), ''))
f1  <- lapply(forms, function (v) c(list(counts = X, dm = D), list(formula = v)))
all <- c(model, 'dbrda', 'capscale')
agree(f1, all, data = meta, permutations = 9)
agree(f1, all, data = meta[24:1, ], permutations = 9, split = 'day', n_axes = 2)
agree(f1[1:52], all, permutations = 9)
agree(f1[c(1, 2, 43, 49, 56)], all, groups = 'two', data = meta, permutations = 9)
g1 <- lapply(forms, function (v) list(counts = X, dm = D, groups = v))
agree(g1, c(all, 'capda'), data = meta, permutations = 9)
agree(g1[41:63], c(all, 'capda'), permutations = 9)
agree(g1[43:56], c(all, 'capda'), data = meta, permutations = 9, split = 'day')

datas <- list(
  frame = meta, turned = meta[24:1, ], more = rbind(meta, meta[1:2, ]), few = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[c('two', 'three')]),
  bare_m = unname(as.matrix(meta[1:2])), vector = meta$two, list = as.list(meta), null = NULL, formula = ~ two, sample = cbind(.sample = rownames(meta), `rownames<-`(meta, NULL)),
  others = `rownames<-`(meta, letters[1:24]), grouped = cbind(meta, group = 1, group.1 = 2), number = 5 )
d1 <- lapply(datas, function (v) list(counts = X, dm = D, data = v))
agree(d1, all, formula = ~ two + three, permutations = 9)
agree(d1, c(all, 'capda'), groups = 'two', permutations = 9)
agree(d1, c(all, 'capda'), groups = meta$three, permutations = 9)
agree(d1, c(all, 'capda', plain, dists), split = 'block', groups = 'two', permutations = 9, n_starts = 1, max_iters = 5, tree = tree)

# The table or the distances on a formula's left side.
left <- list(
  plain = list(X ~ two, D ~ two), cond = list(X ~ dose + Condition(two), D ~ dose + Condition(two)), lost = list(nowhere ~ two, nowhere ~ two),
  call = list(X[24:1, ] ~ two + dose, stats::dist(X) ~ two + dose), null = list(NULL ~ two, NULL ~ two), normed = list(normalize(X, 'percent') ~ two, D ~ gap),
  sided = list(~ two, ~ two) )
for (nm in names(left)) {
  a <- list(counts = left[[nm]][[1L]], dm = left[[nm]][[2L]])
  agree(list(data = c(a, list(data = meta)), second = c(a, list(groups = meta)), both = c(a, list(data = meta, formula = ~ three)), one = c(a, list(data = meta, groups = 'two')),
             none = a, wrong = c(a, list(data = ~ two)), split = c(a, list(data = meta, split = 'block')), split2 = c(a, list(groups = meta, split = 'block')),
             split3 = c(a, list(data = meta, split = 'block', formula = ~ dose))), all, permutations = 9, info = nm)
}
agree(list(counts = list(counts = X ~ two, dm = D ~ two, data = meta)), 'rda', norm = 'clr')


# Every argument, at good and bad values =====================================
bad <- list(0, 1, 2L, 3.5, -1, 100, 1e10, NA, NaN, Inf, NULL, 'a', '', 'auto', TRUE, FALSE, c(1, 2), c(a = 2), list(1), character(0), numeric(0), NA_character_, factor('a'), 1i)
names(bad) <- vapply(bad, function (v) paste(deparse(v), collapse = ''), '')
base <- list(
  ca = list(counts = X), dca = list(counts = X), pca = list(counts = X), dpcoa = list(counts = X, taxa_dm = taxa), rda = list(counts = X, formula = ~ two, data = meta),
  cca = list(counts = X, formula = ~ two, data = meta, permutations = 5), pcoa = list(dm = D), nmds = list(dm = D, n_starts = 1, max_iters = 5), mds = list(dm = D, n_starts = 1, max_iters = 5),
  dbrda = list(dm = D, groups = 'two', data = meta), capscale = list(dm = D, groups = 'two', data = meta), capda = list(dm = D, groups = 'two', data = meta, permutations = 9),
  procrustes = list(ord = pcoa(D), target = pca(X), data = meta), procrustes_test = list(ord = pcoa(D), target = pca(X), permutations = 9, data = meta),
  coinertia = list(x = X, y = D, permutations = 9, data = meta), ord_biplot = list(ord = pcoa(D), counts = X) )
for (fn in names(base)) for (arg in setdiff(names(formals(fn)), c('counts', 'dm', 'data', 'formula', 'groups', 'ord', 'target', 'x', 'y', 'cpus', 'taxa_dm', 'tree'))) {
  # (Complex numbers have no node; what 'max_iters' and 'n_starts' leave out would take long.)
  vals <- bad[names(bad) != '0+1i']
  if (arg %in% c('max_iters', 'n_starts', 'permutations')) vals <- vals[!names(vals) %in% '1e+10']
  agree(lapply(vals, function (v) { a <- base[[fn]]; a[arg] <- list(v); a }), fn, info = paste(fn, arg))
}
agree(stats::setNames(lapply(list(1, 2, 0, NA, 'a', 1.5), function (v) list(cpus = v)), 1:6), names(base)[1:3], counts = X)
for (fn in names(base)) agree(list(cpus0 = c(base[[fn]], cpus = 0), cpus1 = c(base[[fn]], cpus = 1), cpus2 = c(base[[fn]], cpus = 2)), fn)
# Without what they need.
# (R's own words, in English; from R 4.5 on, of a class of its own.)
for (fn in c(plain, model, dists, models, pairs, 'ord_biplot'))
  expect_identical(call_outcome(native_call(fn))$message, call_outcome(do.call(fn, list()))$message, info = fn)
agree(list(tree = list(tree = NULL), both = list(tree = tree, taxa_dm = taxa), short = list(tree = `[[<-`(tree, 'edge.length', NULL)), hole = list(tree = `[[<-`(tree, 'edge.length', replace(tree$edge.length, 3L, NA))),
           minus = list(tree = `[[<-`(tree, 'edge.length', replace(tree$edge.length, 3L, -1))), other = list(tree = `[[<-`(tree, 'tip.label', letters[1:9])), wrong = list(tree = 5),
           turned = list(taxa_dm = as.matrix(taxa)[9:1, 9:1]), more = list(taxa_dm = structure(stats::dist(matrix(1:36, 12)), Labels = c('z', colnames(X), 'y', 'w'))),
           bare = list(taxa_dm = structure(taxa, Labels = NULL)), few = list(taxa_dm = stats::dist(1:4)), lost = list(taxa_dm = structure(taxa, Labels = letters[1:9])),
           twice = list(taxa_dm = structure(taxa, Labels = rep('f1', 9))), bent = list(taxa_dm = structure(taxa^4, Labels = colnames(X))), frame = list(taxa_dm = as.data.frame(as.matrix(taxa)))),
      'dpcoa', counts = X)
for (norm in list_norms()) agree(list(a = list(norm = norm), b = list(norm = norm, scale = TRUE), c = list(norm = toupper(norm), split = 'block')), c('pca', 'rda'), counts = X, data = meta, formula = ~ dose)
agree(list(a = list(norm = 'clr', pseudocount = 1), b = list(norm = 'log', split = 'block')), c('pca', 'rda'), counts = X, data = meta)

# Permutations and strata.
perms <- t(vapply(1:7, function (i) ((seq_len(24L) * 5L + i) %% 24L) + 1L, integer(24)))
plist <- list(matrix = perms, doubles = perms + 0, wrong = perms[, -1L], repeated = replace(perms, 9L, perms[2L, 1L]), beyond = perms + 1L, parts = perms + 0.5, text = matrix('a', 2, 24),
              missing = replace(perms, 3L, NA), none = perms[0L, ], zero = 0, one = 1, three = 3)
slist <- list(none = NULL, block = meta$block, name = 'block', fac = meta$fac, level = meta$level, gap = meta$gap, few = meta$block[1:4], numbers = meta$day, dates = meta$when)
for (p in names(plist)) for (s in names(slist)) {
  if (p != 'three' && !s %in% c('none', 'block')) next
  a <- list(a = list(permutations = plist[[p]], strata = slist[[s]], seed = 7))
  agree(a, 'cca', counts = X, formula = ~ two + Condition(dose), data = meta, info = p)
  agree(a, 'capda', dm = D, groups = 'two', data = meta, info = paste(p, s))
  agree(a, 'procrustes_test', ord = X, target = X[, 3:1], info = paste(p, s))
  agree(a, 'coinertia', x = X, y = D, info = p)
  agree(a, c('capda', 'procrustes_test'), dm = D, groups = 'two', ord = X, target = X[, 3:1], data = meta, split = 'day', info = paste(p, s, 'split'))
}
agree(list(cca = list(data = meta, groups = 'gap', permutations = perms)), 'cca', counts = X)
for (k in 1:9) agree(list(a = list(n_pcoa_axes = k), b = list(max_pcoa_axes = k), c = list(n_axes = k)), 'capda', dm = D, groups = 'three', data = meta, permutations = 9)
agree(list(a = list(groups = replace(meta$two, 1:20, 'overall')), b = list(groups = rep(letters[1:24], length.out = 24)), c = list(groups = rep(letters[1:12], 2), n_pcoa_axes = 2), d = list(groups = 'same'),
           e = list(groups = rep(c('n_pcoa_axes', 'overall', 'NA'), 8)), f = list(groups = rep(1:2, each = 12), n_pcoa_axes = 3)), 'capda', dm = D, data = meta, permutations = 9)
agree(list(a = list(dm = stats::dist(rep(1:2, each = 12)))), 'capda', groups = rep(1:2, each = 12), permutations = 9)


# Pairs of configurations ====================================================
P <- pcoa(D); Q <- pca(X, norm = 'clr', pseudocount = 1)
confs <- list(
  ord = P, other = Q, dist = D, stats = stats::dist(X), matrix = X[, 1:3], bare = unname(X[, 1:3]), frame = as.data.frame(X[, 1:2]), bare_f = `rownames<-`(as.data.frame(X[, 1:2]), NULL),
  turned = X[24:1, 2:4], one_col = X[, 2L, drop = FALSE], na_cols = `colnames<-`(X[, 1:3], c('a', NA, '')), few = X[1:20, 1:3], others = `rownames<-`(X, c(letters[1:10], rownames(X)[11:24])),
  twice = `rownames<-`(X, rep('a', 24)), na_name = `rownames<-`(X, replace(rownames(X), 3, NA)), one = X[1L, , drop = FALSE], two = X[1:2, 1:2], same = X * 0 + 1, zeros = stats::dist(X * 0),
  one_d = stats::dist(1), missing = replace(X, 3L, NA), infinite = replace(X + 0, 3L, Inf), text = matrix('a', 24, 2), mixed = data.frame(a = 1:24, b = 'x'), vector = X[, 1L], null = NULL, none = X[, 0L],
  flags = X > 9, split = pca(X, split = meta$block), bad_dist = replace(D, 3L, NA), formula = ~ two, list = list(1) )
for (nm in names(confs)) {
  agree(lapply(confs, function (v) list(ord = v)),    pairs[1:2], target = confs[[nm]], permutations = 5, info = nm)
  if (nm %in% c('ord', 'dist', 'matrix', 'bare', 'few')) agree(lapply(confs, function (v) list(ord = v)), pairs[1:2], target = confs[[nm]], permutations = 5, split = 'day', data = meta, info = nm)
}
axes <- list(1, 2:1, 3, c(1, 1), 4, 9, 10, 0, NA, 1.5, 'a', numeric(0), c(1, 9), Inf, TRUE)
names(axes) <- seq_along(axes)
agree(lapply(axes, function (v) list(axes = v)), pairs[1:2], ord = P, target = X, permutations = 5, symmetric = TRUE)
agree(lapply(axes, function (v) list(axes = v)), pairs[1:2], ord = D, target = Q, n_axes = 5, permutations = 5, dilate = FALSE)

# coinertia(): two tables.
sides <- c(confs[!names(confs) %in% c('split', 'one_d')], list(
  counts = X, percent = normalize(X, 'percent'), dates = meta['when'], logical = meta[c('used', 'dose')], factor = meta$fac, names = c('dose', 'day'), name = 'dose', twice_n = c('dose', 'dose'), lost = c('dose', 'nowhere'),
  not_num = 'two', no_names = character(0), empty = replace(X, 5L + 24L * 0:8, 0), negative = -X, ones = X * 0 + 1), if (!is.null(tables$dgC)) list(dgC = tables$dgC, dge = tables$dge, slam = tables$slam),
  lapply(objs, `[[`, 'counts'))
for (m in list(NULL, 'pca', 'pca_scaled', 'ca', 'pcoa')) {
  agree(lapply(sides, function (v) list(x = v)), 'coinertia', y = X[, 3:9] + 1, x_method = m, permutations = 5, data = meta, info = paste('x', m))
  agree(lapply(sides, function (v) list(y = v)), 'coinertia', x = Q, y_method = m, permutations = 5, data = meta, n_axes = 9, info = paste('y', m))
  agree(lapply(sides, function (v) list(y = v)), 'coinertia', x = X, y_method = m, x_method = 'ca', permutations = 0, info = paste('ca', m))
}
agree(lapply(sides, function (v) list(x = v)), 'coinertia', y = 'dose', permutations = 5, data = meta, split = 'day')
agree(lapply(sides, function (v) list(y = v)), 'coinertia', x = X, permutations = 5, data = meta, split = 'block', x_method = 'ca')
agree(lapply(datas, function (v) list(data = v)), 'coinertia', x = X, y = 'dose', permutations = 5)
agree(list(a = list(x = X, y = X), b = list(x = X, y = X[, 1L]), c = list(x = D, y = D), d = list(x = X[, 1:2], y = cbind(rep(1:2, 12), 1))), 'coinertia', permutations = 5)


# ord_biplot() ===============================================================
two  <- pca(X, split = 'block', data = meta)
ords <- c(confs, list(
  two_axes = pcoa(D, n_axes = 2), rda = rda(X, ~ two, meta), nmds = suppressWarnings(nmds(D, n_starts = 0, max_iters = 5)), dca = suppressWarnings(dca(X)), split_pcoa = pcoa(D, split = 'block', data = meta),
  split_two = two, tsne = structure(X[, 1:2], method = 'tsne'), renamed = `colnames<-`(P, c('a', 'b', 'c')), nameless = `colnames<-`(P, NULL), hole = replace(X + 0, 3L, NA), all_na = replace(X[, 1:2] + 0, 1:24, NA),
  p_hole = replace(P, 3L, NA), result = D, broken = structure(P, eig = 1), kept = structure(two, split = NULL),
  failing = suppressWarnings(pca(replace(X, row(X) < 9L, 3L), split = 'block', data = meta)), bare_split = pca(unname(X), split = meta$block) ))
agree(lapply(ords, function (v) list(ord = v)), 'ord_biplot', counts = X)
agree(lapply(ords, function (v) list(ord = v)), 'ord_biplot', counts = X[24:1, ], norm = 'clr', axes = 1:2)
agree(lapply(ords, function (v) list(ord = v)), 'ord_biplot', counts = t(unname(X)), margin = 2, norm = 'percent')
for (o in list(P, Q, two)) {
  agree(lapply(tables, function (x) list(counts = x)), 'ord_biplot', ord = o)
  agree(turned, 'ord_biplot', ord = o, margin = 2L, norm = 'log')
  agree(objs, 'ord_biplot', ord = o)
  agree(stats::setNames(lapply(c(axes, list('PC1', c('PCoA2', 'PCoA1'), 'x')), function (v) list(axes = v)), 1:18), 'ord_biplot', ord = o, counts = X)
}


# Splits: few and missing levels, and what they say ==========================
splits <- list('block', 'gap', 'day', 'used', 'level', 'same', 'own', 'fac', 'when', 'lost', meta$block, stats::setNames(meta$block, rownames(meta)), rep(c('a', 'b', 'c'), c(1, 2, 21)), 5, NA, c('two', 'day'), NULL)
names(splits) <- seq_along(splits)
s1 <- lapply(splits, function (v) list(split = v))
for (fn in names(base)) if ('split' %in% names(formals(fn))) agree(s1, fn, counts = X, dm = D, data = meta, ord = P, target = Q, x = X, y = D, groups = 'two', n_starts = 0, max_iters = 5, permutations = 9, taxa_dm = taxa)
for (a in list(list(split_adjust = 'level'), list(split_adjust = 'no'), list(p_adjust = 'none'), list(p_adjust = 'BH'), list(p_adjust = 'no'), list(permutations = 1), list(permutations = 0), list(permutations = perms)))
  agree(list(a = a), c('capda', pairs[2:3]), dm = D, groups = 'two', data = meta, split = 'block', ord = P, target = Q, x = X, y = 'dose')
agree(list(a = list(split_adjust = 'level'), b = list(p_adjust = 'BH')), c('capda', pairs[2:3]), dm = D, groups = 'two', data = meta, ord = P, target = Q, x = X, y = D)
