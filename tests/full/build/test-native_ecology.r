# nodf() and its test, niche breadth, simper() and indicator_species() as the C core
# runs them by name (native_call(), R/native_call.r) against the R functions: the
# same object, its attributes in the same order, the same errors, warnings and
# messages (plans/core_call.md, "Parity is the test"). The validation tier has
# thousands of random calls.
source('../native_eco.r', local = TRUE)
agree <- eco_agree
each  <- eco_each
bad   <- ECO_BAD

nested <- c('nodf', 'weighted_nodf', 'nodf_test')
niche  <- c('niche_breadth', 'niche_breadth_test', 'niche_breadth_community')
groupy <- c('simper', 'indicator_species')
fns    <- c(nested, niche, groupy)
expect_true(all(fns %in% native_functions()))

# Fixed numbers, not R's generator.
n    <- 12L
D    <- 9L
X    <- matrix((seq_len(n * D) * 7919L) %% 13L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', seq_len(D))))
X[X < 5L] <- 0L
meta <- data.frame(row.names = rownames(X), site = rep(c('b', 'a', 'c'), 4), num = rep(c(2, 10, 1.5), 4), fac = factor(rep(c('u', 'v', 'u'), each = 4), levels = c('v', 'w', 'u')), gap = replace(rep(c('p', 'q', 'p'), 4), 4L, NA), alone = letters[1:12],
                   wet = rep(c(TRUE, FALSE, TRUE), 4), half = rep(c('m', 'n'), c(7, 5)), when = as.Date('2024-01-01') + rep(0:2, 4), one = 'x', stringsAsFactors = FALSE )
meta$`a+b` <- rep(c('a', 'b+a', 'a+b'), 4)


# Tables =====================================================================

tables <- list(
  int = X, dbl = X + 0, bare = unname(X), others = `rownames<-`(X, NULL), untaxed = `colnames<-`(X, NULL), one = X[, 1L, drop = FALSE], single = X[1L, , drop = FALSE], pair = X[1:2, ], vector = X[1L, ],
  empty = replace(X, row(X) == 3L, 0L), empties = replace(X, row(X) %in% 3:10, 0L), gone = replace(X, col(X) == 3L, 0L), zeros = X * 0L, ones = (X > 0) + 0, flags = X > 0, halves = X / 2, negative = replace(X, 5L, -1L), na = replace(X, 5L, NA), inf = replace(X + 0, 5L, Inf), text = matrix('a', 2, 2), null = NULL, list = list(1),
  frame = as.data.frame(X), twice = `colnames<-`(X, c('t1', colnames(X)[-9L])), percent = normalize(X, 'percent'), clr = normalize(X + 1L, 'clr'), moxi = moxi_object(X, data = meta), full = X + 1L, stairs = (row(X) + col(X) <= 10) + 0L, same = X * 0L + 3L )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
agree(fns, each('counts', tables), groups = meta$site, n_draws = 19L, permutations = 19L)
agree(fns, each('counts', tables[!names(tables) %in% c('list')]), groups = 'gap', data = meta, n_draws = 9L, permutations = 9L)
agree(niche, each('counts', tables), n_draws = 19L)
turned <- lapply(Filter(Negate(is.null), tables[c('int', 'bare', 'single', 'dgC', 'slam', 'empty')]), function (x) if (isS4(x)) Matrix::t(x) else t(x))
agree(fns, each('counts', turned), groups = rep(1:3, 4), margin = 2L, n_draws = 9L, permutations = 9L)
for (fn in fns) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split', 'strata', 'permutations')))
  agree(fn, each(a, bad), counts = X, groups = meta$half, n_draws = 9L, permutations = 9L, info = a)
expect_identical(native_differ(list(simper = list('simper', counts = X), indicator_species = list('indicator_species', counts = X))), character(0))


# Nestedness =================================================================

models <- list('r00', 'R0', 'r1', 'r2', 'c0', 'curveball', 'quasi.swap', 'independent_swap', 'trial_swap', 'swap', 'tswap', 'r00_samp', 'r0samp', 'c0samp', 'swsh_samp', 'swshsamp', 'other', NA_character_, c('r0', 'r1'), factor('r0'))
for (weighted in c(TRUE, FALSE)) for (order in c(TRUE, FALSE)) for (x in list(X, tables$stairs, tables$full))
  agree('nodf_test', each('null_model', models), counts = x, weighted = weighted, order = order, n_draws = 19L, seed = 4, wbinary = order)
for (side in list('greater', 'less', 'two.sided', 'Two Sided', 'both')) agree('nodf_test', list(own = list(alternative = side)), counts = X, n_draws = 39L, null_model = 'r1')
agree('nodf_test', each('n_swaps', list('auto', 0, 1L, 50, 'Auto', NULL, 1e9 + 0.5)), counts = X, n_draws = 9L, null_model = 'trial_swap')
agree('weighted_nodf', list(a = list(order = FALSE, wbinary = TRUE), b = list(wbinary = TRUE), c = list(order = c(a = TRUE))), counts = X)


# Niche breadth ==============================================================

indices <- c('levins', 'levins_std', 'shannon', 'hurlbert', 'feinsinger', 'occurrence')
agree(niche, each('index', c(as.list(indices), list(indices, rev(indices), c('Shannon', 'levins', 'shannon'), 'Levins.Std', c('levins', 'x', 'y'), character(0), c(NA, 'levins'), 'occurrence'))), counts = tables$empty, n_draws = 9L)
agree(niche, each('norm', list('none', 'PERCENT', 'chord', 'hellinger', 'binary', 'clr', c('none', 'percent'))), counts = X, index = 'hurlbert', groups = 'site', data = meta, n_draws = 9L)
shares <- list(
  named = c(c = 1, a = 2, b = 5), more = c(a = 1, b = 1, c = 2, d = 4), less = c(a = 1, b = 2), order = c(3, 1, 2), few = 1:2, zero = c(0, 1, 2), minus = c(-1, 1, 2), na = c(NA, 1, 2), table = table(meta$site), counts = tapply(rep(1, 12), meta$site, sum), text = letters[1:3], matrix = matrix(1:3), factor = factor(1:3), int = 1:3, list = list(1, 2, 3) )
agree(niche[1:2], each('resources', shares), counts = X, index = 'feinsinger', groups = meta$site, n_draws = 9L)
agree(niche[1:2], each('resources', list(all = 1:12, named = stats::setNames(1:12, rownames(X)))), counts = X, index = 'hurlbert', n_draws = 9L)
agree('niche_breadth_test', each('null_model', list('quasiswap', 'QuasiSwap_count', 'r2dtable', 'r2d', 'curveball')), counts = X, n_draws = 19L, seed = 9L, conf_level = 0.8)
own <- list(
  result = niche_breadth(X, index = indices), other = niche_breadth(X, index = 'shannon'), named = stats::setNames((1:9) / 7, rev(colnames(X))), bare = (1:9) / 7, short = 1:3, some = c(t1 = 1, t2 = 5, t9 = NA, zz = 4), inf = c(Inf, 1:8), text = letters[1:9], matrix = matrix(1:9), test = niche_breadth_test(X, n_draws = 9L), frame = data.frame(levins = 1:9), logical = rep(TRUE, 9L) )
for (w in c(TRUE, FALSE)) for (x in list(X, unname(X), tables$empty)) agree('niche_breadth_community', each('breadth', own), counts = x, weighted = w)


# Groups, strata, permutations ===============================================

groups <- list(
  site = 'site', num = 'num', fac = 'fac', gap = 'gap', alone = 'alone', wet = 'wet', when = 'when', plus = 'a+b', one = 'one', nobody = 'nobody', values = meta$site, named = stats::setNames(rev(meta$half), rev(rownames(meta))), short = 1:3, nas = replace(meta$site, 2:4, NA), all = rep(NA, 12L), factor = meta$fac, addna = addNA(factor(meta$gap)),
  close = rep(c(0.1, 0.1 + 1e-17, 0.3), 4), matrix = matrix(1:12), list = as.list(1:12), null = NULL, two = c('site', 'num') )
of <- c(niche[1:2], groupy)
agree(of, each('groups', groups), counts = X, data = meta, n_draws = 9L, permutations = 19L, index = 'levins')
agree(of, each('groups', groups[-(1:10)]), counts = X, n_draws = 9L, permutations = 19L)
agree(of, each('groups', groups[c('site', 'nas', 'factor', 'addna')]), counts = tables$empty, data = meta, n_draws = 9L, permutations = 19L)
agree(of, each('data', list(turned = meta[12:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta['site']), vector = meta$site, list = as.list(meta), text = 'a')), counts = X, groups = 'site', n_draws = 9L, permutations = 9L)
agree(of, each('data', list(less = meta[-1L, ], list = as.list(meta))), counts = X, groups = meta$half, n_draws = 9L, permutations = 9L)
agree(groupy, each('strata', groups), counts = X, groups = 'half', data = meta, permutations = 19L, seed = 3L)
perms <- t(vapply(1:9, function (k) order((seq_len(n) * (k + 1L)) %% 13L), integer(n)))
agree(groupy, each('permutations', c(bad[names(bad) != 'big'], list(matrix = perms, doubles = perms + 0, half = perms + 0.5, narrow = perms[, -1L], wrong = replace(perms, 1L, perms[1L, 2L]), beyond = perms + 5, na = replace(perms, 4L, NA), none = perms[0L, ]))), counts = X, groups = meta$site)
agree(groupy, list(both = list(strata = meta$half), gap = list(groups = replace(meta$site, 1L, NA))), counts = X, groups = meta$site, permutations = perms)
for (norm in c('none', 'percent', 'chord', 'hellinger', 'binary', 'chisq', 'tmm', 'css', 'CLR', 'log')) agree('simper', list(norm = list(norm = norm)), counts = X, groups = meta$site, permutations = 9L, p_adjust = 'holm')
for (x in list(X, tables$empty, tables$ones, tables$same)) for (index in list('indval', 'IndVal.g', 'r', 'r.g', 'R_G', c('indval_g', 'indval', 'r', 'r_g'), c('r', 'r_g'), 'phi', NA, 2)) for (negative in c(FALSE, TRUE))
  agree('indicator_species', list(own = list(index = index)), counts = x, groups = meta$site, negative = negative, permutations = 19L)
combos <- list(
  names = c('a', 'b+c', 'c+b', 'a'), ids = c(3, 1, 7, 1), all = 1:7, beyond = 8, zero = 0, half = 1.5, none = character(0), numbers = numeric(0), na = c('a', NA), unknown = c('a', 'd'), twice = 'a+a', factor = factor('a+c'), flag = TRUE, whole = 'a+b+c', list = list('a') )
for (index in c('indval', 'r')) { agree('indicator_species', each('combinations', combos), counts = X, groups = meta$site, index = index, permutations = 9L); agree('indicator_species', each('combinations', combos[1:3]), counts = X, groups = meta$site, index = index, min_order = 2, max_order = 2, permutations = 9L) }
agree('indicator_species', each('combinations', list('a+b', 'a+a+b', 'b+a', 'b+a+a+b', 'a+b+a', 'a+b+b')), counts = X, groups = meta$`a+b`, permutations = 9L)
agree('indicator_species', list(low = list(min_order = 2), high = list(max_order = 1), three = list(min_order = 3), far = list(max_order = 4), turned = list(min_order = 3, max_order = 2)), counts = X, groups = meta$site, permutations = 0)
agree('indicator_species', list(three = list(min_order = 3)), counts = X, groups = meta$site, index = 'r')
wide <- matrix(X, 36L, 9L, dimnames = list(NULL, colnames(X)))
agree('indicator_species', list(some = list(max_order = 2L), all = list(), far = list(groups = 1:36)), counts = wide, groups = rep(1:24, length.out = 36), permutations = 3L)
splits <- list(half = 'half', gap = 'gap', alone = 'alone', vector = meta$half, factor = meta$fac, nobody = 'nobody', na = NA)
for (scope in list('all', 'level')) agree('indicator_species', each('split', splits), counts = X, data = meta, groups = 'site', split_adjust = scope, permutations = 19L)
agree('indicator_species', each('split', splits[1:3]), counts = tables$gone, data = meta, groups = 'wet', strata = 'site', permutations = 19L, p_adjust = 'holm')
