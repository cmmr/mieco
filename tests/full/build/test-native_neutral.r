# neutral_model(), stochasticity_ratio() and titan() as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). The validation tier has thousands of
# random calls.
source('../native_eco.r', local = TRUE)
agree <- eco_agree
each  <- eco_each
bad   <- ECO_BAD

fns  <- c('neutral_model', 'stochasticity_ratio', 'titan')
both <- fns[1:2]
expect_true(all(fns %in% native_functions()))

# Fixed numbers, not R's generator.
n    <- 14L
D    <- 11L
X    <- matrix((seq_len(n * D) * 7919L) %% 17L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', seq_len(D))))
X[X < 8L] <- 0L
meta <- data.frame(row.names = rownames(X), site = rep(c('b', 'a'), 7), num = rep(c(2, 10, 1.5, 7), length.out = 14), fac = factor(rep(c('u', 'v', 'u'), c(4, 5, 5)), levels = c('v', 'w', 'u')), gap = replace(rep(c('p', 'q'), 7), 4L, NA), alone = c('a', rep('b', 13)),
                   wet = rep(c(TRUE, FALSE), 7), half = rep(c('m', 'n'), c(8, 6)), when = as.Date('2024-01-01') + rep(0:1, 7), one = 'x', ph = ((1:14) * 5) %% 11 / 2, hole = replace(((1:14) * 3) %% 7, 2:3, NA), same = 1, stringsAsFactors = FALSE )
few  <- list(n_draws = 9L, n_bootstraps = 9L, permutations = 9L, min_split = 3L)
run  <- function (of, args, ...) do.call(agree, c(list(of, args), utils::modifyList(few, list(...))))

tables <- list(
  int = X, dbl = X + 0, bare = unname(X), others = `rownames<-`(X, NULL), untaxed = `colnames<-`(X, NULL), one = X[, 1L, drop = FALSE], two = X[, 1:2], single = X[1L, , drop = FALSE], pair = X[1:2, ], vector = X[1L, ], even = X[rep(1L, 14L), ],
  empty = replace(X, row(X) == 3L, 0L), empties = replace(X, row(X) %in% 3:12, 0L), gone = replace(X, col(X) == 3L, 0L), zeros = X * 0L, ones = (X > 0) + 0, flags = X > 0, halves = X / 2, negative = replace(X, 5L, -1L), na = replace(X, 5L, NA), inf = replace(X + 0, 5L, Inf), text = matrix('a', 2, 2), null = NULL, list = list(1),
  frame = as.data.frame(X), twice = `colnames<-`(X, c('t1', colnames(X)[-11L])), percent = normalize(X, 'percent'), moxi = moxi_object(X, data = meta), full = X + 1L, same = X * 0L + 3L, large = X * 100 )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
run(fns, each('counts', tables), groups = meta$site, gradient = meta$ph)
run(fns, each('counts', tables))
run(fns, each('counts', tables[names(tables) != 'list']), groups = 'gap', data = meta, gradient = 'hole')
turned <- lapply(Filter(Negate(is.null), tables[c('int', 'bare', 'single', 'dgC', 'slam', 'empty')]), function (x) if (isS4(x)) Matrix::t(x) else t(x))
run(fns, each('counts', turned), groups = rep(1:2, 7), margin = 2L, gradient = meta$ph)
for (fn in fns) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split', 'gradient', 'pool', 'permutations')))
  run(fn, each(a, bad), counts = X, groups = meta$half, gradient = meta$ph, info = a)

groups <- list(
  site = 'site', num = 'num', fac = 'fac', gap = 'gap', alone = 'alone', wet = 'wet', when = 'when', one = 'one', nobody = 'nobody', values = meta$site, named = stats::setNames(rev(meta$half), rev(rownames(meta))), short = 1:3, nas = replace(meta$site, 2:4, NA), all = rep(NA, 14L), factor = meta$fac, addna = addNA(factor(meta$gap)),
  each = 1:14, matrix = matrix(1:14), list = as.list(1:14), null = NULL, two = c('site', 'num') )
run(both, each('groups', groups), counts = X, data = meta)
run(both, each('groups', groups[-(1:9)]), counts = tables$empty)
run(fns, each('data', list(turned = meta[14:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[c('num', 'ph')]), vector = meta$site, list = as.list(meta), text = 'a')), counts = X, groups = 'num', gradient = 'ph')
run(fns, each('data', list(less = meta[-1L, ], list = as.list(meta))), counts = X, groups = meta$half, gradient = meta$ph)
splits <- list(half = 'half', gap = 'gap', alone = 'alone', vector = meta$half, factor = meta$fac, nobody = 'nobody', na = NA)
for (g in list('site', NULL)) run(both, each('split', splits), counts = X, data = meta, groups = g)
run('stochasticity_ratio', each('split', splits), counts = X, data = meta, groups = 'site', split_adjust = 'level', p_adjust = 'BH')

# The neutral model.
P     <- colSums(X)
pools <- list(
  more = cbind(X, zz = 5L), some = X[, 11:3], turned = X[, 11:1], bare = unname(X), fewer = unname(X)[, 1:5], twice = tables$twice, zero = X * 0L, percent = tables$percent, vector = P, one = X[1L, , drop = FALSE], text = 'a', list = list(1), na = tables$na, minus = tables$negative, frame = as.data.frame(X), moxi = tables$moxi, dgC = tables$dgC, null = NULL )
for (x in list(X, unname(X), tables$gone)) agree('neutral_model', each('pool', pools), counts = x, groups = meta$half)
agree('neutral_model', each('pool', list(turned = t(X), bare = unname(t(X)))), counts = t(X), margin = 2)
neutral <- t(vapply(1:20, function (i) as.integer(round(200 * exp(-(1:30) / 4)) + ((1:30) * i * 31L) %% 5L - 2L), integer(30)))
neutral <- pmax(neutral, 0L)
even    <- rarefy(neutral, 300L)
for (x in list(neutral, even, neutral * 50L, (even > 3) + 0L, even[, 1:2], pmin(neutral, 1L))) for (conf in c(0.5, 0.95, 0.999)) agree('neutral_model', list(all = list(), two = list(groups = rep(1:2, 10))), counts = x, conf_level = conf)

# Stochasticity ratios.
choices <- list(jaccard = 'jaccard', bray = 'bray', j = 'j', Bray = 'Bray', none = '', p = 'p', pe = 'pe', f = 'f', ff = 'ff', b = 'b', B = 'B', h = 'h', ho = 'hom', fdr = 'fdr', two = c('bray', 'jaccard'), na = NA_character_, one = 1, factor = factor('bray'))
for (a in c('metric', 'null_model', 'p_adjust')) run('stochasticity_ratio', each(a, choices), counts = X, groups = meta$fac)
for (metric in c('jaccard', 'bray')) for (model in c('pf', 'pe', 'ff')) for (w in c(TRUE, FALSE)) for (B in c(TRUE, FALSE))
  run('stochasticity_ratio', list(one = list(), three = list(groups = rep(c('a', 'b', 'c'), c(5, 5, 4))), alone = list(groups = 'alone', data = meta)), counts = tables$dbl, metric = metric, null_model = model, abundance_weighted = w, compare = B, n_draws = 19L, seed = 5L)

# TITAN.
perms <- t(vapply(1:9, function (k) order((seq_len(n) * (k + 1L)) %% 15L), integer(n)))
grads <- list(ph = 'ph', hole = 'hole', same = 'same', site = 'site', fac = 'fac', when = 'when', wet = 'wet', nobody = 'nobody', values = meta$ph, int = 14:1, named = stats::setNames(1:14, rev(rownames(X))), short = 1:3, na = c(NA, 2:14), nas = rep(NA_real_, 14), inf = c(Inf, 2:14), text = letters[1:14], null = NULL, list = as.list(1:14))
run('titan', each('gradient', grads), counts = X, data = meta)
run('titan', each('gradient', grads[-(1:8)]), counts = X)
expect_identical(call_outcome(native_call('titan', counts = X)), call_outcome(titan(X)))
for (permute in c('split', 'gradient')) run('titan', each('permutations', c(bad[names(bad) != 'big'], list(two = 2, matrix = perms, half = perms + 0.5, narrow = perms[, -1L], one = perms[1L, , drop = FALSE], much = 2e6))), counts = X, gradient = meta$ph, permute = permute)
for (cp in list('z', 'indval', c('z', 'indval'), 'Z')) for (index in list('indval', 'IndVal.g', c('indval_g', 'indval'), 'r')) for (permute in list('split', 'gradient', c('split', 'gradient'), 'x'))
  run('titan', list(a = list(), none = list(n_bootstraps = 0L)), counts = X, gradient = meta$ph, change_point = cp, index = index, permute = permute, seed = 7L)
run('titan', list(low = list(min_purity = 0, min_reliability = 0, alpha = 0.99), high = list(min_purity = 1, min_reliability = 1), seven = list(min_split = 7), eight = list(min_split = 8), one = list(min_split = 1), much = list(n_bootstraps = 2e6)), counts = X, gradient = meta$ph)
