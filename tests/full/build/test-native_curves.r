# Species accumulation and sampling effort, as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object, its
# attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). The validation tier has thousands of
# random calls.

curves <- c('species_accumulation', 'species_pool', 'species_pool_accumulation')
hills  <- c('hill_extrapolation', 'hill_standardize')
expect_true(all(c(curves, hills, 'rarefaction_curve', 'alpha_div_rarefied', 'beta_div_rarefied') %in% native_functions()))

source('../native_eco.r', local = TRUE)
agree <- eco_agree
each  <- eco_each

# Fixed numbers, not R's generator.
n    <- 12L
D    <- 15L
X    <- matrix((seq_len(n * D) * 7919L) %% 13L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', seq_len(D))))
X[X < 6L] <- 0L
X[X > 5L & X < 8L] <- X[X > 5L & X < 8L] - 5L
meta <- data.frame(row.names = rownames(X), site = rep(c('b', 'a', 'c'), 4), num = rep(c(2, 10, 1.5), 4), fac = factor(rep(c('u', 'v', 'u'), each = 4), levels = c('v', 'w', 'u')), gap = replace(rep(c('p', 'q', 'p'), 4), 4L, NA), alone = c('a', rep('b', 11)),
                   wet = rep(c(TRUE, FALSE, TRUE), 4), half = rep(c('m', 'n'), c(7, 5)), ids = letters[1:12], stringsAsFactors = FALSE)
mox  <- moxi_object(X, meta)
tables <- list(
  int = X, dbl = X + 0, bare = unname(X), one = X[, 1L, drop = FALSE], single = X[1L, , drop = FALSE], pair = X[1:2, ], vector = X[1L, ], empty = replace(X, row(X) == 3L, 0L), gone = replace(X, col(X) == 3L, 0L), zeros = X * 0L, ones = (X > 0) + 0, flags = X > 0, halves = X / 2,
  negative = replace(X, 5L, -1L), na = replace(X, 5L, NA), inf = replace(X + 0, 5L, Inf), text = matrix('a', 2, 2), null = NULL, list = list(1), frame = as.data.frame(X), twice = `rownames<-`(X, rep(letters[1:6], 2)), percent = normalize(X, 'percent'), moxi = mox, singles = matrix(diag(4), 4), large = X * 1000L )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
turned <- lapply(Filter(Negate(is.null), tables[c('int', 'bare', 'single', 'dgC', 'slam')]), function (x) if (isS4(x)) Matrix::t(x) else t(x))
groups <- list(
  site = 'site', num = 'num', fac = 'fac', gap = 'gap', alone = 'alone', wet = 'wet', ids = 'ids', nobody = 'nobody', values = meta$site, named = stats::setNames(rev(meta$half), rev(rownames(meta))), short = 1:3, nas = replace(meta$site, 2:4, NA), all = rep(NA, 12L), factor = meta$fac,
  addna = addNA(factor(meta$gap)), dates = as.Date('2024-01-01') + meta$num, matrix = matrix(1:12), list = as.list(1:12), one = rep('a', 12L), null = NULL )
splits <- list(half = 'half', gap = 'gap', alone = 'alone', site = 'site', vector = meta$half, factor = meta$fac, nobody = 'nobody', na = NA)
data   <- list(turned = meta[12:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta['site']), vector = meta$site, list = as.list(meta))
bad    <- c(ECO_BAD, list(start = 'c', rand = 'Rand', wide = matrix(5L)))
perms  <- t(vapply(1:5, function (k) as.integer(c(k:12, seq_len(k - 1L))), integer(12)))


# Accumulation ===============================================================

for (m in c('exact', 'random', 'collector', 'coleman', 'rarefaction')) {
  agree(curves[1], each('counts', tables), method = m, permutations = 19L, info = m)
  agree(curves[1], each('counts', turned), method = m, permutations = 19L, margin = 2L, info = m)
  agree(curves[1], each('groups', groups), counts = X, data = meta, method = m, permutations = 9L, seed = 5, info = m)
  agree(curves[1], each('split', splits),  counts = X, data = meta, method = m, permutations = 9L, info = m)
  agree(curves[1], each('split', splits),  counts = X, data = meta, method = m, permutations = 9L, groups = 'wet', info = m)
}
agree(curves[-1], each('counts', tables), permutations = 19L)
agree(curves[-1], each('counts', turned), permutations = 19L, margin = 2L)
agree(curves[3],  each('counts', tables), permutations = 19L, abundance = TRUE)
agree(curves, each('groups', groups), counts = X, data = meta, permutations = 9L)
agree(curves, each('groups', groups[-(1:8)]), counts = X, permutations = 9L)
agree(curves, each('data', data), counts = X, groups = 'site', permutations = 9L)
agree(curves, each('data', data), counts = X, permutations = 9L)
agree(curves[1], list(gone = list(conditioned = FALSE), chao = list(conditioned = FALSE, gamma = 'chao2'), jack2 = list(conditioned = FALSE, gamma = 'JACK2'), boot = list(conditioned = FALSE, gamma = 'b'), ice = list(conditioned = FALSE, gamma = 'ice'), jack = list(conditioned = FALSE, gamma = 'jack')), counts = X, groups = meta$site)
for (fn in curves) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split')))
  for (m in if (fn == curves[1]) c('exact', 'random') else 'one') agree(fn, each(a, bad), counts = X, method = m, info = paste(fn, a, m))
for (fn in curves[c(1, 3)]) for (g in list(NULL, 'site')) agree(fn, each('permutations', list(all = perms, short = perms[, -1L], odd = replace(perms, 1L, 2L), halves = perms + 0.5, none = perms[0L, ], one = perms[1L, , drop = FALSE])), counts = X, method = 'random', data = meta, groups = g)
agree(curves[2:3], list(small = list(small_sample = FALSE), bc = list(bias_corrected = TRUE), cut = list(cutoff = 2), conf = list(conf_level = 0.5), few = list(min_sites = 5), many = list(min_sites = 13L), first = list(min_sites = 1L), seed = list(seed = -4)), counts = X, groups = 'site', data = meta, permutations = 9L)
agree(curves[3], list(abund = list(abundance = TRUE), both = list(abundance = TRUE, bias_corrected = FALSE, small_sample = FALSE)), counts = X, groups = 'gap', data = meta, permutations = 9L)
agree(curves[3], each('split', splits), counts = X, data = meta, permutations = 9L, min_sites = 4)
agree(curves[3], each('split', splits), counts = X, data = meta, permutations = 9L, min_sites = 6, groups = 'wet')
agree(curves, list(own = list(groups = 'site')), counts = mox, permutations = 9L)


# Hill numbers ===============================================================

agree(hills, each('counts', tables), n_bootstraps = 9L, n_depths = 7L)
agree(hills, each('counts', tables), n_bootstraps = 5L, n_depths = 7L, incidence = TRUE)
agree(hills, each('counts', turned), n_bootstraps = 5L, n_depths = 7L, margin = 2L)
agree(hills, each('counts', tables), n_bootstraps = 0L, n_depths = 40L)
agree(hills, each('groups', groups), counts = X, data = meta, incidence = TRUE, n_bootstraps = 5L)
agree(hills, each('groups', groups), counts = replace(X, row(X) < 4L, 0L), data = meta, incidence = TRUE, n_bootstraps = 5L)
agree(hills, each('groups', groups[c('site', 'values')]), counts = X, n_bootstraps = 5L)
agree(hills, each('data', data), counts = X, incidence = TRUE, groups = 'site', n_bootstraps = 1L)
for (inc in c(TRUE, FALSE)) {
  for (fn in hills) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split', 'incidence')))
    agree(fn, each(a, bad), counts = X, incidence = inc, info = paste(fn, a, inc), n_bootstraps = 3L)
  agree(hills, each('q', list(one = 1, two = c(2, 0), twice = c(1, 1, 0), three = 3, na = c(0, NA), whole = 0:2)), counts = X, incidence = inc, n_bootstraps = 5L, seed = 9)
  agree(hills[1], list(few = list(depths = c(3, 1, 9, 3)), many = list(depths = 1:60), cap = list(depths = c(2, 40, 90), max_depth = 50), deep = list(max_depth = 200), low = list(max_depth = 3), one = list(max_depth = 1), odd = list(n_depths = 5), two = list(n_depths = 2), all = list(n_depths = 200), three = list(n_depths = 3)),
        counts = X, incidence = inc, n_bootstraps = 5L)
  agree(hills[2], list(depth = list(depth = 5), deep = list(depth = 300L), low = list(coverage = 0.1), high = list(coverage = 0.999), full = list(coverage = 1), both = list(coverage = 0.5, depth = 3), base = list(), named = list(coverage = c(a = 0.7)), over = list(coverage = 1.1), pair = list(coverage = c(0.1, 0.2))),
        counts = X, incidence = inc, n_bootstraps = 5L)
  agree(hills[1], each('split', splits), counts = X, data = meta, incidence = inc, n_bootstraps = 5L, n_depths = 5L)
  agree(hills[1], each('split', splits), counts = replace(X, row(X) > 7L, 0L), data = meta, incidence = inc, n_bootstraps = 0L, n_depths = 5L)
}
agree(hills[1], each('split', splits), counts = X, data = meta, incidence = TRUE, groups = 'wet', n_bootstraps = 5L, n_depths = 5L)
agree(hills[1], list(own = list(split = 'half'), both = list(split = 'half', groups = 'wet', incidence = TRUE)), counts = mox, n_bootstraps = 5L)
agree(hills, each('incidence', bad), counts = X, n_bootstraps = 0L)
agree(hills, list(own = list(incidence = TRUE, groups = 'site'), not = list(groups = 'site')), counts = mox, n_bootstraps = 0L)


# Rarefied metrics ===========================================================

tree <- read_tree('((((t1:1,t2:1.5):0.5,(t3:0.3,t4:0.6):1.2):0.4,(t5:2,(t6:0.7,t7:0.2):0.9):0.3):0.5,((t8:1,t9:1.1,t10:0.4):0.8,((t11:0.5,t12:0.5):0.6,(t13:0.2,(t14:0.3,t15:0.1):0.7):0.2):0.9):0.6,x2:3);')
rare <- c('rarefaction_curve', 'alpha_div_rarefied')
agree(rare, each('counts', tables), metric = 'shannon', times = 3L, n_depths = 5L)
agree(rare, each('counts', turned), metric = 'chao1', times = 3L, n_depths = 5L, margin = 2L)
agree(rare, each('counts', c(tables[c('int', 'twice', 'moxi', 'dgC', 'slam')], list(carried = structure(X, tree = tree)))), metric = 'faith', times = 2L, n_depths = 4L)
ids <- METRICS$id[METRICS$div == 'alpha' & !is.na(METRICS$div)]
agree(rare, each('metric', c(stats::setNames(nm = ids), list(none = NULL, two = c('shannon', 'obs'), na = NA_character_, number = 1, text = 'zzz', chao = 'Chao 1', s = 's', blank = '', three = c('observed', 'simpson', 'Shannon', 'faith')))), counts = X, tree = tree, times = 3L, n_depths = 4L, sd = TRUE)
agree(rare[2], list(gone = list()), counts = X, times = 2L)
for (fn in rare) for (a in setdiff(names(formals(fn)), c('counts', 'metric', 'data', 'split', 'tree')))
  agree(fn, each(a, bad), counts = X, metric = if (fn == rare[1]) c('observed', 'hill', 'ace') else 'hill', times = 3L, n_depths = 4L, info = paste(fn, a))
for (m in c('observed', 'fisher', 'chao1', 'ace', 'bwpd', 'renyi')) for (av in c('mean', 'MED', 'medoid', 'me', 'x'))
  agree(rare, list(plain = list(), once = list(times = 1L), other = list(q = 1.5, theta = 0.25, cutoff = 3L, digits = 5L, bias_corrected = FALSE, seed = -3)), counts = X, tree = tree, metric = m, average = av, times = 4L, n_depths = 5L, sd = TRUE, info = paste(m, av))
agree(rare[1], list(some = list(depths = c(20, 5, 5, 1)), beyond = list(depths = c(5, 900)), cap = list(depths = c(5, 30, 50), max_depth = 30), small = list(max_depth = 10), all = list(analytic = TRUE), none = list(analytic = FALSE), deep = list(max_depth = 1000), one = list(max_depth = 1), many = list(n_depths = 100)), counts = X, metric = 'observed', times = 2L)
agree(rare[1], list(all = list(analytic = TRUE), none = list(analytic = FALSE), two = list(metric = c('simpson', 'observed'), analytic = TRUE), three = list(metric = c('simpson', 'observed', 'simpson'))), counts = X, metric = c('observed', 'simpson'), times = 2L, n_depths = 4L)
agree(rare[1], each('split', splits), counts = X, data = meta, metric = c('observed', 'invsimpson'), times = 2L, n_depths = 4L)
agree(rare[1], each('split', splits), counts = replace(X, row(X) > 7L, 0L), data = meta, times = 2L, n_depths = 4L)
agree(rare[1], list(own = list(split = 'half')), counts = mox, times = 2L, n_depths = 4L)
agree(rare[2], list(low = list(depth = 1), all = list(depth = 20L), most = list(depth = 58), over = list(depth = 1e6), two = list(depth = c(5, 6)), max = list(seed = 2147483647)), counts = X, metric = 'shannon', times = 3L, sd = TRUE)

# Distances: the metrics of beta diversity, and the draws' medians and medoids.
betas <- METRICS$id[METRICS$div == 'beta' & !is.na(METRICS$div)]
beta  <- 'beta_div_rarefied'
agree(beta, each('counts', tables), metric = 'bray', times = 3L)
agree(beta, each('counts', turned), metric = 'jaccard', times = 3L, margin = 2L)
agree(beta, each('counts', c(tables[c('int', 'twice', 'moxi', 'dgC', 'slam')], list(carried = structure(X, tree = tree)))), metric = 'unweighted_unifrac', times = 2L)
agree(beta, each('metric', c(stats::setNames(nm = betas), list(none = NULL, two = c('bray', 'jaccard'), na = NA_character_, number = 1, text = 'zzz', name = 'Bray-Curtis', b = 'b', blank = ''))), counts = X, tree = tree, times = 3L, sd = TRUE)
# (Of a formula, and of numbers past the integers, as `pairs`, R warns too.)
for (a in setdiff(names(formals(beta)), c('counts', 'metric', 'tree')))
  for (av in c('mean', 'medoid')) agree(beta, each(a, c(if (a == 'pairs') bad[setdiff(names(bad), c('formula', 'big'))] else bad, list(pair = c(1, 3), log = 'clr', linkage = 'average'))), counts = X, metric = 'generalized_unifrac', tree = tree, times = 3L, average = av, info = paste(a, av))
wants <- list(all = NULL, some = list(pairs = c(1, 5, 3)), one = list(pairs = 2), chosen = list(pairs = function (i, j) j - i < 3), wards = list(clust = 'ward.D2'), pcoa = list(clust = 'pcoa'), none = list(clust = 'none'), named = list(clust = c(a = 'none')), no = list(clust = FALSE),
  once = list(times = 1L), many = list(times = 7), last = list(seed = 2147483647), low = list(depth = 1), deep = list(depth = 58), over = list(depth = 1e6), both = list(pairs = 1:3, clust = 'average'), log = list(norm = 'clr'), logs = list(norm = 'log', pseudocount = 2), small = list(counts = X[1:2, ], depth = 5))
for (av in c('mean', 'median', 'medoid', 'med', 'Mea', 'm', 'x')) for (sd in c(TRUE, FALSE)) for (m in c('bray', 'euclidean', 'minkowski', 'weighted_unifrac'))
  agree(beta, wants, counts = X, metric = m, tree = tree, average = av, sd = sd, times = 4L, info = paste(av, sd, m))
agree(beta, wants, counts = unname(X), metric = 'bray', average = 'median', sd = TRUE, times = 4L)
agree(beta, list(text = list(power = '2'), alpha = list(metric = 'generalized_unifrac', alpha = '0.3')), counts = X, metric = 'minkowski', tree = tree, times = 2L)
# (So many rarefactions are refused before anything is allocated.)
agree('beta_div_rarefied', list(many = list(times = 2e6), more = list(times = 1e10)), counts = X, metric = 'bray')
