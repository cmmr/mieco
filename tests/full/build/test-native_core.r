# The core microbiome, shared features and abundance classes as the C core runs them
# by name (native_call(), R/native_call.r) against the R functions: the same object,
# its attributes in the same order, the same errors, warnings and messages
# (plans/core_call.md, "Parity is the test"). The validation tier has thousands of
# random calls.
source('../native_eco.r', local = TRUE)
agree <- eco_agree
each  <- eco_each
bad   <- ECO_BAD

fns  <- c('core_features', 'core_abundance', 'abundance_classes', 'core_occupancy', 'shared_features')
cut  <- fns[c(1, 3, 4)]
rule <- fns[c(1, 2, 5)]
expect_true(all(fns %in% native_functions()))

# Fixed numbers, not R's generator.
n    <- 12L
D    <- 9L
X    <- matrix((seq_len(n * D) * 7919L) %% 13L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', seq_len(D))))
X[X < 6L] <- 0L
meta <- data.frame(row.names = rownames(X), site = rep(c('b', 'a', 'c'), 4), num = rep(c(2, 10, 1.5), 4), fac = factor(rep(c('u', 'v', 'u'), each = 4), levels = c('v', 'w', 'u')), gap = replace(rep(c('p', 'q', 'p'), 4), 4L, NA), alone = letters[1:12],
                   wet = rep(c(TRUE, FALSE, TRUE), 4), half = rep(c('m', 'n'), c(7, 5)), when = as.Date('2024-01-01') + rep(0:2, 4), one = 'x', six = rep(letters[1:6], 2), stringsAsFactors = FALSE )

tables <- list(
  int = X, dbl = X + 0, bare = unname(X), others = `rownames<-`(X, NULL), untaxed = `colnames<-`(X, NULL), one = X[, 1L, drop = FALSE], single = X[1L, , drop = FALSE], pair = X[1:2, ], vector = X[1L, ], even = X[rep(1L, 12L), ],
  empty = replace(X, row(X) == 3L, 0L), empties = replace(X, row(X) %in% 3:10, 0L), gone = replace(X, col(X) == 3L, 0L), zeros = X * 0L, ones = (X > 0) + 0, flags = X > 0, thirds = X / 3, negative = replace(X, 5L, -1L), na = replace(X, 5L, NA), inf = replace(X + 0, 5L, Inf), text = matrix('a', 2, 2), null = NULL, list = list(1),
  frame = as.data.frame(X), twice = `colnames<-`(X, c('t1', colnames(X)[-9L])), percent = normalize(X, 'percent'), clr = normalize(X + 1L, 'clr'), moxi = moxi_object(X, data = meta), full = X + 1L, same = X * 0L + 3L, large = X * 1e5 )
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
agree(fns, each('counts', tables), groups = meta$site)
agree(fns, each('counts', tables))
agree(fns, each('counts', tables[names(tables) != 'list']), groups = 'gap', data = meta, detection = 0.1, prevalence = 0.3)
agree(rule, each('counts', tables), groups = rep(1:2, 6), detection = 8, prevalence = 2)
turned <- lapply(Filter(Negate(is.null), tables[c('int', 'bare', 'single', 'dgC', 'slam', 'empty')]), function (x) if (isS4(x)) Matrix::t(x) else t(x))
agree(fns, each('counts', turned), groups = rep(1:3, 4), margin = 2L)
for (fn in fns) for (a in setdiff(names(formals(fn)), c('counts', 'groups', 'data', 'split')))
  agree(fn, each(a, bad), counts = X, groups = meta$half, info = a)

groups <- list(
  site = 'site', num = 'num', fac = 'fac', gap = 'gap', alone = 'alone', wet = 'wet', when = 'when', one = 'one', six = 'six', nobody = 'nobody', values = meta$site, named = stats::setNames(rev(meta$half), rev(rownames(meta))), short = 1:3, nas = replace(meta$site, 2:4, NA), all = rep(NA, 12L), factor = meta$fac, addna = addNA(factor(meta$gap)),
  matrix = matrix(1:12), list = as.list(1:12), null = NULL, two = c('site', 'num') )
agree(fns, each('groups', groups), counts = X, data = meta)
agree(fns, each('groups', groups[-(1:10)]), counts = tables$empties)
agree(fns, each('data', list(turned = meta[12:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta['site']), vector = meta$site, list = as.list(meta), text = 'a')), counts = X, groups = 'site')
agree(fns, each('data', list(less = meta[-1L, ], list = as.list(meta))), counts = X, groups = meta$half)

# The rule, and the grids.
limits <- list(none = 0, tenth = 0.1, small = 1e-6, one = 1, seven = 7, half = 7.5, much = 1e9, near = 1 - 1e-16, exact = 12 / 66, several = c(0, 0.1, 0.05), counts = c(3, 1, 9), mixed = c(0.1, 2), zeros = c(0, 0), empty = numeric(0), minus = c(1, -1), na = c(1, NA), inf = c(1, Inf), matrix = matrix(1:2), text = 'a')
shares <- list(none = 0, half = 0.5, tenth = 0.1, third = 1 / 3, one = 1, three = 3, all = Inf, much = 100, part = 1.5, several = c(0.1, 3, Inf, 0.1), empty = numeric(0), minus = -1, na = NA_real_, matrix = matrix(0.5))
for (x in list(X, tables$thirds, tables$ones)) {
  agree(rule, each('detection', limits), counts = x, groups = meta$site)
  agree(rule, each('prevalence', shares), counts = x, groups = meta$site)
  agree('core_features', each('detections', limits), counts = x)
  agree('core_features', each('detections', limits), counts = x, detection = 2, groups = meta$site)
  agree('core_features', each('detections', limits), counts = x, detection = 0.2)
  agree('core_features', each('prevalences', shares), counts = x, groups = meta$half, prevalence = 0.7)
}
agree('shared_features', list(none = list(detection = 100, prevalence = 0.5), all = list(detection = 100, prevalence = Inf), one = list(detection = 100), share = list(detection = 0.9), three = list(detection = 0.9, prevalence = 3)), counts = X, groups = meta$site)
agree('shared_features', list(none = list(detection = 2)), counts = normalize(X, 'percent'), groups = meta$site)
wide <- matrix((seq_len(60 * 40) * 104729L) %% 7L == 0L, 60, 40) + 0L
agree(fns, list(many = list(groups = rep(1:30, 2)), few = list(groups = rep(1:5, 12))), counts = wide)
agree('shared_features', list(more = list(groups = 1:60)), counts = wide)

# Classes and ranks.
agree('abundance_classes', each('rule', list('all_samples', 'mean', 'All', 'M', 'x', '', NA_character_, c('mean', 'all_samples'), factor('mean'))), counts = tables$gone, groups = meta$site, abundant = 0.2, rare = 0.05)
agree('abundance_classes', list(same = list(abundant = 0.1, rare = 0.1), turned = list(abundant = 0.1, rare = 0.25), tiny = list(rare = 1e-310), exact = list(abundant = 7 / 51, rare = 6 / 61), close = list(abundant = 0.3, rare = 0.1 + 0.2)), counts = X)
agree('core_occupancy', each('rule', list('last_increase', 'elbow', 'Last', 'E', 'x', '', NA_character_, c('elbow', 'x'))), counts = X, groups = meta$site)
for (x in list(X, tables$even, tables$thirds, tables$one, tables$empty)) agree('core_occupancy', list(one = list(max_rank = 1), three = list(max_rank = 3), all = list(max_rank = Inf), much = list(max_rank = 1e12), steep = list(increase = 1.5), flat = list(increase = 1), elbow = list(rule = 'elbow', max_rank = 2)), counts = x)
splits <- list(half = 'half', gap = 'gap', alone = 'alone', vector = meta$half, factor = meta$fac, nobody = 'nobody', na = NA)
agree(cut, each('split', splits), counts = X, data = meta, groups = 'site')
agree(cut, each('split', splits), counts = tables$gone, data = meta)
agree(cut, each('split', splits[1:2]), counts = tables$empties, data = meta)
