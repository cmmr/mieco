# The functions of phylogenetic structure and turnover, and those whose result is
# a tree, as the C core runs them by name (native_call(), R/native_call.r) against
# the R functions: the same object, its attributes in the same order, the same
# errors, warnings and messages (plans/core_call.md, "Parity is the test").
# native_differ() is in helper.r. The validation tier has thousands of random calls.

ses   <- c('mpd_ses', 'mntd_ses')
tests <- c(ses, 'beta_nti', 'raup_crick_bray', 'raup_crick_null', 'assembly_processes', 'icamp')
trees <- c('read_tree', 'root_midpoint', 'prune_tree')
expect_true(all(c(tests, 'phylo_signal', trees) %in% native_functions()))

# (On Windows from R 4.5 on, R ended without a word two thirds through this
# file on GitHub's machines: until it is found, the cases name themselves there.)
if (.Platform$OS.type == 'windows') options(mieco.trace_cases = TRUE)

source('../native_eco.r', local = TRUE)
agree <- eco_agree
each  <- eco_each

# Fixed numbers, not R's generator.
n    <- 9L
D    <- 14L
X    <- matrix((seq_len(n * D) * 7919L) %% 11L, n, D, dimnames = list(sprintf('S%02d', seq_len(n)), paste0('t', seq_len(D))))
X[X < 4L] <- 0L
tree <- read_tree('((((t1:1,t2:1.5):0.5,(t3:0.3,t4:0.6):1.2):0.4,(t5:2,(t6:0.7,t7:0.2):0.9):0.3):0.5,((t8:1,t9:1.1,t10:0.4):0.8,((t11:0.5,t12:0.5):0.6,(t13:0.2,(t14:0.3,x1:0.1):0.7):0.2):0.9):0.6,x2:3);')
dm   <- stats::dist(outer(seq_len(D + 2L), 1:3, function (i, j) (i * j * 37) %% 19))
attr(dm, 'Labels') <- c('x9', rev(colnames(X)), 'x8')
meta <- data.frame(row.names = rownames(X), site = rep(c('b', 'a', 'c'), 3), num = rep(c(2, 10, 1.5), 3), fac = factor(rep(c('u', 'v', 'u'), each = 3), levels = c('v', 'w', 'u')), gap = replace(rep(c('p', 'q', 'p'), 3), 4L, NA), alone = letters[1:9],
                   wet = rep(c(TRUE, FALSE, TRUE), 3), half = rep(c('m', 'n'), c(5, 4)), stringsAsFactors = FALSE)


mox  <- moxi_object(X)
mox$trees <- list(phylogeny = list(axis = 'taxon', tree = tree, metric = NULL, attributes = list()))

# Tables, trees and distances ================================================

tables <- list(
  int = X, dbl = X + 0, bare = unname(X), others = `rownames<-`(X, NULL), untaxed = `colnames<-`(X, NULL), one = X[, 1L, drop = FALSE], two = X[, 1:2], single = X[1L, , drop = FALSE], pair = X[1:2, ], vector = X[1L, ], numbers = as.integer(X[1L, ]),
  empty = replace(X, row(X) == 3L, 0L), gone = replace(X, col(X) == 3L, 0L), zeros = X * 0L, ones = (X > 0) + 0, flags = X > 0, halves = X / 2, negative = replace(X, 5L, -1L), na = replace(X, 5L, NA), inf = replace(X + 0, 5L, Inf), text = matrix('a', 2, 2), null = NULL, list = list(1),
  frame = as.data.frame(X), twice = `colnames<-`(X, c('t1', colnames(X)[-14L])), strange = `colnames<-`(X, c('zz', 'yy', colnames(X)[-(1:2)])), percent = normalize(X, 'percent'), moxi = mox, carried = structure(X, tree = tree), nested = (row(X) >= col(X)[, 1:14]) + 0L )
tables$nested <- `dimnames<-`(tables$nested, dimnames(X))
if (requireNamespace('Matrix', quietly = TRUE)) tables$dgC <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
if (requireNamespace('slam', quietly = TRUE))   tables$slam <- slam::as.simple_triplet_matrix(X)
for (by in list(list(tree = tree), list(taxa_dm = dm), list()))
  do.call(agree, c(list(tests, each('counts', tables), n_draws = 19L, seed = 3L, max_distance = 0.4, min_bin_size = 3L, info = names(by)), by))
turned <- lapply(Filter(Negate(is.null), tables[c('int', 'bare', 'single', 'dgC', 'slam')]), function (x) if (isS4(x)) Matrix::t(x) else t(x))
agree(tests, each('counts', turned), n_draws = 9L, tree = tree, margin = 2L, min_bin_size = 2L)

dms <- list(
  matrix = as.matrix(dm), bare = stats::dist(1:14), short = stats::dist(1:5), fewer = as.matrix(dm)[1:9, 1:9], frame = as.data.frame(as.matrix(dm)), exact = stats::as.dist(as.matrix(dm)[colnames(X), colnames(X)]), na = replace(dm, 3L, NA), zero = dm * 0, both = structure(dm, Labels = rep('a', 16L)),
  negative = -dm, odd = matrix(1:6, 2), text = 'a', clust = bray(t(X), clust = 'average') )
agree(tests, each('taxa_dm', dms), counts = X, n_draws = 9L, max_distance = 0.4, min_bin_size = 3L)
agree(tests, list(both = list(taxa_dm = dm, tree = tree)), counts = X)
some <- function (...) utils::modifyList(tree, list(...))
odd  <- list(
  none = some(edge.length = NULL), na = some(edge.length = replace(tree$edge.length, 2L, NA)), negative = some(edge.length = replace(tree$edge.length, 2L, -1)), text = some(edge.length = as.character(tree$edge.length)), few = some(edge.length = 1), zero = some(edge.length = tree$edge.length * 0),
  untipped = some(tip.label = NULL), list = unclass(tree), string = 'tree', factor = some(tip.label = factor(tree$tip.label)), repeated = some(tip.label = replace(tree$tip.label, 16L, 't1')), edge = some(edge = tree$edge + 0), halves = some(edge = tree$edge + 0.5), edgeless = some(edge = NULL),
  flat = some(edge = as.vector(tree$edge)), wide = some(edge = cbind(tree$edge, 1L)), moxi = mox, nodes = some(node.label = paste0('n', seq_len(tree$Nnode))), counts = some(node.label = seq_len(tree$Nnode) + 0.5), labels = some(node.label = 'a'), codes = some(node.label = factor(rev(seq_len(tree$Nnode)))),
  Nnode = some(Nnode = 3), noNnode = some(Nnode = NULL), textNnode = some(Nnode = 'a'), parents = some(edge = replace(tree$edge, 27L, 1L)), loops = some(edge = replace(tree$edge, 3L, 2L)), cut = some(edge = tree$edge[-1L, ], edge.length = tree$edge.length[-1L]), beyond = some(edge = replace(tree$edge, 1L, 99L)),
  naedge = some(edge = replace(tree$edge, 1L, NA)), one = structure(list(edge = cbind(2L, 1L), Nnode = 1L, tip.label = 't1', edge.length = 1), class = 'phylo'), hundred = some(tip.label = seq_along(tree$tip.label)), inf = some(edge.length = replace(tree$edge.length, 2:3, c(Inf, NaN))), midpoint = root_midpoint(tree) )
agree(tests, each('tree', odd), counts = X, n_draws = 9L, max_distance = 0.4, min_bin_size = 3L)


# The null models ============================================================

models <- list('taxa_labels', 'richness', 'frequency', 'sample_pool', 'phylogeny_pool', 'independent_swap', 'trial_swap', 'exact', 'Taxa.Labels', 'IndependentSwap', 'other', NA_character_, 1, c('richness', 'exact'), character(0), NULL, c(a = 'Exact'), factor('exact'))
for (by in list(list(tree = tree), list(taxa_dm = dm))) for (weighted in c(TRUE, FALSE)) for (x in list(X, tables$nested, tables$empty))
  do.call(agree, c(list(ses, each('null_model', models), counts = x, weighted = weighted, n_draws = 29L, n_swaps = 40, seed = 11), by))
agree(ses, each('null_model', models[c(1, 5, 6, 8)]), counts = X[, 1L, drop = FALSE], tree = tree, n_draws = 9L)
agree(ses, each('null_model', models[c(1, 5, 6, 8)]), counts = replace(X[, 1L, drop = FALSE], 2L, 0L), tree = odd$one, n_draws = 9L)

bad <- ECO_BAD
for (fn in tests) for (a in setdiff(names(formals(fn)), c('counts', 'tree', 'taxa_dm', 'null_model', 'groups', 'data', 'split', 'beta_nti', 'rc_bray', 'pairs')))
  agree(fn, each(a, bad), counts = X, tree = tree, n_draws = 9L, info = a)
pairs <- list(two = c(3, 1), twice = c(5, 5, 2), all = 1:36, flags = rep(c(TRUE, FALSE), 18), short = TRUE, none = integer(0), beyond = 40, half = 1.5, fun = function (i, j) i < 3, lost = function (i, j) stop('no'), text = 'a', na = NA)
agree(tests[3:5], each('pairs', pairs), counts = X, tree = tree, n_draws = 9L)


# Groups, and results given ==================================================

both   <- c('assembly_processes', 'icamp')
groups <- list(
  site = 'site', num = 'num', fac = 'fac', gap = 'gap', alone = 'alone', wet = 'wet', nobody = 'nobody', values = meta$site, named = stats::setNames(rev(meta$half), rev(rownames(meta))), short = 1:3, nas = replace(meta$site, 2:4, NA), all = rep(NA, 9L), factor = meta$fac, addna = addNA(factor(meta$gap)),
  dates = as.Date('2024-01-01') + meta$num, matrix = matrix(1:9), list = as.list(1:9), one = rep('a', 9L), null = NULL )
agree(both, each('groups', groups), counts = X, tree = tree, data = meta, n_draws = 9L, min_bin_size = 3L)
agree(both, each('groups', groups[-(1:7)]), counts = X, tree = tree, n_draws = 9L, min_bin_size = 3L)
agree(both, each('data', list(turned = meta[9:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta['site']), vector = meta$site, list = as.list(meta))), counts = X, taxa_dm = dm, groups = 'site', n_draws = 9L)
nti <- beta_nti(X, tree, n_draws = 19L)
rc  <- raup_crick_bray(X, n_draws = 19L)
far <- list(
  nti = list(beta_nti = nti), rc = list(rc_bray = rc), both = list(beta_nti = nti, rc_bray = rc), matrices = list(beta_nti = as.matrix(nti), rc_bray = as.matrix(rc)), bare = list(beta_nti = unname(as.matrix(nti)), rc_bray = structure(rc, Labels = NULL)), one = list(beta_nti = nti, rc_bray = as.matrix(rc)[1:8, 1:8]),
  small = list(beta_nti = as.matrix(nti)[1:8, 1:8], rc_bray = as.matrix(rc)[1:8, 1:8]), others = list(beta_nti = structure(nti, Labels = letters[1:9]), rc_bray = rc), other = list(beta_nti = nti, rc_bray = structure(rc, Labels = letters[1:9])), text = list(beta_nti = 'a', rc_bray = rc), wide = list(beta_nti = as.matrix(nti)[, 1:3], rc_bray = rc),
  frame = list(beta_nti = as.data.frame(as.matrix(nti)), rc_bray = rc), gaps = list(beta_nti = replace(nti, 1:20, NA), rc_bray = replace(rc, c(2, 25:30), NA)) )
agree('assembly_processes', far, counts = X, tree = tree, n_draws = 9L)
agree('assembly_processes', far)
for (g in c('site', 'gap', 'fac')) { agree('assembly_processes', far, counts = X, tree = tree, n_draws = 9L, groups = g, data = meta); agree('assembly_processes', far, groups = g, data = meta) }
agree('assembly_processes', list(given = list(n_draws = 'a')), beta_nti = nti, rc_bray = rc)
agree('icamp', each('index', list('ses_rc', 'SES.RC', 'Confidence', 'x', NA_character_, 1, c('ses_rc', 'confidence'), NULL)), counts = X, tree = tree, n_draws = 19L, max_distance = 0.5, min_bin_size = 2L, groups = meta$site)
for (ds in c(0, 0.1, 0.5, 1, 9)) for (size in c(1, 4, 30)) for (by in list(list(tree = tree), list(taxa_dm = dm)))
  do.call(agree, c(list('icamp', list(a = list(max_distance = ds, min_bin_size = size)), counts = X, n_draws = 9L, info = paste(ds, size)), by))
splits <- list(half = 'half', gap = 'gap', alone = 'alone', site = 'site', vector = meta$half, factor = meta$fac, nobody = 'nobody', na = NA)
agree(both, each('split', splits), counts = X, tree = tree, data = meta, n_draws = 9L, min_bin_size = 3L)
agree(both, each('split', splits), counts = X, tree = tree, data = meta, groups = 'wet', n_draws = 9L, min_bin_size = 3L)
agree('assembly_processes', each('split', splits), beta_nti = nti, rc_bray = rc, data = meta)
agree(both, each('split', splits[1:2]), counts = tables$moxi, data = meta, n_draws = 9L)


# phylo_signal() =============================================================

meta$pH  <- c(6.1, 7.2, 5.5, 8.1, 6.6, 7.9, 5.2, 6.9, 7.4)
meta$ppm <- (1:9)^2
meta$`Body Temp` <- c(36, 37.5, 38, 36.2, 37, 39, 36.6, 37.1, 35.9)
meta$hole <- replace(meta$pH, 5L, NA)
signal <- function (...) agree('phylo_signal', ..., permutations = 29L)
for (by in list(list(tree = tree), list(taxa_dm = dm), list()))
  do.call(signal, c(list(each('counts', tables), data = meta, formula = 'pH', n_classes = 6L, seed = 3L), by))
signal(each('counts', turned), data = meta, formula = ~ pH + ppm, tree = tree, margin = 2L)
signal(each('taxa_dm', dms), counts = X, data = meta, n_classes = 5L)
signal(each('taxa_dm', dms), counts = tables$gone, data = meta, n_classes = 5L)
signal(each('taxa_dm', dms), counts = unname(tables$gone), data = meta, n_classes = 5L)
signal(each('tree', odd), counts = tables$gone, data = meta, formula = 'pH')
signal(list(both = list(taxa_dm = dm, tree = tree)), counts = X, data = meta)
formulas <- list(
  null = NULL, name = 'pH', names = c('pH', 'Body Temp'), twice = c('pH', 'pH'), text = '~ pH + log(ppm)', plain = pH ~ ppm, sum = ~ pH + ppm, sums = ~ pH + ppm + `Body Temp`, made = ~ I(pH * 2) + sqrt(ppm), join = ~ pH:ppm, cross = ~ pH * ppm, factor = ~ site, mixed = ~ pH + fac, hole = ~ hole, gap = 'gap', holes = c('pH', 'hole'),
  lost = 'zz', some = c('pH', 'zz'), na = NA_character_, none = character(0), number = 3, const = ~ I(pH * 0), inf = ~ log(ppm - 1), empty = ~ 1, given = ~ pH + Condition(ppm), flag = ~ wet, list = list('pH') )
signal(each('formula', formulas), counts = X, data = meta, tree = tree)
signal(each('data', list(turned = meta[9:1, ], less = meta[-1L, ], bare = `rownames<-`(meta, NULL), matrix = as.matrix(meta[c('pH', 'ppm')]), unnamed = unname(as.matrix(meta[c('pH', 'ppm')])), text = meta['site'], one = cbind(meta['pH'], same = 1, void = NA_real_), same = data.frame(a = rep(1, 9)), none = meta[0], vector = meta$pH, list = as.list(meta), null = NULL, inf = data.frame(a = c(Inf, 1:8)))), counts = X, tree = tree)
for (a in setdiff(names(formals('phylo_signal')), c('counts', 'tree', 'taxa_dm', 'data', 'formula', 'split', 'permutations')))
  signal(each(a, if (a == 'method') bad[names(bad) != 'text'] else bad), counts = X, tree = tree, data = meta, formula = 'pH', info = a)
perms <- t(vapply(1:7, function (i) (seq_len(14) * i + 3L) %% 15L + 0, numeric(14)))
perms[perms == 0] <- 3
agree('phylo_signal', each('permutations', c(bad, list(matrix = t(apply(perms, 1L, order)), odd = perms, narrow = matrix(1:9, 1L)))), counts = X, data = meta, formula = 'pH', tree = tree)
# (match.arg()'s own words, which R's versions write in different quotes.)
expect_identical(call_outcome(native_call('phylo_signal', counts = X, tree = tree, data = meta, method = 'x'))[2:3], list(message = "`method` must be one of 'pearson', 'spearman', 'kendall'.", arg = 'method'))
for (method in c('pearson', 'spearman', 'kendall', 'k')) for (x in list(X, tables$gone, tables$nested))
  signal(list(plain = list(), classes = list(n_classes = 4), auto = list(n_classes = 'auto'), breaks = list(breaks = c(0, 1, 2.5, 5)), raw = list(scale = FALSE), each = list(progressive = FALSE), sidak = list(p_adjust = 'sidak'), bh = list(p_adjust = 'BH', seed = 4), both = list(breaks = 1:3, n_classes = 3L), far = list(breaks = c(50, 60))),
         counts = x, data = meta, formula = c('pH', 'ppm'), tree = tree, method = method, info = method)
signal(list(two = list(counts = X[, 1:3]), flat = list(counts = X, tree = odd$zero), few = list(counts = X[, 1:3], n_classes = 1L)), data = meta, formula = 'pH', tree = tree)
for (sa in c('all', 'level')) signal(each('split', splits), counts = X, tree = tree, data = meta, formula = 'pH', n_classes = 4L, split_adjust = sa, info = sa)
signal(each('split', splits[1:4]), counts = X, tree = tree, data = meta, n_classes = 4L, p_adjust = 'none')
full <- moxi_object(X, meta)   # Its own metadata and tree.
full$trees <- mox$trees
signal(list(own = list(), one = list(formula = 'pH'), given = list(data = meta['ppm']), object = list(data = full), split = list(split = 'half', formula = 'pH')), counts = full)
signal(list(none = list(counts = mox)))


# Trees ======================================================================

agree(c('root_midpoint', 'prune_tree'), each('tree', c(odd, list(as_is = tree, null = NULL))), tips = c('t1', 't2', 't9'))
agree('root_midpoint', each('edge_labels', bad), tree = odd$nodes)
agree('root_midpoint', each('edge_labels', c(TRUE, FALSE)), tree = odd$midpoint)
tips <- list(
  some = c('t3', 't1', 't9', 't1'), one = 't5', all = tree$tip.label, factor = factor(c('t3', 't4')), na = c('t1', NA), none = character(0), lost = c('t1', 'no', 'nope', 'no'), many = paste0('z', 1:8), number = 1, null = NULL, table = X, tall = t(X), bare = unname(X), list = list('t1'), frame = as.data.frame(X), flat = matrix('t1'),
  moxi = tables$moxi, dgC = tables$dgC )
for (tr in list(tree, odd$nodes, odd$none, odd$hundred, odd$repeated, odd$factor, odd$counts)) for (root in list('mrca', 'keep', c('mrca', 'keep')))
  agree('prune_tree', each('tips', tips), tree = tr, root = root)
agree('prune_tree', each('tips', tips), tree = tree, margin = 2L)
for (a in c('root', 'margin')) agree('prune_tree', each(a, c(bad, list(other = 'other', turned = c('keep', 'mrca'), named = c(a = 'keep')))), tree = tree, tips = X, info = a)
newick <- list(
  tree = '((a:1,b:2)x:1,(c_d:1,\'e f\':0.5):2);', flat = '(a,b,c);', zero = '(a:0,b:0);', blank = '  (a:1,b:2);\n ', comment = '[hello](a:1,b[x]:2);', broken = '((a,b;', empty = '', space = ' ', number = 1, two = c('(a,b);', '(c,d);'), na = NA_character_, null = NULL, nodes = '((a,b)n1,c)root;', twice = '(a,b);(c,d);',
  quoted = "('it''s':1,\"b\":2);", words = '(a,b); and more', lengths = '(a:x,b:1);' )
for (u in list(FALSE, TRUE)) agree('read_tree', each('newick', newick), underscores = u)
agree('read_tree', each('underscores', c(bad[names(bad) != 'formula'], list(true = 'true', T = 'T', no = 'no', False = 'False'))), newick = newick$tree)
file <- tempfile(fileext = '.nwk')
writeLines(newick$tree, file)
agree('read_tree', list(file = list(newick = file)))
unlink(file)
options(mieco.trace_cases = NULL)
