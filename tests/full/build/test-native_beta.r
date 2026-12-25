# The beta diversity metrics as the C core runs them by name (native_call(),
# R/native_call.r) against the R functions: the same object, `.mieco` and
# all, the same errors, warnings and messages (plans/core_call.md, "Parity is
# the test"). native_agrees() and native_differ() are in helper.r;
# test-native_call.r has the frame of a call; the validation tier's
# test-native_beta.r, every function with every argument.

fns   <- intersect(native_functions(), METRICS$id[METRICS$div == 'beta'])
takes <- function (arg) fns[vapply(fns, function (fn) arg %in% names(formals(fn)), NA)]
treed <- takes('tree')
plain <- setdiff(fns, treed)

# All but those that cut a tree to the table's features in R (philr_tree()).
expect_identical(
  sort(setdiff(METRICS$id[METRICS$div == 'beta'], fns)),
  c('beta_mntd', 'beta_mpd', 'philr_distance', 'weighted_beta_mntd', 'weighted_beta_mpd') )
expect_false('beta_div' %in% native_functions())

# A named list of cases, one per value: `args` is a function of it.
cases_of <- function (values, args) stats::setNames(lapply(values, args), names(values))


# Every function, at its defaults and away from them =========================

negative <- replace(counts, 3L, -2)
tables   <- list(
  dbl      = counts,
  int      = counts_int,
  lgl      = counts > 0,
  more     = nz_counts,
  bare     = unname(counts),
  parts    = counts / 7,
  text     = `rownames<-`(counts, c('\u00e9', '\u4e2d', NA, '')),
  twice    = `rownames<-`(counts, c('a', 'b', 'a', 'b')),
  frame    = as.data.frame(counts),
  negative = negative,
  missing  = replace(counts, c(2L, 7L), c(NA, NaN)),
  infinite = replace(counts, 6L, Inf),
  zeros    = counts * 0,
  gap      = replace(counts, cbind(2L, 1:5), 0),
  one      = counts[1L, , drop = FALSE],
  vector   = c(a = 3, b = 1, c = 0) )
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgC <- methods::as(Matrix::Matrix(counts, sparse = TRUE), 'CsparseMatrix')
  dgT <- methods::as(dgC, 'TsparseMatrix')
  k <- 1:3   # Repeated cells: summed, and one of the sums is 0.
  dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], -dgT@x[[3L]])
  tables$dgC <- dgC
  tables$dgT <- dgT
  tables$dge <- Matrix::Matrix(counts, sparse = FALSE)
}
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(counts)

other <- list(power = 3, alpha = 0.25, norm = 'percent', pairs = c(5, 2), clust = 'none', cpus = 1L)
for (fn in fns) {
  has   <- names(formals(fn))
  tr    <- if ('tree' %in% has) list(tree = tree)
  cases <- c(
    cases_of(tables, function (x) c(list(fn, counts = x), tr)),
    list(
      other   = c(list(fn, counts = counts), tr, other[intersect(names(other), has)]),
      columns = c(list(fn, counts = t(counts), margin = 2L), tr),
      least   = c(list(fn, counts = counts[1:2, ]), tr) ))
  expect_identical(native_differ(cases), character(0), info = fn)
}

# The same for any number of threads.
for (fn in fns) {
  x <- list(fn, counts = big_mtx + (seq_along(big_mtx) * 7919) %% 11)
  if (fn %in% treed) x$tree <- tree
  expect_identical(call_outcome(do.call(native_call, c(x, cpus = 1L))), call_outcome(do.call(native_call, c(x, cpus = 2L))), info = fn)
}


# `norm` and `pseudocount` ===================================================

norms <- stats::setNames(nm = NORMS$id)
for (fn in c('bray', 'euclidean', 'bray_balanced', 'mahalanobis_distance', 'divergence', 'kulczynski')) for (x in list(counts, nz_counts, negative))
  expect_identical(native_differ(cases_of(norms, function (n) list(fn, counts = x, norm = n))), character(0), info = fn)

# What match.arg() took: the start of a name, in any case.
odd <- list(
  start = 'per', upper = 'CLR', exact = 'rle', under = 'rle_', several = 'r', none = '', no_such = 'nope', na = NA, null = NULL,
  factor = factor('percent'), list = list('percent'), symbol = quote(percent), number = 1, two = c('none', 'percent'), all = NORMS$id,
  named = c(a = 'percent'), fun = sum )
for (fn in c('euclidean', 'soergel_gradient'))
  expect_identical(native_differ(cases_of(odd, function (n) list(fn, counts = counts, norm = n))), character(0), info = fn)
e <- tryCatch(native_call('euclidean', counts = counts, norm = 'r'), error = identity)
expect_identical(
  conditionMessage(e),
  '`norm` must be one of "none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr".' )
expect_identical(e$arg, 'norm')

pc <- list(
  auto = 'auto', null = NULL, one = 1, int = 2L, small = 1e-9, zero = 0, negative = -1, inf = Inf, na = NA_real_, two = 1:2,
  text = '1', flag = TRUE, named_auto = c(a = 'auto'), named = c(a = 0.5), none = numeric(0) )
for (n in c('none', 'clr', 'log')) {
  expect_identical(native_differ(cases_of(pc, function (p) list('euclidean', counts = counts, norm = n, pseudocount = p))), character(0), info = n)
  expect_identical(native_differ(cases_of(tables, function (x) list('euclidean', counts = x, norm = n))), character(0), info = n)
}
expect_identical(native_differ(cases_of(pc, function (p) list('aitchison', counts = counts, pseudocount = p))), character(0))
expect_identical(native_differ(cases_of(pc, function (p) list('divergence', counts = counts, pseudocount = p))), character(0))
for (x in list(matrix('a', 2, 2), matrix(list(1, 2, 0, 4), 2), counts * 0 + 1)) for (n in c('hellinger', 'clr', 'log'))
  expect_true(native_agrees('euclidean', list(counts = x, norm = n)))

# What "auto" chose: said, and recorded; rounded as signif() does.
out <- call_outcome(native_call('aitchison', counts = counts / 3))
expect_identical(out$messages, list(list(c('mieco_auto', 'message', 'condition'), list(
  message = 'pseudocount = 0.33: half the smallest value above zero.', call = NULL, fn = 'aitchison', arg = 'pseudocount',
  value = 0.33, columns = NULL ))))
expect_identical(attr(out$value, '.mieco')$history[[1L]], list(fn = 'aitchison', omitted = 'counts', args = list(pseudocount = 0.33)))
expect_identical(call_outcome(native_call('aitchison', counts = nz_counts))$messages, list())
scale <- c(1e-290, 1.23456e-25, 2.3, 0.0115, 1.15, 7.7e21, 1e200)
expect_identical(native_differ(cases_of(stats::setNames(scale, scale), function (s) list('aitchison', counts = counts * s))), character(0))


# `clust` ====================================================================

ok <- list(null = NULL, false = FALSE, named = c(a = FALSE), none = 'none')
expect_identical(native_differ(cases_of(ok, function (v) list('bray', counts = counts, clust = v))), character(0))
expect_identical(attr(native_call('bray', counts = counts, clust = FALSE), '.mieco')$clust, 'none')
bad <- list(true = TRUE, na = NA, na_text = NA_character_, no_such = 'ward', two = c('none', 'pcoa'), number = 0, list = list('none'), factor = factor('none'), named = c(a = 'none'))
expect_identical(native_differ(cases_of(bad, function (v) list('bray', counts = counts, clust = v))), character(0))

# A clustering: the samples in its order, with `order` and `clust`.
ties <- rbind(counts_int, counts_int[3:1, ], counts_int[2, , drop = FALSE] * 2L)
rownames(ties) <- letters[1:8]
some <- list(counts = big_mtx, ties = ties, bare = unname(ties), two = counts[1:2, ], one = counts[1L, , drop = FALSE], na_name = `rownames<-`(ties, replace(letters[1:8], 3L, NA)))
for (cl in setdiff(DIST_CLUST, 'none')) {
  for (fn in c('bray', 'euclidean', 'jaccard'))
    expect_identical(native_differ(cases_of(some, function (x) list(fn, counts = x, clust = cl))), character(0), info = paste(fn, cl))
  expect_true(native_agrees('weighted_unifrac', list(counts = counts, tree = tree, clust = cl)), info = cl)
}
for (fn in fns) {
  tr <- if (fn %in% treed) list(tree = tree)
  expect_identical(native_differ(cases_of(c(a = 'average', p = 'pcoa'), function (cl) c(list(fn, counts = counts, clust = cl), tr))), character(0), info = fn)
}
d <- native_call('bray', counts = ties, clust = 'average')
expect_identical(attr(d, 'order'), stats::hclust(bray(ties), 'average')$order)
expect_identical(names(attributes(d)), c('class', 'Size', 'Diag', 'Upper', 'Labels', 'method', 'order', '.mieco'))
expect_identical(attr(d, '.mieco')$clust, 'average')
d <- native_call('bray', counts = unname(ties), clust = 'single')
expect_identical(attr(d, 'Labels'), as.character(attr(d, 'order')))

# With a name, `clust` keeps it; 'pcoa' and 'none' are then no methods.
named <- list(average = c(a = 'average'), pcoa = c(a = 'pcoa'), none = c(a = 'none'), classed = structure('single', class = 'mine'))
for (x in list(counts, counts[1:2, ]))
  expect_identical(native_differ(cases_of(named, function (v) list('bray', counts = x, clust = v))), character(0))

# What can't be clustered: a pair left out, NaN, infinite distances; for
# 'pcoa', also negative or huge ones, and samples that are all the same.
inf  <- replace(big_mtx, 6L, Inf)
hair <- rbind(  # A divergence a hair below 0.
  c(1.731, 1.233, 0.204, 2.284, 0.068, 0.077),
  c(1.73100001731, 1.23300002466, 0.20400000612, 2.28400009136, 0.0680000034, 0.07700000462), 6:1, c(1, 5, 2, 2, 0, 3) )
expect_true(min(jsd(hair)) < 0)
for (cl in c('average', 'pcoa')) expect_identical(native_differ(list(
  pairs    = list('bray', counts = counts, clust = cl, pairs = 1:6),
  some     = list('bray', counts = counts, clust = cl, pairs = 1:2),
  nan      = list('bray', counts = replace(counts, cbind(2:3, rep(1:5, each = 2)), 0), clust = cl),
  negative = list('morisita', counts = rbind(diag(4L), 1L), clust = cl),
  minus    = list('euclidean', counts = -counts, clust = cl),
  huge     = list('euclidean', counts = counts * 1e151, clust = cl),
  same     = list('euclidean', counts = counts[c(1, 1, 1, 1), ], clust = cl),
  cpus     = list('bray', counts = counts, clust = cl, cpus = 0),
  norm     = list('bray', counts = counts, clust = cl, norm = 'clr', pseudocount = 1),
  below    = list('squared_chisq', counts = negative * -1, clust = cl),
  hair     = list('jsd', counts = hair, clust = cl) )), character(0), info = cl)
expect_true(native_agrees('manhattan', list(counts = counts * 1e200, clust = 'ward.D2')))
expect_error(native_call('manhattan', counts = counts * 1e200, clust = 'ward.D2'), 'too large to cluster')
# (R's error has every sample of the infinite distances, the core's the first.)
r <- call_outcome(euclidean(inf, clust = 'average'))
n <- call_outcome(native_call('euclidean', counts = inf, clust = 'average'))
expect_identical(n[names(n) != 'samples'], r[names(r) != 'samples'])
expect_true(startsWith(n$message, 'The samples can\'t be clustered: '))
expect_identical(n$samples, r$samples[[1L]])


# `pairs` ====================================================================

pairs <- list(
  null = NULL, one = 1, some = c(6L, 2L), twice = c(1, 1, 3), none = integer(0), flags = c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE),
  named = c(a = 1), matrix = matrix(1:4, 2), all = 1:6, nine = c(1:6, 1:3), few_flags = TRUE, zero = 0, seven = 7L, part = 1.5,
  below = -1, hair = -1e-20, inf = Inf, inf_part = c(Inf, 1.5), na = NA, na_int = c(1L, NA), nan = NaN, na_text = NA_character_,
  text = 'a', list = list(1), list_na = list(1, NA), empty_list = list(), factor = factor(1), date = as.Date('2020-01-01'),
  complex = 1i, raw = raw(1),
  picks = function (i, j) i == 1, numbers = function (i, j) j - i, all_false = function (i, j) FALSE, one_arg = function (i) TRUE,
  stops = function (i, j) stop('no way'), refuses = function (i, j) stop_input('mine', arg = 'x'), nulls = function (i, j) NULL,
  words = function (i, j) 'a', missings = function (i, j) NA, primitive = `<` )
for (fn in c('jaccard', 'unweighted_unifrac')) {
  tr <- if (fn %in% treed) list(tree = tree)
  expect_identical(native_differ(cases_of(pairs, function (p) c(list(fn, counts = counts, pairs = p), tr))), character(0), info = fn)
  expect_identical(native_differ(cases_of(pairs[c('picks', 'numbers')], function (p) c(list(fn, counts = t(counts), margin = 2L, pairs = p), tr))), character(0))
}
# The samples of an object, and of no table at all.
pick <- function (i, j) i + j == 4
for (x in list(moxi_object(counts), as.data.frame(counts), c(1, 2), 'a', NULL, sum, counts[1L, , drop = FALSE]))
  expect_true(native_agrees('bray', list(counts = x, pairs = pick)))
if (exists('dgC')) expect_true(native_agrees('bray', list(counts = dgC, pairs = pick)))
if (!is.null(tables$slam)) expect_true(native_agrees('bray', list(counts = tables$slam, pairs = pick)))
expect_true(native_agrees('bray', list(counts = counts, margin = 3, pairs = pick)))


# `power` and `alpha` ========================================================

numbers <- list(
  two = 2, int = 1L, half = 0.5, one = 1, zero = 0, below = -1, inf = Inf, na = NA, nan = NaN, flag = TRUE, both = 1:2, null = NULL,
  none = numeric(0), text = '0.5', spaced = ' 5e-1 ', word = 'a', list = list(0.5), lists = list(0.5, 1), factor = factor('x'),
  date = as.Date(1, origin = '1970-01-01'), named = c(a = 0.5), matrix = matrix(0.5), classed = structure(0.5, class = 'mine'),
  symbol = quote(x), fun = sum )
expect_identical(native_differ(cases_of(numbers, function (p) list('minkowski', counts = counts, power = p))), character(0))
expect_identical(native_differ(cases_of(numbers, function (p) list('generalized_unifrac', counts = counts, tree = tree, alpha = p))), character(0))


# The record of the call =====================================================

rare    <- rarefy(counts_int, depth = 5)
history <- list(
  rarefied  = list('bray', counts = rare),
  after     = list('bray', counts = rare, norm = 'percent'),
  gate      = list('bray', counts = normalize(nz_counts, 'hellinger'), norm = 'percent'),
  counts    = list('bray', counts = normalize(nz_counts, 'percent'), norm = 'css'),
  fixed     = list('aitchison', counts = normalize(nz_counts, 'clr')),
  auto      = list('aitchison', counts = rare),
  auto_args = list('euclidean', counts = counts, norm = 'clr'),
  auto_both = list('minkowski', counts = rare, power = shannon(counts[1L, , drop = FALSE]), norm = 'log'),
  given     = list('minkowski', counts = counts, power = '2', margin = 1),
  omitted   = list('minkowski', counts = counts, power = list(2)),
  overruled = list('divergence', counts = counts, norm = 'clr'),
  ignored   = list('divergence', counts = counts, norm = 7),
  moxi      = list('jaccard', counts = moxi_object(rare)),
  small     = list('hamming', counts = matrix(1:4, 2)) )
expect_identical(native_differ(history), character(0))
expect_identical(attr(native_call('bray', counts = rare, norm = 'percent'), '.mieco')$norm, c('rarefy', 'percent'))


# Distances that are not finite, or negative =================================

labelled <- function (x, labels) `rownames<-`(x, labels)
gap <- counts
gap[2:3, ] <- 0
invalid <- list(
  gaps     = list('bray', counts = gap),
  bare     = list('bray', counts = unname(gap)),
  na_name  = list('bray', counts = labelled(gap, c('a', NA, 'b', 'c'))),
  twice    = list('bray', counts = labelled(gap, c('a', 'b', 'b', 'a'))),
  accents  = list('bray', counts = labelled(gap, c('\u00e9', '\u4e2d', 'c', 'd'))),
  one      = list('canberra', counts = gap[2:3, ]),
  pairs    = list('bray', counts = gap, pairs = 1:4),
  minus    = list('squared_chisq', counts = negative * -1),
  many     = list('bray', counts = big_mtx * 0),
  infinite = list('bhattacharyya', counts = diag(3)),
  two      = list('bhattacharyya', counts = labelled(diag(4)[1:2, ], c(NA, 'x'))),
  # Two samples that differ in the last digits: a divergence a hair below 0,
  # whose root is NaN.
  root     = list('jensen', counts = rbind(
    c(1.731, 1.233, 0.204, 2.284, 0.068, 0.077),
    c(1.73100001731, 1.23300002466, 0.20400000612, 2.28400009136, 0.0680000034, 0.07700000462) )))
expect_identical(native_differ(invalid), character(0))
out <- call_outcome(native_call('bray', counts = gap))$warnings
expect_identical(out[[1L]][[1L]], c('mieco_invalid_distances', 'mieco_warning', 'warning', 'condition'))
expect_identical(out[[1L]]$samples, c('B', 'C'))
expect_true(native_agrees('morisita', list(counts = counts_int[c(1, 1, 2), ])))


# With a tree ================================================================

unrooted <- read_tree('(OTU1:1,OTU2:1,OTU3:2,OTU4:1.5,OTU5:1);')
mox      <- moxi_object(t(counts), flip = TRUE)
mox$trees <- list(phylogeny = list(
  axis   = 'taxon',
  parent = c(7L, 6L, 6L, 8L, 9L, 7L, 8L, 9L, NA),
  length = c(0.751, 0.548, 0.629, 0.676, 0.432, 0.25, 0.276, 0.056, 0) ))
for (fn in treed) expect_identical(
  native_differ(list(
    shuffled = list(fn, counts = counts[, c(3, 1, 5)], tree = tree),
    columns  = list(fn, counts = t(counts), tree = tree, margin = 2L),
    unrooted = list(fn, counts = counts, tree = unrooted),
    carried  = list(fn, counts = structure(counts, tree = tree)),
    object   = list(fn, counts = mox),
    from     = list(fn, counts = counts, tree = mox),
    none     = list(fn, counts = counts),
    no_tree  = list(fn, counts = counts, tree = 1),
    order    = list(fn, counts = counts, tree = 1, pairs = 9) )),
  character(0), info = fn )
expect_warning(native_call('unweighted_unifrac', counts = counts, tree = unrooted), 'looks unrooted', fixed = TRUE)
expect_silent(native_call('weighted_unifrac', counts = counts, tree = unrooted))


# Where the two differ (plans/core_call.md) ==================================

# A sparse table without a value above zero: R's range() warns of it first,
# twice; the error is the same.
if (exists('dgC')) {
  none <- methods::as(dgC * 0, 'CsparseMatrix')
  none <- Matrix::drop0(none)
  for (n in c('clr', 'log')) {
    r <- call_outcome(euclidean(none, norm = n))
    n <- call_outcome(native_call('euclidean', counts = none, norm = n))
    expect_identical(n[names(n) != 'warnings'], r[names(r) != 'warnings'])
    expect_identical(n$warnings, list())
    expect_true(all(vapply(r$warnings, function (w) grepl('no non-missing arguments', w[[2L]]), NA)))
  }
}

# `pairs` beyond any integer: refused in both; R warns of the conversion too.
r <- call_outcome(bray(counts, pairs = 1e10))
n <- call_outcome(native_call('bray', counts = counts, pairs = 1e10))
expect_identical(n[names(n) != 'warnings'], r[names(r) != 'warnings'])
expect_identical(c(length(n$warnings), length(r$warnings)), 0:1)

# `pairs` that is code, or an environment, is refused in both: R can't look
# into it for missing values, and says that.
for (p in list(quote(x), quote(f(x)), y ~ x, globalenv())) {
  r <- call_outcome(bray(counts, pairs = p))
  n <- call_outcome(native_call('bray', counts = counts, pairs = p))
  expect_identical(n[c('error', 'arg')], r[c('error', 'arg')])
  expect_true(startsWith(n$message, '`pairs` must be a numeric or logical vector, or a function, not '))
}

# Complex and raw values, which nodes have no type for, are refused in an
# argument that the call doesn't use (R keeps them in the history), or that
# as.numeric() makes a number of.
for (args in list(
  list('bray',                counts = counts, pseudocount = 1i),
  list('divergence',          counts = counts, norm = raw(1)),
  list('generalized_unifrac', counts = counts, tree = tree, alpha = raw(1)) ))
  expect_error(do.call(native_call, args), 'which mieco\'s core doesn\'t have', fixed = TRUE)

# The message of a pseudocount follows R's options in R alone.
old <- options(digits = 1)
r <- call_outcome(aitchison(counts / 3))
n <- call_outcome(native_call('aitchison', counts = counts / 3))
options(old)
expect_identical(r$value, n$value)
expect_identical(r$messages[[1L]][[2L]]$message, 'pseudocount = 0.3: half the smallest value above zero.')
expect_identical(n$messages[[1L]][[2L]]$message, 'pseudocount = 0.33: half the smallest value above zero.')
