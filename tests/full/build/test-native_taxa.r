# The metrics that read the distances among a table's features, from a tree
# cut to those features (philr_tree()) or from `taxa_dm`, and the functions
# that run any metric by its name, as the C core runs them by name
# (native_call(), R/native_call.r) against the R functions: the same object,
# errors, warnings and messages (plans/core_call.md, "Parity is the test").
# native_agrees() and native_differ() are in helper.r. test-native_call.r and
# test-native_beta.r run these functions too, with their tables and their
# other arguments.

alpha <- c('mpd', 'mntd', 'weighted_mpd', 'weighted_mntd')
beta  <- c('beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd')
taxa  <- c(alpha, beta)
fns   <- c(taxa, 'philr_distance')
expect_true(all(c(fns, 'alpha_div', 'beta_div') %in% native_functions()))

cases_of <- function (values, args) stats::setNames(lapply(values, args), names(values))
no       <- function (x, what) { x[[what]] <- NULL; x }
with     <- function (x, what, value) { x[[what]] <- value; x }


# The tree ===================================================================

shuffled <- counts[, c(3, 1, 5, 2, 4)]
nodes    <- read_tree('(((OTU1:0.1,OTU2:0.2)a:0.3,OTU3:0.4)b:0.5,(OTU4:0.6,OTU5:0.7)c:0.8)r;')
wider    <- read_tree('((((x1:1,OTU1:0.1):0.2,(x2:1,OTU2:0.2):0.1)a:0.3,OTU3:0.4)b:0.5,((OTU4:0.6,OTU5:0.7)c:0.8,x3:2)d:0.1)r;')
backward <- tree                       # Its inner nodes numbered from the tips up.
backward$edge[] <- c(6L, 9L, 8L, 7L)[match(tree$edge, 6:9)]
backward$edge[tree$edge <= 5L] <- tree$edge[tree$edge <= 5L]
trees <- list(
  plain    = tree,
  labelled = nodes,
  wider    = wider,
  backward = backward,
  unrooted = read_tree('(OTU1:1,OTU2:1,OTU3:2,OTU4:1.5,OTU5:1);'),
  star     = read_tree('(OTU1:1,OTU2:1,OTU3:1,OTU4:1,OTU5:1);'),
  bushes   = read_tree('((OTU1:1,OTU2:1,OTU3:2):1,(OTU4:1.5,OTU5:1,x1:1,x2:3):0.5);'),
  zeros    = read_tree('((OTU1:0,OTU2:0):0,(OTU3:0,(OTU4:0,OTU5:1):0):0);'),
  flat     = with(tree, 'edge.length', rep(0, 8)),
  whole    = with(with(tree, 'edge.length', 1:8), 'edge', tree$edge + 0),
  factors  = with(tree, 'tip.label', factor(tree$tip.label)),
  no_nnode = no(tree, 'Nnode') )
tables <- list(
  all = counts, shuffled = shuffled, less = shuffled[, 1:3], two = shuffled[, 4:5], one = shuffled[, 2L, drop = FALSE],
  bare = unname(counts), no_rows = `rownames<-`(counts, NULL), logical = counts > 0 )
for (fn in fns) {
  cases <- list()
  for (t in names(trees)) for (x in names(tables)) cases[[paste(t, x)]] <- list(fn, counts = tables[[x]], tree = trees[[t]])
  cases$columns <- list(fn, counts = t(shuffled), tree = wider, margin = 2L)
  cases$carried <- list(fn, counts = structure(shuffled, tree = wider))
  cases$both    <- list(fn, counts = structure(shuffled, tree = 1), tree = wider)
  cases$number  <- list(fn, counts = `colnames<-`(counts, 1:5), tree = with(tree, 'tip.label', c(5L, 2L, 3L, 1L, 4L)))
  cases$decimal <- list(fn, counts = `colnames<-`(counts, c('1.5', '1e+05', '3', 'NA', '0.3')), tree = with(tree, 'tip.label', c(3, 1e5, 1.5, NaN, 0.1 + 0.2)))
  expect_identical(native_differ(cases), character(0), info = fn)
}

# Each check of the tree and the names, in R's order.
broken <- list(
  none       = NULL,
  number     = 1,
  list       = unclass(tree),
  atomic     = structure(1, class = 'phylo'),
  empty      = structure(list(), class = 'phylo'),
  no_edge    = no(tree, 'edge'),
  no_tips    = no(tree, 'tip.label'),
  no_length  = no(tree, 'edge.length'),
  edge_wide  = with(tree, 'edge', matrix(1L, 2, 3)),
  edge_none  = with(tree, 'edge', tree$edge[0L, ]),
  edge_list  = with(tree, 'edge', as.vector(tree$edge)),
  edge_text  = with(tree, 'edge', matrix(as.character(tree$edge), ncol = 2)),
  edge_part  = with(tree, 'edge', tree$edge + 0.5),
  edge_na    = with(tree, 'edge', replace(tree$edge, 2L, NA)),
  edge_large = with(tree, 'edge', replace(tree$edge, 2L, 1e10)),
  edge_inf   = with(tree, 'edge', replace(tree$edge, 2L, Inf)),
  edge_far   = with(tree, 'edge', replace(tree$edge, 1L, 99L)),
  edge_twice = with(tree, 'edge', replace(tree$edge, 16L, 4L)),
  loop       = with(tree, 'edge', rbind(c(6L, 1L), c(6L, 2L), c(7L, 3L), c(7L, 4L), c(8L, 9L), c(9L, 8L), c(6L, 7L), c(8L, 5L))),
  two_roots  = with(tree, 'edge', rbind(c(6L, 1L), c(6L, 2L), c(6L, 3L), c(6L, 4L), c(7L, 5L), c(7L, 8L), c(8L, 9L), c(9L, 6L))),
  childless  = with(tree, 'edge', rbind(c(6L, 1L), c(6L, 2L), c(6L, 3L), c(6L, 4L), c(6L, 5L), c(6L, 7L), c(6L, 8L), c(6L, 9L))),
  len_text   = with(tree, 'edge.length', letters[1:8]),
  len_short  = with(tree, 'edge.length', tree$edge.length[-1L]),
  len_na     = with(tree, 'edge.length', replace(tree$edge.length, 3L, NA)),
  len_nan    = with(tree, 'edge.length', replace(tree$edge.length, 3L, NaN)),
  len_below  = with(tree, 'edge.length', replace(tree$edge.length, 3L, -1)),
  len_inf    = with(tree, 'edge.length', replace(tree$edge.length, 3L, Inf)),
  len_none   = with(tree, 'edge.length', numeric(0)),
  tips_twice = with(tree, 'tip.label', c('OTU1', 'OTU2', 'OTU2', 'OTU4', 'OTU5')),
  tips_na    = with(tree, 'tip.label', c('OTU1', NA, 'OTU3', NA, 'OTU5')),
  tips_other = with(tree, 'tip.label', letters[1:5]),
  tips_one   = with(tree, 'tip.label', c('OTU1', 'OTU2', 'OTU3', 'OTU4', 'other')),
  tips_none  = with(tree, 'tip.label', character(0)),
  tips_more  = with(tree, 'tip.label', c(tree$tip.label, letters)) )
named <- list(
  all = counts, two = counts[, 1:2], one = counts[, 5L, drop = FALSE], bare = unname(counts), twice = cbind(counts, OTU2 = 9),
  missing = `colnames<-`(counts, c('OTU1', NA, 'OTU3', 'OTU4', 'OTU5')), wide = cbind(counts, `colnames<-`(counts, letters[1:5])) )
for (fn in fns) for (x in if (fn %in% c('mpd', 'beta_mntd', 'philr_distance')) names(named) else c('all', 'one')) {
  cases <- cases_of(broken, function (tr) c(list(fn, counts = named[[x]]), list(tree = tr)))
  expect_identical(native_differ(cases), character(0), info = paste(fn, x))
}
expect_identical(
  call_outcome(native_call('philr_distance', counts = named$wide, tree = tree))[2:3],
  list(message = '5 features of `counts` are not in `tree`: "a", "b", "c", "d", "e".', arg = NULL) )
expect_identical(
  call_outcome(native_call('mpd', counts = `colnames<-`(big_mtx[, rep(1:5, 2)], letters[1:10]), tree = tree))$message,
  '10 features of `counts` are not in `tree`: "a", "b", "c", "d", "e", and 5 more.' )


# `taxa_dm` ==================================================================

phy_dm <- function (tr) {
  n <- length(tr$tip.label)
  up <- function (v) { out <- numeric(0); while (length(e <- which(tr$edge[, 2L] == v))) { out[as.character(v)] <- tr$edge.length[[e]]; v <- tr$edge[e, 1L] }; out }
  ups <- lapply(seq_len(n), up)
  m <- outer(seq_len(n), seq_len(n), Vectorize(function (i, j) {
    a <- ups[[i]]; b <- ups[[j]]
    sum(a[setdiff(names(a), names(b))], b[setdiff(names(b), names(a))])
  }))
  dimnames(m) <- list(tr$tip.label, tr$tip.label)
  m
}
m   <- phy_dm(wider)
d   <- stats::as.dist(m)
own <- m[colnames(counts), colnames(counts)]
clustered <- function (x, clust = 'average') dist_clust(x, clust)
eps <- .Machine$double.eps
forms <- list(
  matrix      = m,
  exact       = own,
  integer     = `storage.mode<-`(round(m * 10), 'integer'),
  bare        = unname(own),
  rows        = `colnames<-`(own, NULL),
  columns     = `rownames<-`(own, NULL),
  unlike      = `colnames<-`(own, letters[1:5]),
  dist        = d,
  dist_bare   = stats::as.dist(unname(own)),
  dist_int    = { x <- d; storage.mode(x) <- 'integer'; x },
  size_dbl    = { x <- d; attr(x, 'Size') <- 8; x },
  labels_fac  = { x <- d; attr(x, 'Labels') <- factor(attr(x, 'Labels')); x },
  frame       = as.data.frame(m),
  frame_auto  = `row.names<-`(as.data.frame(m), NULL),
  frame_text  = data.frame(a = c('a', 'b')),
  clustered   = clustered(d),
  clust_bare  = clustered(stats::as.dist(unname(own))),
  clust_pcoa  = clustered(d, 'pcoa'),
  order_bare  = { x <- stats::as.dist(unname(own)); attr(x, 'order') <- c(3L, 1L, 2L, 5L, 4L); x },
  order_dbl   = { x <- clustered(stats::as.dist(unname(own))); attr(x, 'order') <- attr(x, 'order') + 0; x },
  order_odd   = { x <- d; attr(x, 'order') <- c(1, 1, 2:7); x },
  order_part  = { x <- d; attr(x, 'order') <- 1:8 + 0.5; x },
  order_short = { x <- d; attr(x, 'order') <- 1:3; x },
  order_text  = { x <- d; attr(x, 'order') <- letters[1:8]; x },
  result      = bray(t(shuffled), clust = 'complete'),
  result_mat  = structure(own, class = c('mieco', 'matrix', 'array'), .mieco = list(fn = 'f', kind = 'table', norm = 'g', history = list(list(fn = 'f')))),
  noisy       = own * (1 + 40 * eps * lower.tri(own)),
  uneven      = own * (1 + 400 * eps * lower.tri(own)),
  below       = replace(own, c(2, 6), -1e-14),
  negative    = replace(own, c(2, 6), -0.1),
  all_below   = own * -1,
  large       = own * 1e151,
  na          = replace(own, c(2, 6), NA),
  na_one      = replace(own, 2, NA),
  inf         = replace(own, c(2, 6), Inf),
  nan_dist    = replace(d, 3, NaN),
  wide        = m[1:3, ],
  crooked     = replace(own, 2, 9),
  logical     = own > 1,
  text        = `storage.mode<-`(own, 'character'),
  empty       = matrix(0, 0, 0),
  number      = 0,
  named       = c(OTU1 = 0),
  vector      = 1:3,
  string      = 'a',
  flag        = TRUE,
  list        = list(1, 2),
  formula     = m ~ x,
  call        = quote(f(x)),
  fun         = sum,
  env         = globalenv(),
  date        = as.Date('2020-01-01'),
  no_size     = { x <- d; attr(x, 'Size') <- NULL; x },
  small_size  = { x <- d; attr(x, 'Size') <- 4L; x },
  dist_text   = { x <- d; storage.mode(x) <- 'character'; x },
  dist_na     = { x <- d; attr(x, 'Size') <- NA; x },
  labels_two  = { x <- d; attr(x, 'Labels')[4:5] <- 'OTU2'; x },
  labels_na   = { x <- d; attr(x, 'Labels')[4:5] <- NA; x },
  labels_few  = { x <- d; attr(x, 'Labels') <- colnames(counts); x },
  labels_many = { x <- d; attr(x, 'Labels') <- c(letters[1:9], colnames(counts)); x },
  other_taxa  = `dimnames<-`(own, list(letters[1:5], letters[1:5])),
  one_other   = { x <- own; rownames(x)[[2L]] <- 'z'; x },
  split       = structure(own, class = c('mieco', 'matrix', 'array'), .mieco = list(kind = c('split', 'ord'))) )
if (requireNamespace('Matrix', quietly = TRUE)) {
  forms$dgC <- methods::as(methods::as(Matrix::Matrix(m, sparse = TRUE, doDiag = FALSE), 'generalMatrix'), 'CsparseMatrix')
  forms$sym <- Matrix::Matrix(m, sparse = TRUE)
  forms$dge <- methods::as(Matrix::Matrix(m, sparse = FALSE, doDiag = FALSE), 'generalMatrix')
}
if (requireNamespace('slam', quietly = TRUE)) forms$slam <- slam::as.simple_triplet_matrix(m)

for (fn in taxa) {
  tabs <- if (fn %in% c('mpd', 'weighted_beta_mntd')) named else named['all']
  for (x in names(tabs))
    expect_identical(
      native_differ(cases_of(forms, function (v) c(list(fn, counts = tabs[[x]]), list(taxa_dm = v)))),
      character(0), info = paste(fn, x) )
  expect_identical(native_differ(list(
    columns  = list(fn, counts = t(shuffled), taxa_dm = d, margin = 2L),
    both     = list(fn, counts = counts, taxa_dm = d, tree = tree),
    first    = list(fn, counts = NULL,   taxa_dm = d, tree = tree, margin = 3),
    unused   = list(fn, counts = structure(counts, tree = 1), taxa_dm = d),
    margin   = list(fn, counts = counts, taxa_dm = 'a', margin = 3),
    cpus     = list(fn, counts = counts, taxa_dm = 'a', cpus = 0),
    text     = list(fn, counts = matrix('a', 2, 2), taxa_dm = 'a'),
    negative = list(fn, counts = -counts, taxa_dm = d),
    missing  = list(fn, counts = replace(counts, 3, NA), taxa_dm = d),
    lonely   = list(fn, counts = -counts[, 1L, drop = FALSE], taxa_dm = d) )), character(0), info = fn )
  # The tree and its distances are the same data.
  expect_equal(as.vector(native_call(fn, counts = counts, taxa_dm = d)), as.vector(native_call(fn, counts = counts, tree = wider)), info = fn)
}

# The core reads a sparse matrix itself, for bindings that have no other.
if (!is.null(forms$dgC)) {
  got <- .Call(C_mieco_call, 'mpd', list(counts = counts, taxa_dm = forms$dgC), cpu_limits())
  expect_identical(as.vector(got), as.vector(mpd(counts, taxa_dm = m)))
}

# What isSymmetric() takes for the same: near its limits, for all of a matrix
# and for its first and last rows.
set.seed(20261226)
near <- lapply(1:100, function (i) {
  n <- sample(1:7, 1L)
  x <- matrix(10^stats::runif(n * n, if (i %% 3) -17 else -15, if (i %% 3) 3 else -12), n)
  x[lower.tri(x)] <- t(x)[lower.tri(x)]
  k <- which(stats::runif(n * n) < stats::runif(1))
  x[k] <- x[k] * (1 + stats::runif(length(k), -1, 1) * eps * 10^stats::runif(1, 1.5, 3.7))
  list('mntd', counts = matrix(1:(2 * n), 2), taxa_dm = x)
})
names(near) <- seq_along(near)
expect_identical(native_differ(near), character(0))
ok <- vapply(near, function (case) isSymmetric(case$taxa_dm), NA)
expect_true(min(table(ok)) > 20)


# philr_distance() ===========================================================

positive <- counts + 1
weights  <- list(
  pseudocount = list(counts = counts, pseudocount = 0.1),
  null        = list(counts = counts, pseudocount = NULL),
  zero        = list(counts = counts, pseudocount = 0),
  none        = list(counts = positive),
  same        = list(counts = counts * 0 + 2),
  zeros       = list(counts = counts * 0),
  negative    = list(counts = replace(counts, 3, -1)),
  missing     = list(counts = replace(counts, 3, NA)),
  missing_int = list(counts = replace(counts_int, 3, NA)),
  infinite    = list(counts = replace(counts, 3, Inf)),
  huge        = list(counts = positive * 1e200),
  one_feature = list(counts = counts[, 1L, drop = FALSE]),
  one_sample  = list(counts = counts[1L, , drop = FALSE]),
  vector      = list(counts = c(a = 1, b = 2)),
  columns     = list(counts = t(positive), margin = 2L),
  part        = list(counts = counts / 7),
  pairs       = list(counts = counts, pairs = c(5, 2), clust = 'none'),
  bad_pairs   = list(counts = counts, pairs = 9, clust = 'no'),
  bad_clust   = list(counts = counts, clust = 'no'),
  function_   = list(counts = counts, pairs = function (i, j) i == 1) )
expect_identical(native_differ(lapply(weights, function (a) c(list('philr_distance', tree = tree), a))), character(0))
expect_true(native_agrees('philr_distance', list(counts = counts, tree = no(tree, 'edge.length'))))
expect_true(native_agrees('philr_distance', list(counts = counts, tree = no(tree, 'edge.length'), pseudocount = -1)))
wide <- matrix(1e200, 2, 8, dimnames = list(NULL, wider$tip.label))
expect_true(native_agrees('philr_distance', list(counts = wide, tree = wider)))
expect_identical(
  call_outcome(native_call('philr_distance', counts = wide, tree = wider))$arg, 'part_weights' )
expect_warning(native_call('philr_distance', counts = positive, tree = trees$bushes), '`tree` has 1 node with more than two children', fixed = TRUE)

# A table that mieco already transformed, and what the result records.
for (n in c('percent', 'chord', 'hellinger', 'chisq', 'binary', 'clr', 'tmm'))
  expect_true(native_agrees('philr_distance', list(counts = normalize(nz_counts, n), tree = tree)), info = n)
rare <- rarefy(counts_int, depth = 5)
expect_identical(attr(native_call('philr_distance', counts = rare, tree = tree), '.mieco')$norm, c('rarefy', 'philr'))
for (fn in fns) expect_true(native_agrees(fn, list(counts = rare, tree = tree)), info = fn)

# A clustering is R's alone so far; what else is wrong comes first.
for (fn in c('beta_mpd', 'philr_distance')) {
  e <- tryCatch(native_call(fn, counts = positive, tree = tree, clust = 'average'), error = identity)
  expect_identical(class(e)[[1L]], 'mieco_not_native', info = fn)
  expect_identical(e$arg, 'clust', info = fn)
  expect_true(native_agrees(fn, list(counts = positive, tree = tree, clust = 'average', pairs = 99)), info = fn)
}
expect_true(native_agrees('beta_mpd', list(counts = NULL, clust = 'no', tree = tree, taxa_dm = d)))

# The same for any number of threads.
for (fn in fns) expect_identical(
  native_call(fn, counts = big_mtx + 1, tree = tree, cpus = 1L), native_call(fn, counts = big_mtx + 1, tree = tree, cpus = 2L), info = fn )


# alpha_div() and beta_div() =================================================

# Every metric by its id, with the arguments that others take.
for (div in c('alpha', 'beta')) {
  fn    <- paste0(div, '_div')
  ids   <- METRICS$id[METRICS$div == div]
  extra <- if (div == 'alpha') list(q = 1, cutoff = 3L, digits = 1L, theta = 0.25, bias_corrected = FALSE, norm = 'clr')
           else                list(power = 3, alpha = 0.25, pairs = c(5, 2), clust = 'none')
  cases <- cases_of(stats::setNames(nm = ids), function (id) list(fn, counts = counts, metric = id, tree = tree))
  expect_identical(native_differ(cases), character(0), info = div)
  cases <- cases_of(stats::setNames(nm = ids), function (id) c(list(fn, counts = t(shuffled), metric = id, margin = 2L, tree = wider), extra))
  expect_identical(native_differ(cases), character(0), info = div)
}
taxa_in <- cases_of(stats::setNames(nm = c(alpha, 'faith')), function (id) list('alpha_div', counts = counts, metric = id, taxa_dm = as.data.frame(m)))
taxa_in <- c(taxa_in, cases_of(stats::setNames(nm = c(beta, 'philr', 'bray')), function (id) list('beta_div', counts = counts, metric = id, taxa_dm = d)))
expect_identical(native_differ(taxa_in), character(0))

# Its result is the metric function's own.
got <- native_call('alpha_div', counts = rare, metric = 'Hill', q = 1)
expect_identical(attr(got, '.mieco')$fn, 'hill')
expect_identical(got, native_call('hill', counts = rare, q = 1))

# By name, by alias, and by the start of either. (Every start of every name is
# in the validation tier.)
wanted <- c(METRICS$name, unlist(strsplit(stats::na.omit(METRICS$alt_ids), ' ')))
wanted <- c(
  wanted[seq(1, length(wanted), 3)], letters, 'un', 'uw', 'phylo', 'pd', 'SHANNON', 'JSD!', 'bray curtis', ' Bray-Curtis (1957) ', 'brayx',
  '\u00e9' )
for (fn in c('alpha_div', 'beta_div')) {
  r <- lapply(wanted, function (w) tryCatch(match_metric(w, sub('_div', '', fn))$id, error = function (e) list(error = class(e), message = conditionMessage(e), arg = e$arg, samples = NULL)))
  n <- lapply(wanted, function (w) {
    out <- call_outcome(native_call(fn, counts = counts_int[1:3, ] + 1L, metric = w, tree = tree))
    if (is.null(out$error)) attr(out$value, 'method') else out[c('error', 'message', 'arg', 'samples')]
  })
  # (The metrics that these counts are not fit for have another error.)
  k <- !vapply(n, function (x) is.list(x) && !'metric' %in% x$arg, NA)
  expect_true(mean(k) > 0.9, info = fn)
  expect_identical(n[k], r[k], info = fn)
}

# What is no name, in R's order: `metric` before all else, but after the
# record of the call.
odd <- list(
  null = NULL, number = 1, factor = factor('bray'), list = list('bray'), two = c('bray', 'jaccard'), none = character(0), na = NA,
  na_text = NA_character_, empty = '', digits = '12', no_such = 'nope', named = c(a = 'shannon'), fun = sum,
  symbol = quote(bray), other = 'shannon', other_too = 'bray' )
for (fn in c('alpha_div', 'beta_div')) {
  expect_identical(native_differ(cases_of(odd, function (v) c(list(fn, counts = counts), list(metric = v)))), character(0), info = fn)
  expect_identical(native_differ(cases_of(odd, function (v) c(list(fn), list(counts = NULL), list(metric = v), list(margin = 3)))), character(0), info = fn)
}

# The record of the call, and the values that "auto" chose: said of the
# function that was called.
history <- list(
  rarefied = list('beta_div', counts = rare, metric = 'bray', norm = 'percent'),
  defaults = list('beta_div', counts = counts, metric = 'bray', norm = 'none', pairs = NULL, margin = 1),
  gate     = list('beta_div', counts = normalize(nz_counts, 'hellinger'), metric = 'euclidean', norm = 'percent'),
  auto     = list('beta_div', counts = counts, metric = 'aitchison'),
  auto_too = list('beta_div', counts = counts, metric = 'philr', tree = tree, pseudocount = NULL),
  auto_not = list('beta_div', counts = counts, metric = 'clark', norm = 'clr', pseudocount = 2),
  text     = list('beta_div', counts = counts, metric = 'minkowski', power = '2'),
  input    = list('alpha_div', counts = rare, metric = 'hill', q = shannon(counts[1L, , drop = FALSE])),
  unused   = list('alpha_div', counts = counts, metric = 'shannon', q = 'a', cutoff = -1, taxa_dm = 'a', theta = 1i),
  picks    = list('beta_div', counts = counts, metric = 'bray', pairs = function (i, j) i == 1),
  frame    = list('beta_div', counts = as.data.frame(counts), metric = 'bray'),
  no_dist  = list('beta_div', counts = replace(counts, cbind(rep(2:3, 5), rep(1:5, each = 2)), 0), metric = 'bray') )
expect_identical(native_differ(history), character(0))
out <- call_outcome(native_call('beta_div', counts = counts, metric = 'aitchison'))
expect_identical(out$messages[[1L]][[2L]]$fn, 'beta_div')
expect_identical(attr(out$value, '.mieco')$history[[1L]], list(fn = 'aitchison', omitted = 'counts', args = list(pseudocount = 1)))
e <- tryCatch(native_call('beta_div', counts = counts, metric = 'bray', clust = 'average'), error = identity)
expect_identical(class(e)[[1L]], 'mieco_not_native')
expect_identical(e$arg, 'clust')

# A split result, in an argument that the metric takes or in another.
meta <- data.frame(grp = rep(1:2, 52), site = rep(c('gut', 'skin'), each = 52))
s    <- alpha_kruskal(shannon(big_mtx), 'grp', meta, split = 'site')
expect_true(native_agrees('alpha_div', list(counts = s, metric = 'nope')))
expect_true(native_agrees('alpha_div', list(counts = counts, metric = 'shannon', q = s)))
expect_true(native_agrees('mpd', list(counts = s, tree = tree, taxa_dm = d)))
expect_true(native_agrees('mpd', list(counts = counts, taxa_dm = s)))

# The tree of an object: read only for a metric that takes one.
mox <- moxi_object(t(counts), flip = TRUE)
mox$trees <- list(phylogeny = list(
  axis   = 'taxon',
  parent = c(7L, 6L, 6L, 8L, 9L, 7L, 8L, 9L, NA),
  length = c(0.751, 0.548, 0.629, 0.676, 0.432, 0.25, 0.276, 0.056, 0) ))
two_trees <- mox; two_trees$trees <- stats::setNames(rep(mox$trees, 2L), c('a', 'b'))   # A warning, and no tree.
no_tables <- mox; no_tables$matrices <- list()
for (fn in fns) expect_identical(
  native_differ(list(
    object    = list(fn, counts = mox),
    from      = list(fn, counts = counts, tree = mox),
    two_trees = list(fn, counts = two_trees),
    of_two    = list(fn, counts = counts, tree = two_trees),
    no_tables = list(fn, counts = no_tables) )), character(0), info = fn )
objects <- list(
  tree      = list('alpha_div', counts = mox, metric = 'mpd'),
  dm        = list('alpha_div', counts = mox, metric = 'mpd', taxa_dm = d),
  both      = list('alpha_div', counts = no_tables, metric = 'mpd', taxa_dm = d, tree = two_trees),
  no_tree   = list('alpha_div', counts = two_trees, metric = 'mpd'),
  not_read  = list('alpha_div', counts = two_trees, metric = 'shannon'),
  not_given = list('beta_div', counts = counts, metric = 'bray', tree = two_trees),
  unread_dm = list('beta_div', counts = counts, metric = 'uunifrac', tree = mox, taxa_dm = d),
  no_metric = list('beta_div', counts = no_tables, metric = 'nope') )
expect_identical(native_differ(objects), character(0))


# Where the two differ (plans/core_call.md) ==================================

# An argument that was not given, and has no default: R's own words, in the
# session's language, and with a class of their own from R 4.5.
r <- call_outcome(alpha_div(counts))
n <- call_outcome(native_call('alpha_div', counts = counts))
expect_identical(n$message, 'argument "metric" is missing, with no default')
expect_identical(n$error, c('simpleError', 'error', 'condition'))
if (startsWith(Sys.getenv('LANGUAGE'), 'en') || !nzchar(Sys.getenv('LANGUAGE'))) expect_identical(n$message, r$message)
# ... and `counts`: R warns too, of having looked at it twice.
for (fn in taxa) {
  r <- call_outcome(do.call(fn, list(tree = tree)))
  n <- call_outcome(native_call(fn, tree = tree))
  expect_identical(n[names(n) != 'warnings'], r[names(r) != 'warnings'], info = fn)
  expect_identical(n$warnings, list(), info = fn)
}

# `metric` as a matrix of one name: R can't compare it with its table.
expect_error(alpha_div(counts, matrix('shannon')))
expect_identical(native_call('alpha_div', counts = counts, metric = matrix('shannon')), shannon(counts))

# An argument that is a symbol or a call: R's do.call() evaluates it. (A
# function given such an argument refuses it, or doesn't read it.)
expect_error(suppressWarnings(alpha_div(counts, 'hill', q = quote(no_such))), "object 'no_such' not found")
expect_identical(call_outcome(native_call('alpha_div', counts = counts, metric = 'hill', q = quote(no_such)))$arg, 'q')

# The list of metrics is wrapped for lines of 80 characters, and sorted by
# the letters' codes; in R, by the session's options and language.
old <- options(width = 40)
r <- call_outcome(alpha_div(counts, 'nope'))$message
n <- call_outcome(native_call('alpha_div', counts = counts, metric = 'nope'))$message
options(old)
expect_true(max(nchar(strsplit(r, '\n')[[1L]][-1L])) < 40)
expect_identical(gsub('\\s+', ' ', n), gsub('\\s+', ' ', r))
expect_identical(n, call_outcome(native_call('alpha_div', counts = counts, metric = 'nope'))$message)

# A tree with labels for its inner nodes, but not how many it has: only the
# names of the coordinates need that, which a distance has not.
unsized <- no(nodes, 'Nnode')
expect_error(philr_distance(positive, unsized), 'missing value where TRUE/FALSE needed')
expect_identical(native_call('philr_distance', counts = positive, tree = unsized), philr_distance(positive, nodes))
