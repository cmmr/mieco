# The functions as the C core runs them by name (native_call(), R/native_call.r)
# against the R functions: the same object, `.mieco` and all, the same errors
# and the same warnings (plans/core_call.md, "Parity is the test").
# native_agrees() and native_differ() are in helper.r. Here: the frame of a
# call, and the alpha diversity metrics; test-native_beta.r has the distances.

all_fns <- native_functions()
fns     <- intersect(all_fns, METRICS$id[METRICS$div == 'alpha'])
treed   <- fns[vapply(fns, function (fn) 'tree' %in% names(formals(fn)), NA)]


# What the core says of itself ===============================================

expect_identical(native_version(), as.character(utils::packageVersion('mieco')))
expect_true(all(c('shannon', 'ace', 'hill') %in% fns))
expect_false(anyDuplicated(all_fns) > 0L)
expect_error(native_call('no_such'), 'mieco\'s core has no function "no_such".', fixed = TRUE)

# Its tables are R's: each function's arguments, with their defaults, ...
for (fn in all_fns) {
  own  <- native_call('.args', name = fn)
  fmls <- formals(get(fn))
  expect_identical(own$name, names(fmls), info = fn)
  expect_identical(own$name, vapply(mieco_schema(fn)$params, `[[`, '', 'name'), info = fn)
  expect_identical(own$required, unname(vapply(fmls, identical, NA, quote(expr = ))), info = fn)
  # (That of `cpus` is n_cpus(), a call; a choice's is a call of c(); one that is an
  # attribute of the first argument is NULL without it.)
  k <- which(!own$required & own$name != 'cpus')
  expect_identical(own$default[k], unname(lapply(as.list(fmls)[k], function (d) tryCatch(eval(d, globalenv()), error = function (e) NULL))), info = fn)
}
expect_error(native_call('.args', name = '.echo'), 'no arguments of a function ".echo"', fixed = TRUE)

# ... the arguments' limits, ...
own <- native_call('.limits')
for (k in seq_along(own$name)) {
  lo <- PARAM_SPECS[[own$name[[k]]]][['min']]
  hi <- PARAM_SPECS[[own$name[[k]]]][['max']]
  expect_equal(own$min[[k]], if (is.null(lo)) -Inf else lo, info = own$name[[k]])
  expect_equal(own$max[[k]], if (is.null(hi)) Inf  else hi, info = own$name[[k]])
}

# ... and the metrics, in the order that a match by the start of a name goes
# by.
own <- native_call('.metrics')
expect_identical(own, as.list(METRICS[names(own)]))


# Objects through nodes and back =============================================

awkward <- list(
  null     = NULL,
  logical  = c(TRUE, NA, FALSE),
  integer  = c(a = 1L, b = NA),
  double   = c(1.5, NA, NaN, Inf, -Inf, -0),
  string   = c('a', NA, '', '\u00e9\u4e2d'),
  empty    = list(logical(0), integer(0), double(0), character(0), list()),
  compact  = 1:20,
  nested   = list(1, list(a = 'b', NULL, list())),
  matrix   = counts,
  axes     = matrix(1:4, 2, dimnames = list(samples = c('x', 'y'), features = NULL)),
  array    = array(1:8, c(2, 2, 2)),
  factor   = factor(c('u', NA, 'v'), levels = c('v', 'u', 'w')),
  ordered  = factor(c('lo', 'hi'), levels = c('lo', 'hi'), ordered = TRUE),
  date     = as.Date('2020-02-29'),
  frame    = data.frame(a = 1:3, `Body Site` = c('x', 'y', NA), check.names = FALSE, stringsAsFactors = FALSE),
  rows     = data.frame(a = 1:2, row.names = c('r1', 'r2')),
  no_rows  = data.frame(a = integer(0)),
  picked   = data.frame(a = 1:5)[c(2L, 4L), , drop = FALSE],
  dist     = stats::dist(counts),
  bray     = bray(counts, clust = 'average'),
  tree     = tree,
  test     = alpha_kruskal(shannon(big_mtx), rep(1:2, 52)),
  call     = quote(f(x, y = 2)),
  symbol   = quote(x) )
back <- do.call('native_call', c('.echo', awkward), quote = TRUE)
expect_identical(names(back), names(awkward))
for (nm in names(awkward)) expect_true(identical(back[[nm]], awkward[[nm]], attrib.as.set = FALSE), info = nm)
expect_identical(native_call('.echo'), list())

# A formula's environment is not kept, as in result files.
f <- native_call('.echo', x = y ~ `Body Site` + (1 | id))$x
expect_true(inherits(f, 'formula'))
expect_equal(f, y ~ `Body Site` + (1 | id), check.environment = FALSE)

# Numbers go in without a copy, and are never written to.
m <- counts + 0
native_call('shannon', counts = m)
expect_identical(m, counts + 0)

# What nodes have no type for.
expect_error(native_call('.echo', x = 1i),   'no type for an R object of type "complex"', fixed = TRUE)
expect_error(native_call('.echo', x = sum),  'no type for an R object of type "builtin"', fixed = TRUE)
expect_error(native_call('.echo', x = methods::getClass('numeric')), 'no type for an R object of type "S4"', fixed = TRUE)


# Conditions that the core raises ============================================

expect_identical(
  call_outcome(native_call('.fail', how = 'input'))[1:4],
  list(error = c('mieco_input_error', 'mieco_error', 'error', 'condition'), message = '`how` asked for an input error.', arg = 'how', samples = 'S1') )
expect_identical(call_outcome(native_call('.fail', how = 'error'))$error, c('simpleError', 'error', 'condition'))
expect_warning(native_call('.fail', how = 'warning'), '`how` asked for a warning.', fixed = TRUE)

# A warning with a class and samples, one of them without a name; and a
# message, printed as say_auto() prints it.
expect_identical(
  call_outcome(native_call('.fail', how = 'class_warning'))$warnings,
  list(list(c('mieco_test_warning', 'mieco_warning', 'warning', 'condition'), '`how` asked for a warning of a class.', samples = c('S1', NA))) )
expect_identical(
  call_outcome(native_call('.fail', how = 'message'))$messages,
  list(list(c('mieco_auto', 'message', 'condition'), list(
    message = 'how = 2: it was asked for.', call = NULL, fn = '.fail', arg = 'how', value = 2L, columns = NULL ))) )
expect_identical(utils::capture.output(native_call('.fail', how = 'message')), c('how = 2: it was asked for.', '[1] TRUE'))
expect_silent(suppressMessages(native_call('.fail', how = 'message')))

# The core's text is UTF-8, and says so in any locale.
local({
  old <- Sys.getlocale('LC_CTYPE')
  on.exit(suppressWarnings(Sys.setlocale('LC_CTYPE', old)))
  suppressWarnings(Sys.setlocale('LC_CTYPE', 'C'))
  text <- paste0('no column "', intToUtf8(233L), '"')
  for (how in c('input', 'error', 'warning')) {
    msg <- tryCatch(.Call(C_mieco_call, '.fail', list(how = how, text = text), cpu_limits()), condition = conditionMessage)
    expect_identical(Encoding(msg), 'UTF-8', info = how)
    expect_identical(charToRaw(msg), charToRaw(text), info = how)
  }
})

# What the core has no way to do, though the arguments are valid.
expect_identical(
  call_outcome(native_call('.fail', how = 'not_native'))[1:3],
  list(error = c('mieco_not_native', 'mieco_error', 'error', 'condition'), message = '`how` asked for what the core lacks.', arg = 'how') )

# R checks a call's arguments before the function runs; here the core does.
expect_identical(call_outcome(native_call('shannon', counts = counts, foo = 1))$message, '`shannon()` has no argument `foo`.')
expect_identical(call_outcome(native_call('shannon', counts = counts, foo = 1))$arg, 'foo')
expect_error(native_call('shannon', counts), '`shannon()`: every argument must be named.', fixed = TRUE)
expect_error(native_call('shannon', margin = 1, margin = 2), 'the argument `margin` is given twice', fixed = TRUE)
expect_identical(call_outcome(native_call('shannon')), call_outcome(shannon()))


# Every function, at its defaults and away from them =========================

tables <- list(
  dbl    = counts,
  int    = counts_int,
  lgl    = counts > 0,
  bare   = unname(counts),
  no_col = `colnames<-`(counts, NULL),
  no_row = `rownames<-`(counts, NULL),
  text   = `rownames<-`(counts, c('\u00e9', '\u4e2d', NA, '')),
  vec    = c(3, 1, 0, 2),
  named  = c(a = 3L, b = 1L),
  frame  = as.data.frame(counts) )
if (requireNamespace('Matrix', quietly = TRUE)) {
  dgC <- methods::as(Matrix::Matrix(counts, sparse = TRUE), 'CsparseMatrix')
  dgT <- methods::as(dgC, 'TsparseMatrix')
  tables$dgC <- dgC
  tables$dgT <- dgT
  tables$dge <- Matrix::Matrix(counts, sparse = FALSE)
  k <- 1:3   # Repeated cells: summed, and one of the sums is 0.
  dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], -dgT@x[[3L]])
  tables$repeats <- dgT
  sparse <- tables[c('dgC', 'dgT', 'dge')]
  expect_identical(native_call('.echo', x = sparse)$x, sparse)
}
if (requireNamespace('slam', quietly = TRUE)) tables$slam <- slam::as.simple_triplet_matrix(counts)

other <- list(cutoff = 3L, bias_corrected = FALSE, digits = 1L, q = 1, cpus = 1L)

for (fn in fns) {
  mine  <- other[intersect(names(other), names(formals(fn)))]
  cases <- list()
  for (t in names(tables)) {
    cases[[paste(t, 'default')]] <- list(fn, counts = tables[[t]])
    cases[[paste(t, 'margin')]]  <- c(list(fn, counts = tables[[t]], margin = 2L), mine)
  }
  expect_identical(native_differ(cases), character(0), info = fn)
}

# Orders in titles, as format() writes them.
q <- c(0, 0.1, 1/3, 1, 2.5, 1e5, 123456, 1234567.8, 1e-5, 0.00012345, 1e15, 1e-120, Inf, 0.1 + 0.2)
expect_identical(native_differ(lapply(stats::setNames(q, q), function (v) list('hill', counts = counts, q = v))), character(0))

# The same for any number of threads.
for (fn in setdiff(fns, treed)) expect_identical(
  native_call(fn, counts = big_mtx, cpus = 1L), native_call(fn, counts = big_mtx, cpus = 2L), info = fn )


# The record of the call =====================================================

mieco_in <- list(
  rarefied   = rarefy(counts_int, depth = 5),
  percent    = normalize(counts, 'percent'),
  alpha      = shannon(counts),
  dist       = bray(counts),
  plain_dist = stats::dist(counts),
  moxi       = moxi_object(counts),
  moxi_flip  = moxi_object(rarefy(t(counts_int), depth = 5, margin = 2L), flip = TRUE) )
cases <- lapply(mieco_in, function (x) list('shannon', counts = x))
cases$inputs  <- list('hill', counts = mieco_in$rarefied, q = shannon(counts[1L, , drop = FALSE]))
cases$omitted <- list('hill', counts = counts, margin = matrix(1L))
cases$kept    <- list('hill', counts = counts, q = c(order = 1), margin = c(m = 2))
cases$default <- list('hill', counts = counts, q = 2L, margin = 1)
cases$classed <- list('hill', counts = counts, q = structure(1, class = 'mine'))
cases$omit    <- list('chao1', counts = stats::na.omit(c(4, 2, NA)))
expect_identical(native_differ(cases), character(0))
expect_identical(attr(native_call('hill', counts = mieco_in$rarefied, q = 1), '.mieco')$norm, 'rarefy')

# What history keeps of an argument, and of which it only has the name (the
# core's step_value()): these are refused after the call is recorded.
long <- strrep('a', 201)
wide <- stats::as.formula(paste('y ~', paste0('a_long_name_', 1:80, collapse = ' + ')))
expect_true(native_agrees('hill', list(counts = mieco_in$rarefied, q = wide)))
for (v in list(factor(c('b', NA)), 1:9, 'a', long, y ~ x, quote(f(x)), list(1), NULL))
  expect_true(native_agrees('hill', list(counts = counts, q = v)))


# Checks and their messages ==================================================

bad <- list(
  null = NULL, na = NA_real_, na_int = NA_integer_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE,
  negative = -1, zero = 0, half = 1.5, inf = Inf, big = 1e10, list = list(1), factor = factor(1),
  date = as.Date('2020-01-01'), named_flag = c(a = TRUE), complex = 1i, fun = sum, formula = y ~ x )
for (fn in c('ace', 'chao1', 'fisher', 'hill'))
  for (a in setdiff(names(formals(fn)), 'counts')) {
    # (R's own call goes on with a missing `cutoff`: see below.)
    vals  <- bad[setdiff(names(bad), if (a == 'cutoff') 'big')]
    cases <- lapply(vals, function (v) c(list(fn, counts = counts), stats::setNames(list(v), a)))
    expect_identical(native_differ(cases), character(0), info = paste(fn, a))
  }

# A `cutoff` that no integer holds is refused, where ace() warns and then
# gives its C code NA.
expect_error(native_call('ace', counts = counts, cutoff = 1e10), '`cutoff` must be a positive integer.', fixed = TRUE)

# In R's order: counts, margin, then by name.
expect_true(native_agrees('hill', list(counts = NULL,   q = -1, margin = 3, cpus = 0)))
expect_true(native_agrees('hill', list(counts = counts, q = -1, margin = 3, cpus = 0)))
expect_true(native_agrees('hill', list(counts = counts, q = -1, cpus = 0)))

worse <- list(
  null    = NULL, text = matrix('a', 2, 2), list = list(1, 2), list_matrix = matrix(list(1, 2), 1),
  empty   = list(), none = numeric(0), no_rows = counts[0L, ], no_cols = counts[, 0L], fun = sum,
  formula = y ~ x, factors = data.frame(a = factor(1:3)), env = globalenv(),
  na      = replace(counts, 2L, NA), na_int = replace(counts_int, 2L, NA), nan = replace(counts, 2L, NaN),
  inf     = replace(counts, 6L, Inf), negative = -counts, part = counts / 3, zeros = counts * 0 )
if (exists('dgC')) {
  worse$short_i <- dgC; worse$short_i@i <- dgC@i[-1L]
  worse$short_p <- dgC; worse$short_p@p <- dgC@p[-1L]
  worse$bad_p   <- dgC; worse$bad_p@p[[2L]] <- 99L
  worse$far_i   <- dgC; worse$far_i@i[[1L]] <- 99L
}
if (!is.null(tables$slam)) {
  for (what in c('integer', 'nrow', 'by_row', 'no_nrow')) {
    x <- tables$slam
    if (what != 'nrow') storage.mode(x$v) <- 'integer'
    if (what == 'nrow')    x$nrow <- as.double(x$nrow)
    if (what == 'no_nrow') x$nrow <- NA_integer_
    if (what == 'by_row')  { o <- order(x$i, x$j); x$i <- x$i[o]; x$j <- x$j[o]; x$v <- x$v[o] }
    worse[[paste0('slam_', what)]] <- x
  }
  worse$dbl_i <- tables$slam; worse$dbl_i$i <- as.double(worse$dbl_i$i)
  worse$far_j <- tables$slam; worse$far_j$j[[1L]] <- 99L
}
for (fn in c('shannon', 'chao1')) for (margin in 1:2)
  expect_identical(
    native_differ(lapply(worse, function (x) c(list(fn), list(counts = x), list(margin = margin)))),
    character(0), info = paste(fn, margin) )

# Nodes have no complex numbers, so such a table is refused as others are.
expect_error(native_call('shannon', counts = matrix(1i, 2, 2)), '`counts` must be a valid numeric matrix', fixed = TRUE)

# A table that mieco already transformed (norm_gate()).
for (n in c('percent', 'chord', 'hellinger', 'chisq', 'binary', 'clr', 'tmm')) {
  x <- normalize(nz_counts, n)
  expect_true(native_agrees('shannon', list(counts = x)), info = n)
  expect_true(native_agrees('observed', list(counts = x)), info = n)
}
expect_true(native_agrees('shannon', list(counts = normalize(normalize(nz_counts, 'hellinger'), 'chord'))))
expect_true(native_agrees('shannon', list(counts = structure(counts, .mieco = list(kind = 'table', norm = c('rarefy', 'zeros', 'clr'))))))
expect_inherits(tryCatch(native_call('shannon', counts = normalize(nz_counts, 'clr')), error = identity), 'mieco_norm_error')

# A split result.
meta <- data.frame(grp = rep(1:2, 52), site = rep(c('gut', 'skin'), each = 52))
s    <- alpha_kruskal(shannon(big_mtx), 'grp', meta, split = 'site')
expect_true(native_agrees('shannon', list(counts = s)))
expect_true(native_agrees('hill', list(counts = counts, q = s)))
attr(s, 'split') <- NULL
expect_true(native_agrees('shannon', list(counts = s)))


# With a tree ================================================================

expect_true(all(c('faith', 'hill_phylo', 'shannon_phylo', 'bwpd') %in% treed))

tree_int  <- tree; tree_int$edge.length <- 1:8; storage.mode(tree_int$edge) <- 'double'
unrooted  <- read_tree('(OTU1:1,OTU2:1,OTU3:2,OTU4:1.5,OTU5:1);')
star      <- read_tree('(OTU1:1,OTU2:1,OTU3:1,OTU4:1,OTU5:1);')  # At its midpoint: no warning.
numbered  <- tree; numbered$tip.label <- c(5L, 2L, 3L, 1L, 4L); numbered$Nnode <- as.double(tree$Nnode)
shuffled  <- counts[, c(3, 1, 5, 2, 4)]
less      <- shuffled[, 1:3]
trees     <- list(plain = tree, int = tree_int, unrooted = unrooted, star = star)

with_tree <- list(counts = counts, shuffled = shuffled, less = less, int = counts_int[, 2:1], twice = cbind(counts, OTU2 = 9))
if (exists('dgC')) {
  with_tree$dgC <- dgC[, c(3, 1, 5, 2, 4)]
  with_tree$few <- dgC[, 4:2]
  with_tree$dgT <- tables$dgT
  with_tree$dge <- tables$dge[, 5:1]
}
if (!is.null(tables$slam)) with_tree$slam <- slam::as.simple_triplet_matrix(shuffled)

for (fn in treed) {
  mine  <- if (fn == 'hill_phylo') list(q = 1) else if (fn == 'bwpd') list(theta = 0.25)
  cases <- list()
  for (t in names(with_tree)) {
    x <- with_tree[[t]]
    cases[[t]]                      <- list(fn, counts = x, tree = tree)
    cases[[paste(t, 'other args')]] <- c(list(fn, counts = x, tree = tree), mine)
  }
  for (t in names(trees)) cases[[paste('tree', t)]] <- list(fn, counts = shuffled, tree = trees[[t]])
  cases$columns <- list(fn, counts = t(less), tree = tree, margin = 2L)
  cases$carried <- list(fn, counts = structure(shuffled, tree = tree))
  cases$both    <- list(fn, counts = structure(shuffled, tree = tree), tree = star)
  cases$number  <- list(fn, counts = `colnames<-`(counts, 1:5), tree = numbered)
  cases$null    <- list(fn, counts = shuffled, tree = NULL)
  expect_identical(native_differ(cases), character(0), info = fn)
  expect_identical(
    native_call(fn, counts = big_mtx, tree = tree, cpus = 1L),
    native_call(fn, counts = big_mtx, tree = tree, cpus = 2L), info = fn )
}
expect_warning(native_call('faith', counts = counts, tree = unrooted), 'looks unrooted: its root has 5 children', fixed = TRUE)
for (theta in c(0, 0.5, 0.5 + 1e-9, 0.5 + 1e-7, 1, 2, NA))
  expect_true(native_agrees('bwpd', list(counts = counts, tree = tree, theta = theta)), info = theta)

# The tree of an object, and an object given for its tree.
mox <- moxi_object(t(counts), flip = TRUE)
mox$trees <- list(phylogeny = list(
  axis   = 'taxon',
  parent = c(7L, 6L, 6L, 8L, 9L, 7L, 8L, 9L, NA),
  length = c(0.751, 0.548, 0.629, 0.676, 0.432, 0.25, 0.276, 0.056, 0) ))
for (fn in treed) {
  expect_true(native_agrees(fn, list(counts = mox)), info = fn)
  expect_true(native_agrees(fn, list(counts = counts, tree = mox)), info = fn)
  expect_true(native_agrees(fn, list(counts = mox, tree = star)), info = fn)
}
two_trees <- mox; two_trees$trees <- stats::setNames(rep(mox$trees, 2L), c('a', 'b'))   # A warning, and no tree.
expect_true(native_agrees('faith', list(counts = two_trees)))
expect_true(native_agrees('shannon', list(counts = two_trees)))
expect_equal(as.vector(native_call('faith', counts = mox)), as.vector(faith(counts, tree)))

# Each check of the tree, in R's order.
no <- function (x, what) { x[[what]] <- NULL; x }
broken <- list(
  none = NULL, number = 1, no_edge = no(tree, 'edge'), no_length = no(tree, 'edge.length'), no_tips = no(tree, 'tip.label'),
  edge_vector = { x <- tree; x$edge <- 1:8; x }, edge_wide = { x <- tree; x$edge <- matrix(1L, 2, 3); x },
  other_tips = { x <- tree; x$tip.label <- letters[1:5]; x }, factor_tips = { x <- tree; x$tip.label <- factor(x$tip.label); x } )
for (margin in 1:2) {
  x <- if (margin == 1L) counts else t(counts)
  expect_identical(
    native_differ(lapply(broken, function (tr) c(list('faith', counts = x), list(tree = tr), list(margin = margin)))),
    character(0), info = margin )
  expect_true(native_agrees('faith', list(counts = unname(x), tree = tree, margin = margin)))
}
expect_true(native_agrees('faith', list(counts = c(1, 2), tree = tree)))
expect_true(native_agrees('hill_phylo', list(counts = counts, tree = 1, q = -1)))
expect_true(native_agrees('bwpd', list(counts = counts, tree = 1, theta = -1)))

# A tree that is none, which the R function gives to its C code as it is.
not_trees <- list(
  far = { x <- tree; x$edge[[1L]] <- 99L; x }, short = { x <- tree; x$edge.length <- x$edge.length[-1L]; x },
  no_edges = { x <- tree; x$edge <- x$edge[0L, ]; x }, nodes = { x <- tree; x$Nnode <- 9L; x } )
for (nm in names(not_trees)) expect_error(
  native_call('faith', counts = counts, tree = not_trees[[nm]]),
  if (nm == 'short') 'it has 8 edges but 7 edge lengths' else 'its edges, their lengths and its tips do not make a tree', fixed = TRUE, info = nm )
