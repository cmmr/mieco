# The core's functions by name (native_call(), native_fn(); R/native_call.r): what the
# core says of itself, R's objects as nodes and back, and the conditions that it raises
# (plans/core_call.md). What the functions give is held to what their R code gave by
# test-native_stored.r; and native_agrees() and native_differ() (helper.r) hold to each
# other a function's R code and its native one, for the next function that has both.

all_fns <- native_functions()
fns     <- intersect(all_fns, METRICS$id[METRICS$div == 'alpha'])


# What the core says of itself ===============================================

expect_identical(native_version(), as.character(utils::packageVersion('mieco')))
expect_true(all(c('shannon', 'ace', 'hill') %in% fns))
expect_false(anyDuplicated(all_fns) > 0L)
expect_error(native_call('no_such'), 'mieco\'s core has no function "no_such".', fixed = TRUE)

# Its tables are R's: each function's arguments, with their defaults, ...
for (fn in all_fns) {
  own  <- native_call('.args', name = fn)
  fmls <- formals(get(fn))
  expect_identical(own$name, as.character(names(fmls)), info = fn)
  expect_identical(own$name, vapply(mieco_schema(fn)$params, `[[`, '', 'name'), info = fn)
  expect_identical(own$required, unname(vapply(as.list(fmls), identical, NA, quote(expr = ))), info = fn)
  # (That of `cpus` is n_cpus(), a call; a choice's is a call of c(); one that is an
  # attribute of the first argument is NULL without it.)
  k <- which(!own$required & own$name != 'cpus')
  expect_identical(own$default[k], unname(lapply(as.list(fmls)[k], function (d) tryCatch(eval(d, globalenv()), error = function (e) NULL))), info = fn)
}
expect_error(native_call('.args', name = '.echo'), 'no arguments of a function ".echo"', fixed = TRUE)

# ... the arguments' limits, ...
own <- native_call('.limits')
use_schema_source('PARAM_SPECS')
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


# Tables and trees ===========================================================

if (requireNamespace('Matrix', quietly = TRUE)) {
  dgC    <- methods::as(Matrix::Matrix(counts, sparse = TRUE), 'CsparseMatrix')
  sparse <- list(dgC = dgC, dgT = methods::as(dgC, 'TsparseMatrix'), dge = Matrix::Matrix(counts, sparse = FALSE))
  expect_identical(native_call('.echo', x = sparse)$x, sparse)
}

# Nodes have no complex numbers, so such a table is refused as others are.
expect_error(shannon(matrix(1i, 2, 2)), '`counts` must be a valid numeric matrix', fixed = TRUE)
expect_error(ace(counts, cutoff = 1e10), '`cutoff` must be a positive integer.', fixed = TRUE)

# The tree of an object, and an object given for its tree.
mox <- moxi_object(t(counts), flip = TRUE)
mox$trees <- list(phylogeny = list(
  axis   = 'taxon',
  parent = c(7L, 6L, 6L, 8L, 9L, 7L, 8L, 9L, NA),
  length = c(0.751, 0.548, 0.629, 0.676, 0.432, 0.25, 0.276, 0.056, 0) ))
expect_equal(as.vector(faith(mox)), as.vector(faith(counts, tree)))
expect_equal(as.vector(faith(counts, mox)), as.vector(faith(counts, tree)))

# A tree that is none.
not_trees <- list(
  far = { x <- tree; x$edge[[1L]] <- 99L; x }, short = { x <- tree; x$edge.length <- x$edge.length[-1L]; x },
  no_edges = { x <- tree; x$edge <- x$edge[0L, ]; x }, nodes = { x <- tree; x$Nnode <- 9L; x } )
for (nm in names(not_trees)) expect_error(
  faith(counts, not_trees[[nm]]), if (nm == 'short') 'it has 8 edges but 7 edge lengths' else 'its edges, their lengths and its tips do not make a tree', fixed = TRUE, info = nm )

# A result's numbers are given as the core made them, not as a copy; and one that a
# result has twice, or that a message has shown, is each its own.
big <- matrix((seq_len(400L * 30L) * 7919L) %% 31L, 400L, 30L)
d   <- bray(big)
expect_identical(length(d), 79800L)
expect_identical(as.vector(d)[1:20], as.vector(bray(big[1:21, ]))[1:20])
expect_identical(bray(big), d)
r   <- pcoa(d, split = rep(c('a', 'b'), 200L))
one <- split_level(r, 'a')
one[1L, 1L] <- 99
expect_false(identical(split_level(r, 'a')[1L, 1L], 99))
