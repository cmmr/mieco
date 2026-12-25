# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# mieco's functions as its C core runs them, by name (plans/core_call.md):
# what every binding of the core calls. Not exported: the R functions do not
# use it yet, and tests/full/{build,validation}/test-native_call.r hold the
# two to each other.
#
#   native_call()       runs one; its result is the R function's.
#   native_functions()  those the core has.
#   native_version()    the core's version.
#
# A valid argument that asks for what the core lacks is an error of class
# mieco_not_native, with its `arg` (stop_not_native()).


# native_call('shannon', counts = m): the arguments by name, as the R
# function takes them; those not given keep their defaults.
native_call <- function (fn, ...) {
  args   <- list(...)
  method <- native_method(fn, args[['metric']])
  takes  <- if (method %in% native_functions()) native_call('.args', name = method)$name
  has    <- function (arg) arg %in% takes && !is.null(args[[arg]])

  # What the core refuses before it looks at any of these: a metric of no such
  # name, and distances among the features given twice. (A result with several
  # levels comes first of all.)
  if (is.null(takes) && method != fn || has('tree') && has('taxa_dm')) {
    if (!is_mieco(args$counts, 'split')) args <- args[names(args) != 'counts']
  }
  else {
    if (has('tree') && inherits(args$tree, 'moxi')) args$tree <- native_record(moxi_tree(args$tree), args$tree)
    if (has('taxa_dm'))            args['taxa_dm'] <- list(native_dm(args$taxa_dm))
    if ('counts' %in% names(args)) args['counts']  <- list(native_counts(args$counts, 'tree' %in% takes, args[['tree']]))
  }
  if (is.function(args[['pairs']])) args$pairs <- native_pairs(args)
  for (nm in intersect(intersect(c('alpha', 'power'), takes), names(args))) args[nm] <- list(native_number(args[[nm]]))
  .Call(C_mieco_call, fn, args, cpu_limits())
}


native_functions <- function () {
  fns <- .Call(C_mieco_functions)[[2L]]
  fns[!startsWith(fns, '.')]  # Those are for tests.
}


native_version <- function () .Call(C_mieco_functions)[[1L]]


# The function that reads the arguments of `fn`: itself, or the metric that
# alpha_div() and beta_div() run ('' when `metric` names none).
native_method <- function (fn, metric) {
  if (!fn %in% c('alpha_div', 'beta_div')) return (fn)
  tryCatch(match_metric(as.vector(metric), div = sub('_div', '', fn, fixed = TRUE))$id, error = function (e) '')
}


# `counts` as the core reads one: a matrix, sparse or not, or one sample's
# values, as it is; any other object (rbiom, phyloseq, moxi, a data frame,
# ...) as the matrix that validate_counts() takes from it, with
#
#   .margin   where its samples are, when the object says so itself;
#   .given    what history keeps of the object, when that is its values;
#   .mieco    the object's history (native_record());
#   tree      the object's tree, for a function that takes one (`treed`) and
#             was given none (`tree`).
native_counts <- function (counts, treed = FALSE, tree = NULL) {

  if (inherits(counts, c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix')) ||
      is.vector(counts) || is_mieco(counts, 'split')) return (counts)

  env <- list2env(list(counts = counts, margin = 0L), parent = environment())
  if (is.null(tree) && treed)
    assign('tree', NULL, envir = env)
  # What is no table at all is the core's to refuse, after what else it checks
  # first (as divergence() does).
  ok <- tryCatch(
    { validate_counts(env); TRUE },
    mieco_input_error = function (e) if (startsWith(conditionMessage(e), '`counts` must be a valid')) FALSE else stop(e) )
  if (!ok) return (NULL)
  out <- env$counts

  if (env$margin != 0L) attr(out, '.margin') <- env$margin

  kept <- if (is.atomic(counts)) step_value(counts)
  if (!is.null(kept)) attr(out, '.given') <- kept

  attr(out, 'tree') <- get0('tree', envir = env, inherits = FALSE)
  native_record(out, counts)
}


# Distances among the features as the core reads them, a dist object or a
# matrix: another object (a data frame, a matrix of the Matrix package, a mieco
# result, ...) as the matrix that dist_vector() makes of it, with `.given` and
# `.mieco` as native_counts() has them. What has none is the core's to refuse.
native_dm <- function (x) {
  if (inherits(x, c('dist', 'formula')) || is.matrix(x) && !is.object(x) || is_mieco(x, 'split')) return (x)
  out <- tryCatch(as.matrix(x), error = function (e) NULL)
  if (is.null(out)) return (x)
  kept <- if (is.atomic(x)) step_value(x)
  if (!is.null(kept)) attr(out, '.given') <- kept
  native_record(out, x)
}


# `pairs`, a function, as what it says of the pairs of samples of
# `args$counts` (native_counts()'s). History keeps no function, and `.given`
# is a value that it doesn't keep either.
#
# The core checks `pairs` after most of the other arguments, so an error of
# the function's is left for it to raise (`.error`); and where the samples
# can't be counted, the core has an error of its own to raise first.
native_pairs <- function (args) {
  margin <- attr(args$counts, '.margin', exact = TRUE)
  if (is.null(margin)) margin <- if (is.null(args$margin)) 1L else args$margin
  n   <- tryCatch(dim(args$counts)[[margin]], error = function (e) 0L)
  out <- if (isTRUE(n >= 2)) tryCatch(
    pairs_from(args$pairs, n),
    error = function (e) {
      if (inherits(e, 'mieco_input_error')) stop(e)
      structure(list(), .error = conditionMessage(e))
    })
  if (is.null(out)) out <- list()
  attr(out, '.given') <- list()
  out
}


# A number given as something else (text, a list), as as.numeric() reads it
# (validate_power(), validate_alpha()), with what history keeps of it.
native_number <- function (x) {
  if (typeof(x) %in% c('NULL', 'logical', 'integer', 'double')) return (x)
  num <- tryCatch(as.numeric(x), error = function (e) NULL)
  if (is.null(num)) x else structure(num, .given = x)
}


# The core's status "not native for these arguments" (src/conditions.c).
stop_not_native <- function (message, arg) {
  stop(mieco_condition(
    message, c('mieco_not_native', 'mieco_error', 'error', 'condition'), arg = arg ))
}


# `x`, taken from the object `from`, with the record that mieco_begin()
# reads from that object. (Without its kind it is no table's record, which
# norm_gate() would read.)
native_record <- function (x, from) {
  info <- mieco_attr(from)
  if (is.list(info) && is.null(attr(x, '.mieco', exact = TRUE)))
    attr(x, '.mieco') <- info[setdiff(names(info), 'kind')]
  x
}


#------------------------------------------------------------------------------
# For src/mieco_call.c: what only R can read or make.
#------------------------------------------------------------------------------

# The text of a formula or a call, as result files hold it (node_write()).
native_text <- function (x) {
  attributes(x) <- NULL
  paste(deparse(x, width.cutoff = 500L), collapse = '\n')
}

native_language <- function (text) str2lang(text)

native_formula <- function (text) {
  x <- str2lang(text)
  attr(x, '.Environment') <- globalenv()
  x
}
