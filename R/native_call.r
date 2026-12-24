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


# native_call('shannon', counts = m): the arguments by name, as the R
# function takes them; those not given keep their defaults.
native_call <- function (fn, ...) {
  args <- list(...)
  if ('counts' %in% names(args)) args['counts'] <- list(native_counts(args$counts))
  .Call(C_mieco_call, fn, args, cpu_limits())
}


native_functions <- function () {
  fns <- .Call(C_mieco_functions)[[2L]]
  fns[!startsWith(fns, '.')]  # Those are for tests.
}


native_version <- function () .Call(C_mieco_functions)[[1L]]


# `counts` as the core reads one: a matrix, sparse or not, or one sample's
# values, as it is; any other object (rbiom, phyloseq, moxi, a data frame,
# ...) as the matrix that validate_counts() takes from it, with
#
#   .margin   where its samples are, when the object says so itself;
#   .given    what history keeps of the object, when that is its values;
#   .mieco    the object's history (mieco_attr()).
native_counts <- function (counts) {

  if (inherits(counts, c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix')) ||
      is.vector(counts) || is_mieco(counts, 'split')) return (counts)

  env <- list2env(list(counts = counts, margin = 0L), parent = environment())
  validate_counts(env)
  out <- env$counts

  if (env$margin != 0L) attr(out, '.margin') <- env$margin

  kept <- if (is.atomic(counts)) step_value(counts)
  if (!is.null(kept)) attr(out, '.given') <- kept

  # (Without its kind, the record is no table's: norm_gate() reads those.)
  info <- mieco_attr(counts)
  if (is.list(info) && is.null(attr(out, '.mieco', exact = TRUE)))
    attr(out, '.mieco') <- info[setdiff(names(info), 'kind')]

  out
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
