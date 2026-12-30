# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The build tier's regression check (tests/full/build/test-probes.r):
# every function's probe call (SCHEMA_PROBES, schema_probes.r) returns the
# values stored in expected/regression.rds. data-raw/expected/regression.r
# writes that file with regression_run(), below. The stored values are
# mieco's own, from a commit whose validation tier passed: they catch a
# change in any result; the validation tier says whether results are right.

# Every number, string and logical in `x`, as a flat named list: list
# elements, data frame columns and attributes, recursively, with each
# vector's names, dim and dimnames. Not kept: the `.mieco` list (its
# history; test-result_contract.r checks the rest), classes, and calls,
# formulas, functions and environments; nor mgcv's model objects (class
# `gam`, as ord_surface(keep_gam = TRUE) returns them), whose QR factors
# and other internals differ in sign and rounding between BLAS libraries
# (Windows, OpenBLAS): the results mieco takes from them are kept.
regression_values <- function (x) {
  out <- new.env(parent = emptyenv())
  out$v <- list()
  regression_walk(x, 'x', out)
  out$v
}

REGRESSION_ATTR_SKIP <- c('class', '.mieco', 'names', 'dim', 'dimnames', 'row.names', 'srcref', 'levels', 'tsp', 'comment')

# (A function of its own, not a closure made at each call: R compiles a
# new closure at each call, which took most of the time.)
regression_walk <- function (v, path, out) {
  if (is.null(v) || is.environment(v) || is.function(v) || is.language(v) ||
      inherits(v, c('formula', 'gam'))) return()
  if (is.list(v)) {
    nm <- names(v)
    for (i in seq_along(v)) regression_walk(v[[i]], paste0(path, '$', if (!is.null(nm) && nzchar(nm[i])) nm[i] else i), out)
    if (is.data.frame(v) && is.character(attr(v, 'row.names')))
      out$v[[paste0(path, '@row.names')]] <- attr(v, 'row.names')
  }
  else if (is.atomic(v)) {
    w <- if (is.factor(v)) structure(as.character(v), names = names(v)) else v
    a <- attributes(w)
    attributes(w) <- a[intersect(names(a), c('names', 'dim', 'dimnames'))]
    out$v[[path]] <- w
  }
  else return()
  for (a in setdiff(names(attributes(v)), REGRESSION_ATTR_SKIP)) regression_walk(attr(v, a), paste0(path, '@', a), out)
}

# Functions whose probe result isn't a result of mieco's methods: the
# registries and the schema (their own tests check them), what the
# machine decides (threads), and BIOM files, whose paths are temporary
# (test-biom.r).
REGRESSION_SKIP <- c(
  'blas_threads', 'n_cpus', 'is_mieco', 'methods_text', 'mieco_schema', 'mieco_check', 'mieco_cli', 'mieco_resolve',
  'mieco_data', 'list_methods', 'list_references', 'list_wrappers', 'read_biom', 'write_biom', 'read_result', 'write_result', 'save_plot' )

# The functions whose probe results have stored values: all but the
# plot_*() functions, which return their input, the list_*() registries and
# REGRESSION_SKIP.
regression_fns <- function () {
  fns <- names(SCHEMA_PROBES)
  fns[!startsWith(fns, 'plot_') & !startsWith(fns, 'list_') & !fns %in% REGRESSION_SKIP]
}

# Each probe's result, by function, in the environment `fx`.
probe_results <- function (fns = regression_fns(), fx = schema_fixtures()) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  res <- lapply(fns, function (fn) suppressWarnings(suppressMessages(eval(SCHEMA_PROBES[[fn]], fx))))
  names(res) <- fns
  # The split calls of those that take `split` (SPLIT_PROBES).
  if (identical(fns, regression_fns())) {
    split <- lapply(SPLIT_PROBES, function (cl) suppressWarnings(suppressMessages(eval(cl, fx))))
    res   <- c(res, stats::setNames(split, paste0(names(split), ':split')))
  }
  res
}

# regression_values() of a result and of the tables as.data.frame() makes
# of it (one per part, result_parts()).
regression_entry <- function (r) {
  tables <- NULL
  # (read_moxi()'s object has the class `mieco`, but isn't a result.)
  if (is_mieco(r) && !inherits(r, 'moxi')) {
    parts  <- result_parts(r)
    tables <- c(list(as.data.frame(r)), lapply(parts, function (p) as.data.frame(r, part = p)))
    names(tables) <- c('', parts)
  }
  regression_values(list(result = r, tables = tables))
}

# What data-raw/expected/regression.r stores.
regression_run <- function () lapply(probe_results(), regression_entry)

# NULL when `got` holds the values `stored` holds: the same paths, types,
# names and dims, the same strings and logicals, and numbers within `tol`
# (1e-6) relative, each number's own magnitude floored at 1/1000 of the
# largest in its vector (its scale) and at 1e-5: |got - stored| <= tol *
# max(|stored|, scale / 1000, 1e-5). Else the first difference, in words.
#
# The check is for "this change broke something", not for numerics across
# BLAS libraries and maths libraries, which move results by more than
# rounding: about 1e-7 relative in an iterative fit (deseq2()'s lfc_se on
# Windows), and, in a number that is the difference of larger ones, by up
# to about 1e-10 of its vector's scale (ancombc2()'s log_fc of -8.6e-4,
# 3.4e-11 off with OpenBLAS, in a vector of scale 0.4). A change to a
# method moves its results by far more. The reference parity of the
# validation tier stays at about 1e-10.
regression_diff <- function (got, stored, tol = 1e-6) {
  if (!identical(names(got), names(stored))) {
    extra <- setdiff(names(got), names(stored)); gone <- setdiff(names(stored), names(got))
    return(paste0('values ', if (length(extra)) paste0('added: ', paste(head(extra, 3), collapse = ', '), ' '),
                  if (length(gone)) paste0('gone: ', paste(head(gone, 3), collapse = ', ')),
                  if (!length(extra) && !length(gone)) 'in another order'))
  }
  for (p in names(stored)) {
    a <- got[[p]]; b <- stored[[p]]
    num <- function (v) is.numeric(v) || is.complex(v)
    if (!identical(num(a), num(b)) || (!num(a) && !identical(typeof(a), typeof(b))))
      return(paste0(p, ': ', typeof(a), ', stored ', typeof(b)))
    if (!identical(attributes(a), attributes(b))) return(paste0(p, ': names or dims differ'))
    if (!num(a)) {
      if (!identical(a, b)) return(paste0(p, ': differs'))
      next
    }
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return(paste0(p, ': length ', length(a), ', stored ', length(b)))
    if (!identical(is.na(a), is.na(b)) || !identical(is.nan(a), is.nan(b)))
      return(paste0(p, ': NAs differ'))
    fin   <- is.finite(b)
    scale <- if (any(fin)) max(abs(b[fin])) else 0
    ok <- is.na(b) | (is.infinite(b) & a == b) |
      (fin & abs(a - b) <= tol * pmax(abs(b), scale / 1000, 1e-5))
    if (!all(ok)) {
      i <- which(!ok)[1]
      return(sprintf('%s[%d]: %.15g, stored %.15g', p, i, a[i], b[i]))
    }
  }
  NULL
}
