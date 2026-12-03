# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' mieco Results
#'
#' Every result that mieco returns has the class `mieco`, in front of the
#' class of what it is (a `matrix`, a `dist`, a `data.frame`, or none for a
#' list or a vector), and one attribute for mieco's own use, `.mieco`.
#' Everything else about a result is ordinary R: its values, its dimnames,
#' and the attributes that hold its other results (such as an ordination's
#' `eig`).
#'
#' `.mieco` is a plain named list. `print()` never shows it.
#'
#' * `fn`: the name of the mieco function that made the result.
#' * `kind`: what the result is, most specific first, such as
#'   `c("permanova", "test")` or `c("deseq2", "da", "features")`; see
#'   [mieco_kinds]. `is_mieco(x, "test")` tests for one.
#' * `title`: the title that `plot()` and `print()` give the result, unless
#'   `main` is given. It is the method's name, then " of " and the title of
#'   the result it was computed from, when that has one, such as
#'   `"Principal Coordinates Analysis of Bray-Curtis Dissimilarity"`.
#' * `plots`: the plots that can draw the result, as the suffixes of
#'   mieco's `plot_*()` functions, the default first:
#'   `c("volcano", "ma", "rank")` means [plot_volcano()], [plot_ma()] and
#'   [plot_rank()]. See [plot.mieco()].
#' * `norm`: the normalizations and transformations that mieco applied to
#'   the counts behind the result, in order, such as `c("rarefy", "clr")`.
#'   mieco reads it to refuse a second transformation that would distort
#'   the data (see [mieco_norm]).
#' * `history`: the mieco functions that built the result, in order, each
#'   with the arguments that were given a value other than the default.
#'   Tables, trees, metadata and other large objects are not kept, only
#'   their argument names (see **History** below). [methods_text()] writes
#'   a methods paragraph from it.
#' * Other values that only `plot()` reads, such as `clust` on a distance
#'   matrix made with `clust`.
#'
#' @section History:
#' Each step of `history` is a list:
#'
#' * `fn`: the function's name.
#' * `args`: the arguments given a value other than the default, when the
#'   value is small: `NULL`, a formula (kept as a string), or a vector of
#'   up to eight values.
#' * `omitted`: the names of the other arguments that were given
#'   (count tables, metadata, trees, one value per sample).
#' * `inputs`: for each further argument that was itself a mieco result
#'   (the second matrix of [mantel()], the ordination of [envfit()]), that
#'   result's history.
#'
#' The steps of the first argument that is a mieco result come first, so a
#' PCoA of Bray-Curtis distances of rarefied counts has three steps:
#' `rarefy`, `bray`, `pcoa`. The record follows a result only while mieco
#' makes it: passing it through another package usually gives a plain
#' object, and what is made from that starts a new history.
#'
#' @section Arithmetic and subsetting:
#' Arithmetic on a distance matrix, such as `sqrt(d)` or `1 - d`, gives new
#' values, so the result loses its title and its `method` attribute (the
#' metric's ID), and plots as "Distances"; it keeps `clust` and `order`.
#' Arithmetic on other results gives plain values.
#'
#' Rows of a data frame result taken with `[` are still the result, with
#' its `.mieco`. Anything else taken with `[` (columns of a data frame,
#' part of a matrix, a distance matrix or a vector) is a plain object,
#' without the class or the attribute. To title a result
#' yourself, set `attr(x, ".mieco")$title`, or give `plot()` a `main`.
#'
#' @param x  Any object.
#' @param kind  `NULL`, or a kind (see [mieco_kinds]): then `is_mieco()`
#'        also requires `x` to be of that kind.
#'
#' @return `is_mieco()`: `TRUE` or `FALSE`.
#'
#' @name mieco
#' @aliases .mieco mieco_display
#' @examples
#'     d   <- bray(iris[, 1:4])
#'     ord <- pcoa(d)
#'     ord
#'     class(ord)
#'     str(attr(ord, '.mieco'))
#'
#'     is_mieco(ord)
#'     is_mieco(ord, 'ord')
#'
#'     # Arithmetic drops the title.
#'     attr(sqrt(d), '.mieco')$title
#'
#'     # Your own title.
#'     attr(ord, '.mieco')$title <- 'Iris flowers'
#'     plot(ord, 'Species', iris)
NULL



#------------------------------------------------------------------------------
# Reading and writing `.mieco`.
#------------------------------------------------------------------------------

# The `.mieco` list of `x`, or an empty list.
mieco_info <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (is.list(info)) info else list()
}


# One value of the `.mieco` list of `x`, or NULL.
get_mieco <- function (x, name) {
  mieco_info(x)[[name]]
}


# `x` with the values in `...` set in its `.mieco` list (a NULL value
# removes one). The list is kept last among the attributes, and dropped
# when empty.
set_mieco <- function (x, ...) {
  info <- mieco_info(x)
  new  <- list(...)
  for (nm in names(new)) {
    if (is.null(new[[nm]])) info[[nm]] <- NULL
    else                    info[[nm]] <- new[[nm]]
  }
  attr(x, '.mieco') <- NULL
  if (length(info)) attr(x, '.mieco') <- info
  x
}


# The kinds of `x`, most specific first (character(0) when it has none).
mieco_kind <- function (x) {
  kind <- get_mieco(x, 'kind')
  if (is.character(kind)) kind else character(0)
}


#' @rdname mieco
#' @export
is_mieco <- function (x, kind = NULL) {
  if (is.null(kind)) return (inherits(x, 'mieco'))
  any(kind %in% mieco_kind(x))
}


# The title of `x`: a single non-empty string, or NULL.
mieco_title <- function (x) {
  title <- get_mieco(x, 'title')
  if (is.character(title) && length(title) == 1 && !is.na(title) && nzchar(title)) title
}


# The title for plot(): the title of `x`, or else `fallback`.
plot_title <- function (x, fallback = NULL) {
  title <- mieco_title(x)
  if (is.null(title)) fallback else title
}


# The title of a result made by `what` (a display name) from an input
# titled `from` (a string, or NULL): "<what> of <from>", or `what` alone.
title_of <- function (what, from = NULL) {
  if (is.character(from) && length(from) == 1 && !is.na(from) && nzchar(from) && !is.null(what))
    paste(what, 'of', from)
  else what
}


# `x` without its `mieco` class and `.mieco` attribute: the matrix, dist,
# data frame, list or vector underneath, with its other attributes.
mieco_plain <- function (x) {
  attr(x, '.mieco') <- NULL
  cls <- setdiff(oldClass(x), 'mieco')
  # A matrix's implicit class is not kept as an attribute.
  if (is.matrix(x) && !length(setdiff(cls, c('matrix', 'array')))) cls <- NULL
  oldClass(x) <- if (length(cls)) cls else NULL
  x
}



#------------------------------------------------------------------------------
# Making a result.
#------------------------------------------------------------------------------

# `x` as a mieco result.
#
#   kind   Its kinds, most specific first: c('permanova', 'test').
#   title  Its title (see ?mieco), or NULL.
#   plots  The plot_*() functions that draw it (their suffixes), default
#          first. NULL takes them from MIECO_PLOTS by `kind`.
#   norm   What this function did to the counts, as mieco_norm() names it
#          ('rarefy', 'clr', ...), added to what the input recorded.
#   ...    Other values for the `.mieco` list (such as `clust`).
#   base   The classes after 'mieco'. By default those `x` has (without
#          any 'mieco'), or else 'data.frame', 'dist', or
#          c('matrix', 'array') by what `x` is; none for a list or vector.
#   step   The calling function's record (mieco_begin()).
#
# The class becomes c('mieco', base), and `.mieco` is set last among the
# attributes: list(fn, kind, title, plots, norm, history, ...).
new_mieco <- function (
    x, kind, title = NULL, plots = NULL, norm = NULL, ..., base = NULL,
    step = mieco_step() ) {

  if (is.null(base)) {
    base <- as.character(setdiff(oldClass(x), 'mieco'))
    base <- base[!startsWith(base, 'mieco_')]
    if (!length(base))
      base <- if (is.data.frame(x)) 'data.frame'
              else if (inherits(x, 'dist')) 'dist'
              else if (is.matrix(x)) c('matrix', 'array')
  }
  oldClass(x) <- c('mieco', base)

  # What set_mieco() already put on `x` (a title, `clust`) is kept.
  old <- mieco_info(x)
  old <- old[setdiff(names(old), c('fn', 'kind', 'plots', 'norm', 'history', names(list(...))))]
  if (is.null(title)) title <- old$title
  old$title <- NULL

  info <- mieco_stamp(kind, title = title, plots = plots, norm = norm, ..., step = step)
  attr(x, '.mieco') <- NULL
  attr(x, '.mieco') <- c(info, old)
  x
}


# `x` as a result of kinds `kind`, unless it already has kinds: for values
# that C code returns with the class set.
mieco_ensure <- function (x, kind, base = NULL) {
  if (length(mieco_kind(x))) x else new_mieco(x, kind, base = base)
}


# The `.mieco` list of a result of kinds `kind`, made by the exported
# function now running (see new_mieco()): for structure(x, class = 'mieco',
# .mieco = mieco_stamp(kind)).
mieco_stamp <- function (kind, title = NULL, plots = NULL, norm = NULL, ..., step = mieco_step()) {
  if (is.null(plots)) plots <- plots_of(kind)
  norm <- c(step$norm, norm)
  info <- c(
    list(
      fn      = if (is.null(step$fn)) kind[[1]] else step$fn,
      kind    = kind,
      title   = title,
      plots   = if (length(plots)) plots,
      norm    = if (length(norm)) norm,
      history = step_history(step) ),
    list(...) )
  info[!vapply(info, is.null, logical(1))]
}


# A count table that mieco transformed: `x` with `.mieco` holding `fn`,
# `norm` and `history`. A base matrix also gets the class
# c('mieco', 'matrix', 'array'), so that print() leaves `.mieco` out;
# sparse and other tables keep their class.
mieco_table <- function (x, norm, step = mieco_step()) {
  info <- list(
    fn      = step$fn,
    kind    = 'table',
    norm    = c(step$norm, norm),
    history = step_history(step) )
  info <- info[!vapply(info, is.null, logical(1))]
  if (is.matrix(x) && !isS4(x) && is.null(oldClass(x)))
    oldClass(x) <- c('mieco', 'matrix', 'array')
  attr(x, '.mieco') <- info
  x
}



#------------------------------------------------------------------------------
# History.
#------------------------------------------------------------------------------

# Arguments that say how to compute, not what: never recorded.
STEP_SKIP <- c('cpus', 'warn', 'verbose', 'progress')

# The longest vector kept as an argument's value.
STEP_MAX_LEN <- 8L


# Records the call of the exported function `fn`, for the results it makes:
# the first line of every exported function that returns a result. Sets
# `.mieco_step` in the caller's frame, which new_mieco() finds:
#
#   fn       The function's name.
#   args     The arguments given a value other than the default, when the
#            value is small (see step_value()).
#   omitted  The names of the other arguments given.
#   inputs   The histories of the arguments that are mieco results, after
#            the first.
#   prior    The history of the first argument that is a mieco result.
#   norm     Its `norm`.
#
# It forces the arguments that were given, as the function would anyway.
mieco_begin <- function (fn) {

  env  <- parent.frame()
  fun  <- sys.function(sys.parent())
  fmls <- formals(fun)

  step    <- list(fn = fn)
  args    <- list()
  omitted <- character(0)
  inputs  <- list()
  prior   <- NULL
  norm    <- NULL
  first   <- TRUE

  for (nm in setdiff(names(fmls), c('...', STEP_SKIP))) {

    if (eval(call('missing', as.name(nm)), env)) next
    val <- tryCatch(get(nm, envir = env, inherits = FALSE), error = function (e) STEP_SKIP)
    if (identical(val, STEP_SKIP)) next

    info <- attr(val, '.mieco', exact = TRUE)
    if (is.list(info)) {
      if (first) {
        prior <- info$history
        norm  <- info$norm
        first <- FALSE
      }
      else if (length(info$history)) inputs[[nm]] <- info$history
      next
    }

    kept <- step_value(val)
    if (is.null(kept) && !is.null(val)) {
      omitted <- c(omitted, nm)
      next
    }
    if (step_is_default(kept, fmls[[nm]], env)) next
    args[nm] <- list(kept)
  }

  if (length(args))    step$args    <- args
  if (length(omitted)) step$omitted <- omitted
  if (length(inputs))  step$inputs  <- inputs

  assign('.mieco_step', list(fn = fn, step = step, prior = prior, norm = norm), envir = env)
  invisible()
}


# An argument's value as history keeps it, or NULL when it is too large to
# keep: NULL itself, a formula (as a string), or a vector of up to
# STEP_MAX_LEN values (a factor as its labels), without attributes but
# names.
step_value <- function (val) {
  if (is.null(val)) return (NULL)
  if (inherits(val, 'formula'))
    return (paste(trimws(deparse(val, width.cutoff = 500L)), collapse = ' '))
  if (is.factor(val)) val <- as.character(val)
  if (!is.atomic(val) || !is.null(dim(val)) || length(val) > STEP_MAX_LEN) return (NULL)
  if (is.character(val) && any(nchar(val, 'bytes') > 200L, na.rm = TRUE)) return (NULL)
  nms <- names(val)
  val <- as.vector(val)
  names(val) <- nms
  val
}


# Whether `val` is what the default `default` (an argument's expression in
# the function's formals) gives in `env`: the same value, or the first of
# a vector of choices.
step_is_default <- function (val, default, env) {
  if (missing(default) || identical(default, quote(expr = ))) return (FALSE)
  dv <- tryCatch(eval(default, env), error = function (e) STEP_SKIP)
  if (identical(dv, STEP_SKIP)) return (FALSE)
  if (identical(val, dv)) return (TRUE)
  if (is.numeric(val) && is.numeric(dv) && length(val) == length(dv) &&
      isTRUE(all(val == dv)) && identical(names(val), names(dv))) return (TRUE)
  is.character(dv) && length(dv) > 1 && length(val) == 1 && identical(val, dv[[1]])
}


# The record of the exported function now running: `.mieco_step` in the
# nearest calling frame that has one, or an empty list.
mieco_step <- function () {
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (exists('.mieco_step', envir = env, inherits = FALSE))
      return (get('.mieco_step', envir = env, inherits = FALSE))
  }
  list()
}


# Makes the mieco result `x` the first input of the exported function now
# running, when mieco_begin() could not see it among the arguments (the
# distance matrix on the left of `dm ~ terms`): results made there continue
# its history and inherit its `norm`.
mieco_adopt <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (!is.list(info)) return (invisible())
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (!exists('.mieco_step', envir = env, inherits = FALSE)) next
    step <- get('.mieco_step', envir = env, inherits = FALSE)
    if (is.null(step$prior) && is.null(step$norm)) {
      step$prior <- info$history
      step$norm  <- info$norm
      assign('.mieco_step', step, envir = env)
    }
    break
  }
  invisible()
}


# The history of a result made in the function that `step` records.
step_history <- function (step) {
  if (is.null(step$step)) return (step$prior)
  c(step$prior, list(step$step))
}



#------------------------------------------------------------------------------
# Dispatch by kind: the function <generic>_mieco_<kind> of the first of the
# kinds of `x` that has one, or NULL.
#------------------------------------------------------------------------------
mieco_method <- function (generic, x) {
  ns <- topenv()
  for (k in mieco_kind(x)) {
    f <- get0(paste0(generic, '_mieco_', k), envir = ns, mode = 'function', inherits = FALSE)
    if (!is.null(f)) return (f)
  }
  NULL
}



#' @rdname print_mieco
#' @export
print.mieco <- function (x, ...) {
  f <- mieco_method('print', x)
  if (!is.null(f))           f(x, ...)
  else if (is.data.frame(x)) print_table_result(x, ...)
  else                       print(mieco_plain(x), ...)
  invisible(x)
}


#' @export
format.mieco <- function (x, ...) {
  f <- mieco_method('format', x)
  if (!is.null(f)) return (f(x, ...))
  format(mieco_plain(x), ...)
}


# Arithmetic. Each kind says what is left of the result with a function
# after_math_mieco_<kind>(res); without one, the values are plain.
#' @export
Ops.mieco <- function (e1, e2) {
  x   <- if (is_mieco(e1)) e1 else e2
  res <- NextMethod()
  f   <- mieco_method('after_math', x)
  if (is.null(f)) mieco_plain(res) else f(res)
}

#' @export
Math.mieco <- function (x, ...) {
  res <- NextMethod()
  f   <- mieco_method('after_math', x)
  if (is.null(f)) mieco_plain(res) else f(res)
}


# A subset that lost `.mieco` (columns of a data frame; part of a matrix or
# vector) is no longer a result: it is returned plain.
#' @export
`[.mieco` <- function (x, ...) {
  res <- NextMethod()
  if (inherits(res, 'mieco') && !is.list(attr(res, '.mieco', exact = TRUE))) res <- mieco_plain(res)
  res
}


#' @export
as.data.frame.mieco <- function (x, row.names = NULL, optional = FALSE, ...) {
  f <- mieco_method('as_data_frame', x)
  if (!is.null(f)) return (f(x, row.names = row.names, optional = optional, ...))
  as.data.frame(mieco_plain(x), row.names = row.names, optional = optional, ...)
}


#' @export
as.matrix.mieco <- function (x, ...) {
  f <- mieco_method('as_matrix', x)
  if (!is.null(f)) return (f(x, ...))
  as.matrix(mieco_plain(x), ...)
}


#' Predict from a mieco Model
#'
#' Predictions from a model fitted by [random_forest()], [coda_lasso()],
#' [coda_lasso_pairwise()], [splsda()] or [diablo()]. Each model's page
#' describes its arguments and what it returns.
#'
#' @param object  A fitted model (see [mieco_kinds]).
#' @param ...  The model's arguments, such as `newdata`.
#'
#' @return The predictions, as the model's page describes.
#'
#' @export
predict.mieco <- function (object, ...) {
  f <- mieco_method('predict', object)
  if (is.null(f))
    stop_input(
      'This result is not a model: predict() is for results of ',
      'random_forest(), coda_lasso(), splsda() and diablo().', arg = 'object' )
  f(object, ...)
}


# The values of an arithmetic result alone: its names, or its dim and
# dimnames, and no other attribute.
math_plain <- function (res) {
  keep <- attributes(res)[c('names', 'dim', 'dimnames')]
  attributes(res) <- keep[!vapply(keep, is.null, logical(1))]
  res
}
