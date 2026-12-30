# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# For the scripts of the perturbation survey (plans/perturbation.md): perturb_load()
# has mieco from what build.sh built, perturbed() evaluates a call under one of
# `VARIANTS`, and outcome_move() says how two outcomes differ.

# The perturbations. The first ten are modes of perturb.c ('again' is mode 0, which must
# give the same bits: a function whose result differs there has draws of its own, or
# reads what it should not); the last four are other builds of the C code.
VARIANTS <- c(again = 0, hash1 = 1, hash2 = 2, hash3 = 3, hash4 = 4, up = 5, down = 6, near = 7, ties = 8, nan = 9, fma = NA, clang = NA, contract = NA, x87 = NA)
# (Only some of them: MIECO_VARIANTS=near,clang in the environment.)
if (nzchar(Sys.getenv('MIECO_VARIANTS'))) VARIANTS <- VARIANTS[strsplit(Sys.getenv('MIECO_VARIANTS'), ',')[[1L]]]

PERTURB <- new.env()

perturb_load <- function (dir) {
  dir <- normalizePath(dir)
  .libPaths(c(file.path(dir, 'lib'), .libPaths()))
  suppressMessages(attach(loadNamespace('mieco'), name = 'all_mieco'))
  rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))
  requireNamespace('Matrix', quietly = TRUE)   # (Or the first call that needs it says that it is loaded.)
  stopifnot(startsWith(getNamespaceInfo('mieco', 'path'), dir))
  PERTURB$so <- dyn.load(file.path(dir, 'libperturb.so'))
  at <- function (dll) getDLLRegisteredRoutines(dll)$.Call
  PERTURB$routines <- c(
    list(plain = at(getLoadedDLLs()[['mieco']])),
    sapply(intersect(c('fma', 'clang', 'contract', 'x87'), names(VARIANTS)), function (b) at(dyn.load(file.path(dir, b, 'mieco.so'))), simplify = FALSE) )
  ns  <- asNamespace('mieco')
  env <- as.environment('all_mieco')
  PERTURB$names <- intersect(names(PERTURB$routines$plain), ls(ns, all.names = TRUE))
  for (nm in PERTURB$names) for (e in list(ns, env)) if (exists(nm, e, inherits = FALSE) && bindingIsLocked(nm, e)) unlockBinding(nm, e)
  PERTURB$build <- 'plain'
  perturb_mode(0)
}

perturb_c <- function (fn, ...) .C(getNativeSymbolInfo(fn, PERTURB$so)$address, ...)
perturb_mode <- function (mode) invisible(perturb_c('perturb_mode', as.integer(mode)))
use_build <- function (build) {
  if (build == PERTURB$build) return (invisible())
  ns <- asNamespace('mieco')
  for (nm in PERTURB$names) assign(nm, PERTURB$routines[[build]][[nm]], envir = ns)
  PERTURB$build <- build
}

perturbed <- function (variant, expr) {
  mode <- if (variant %in% names(VARIANTS)) VARIANTS[[variant]] else 0
  if (is.na(mode)) use_build(variant) else perturb_mode(mode)
  if (variant == 'x87') perturb_c('perturb_x87', 1L)
  on.exit({
    if (variant == 'x87') perturb_c('perturb_x87', 0L)
    if (is.na(mode)) use_build('plain') else perturb_mode(0)
  })
  force(expr)
}


# How outcome `b` differs from outcome `a` (call_outcome(), tests/full/helper.r):
# NULL where it does not, or a list of
#
#   move   the largest difference of two numbers, over the largest number of the vector
#          that they are in (over 1, if all of it is below 1e-9)
#   own    the largest, over the number itself; of numbers above 1e-10 of their vector's
#   at     where `move` is, as a path into the result
#   what   the kinds of difference beside numbers, each with where it was seen first:
#          said     another error, warning or message, or one instead of none
#          shape    another length, type, or set of names
#          order    text that is the same in another order
#          choice   an integer, a logical value or text that is another
#          gone     a number that is missing or infinite in one of the two
#          missing  NA in the one and NaN in the other
outcome_move <- function (a, b) {
  if (identical(a, b, attrib.as.set = FALSE)) return (NULL)
  move <- 0; own <- 0; at <- ''; what <- character(0)
  note <- function (kind, path) if (!kind %in% names(what)) what[[kind]] <<- path
  walk <- function (x, y, path) {
    if (identical(x, y)) return (invisible())
    if (is.environment(x) || is.function(x) || is.language(x)) {
      if (!identical(typeof(x), typeof(y))) note('shape', path)
      else if (!is.environment(x) && !identical(paste(deparse(x), collapse = ''), paste(deparse(y), collapse = ''))) note('choice', path)
      return (invisible())
    }
    if (typeof(x) != typeof(y) || length(x) != length(y)) return (note('shape', path))
    ax <- attributes(x); ay <- attributes(y)
    if (!identical(names(ax), names(ay))) note('shape', paste0(path, '@'))
    for (k in intersect(names(ax), names(ay))) if (!identical(ax[[k]], ay[[k]]))
      walk(ax[[k]], ay[[k]], if (k %in% c('names', 'row.names', 'dimnames')) paste0(path, '@', k) else paste0(path, '@', k))
    if (isS4(x)) return (invisible())   # (A matrix of the Matrix package: its slots are its attributes.)
    if (is.list(x)) {
      nms <- names(x)
      for (k in seq_along(x)) walk(.subset2(x, k), .subset2(y, k), paste0(path, '$', if (is.null(nms) || !nzchar(nms[[k]])) k else nms[[k]]))
      return (invisible())
    }
    x <- as.vector(unclass(x)); y <- as.vector(unclass(y))
    if (is.double(x)) {
      if (any(is.nan(x) != is.nan(y) & is.na(x) & is.na(y))) note('missing', path)
      if (any(is.finite(x) != is.finite(y) | is.na(x) != is.na(y) | is.infinite(x) & is.infinite(y) & x != y, na.rm = TRUE)) note('gone', path)
      ok <- which(is.finite(x) & is.finite(y))
      if (!length(ok)) return (invisible())
      x <- x[ok]; y <- y[ok]
      d <- abs(x - y)
      s <- max(abs(x))
      if (s <= 1e-9) s <- 1
      if (max(d) / s > move) { move <<- max(d) / s; at <<- path }
      big <- pmax(abs(x), abs(y))
      use <- big > 1e-10 * s
      if (any(use)) own <<- max(own, (d / big)[use])
    }
    else if (!identical(x, y)) note(if (is.character(x) && !anyNA(x) && !anyNA(y) && identical(sort(x), sort(y))) 'order' else 'choice', path)
    invisible()
  }
  if (!identical(names(a), names(b)) || !identical(a[['error']], b[['error']]) || !identical(a[['message']], b[['message']])) what[['said']] <- paste('error:', a[['message']], '|', b[['message']])
  else if (!identical(a[c('warnings', 'messages')], b[c('warnings', 'messages')])) {
    words <- function (o) vapply(c(o$warnings, o$messages), function (w) paste(as.character(unlist(w[2L]))[1L]), '')
    what[['said']] <- paste('warnings:', paste(setdiff(words(a), words(b)), collapse = ' / '), '|', paste(setdiff(words(b), words(a)), collapse = ' / '))
  }
  if ('value' %in% names(a) && 'value' %in% names(b)) walk(a$value, b$value, '')
  if (move == 0 && !length(what)) return (NULL)
  list(move = move, own = own, at = at, what = what)
}

# The outcomes of `calls` under every variant, against the plain one's: a data frame of
# those that moved by more than `tol`, or otherwise differ, and of each function the
# number of calls and the largest move that is not in it. `run(i)` makes call i,
# `fn[[i]]` is its function.
survey_calls <- function (fn, run, variants = names(VARIANTS), tol = 1e-12, id = seq_along(fn)) {
  rows <- list()
  n    <- table(fn)
  low  <- matrix(0, length(n), length(variants), dimnames = list(names(n), variants))
  for (i in seq_along(fn)) {
    plain <- perturbed('plain', call_outcome(run(i)))
    for (v in variants) {
      m <- outcome_move(plain, perturbed(v, call_outcome(run(i))))
      if (is.null(m)) next
      if (m$move <= tol && !length(m$what)) { low[fn[[i]], v] <- max(low[fn[[i]], v], m$move); next }
      rows[[length(rows) + 1L]] <- data.frame(fn = fn[[i]], call = id[[i]], variant = v, move = m$move, own = m$own, at = m$at,
        what = paste(names(m$what), collapse = ' '), where = substr(paste(names(m$what), m$what, sep = ': ', collapse = '; '), 1, 400), stringsAsFactors = FALSE)
    }
  }
  list(calls = n, moved = do.call(rbind, rows), low = low)
}

# A table of counts drawn again around `x`, or other values with noise: stored.r's MIECO_REDRAW.
redraw <- function (x) {
  if (is.data.frame(x) || is.object(x) && !inherits(x, 'dist') || !is.numeric(x) || length(x) < 8L) return (x)
  v  <- as.vector(x)
  ok <- which(is.finite(v))
  if (!length(ok)) return (x)
  if (inherits(x, 'dist'))         x[ok] <- v[ok] * exp(stats::rnorm(length(ok), 0, 0.05))
  else if (any(v[ok] < 0))         x[ok] <- v[ok] + stats::rnorm(length(ok), 0, 0.2 * stats::sd(v[ok]))
  else {
    w <- v[ok] * exp(stats::rnorm(length(ok), 0, 0.5))
    if (!all(v[ok] == round(v[ok]))) x[ok] <- w
    else if (max(w) < 1e9)         x[ok] <- if (is.integer(x)) as.integer(stats::rpois(length(ok), w)) else as.double(stats::rpois(length(ok), w))
  }
  x
}

# The arguments that calls `which` of a family's stored ones take, so redrawn.
redraw_pool <- function (ref, which, seed) {
  for (k in unique(unlist(lapply(which, function (i) unlist(ref$args[[i]])[ref$names[[ref$named[[i]]]] %in% c('counts', 'x', 'y', 'dm')])))) {
    set.seed(1000L * seed + k)
    ref$pool[k] <- list(redraw(ref$pool[[k]]))
  }
  ref
}
