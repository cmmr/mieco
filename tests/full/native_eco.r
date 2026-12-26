# For the tests of the functions of phylogeny and of community ecology that the C
# core runs by name (test-native_phylo.r, test-native_ecology.r, test-native_curves.r,
# in both tiers): cases by argument, and random tables, trees and metadata.

# Each of `args` (lists of arguments) with `more`, those that `fn` takes.
eco_agree <- function (of, args, ..., info = NULL) {
  more  <- list(...)
  cases <- list()
  if (is.null(names(args))) names(args) <- seq_along(args)
  for (fn in of) for (i in seq_along(args)) {
    a <- c(args[[i]], more[setdiff(names(more), names(args[[i]]))])
    cases[[paste(fn, names(args)[[i]])]] <- c(list(fn), a[names(a) %in% names(formals(fn))])
  }
  expect_identical(native_differ(cases), character(0), info = info)
}
eco_each <- function (name, values) lapply(values, function (v) stats::setNames(list(v), name))

# Values that few arguments take.
ECO_BAD <- list(
  null = NULL, na = NA, na_real = NA_real_, two = c(1, 2), none = integer(0), text = 'a', flag = TRUE, not = FALSE, half = 0.5, zero = 0, one = 1, whole = 19L, three = 3, inf = Inf, minus = -1, list = list(1), named = c(a = TRUE), named_one = c(a = 5), formula = y ~ x, matrix = matrix(3), big = 3e9, factor = factor('a') )

eco_pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
eco_one   <- function (x) eco_pick(x)[[1L]]
eco_maybe <- function (p) runif(1) < p

# A table of n samples and p features, of counts for the most part.
eco_table <- function (n, p, odd = 0.03, whole = TRUE) {
  x <- switch(eco_pick(if (whole) 1:4 else 1:6), matrix(rpois(n * p, 3), n), matrix(rnbinom(n * p, size = 0.4, mu = 20), n), matrix(rpois(n * p, 0.7), n) + 0, matrix(rbinom(n * p, 1L, 0.5), n),
              matrix(round(rexp(n * p), 2), n), matrix(rexp(n * p) * rbinom(n * p, 1L, 0.6), n))
  if (eco_maybe(0.1)) x[eco_pick(seq_len(n)), ] <- 0L
  if (eco_maybe(0.1)) x[, eco_pick(seq_len(p))] <- 0L
  if (eco_maybe(odd)) x[eco_pick(seq_along(x))] <- eco_pick(c(NA, Inf, -1, 0.5))
  dimnames(x) <- list(if (eco_maybe(0.8)) paste0('s', sample(n)), if (eco_maybe(0.9)) paste0('t', seq_len(p)))
  x
}

# Newick text of a random tree of these tips: forks of 1 to 4.
eco_newick <- function (tips, lengths = TRUE) {
  len  <- function () if (lengths) paste0(':', round(if (eco_maybe(0.1)) 0 else rexp(1), 3)) else ''
  node <- function (tips, top) {
    if (length(tips) == 1L) return (paste0(tips, len()))
    k  <- min(length(tips), if (eco_maybe(0.8)) 2L else eco_pick(2:4))
    at <- sort(c(seq_len(k), sample.int(k, length(tips) - k, replace = TRUE)))
    paste0('(', paste(vapply(split(tips, at), node, '', top = FALSE), collapse = ','), ')', if (!top) len())
  }
  paste0(node(sample(tips), TRUE), ';')
}

# Metadata of n samples, with their names or without.
eco_data <- function (n, rows = NULL) {
  group <- function (k = eco_pick(1:4)) {
    g <- sample.int(k, n, replace = TRUE)
    g <- switch(eco_pick(1:6), g, letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = letters[1:k], ordered = TRUE), as.Date('2024-02-28') + g)
    if (eco_maybe(0.1)) g[sample.int(n, 1L)] <- NA
    g
  }
  d <- data.frame(g = group(), h = group(2L), s = eco_pick(c('u', 'v'), n, replace = TRUE), x = round(rnorm(n), 2), y = rexp(n), `Body Site` = eco_pick(c('gut', 'skin'), n, replace = TRUE), check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(rows) && eco_maybe(0.7)) {
    rownames(d) <- rows
    if (eco_maybe(0.4)) d <- d[sample.int(n), , drop = FALSE]
  }
  d
}

# `counts` in another class, or turned with its `margin`.
eco_form <- function (args) {
  if (eco_maybe(0.2)) { args$counts <- t(args$counts); args$margin <- 2L }
  if (!anyNA(args$counts) && eco_maybe(0.15) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- methods::as(Matrix::Matrix(args$counts + 0, sparse = TRUE), 'CsparseMatrix')
  else if (eco_maybe(0.05)) args$counts <- as.data.frame(args$counts)
  args
}

# `sizes`: how many hundreds of calls of each function (a named vector) `make(fn)`
# gives; about half of them, or `least` of them, must have a result.
eco_random <- function (sizes, make, least = 0.3) for (fn in names(sizes)) {
  ok <- 0L
  for (batch in seq_len(sizes[[fn]])) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) make(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > least * 20 * sizes[[fn]], info = paste(fn, ok, 'results of', 20 * sizes[[fn]]))
}
