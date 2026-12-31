# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What methods_text() said of results while it was R code, before it became a call of the
# core's: of the histories of the cases in tests/full/expected/native_*.rds, two of each
# function; and of made-up ones, two of each function of the package, with values of every
# kind for its arguments, inputs, tables, levels and splits. Written to
# tests/full/expected/methods_text.rds: list(history, text, markdown, keys), the texts
# without their last sentence, which names the versions; tests/full/build/test-methods_text.r
# holds methods_text() to it.
#
#   Rscript data-raw/expected/methods_text.r
#
# from the package root, with an installed mieco of commit d596b61a or before. With the
# argument `again`: what methods_text() says now of the same histories, for a change that is
# meant to be one (another sentence, another default of an argument that is shown), after
# looking at each that it prints. So far: none.
#
# On 2026-12-30 the two were compared once in many more: the histories of 21,177 results,
# and 52,000 made-up ones, each in both formats. They differed where the R code stopped at
# what no history has (a required argument that isn't in it; several methods, or a number,
# where a function takes one word), and for niche_breadth() with several indices, an error
# before and a text now. (Those are not among these.)

library(mieco)
file <- 'tests/full/expected/methods_text.rds'
if ('again' %in% commandArgs(TRUE)) {
  ref <- readRDS(file)
  for (i in seq_along(ref$history)) {
    v    <- lapply(c('text', 'markdown'), function (f) methods_text(structure(1, class = 'mieco', .mieco = list(history = ref$history[[i]])), f))
    bare <- vapply(v, function (t) sub(' ?Analyses were run with .*$', '', t[[1L]]), '')
    if (!identical(bare, c(ref$text[[i]], ref$markdown[[i]]))) cat(i, 'was:', ref$text[[i]], '\n  is:', bare[[1L]], '\n')
    ref$text[[i]] <- bare[[1L]]; ref$markdown[[i]] <- bare[[2L]]; ref$keys[[i]] <- names(v[[1L]])[-1L]
  }
  saveRDS(ref, file, version = 2L, compress = 'xz')
  quit(status = 0L)
}
if (any(grepl('native_fn', deparse(body(methods_text))))) stop('methods_text() is a call of the core already.')
suppressMessages(requireNamespace('Matrix'))
ns    <- asNamespace('mieco')
ref   <- list(history = list(), text = character(0), markdown = character(0), keys = list())
count <- numeric(0)
note  <- function (history, from) {
  key <- paste(from, history[[length(history)]]$fn)
  if (isTRUE(count[key] >= 2)) return (invisible())
  x <- structure(1, class = 'mieco', .mieco = list(history = history))
  v <- tryCatch(list(methods_text(x), methods_text(x, 'markdown')), error = function (e) NULL, warning = function (w) NULL)
  if (is.null(v)) return (invisible())
  bare <- vapply(v, function (t) sub(' ?Analyses were run with .*$', '', t[[1L]]), '')
  k    <- length(ref$history) + 1L
  ref$history[[k]] <<- history; ref$text[[k]] <<- bare[[1L]]; ref$markdown[[k]] <<- bare[[2L]]; ref$keys[[k]] <<- names(v[[1L]])[-1L]
  count[key] <<- sum(count[key], 1, na.rm = TRUE)
}

for (family in list.files('tests/full/expected', '^native_.*[.]rds$', full.names = TRUE)) if (!grepl('native_(predict|reread)', family)) {
  s    <- readRDS(family)
  ran  <- numeric(0)
  for (i in which(!is.na(s$value[1L, ]))) {
    fn <- s$fns[[s$fn[[i]]]]
    if (isTRUE(ran[fn] >= 12)) next
    ran[fn] <- sum(ran[fn], 1, na.rm = TRUE)
    args <- stats::setNames(lapply(s$args[[i]], function (k) s$pool[[k]]), s$names[[s$named[[i]]]])
    x    <- tryCatch(suppressWarnings(suppressMessages(do.call(fn, args, quote = TRUE))), error = function (e) NULL)
    if (length(attr(x, '.mieco')$history)) note(attr(x, '.mieco')$history, 'a result of')
  }
}

set.seed(1)
fns     <- setdiff(c(ns$schema_functions(), 'nothing_known'), 'mieco_cli')
formal  <- lapply(stats::setNames(nm = fns), function (fn) if (fn != 'nothing_known') setdiff(names(formals(get(fn, envir = ns))), '...'))
special <- c('subjects', 'strata', 'strata_method', 'groups', 'plots', 'permutations', 'test_permutations', 'chisquare', 'adjusted', 'norm', 'margin', 'method',
             'index', 'rule', 'compare', 'average', 'model', 'coverage', 'depth', 'total', 'data', 'formula', 'term', 'seed', 'metric')
values  <- list(
  NULL, TRUE, FALSE, NA, 1, 0, 0L, 5L, 100000L, 1e5, 123456.789, 1e-7, 2.5, c(a = 1, b = 2.5), c(1, NA, 3), 1:3, 'x', '~ g + `Body Site`', 'y ~ x', c('x', NA), c(p = 'a', 'b'),
  character(0), numeric(0), 'mean', 'elbow', 'last', 'gnm', 'kendall', 'pearson', 'geod', 'haversine', 'clr', 'CLR', 'none', 'zz', 'tss', c('x', 'y'),
  list(a = c('ph', 'x y'), b = '~ x', `c d` = NULL), list(1, 'a'), Inf, NaN, "it's", 'back`tick', 'within', 'van_elteren', 'coin', 'exact', 'random', 'hurlbert',
  999, 99L, 1e6, 1234567.8, 0.5, 'a "quoted" one', 'caf\u00e9' )
some    <- function (x, n = 1L) x[sample.int(length(x), min(n, length(x)))]
chance  <- function (p) stats::runif(1L) < p
history <- function (n, depth) lapply(seq_len(n), function (i) step(some(fns), depth))
step    <- function (fn, depth = 0L) {
  names_ <- unique(c(some(formal[[fn]], sample.int(4L, 1L)), some(special, sample(0:3, 1L)), if (chance(0.15)) 'other_arg'))
  s <- list(fn = fn, args = lapply(stats::setNames(nm = names_), function (nm) values[[sample.int(length(values), 1L)]]))
  if (chance(0.5)) s$omitted <- some(c(special, 'counts', 'x'), sample(1:3, 1L))
  if (depth < 2L && chance(0.3)) {
    s$inputs <- lapply(seq_len(sample(1:3, 1L)), function (i) history(sample(1:2, 1L), depth + 1L))
    names(s$inputs) <- some(c('y', 'ord', '..1', '..2', 'taxa', 'meta`b', 'other'), length(s$inputs))
    if (chance(0.6)) s$tables <- some(c(names(s$inputs), 'more', 'taxa2'), sample(1:3, 1L))
  }
  if (chance(0.1)) s$levels <- stats::setNames(list(some(c('low', 'mid', 'hi`gh', 'x, y'), sample(1:4, 1L))), some(c('dose', 'a`b')))
  if (chance(0.2)) s$split <- c(
    if (chance(0.7)) list(by = 'Body Site'),
    if (chance(0.4)) list(level = 'gut`x')
    else c(list(n_levels = some(1:4), n_tested = some(1:4)), if (chance(0.7)) list(adjust = some(c('all', 'level')), p_adjust = some(c('holm', 'BH', 'none', 'fdr', 'BY', 'zz')))) )
  s
}
for (round in 1:12) for (fn in fns) note(c(if (chance(0.4)) history(1L, 1L), list(step(fn))), 'made up:')

saveRDS(ref, file, version = 2L, compress = 'xz')
cat(length(ref$history), 'histories,', file.size(file), 'bytes\n')
