# What atima, the lab's web application (cmmr/atima), asks of mieco by name in the
# steps of its pages: the table ATIMA_STEPS of
# tests/full/build/test-atima_contract.r. Reads a checkout of atima, runs nothing of
# it, and prints the table, to be put in the test by hand with the commit; the rest
# of that file is read from atima's source by hand (its header says where).
#
#   Rscript data-raw/atima_contract.r <a checkout of atima>

atima <- commandArgs(TRUE)[[1L]]
cat('# From atima', system2('git', c('-C', shQuote(atima), 'log', '-1', '--format=%H'), stdout = TRUE), '\n')

# The arguments of `step(fn, ...)` (atima's R/pages.R): its own, and those whose names are
# arguments of mieco's functions. Any other is an input of the function.
OWN   <- names(formals(eval(Find(function (x) is.call(x) && identical(x[[2L]], quote(step)), parse(file.path(atima, 'R', 'pages.R')))[[3L]])))
NAMED <- c('defaults', 'fixed', 'labels', 'tips', 'without', 'columns', 'second')
WORDS <- c('hide', 'omit')

steps <- list()
value <- function (x) tryCatch(eval(x, baseenv()), error = function (e) NULL)   # (Of a constant.)
walk  <- function (x) {
  if (is.call(x) && identical(x[[1L]], quote(step))) {
    a   <- as.list(x)[-1L]
    nms <- if (is.null(names(a))) rep('', length(a)) else names(a)
    names(a) <- ifelse(nms == '' & cumsum(nms == '') == 1L, 'fn', nms)
    args <- c(setdiff(names(a), c(OWN, '')), unlist(lapply(a[intersect(NAMED, names(a))], function (l) if (is.call(l)) names(as.list(l))[-1L])),
              unlist(lapply(a[intersect(WORDS, names(a))], value)))
    set  <- if (is.call(a[['defaults']])) Filter(Negate(is.null), lapply(as.list(a[['defaults']])[-1L], value))
    steps[[length(steps) + 1L]] <<- list(fns = value(a[['fn']]), args = args, set = set)
  }
  if (is.call(x) || is.expression(x) || is.pairlist(x)) for (y in as.list(x)) if (!missing(y)) walk(y)
}
for (f in sort(list.files(file.path(atima, 'R'), '^pages.*[.]R$', full.names = TRUE))) walk(parse(f))

fns <- vapply(steps, function (s) paste(s$fns, collapse = ' '), '')
for (f in sort(unique(fns), method = 'radix')) {
  mine <- steps[fns == f]
  args <- sort(setdiff(unique(unlist(lapply(mine, `[[`, 'args'))), ''), method = 'radix')
  sets <- unique(Filter(length, lapply(mine, `[[`, 'set')))
  quoted <- function (x) if (is.character(x)) paste0("'", x, "'", collapse = ', ') else deparse(x)
  cat("  '", f, "' = list(args = '", paste(args, collapse = ' '), "'",
      if (length(sets)) paste0(', set = list(', paste(vapply(sets, function (s) paste0('list(', paste(names(s), '=', vapply(s, quoted, ''), collapse = ', '), ')'), ''), collapse = ', '), ')'), '),\n', sep = '')
}
