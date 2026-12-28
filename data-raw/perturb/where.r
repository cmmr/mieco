# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The one call of exp(), log() or the like whose last bit moves a result, and what the
# result becomes: the calls of the maths library are numbered, and the shortest run of
# them, from the first, that moves the result by more than <tol> is found by halves.
#
#   Rscript data-raw/perturb/where.r <dir of build.sh> <variant> <tol> stored <family> <case>
#   MIECO_REDRAW=1 Rscript ...                       (one of the redrawn calls of stored.r)
#   Rscript data-raw/perturb/where.r <dir of build.sh> <variant> <tol> study <study> <function>
#
# It names the function, its argument, and the C functions that it was called from, with
# their lines. From the root of the repository; needs addr2line. (`variant` as in
# perturb.r: hash1 to hash4, up, down, near.)

arg  <- commandArgs(TRUE)
tol  <- as.numeric(arg[[3L]])
mode <- arg[[2L]]
if (arg[[4L]] == 'stored') {
  source('data-raw/perturb/perturb.r')
  perturb_load(arg[[1L]])
  source('tests/full/helper.r')
  ref  <- readRDS(file.path('tests/full/expected', paste0('native_', arg[[5L]], '.rds')))
  i    <- as.integer(arg[[6L]])
  if (nzchar(Sys.getenv('MIECO_REDRAW'))) ref <- redraw_pool(ref, i, as.integer(Sys.getenv('MIECO_REDRAW')))
  fn   <- ref$fns[[ref$fn[[i]]]]
  args <- stats::setNames(lapply(ref$args[[i]], function (k) ref$pool[[k]]), ref$names[[ref$named[[i]]]])
} else {
  words <- c(arg[[1L]], tempfile(), arg[[5L]], arg[[6L]])
  env   <- new.env()
  env$commandArgs <- function (...) words
  sys.source('data-raw/perturb/study.r', env)
  fn    <- arg[[6L]]
  args  <- env$all[[fn]]
}
if ('cpus' %in% names(formals(get(fn)))) args$cpus <- 1L else options(mieco.cpus = 1L)
short <- lapply(args[setdiff(names(args), c('counts', 'data', 'tree', 'dm'))], function (a) if (object.size(a) > 2000) class(a)[[1L]] else a)
cat(fn, substr(paste(deparse(short), collapse = ' '), 1, 600), '\n')

run   <- function (lo, hi) {
  perturb_mode(VARIANTS[[mode]])
  perturb_c('perturb_range', as.double(lo), as.double(hi))
  out <- call_outcome(do.call(fn, args, quote = TRUE))
  n   <- perturb_c('perturb_count', 0)[[1L]]
  at  <- perturb_c('perturb_at', numeric(24), 24L, strrep(' ', 200))
  perturb_mode(0)
  list(out = out, n = n, at = at[[1L]], what = at[[3L]])
}
plain <- run(0, 0)
moved <- function (hi, lo = 0) { m <- outcome_move(plain$out, run(lo, hi)$out); if (is.null(m)) 0 else if (length(m$what)) Inf else m$move }
cat(plain$n, 'calls of the maths library; all moved:', moved(plain$n), '\n')
if (moved(plain$n) <= tol) quit(status = 1L)
lo <- 0; hi <- plain$n
while (hi - lo > 1) { mid <- floor((lo + hi) / 2); if (moved(mid) > tol) hi <- mid else lo <- mid }
one <- run(hi - 1, hi)
m   <- outcome_move(plain$out, one$out)
cat('Call', hi, 'completes it; alone it moves the result by', if (is.null(m)) 0 else m$move, ':', if (!is.null(m)) c(m$at, names(m$what), substr(m$what, 1, 200)), '\n ', one$what, '\n')
maps <- grep('mieco/libs/mieco[.]so', readLines('/proc/self/maps'), value = TRUE)
base <- as.numeric(paste0('0x', sub('-.*', '', maps[[1L]])))
so   <- sub('.* ', '', maps[[1L]])
at   <- one$at[one$at >= base & one$at < base + file.size(so)] - base - 1
if (length(at)) cat(system2('addr2line', c('-f', '-s', '-i', '-e', so, sprintf('0x%x', at)), stdout = TRUE)[seq_len(24L)], sep = c(' ', '\n'))
for (nm in m$at) if (nzchar(nm)) {
  # The part of the result that moved most, before and after.
  get_at <- function (x) { for (p in strsplit(nm, '(?=[$@])', perl = TRUE)[[1L]]) if (p %in% c('$', '@')) how <- p else x <- if (how == '@') attr(x, p) else if (is.null(names(x)) || !p %in% names(x)) x[[as.integer(p)]] else x[[p]]; x }
  a <- tryCatch(get_at(plain$out$value), error = function (e) NULL); b <- tryCatch(get_at(one$out$value), error = function (e) NULL)
  if (is.numeric(a) && length(a) == length(b)) { k <- utils::head(order(-abs(a - b)), 6L); print(data.frame(i = k, was = as.vector(a)[k], now = as.vector(b)[k]), digits = 12) }
}
