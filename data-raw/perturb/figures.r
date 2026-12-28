# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The survey over the stored figures (tests/full/expected/plot_marks.rds): what the core
# lays out for each call, under every perturbation. Numbers are in points: a `move` here is
# in points too, not relative.
#
#   Rscript data-raw/perturb/figures.r <dir of build.sh> <out.rds> [<k> <n>]
#
# From the root of the repository.

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
options(mieco.plot_note = FALSE)
source('tests/full/helper.r')
setwd('tests/full/build')
source('../plot_marks.r')
f   <- readRDS('../expected/plot_marks.rds')
all <- seq_along(f$cases)
if (length(arg) > 2L) all <- all[all %% as.integer(arg[[4L]]) == as.integer(arg[[3L]]) - 1L]
env <- list2env(f$x, parent = globalenv())
# (The figure itself, as numbers and text by mark, in place of its digest.)
figure_digest <- function (fig) fig
flat <- function (figs) {
  num <- list(); txt <- list()
  walk <- function (x, path) {
    if (is.list(x)) for (k in seq_along(x)) walk(x[[k]], paste0(path, '$', if (is.null(names(x)) || !nzchar(names(x)[[k]])) k else names(x)[[k]]))
    else if (is.double(x)) num[[path]] <<- as.vector(x)
    else txt[[path]] <<- as.vector(x)
  }
  walk(figs, '')
  list(num = num, txt = txt)
}
rows <- list()
for (i in all) {
  case  <- f$cases[[i]]
  plain <- flat(perturbed('plain', case_figures(case, env)))
  for (v in names(VARIANTS)) {
    now <- flat(perturbed(v, case_figures(case, env)))
    if (identical(plain, now)) next
    move <- 0; at <- ''; what <- character(0)
    if (!identical(names(plain$num), names(now$num)) || !identical(lengths(plain$num), lengths(now$num)) || !identical(names(plain$txt), names(now$txt))) what <- 'shape'
    else {
      if (length(k <- which(!mapply(identical, plain$txt, now$txt)))) { what <- 'choice'; at <- names(plain$txt)[[k[[1L]]]] }
      for (k in which(!mapply(identical, plain$num, now$num))) {
        a <- plain$num[[k]]; b <- now$num[[k]]
        if (!identical(is.finite(a), is.finite(b))) { what <- union(what, 'gone'); next }
        d <- max(abs(a - b)[is.finite(a)], 0)
        if (d > move) { move <- d; if (!length(what)) at <- names(plain$num)[[k]] }
      }
    }
    if (move > 1e-9 || length(what))
      rows[[length(rows) + 1L]] <- data.frame(fn = as.character(case$call[[1L]])[[1L]], call = i, name = case$name, variant = v, move = move, at = at, what = paste(what, collapse = ' '), stringsAsFactors = FALSE)
  }
}
stopifnot(length(unlist(plain$num)) > 100L)
fns <- vapply(f$cases[all], function (case) as.character(case$call[[1L]])[[1L]], '')
setwd('../../..')
saveRDS(list(calls = table(fns), moved = do.call(rbind, rows)), arg[[2L]])
cat('figures', if (length(arg) > 2L) arg[[3L]], ':', length(all), 'calls,', length(unique(vapply(rows, `[[`, 1L, 'call'))), 'moved\n')
