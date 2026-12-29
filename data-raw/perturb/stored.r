# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The survey over the stored calls of the native functions, tests/full/expected/native_*.rds:
#
#   Rscript data-raw/perturb/stored.r <dir of build.sh> <out.rds> <family> [<k> <n>]
#
# (the k-th of n parts of the family's calls). From the root of the repository.
# MIECO_FNS=edger,limma in the environment: only the calls of these functions.
#
# With MIECO_REDRAW=<seed> in the environment, the same calls on other numbers: each table
# of counts is drawn again around the stored one (Poisson, about its values times
# log-normal noise; zeros stay), and distances and other values get noise.

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')
ref  <- readRDS(file.path('tests/full/expected', paste0('native_', arg[[3L]], '.rds')))
all  <- seq_along(ref$fn)
if (length(arg) > 3L) all <- all[all %% as.integer(arg[[5L]]) == as.integer(arg[[4L]]) - 1L]
only <- strsplit(Sys.getenv('MIECO_FNS'), ',')[[1L]]
if (length(only)) all <- all[ref$fns[ref$fn[all]] %in% only]
args <- function (i) stats::setNames(lapply(ref$args[[i]], function (k) ref$pool[[k]]), ref$names[[ref$named[[i]]]])
seed <- as.integer(Sys.getenv('MIECO_REDRAW', '0'))
if (seed) ref <- redraw_pool(ref, all, seed)
setwd('tests/full/build')
warm <- tryCatch(suppressWarnings(suppressMessages(shannon(matrix(1:4, 2)))), error = identity)
# Mode 0 must be the plain package: the outcomes stored.
off <- if (seed) NA else vapply(all, function (i) {
  now <- native_digest(call_outcome(do.call(ref$fns[[ref$fn[[i]]]], args(i), quote = TRUE)))
  was <- ref$value[, i]
  !identical(now$said, ref$said[[ref$heard[[i]]]]) || !identical(now$value[[1L]], was[[1L]]) && !(identical(now$value[[2L]], was[[2L]]) && isTRUE(abs(now$value[[3L]] - was[[3L]]) <= 1e-9 * max(1, was[[4L]])))
}, NA)
time <- system.time(res <- survey_calls(ref$fns[ref$fn[all]], function (i) do.call(ref$fns[[ref$fn[[all[[i]]]]]], args(all[[i]]), quote = TRUE), id = all))
res$family <- if (seed) paste0(arg[[3L]], ':redraw', seed) else arg[[3L]]
setwd('../../..')
saveRDS(res, arg[[2L]])
cat(res$family, if (length(arg) > 3L) arg[[4L]], ':', length(all), 'calls,', sum(off), 'not as stored,', length(unique(res$moved$call)), 'moved,', round(time[[3L]]), 's\n')
