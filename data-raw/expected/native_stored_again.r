# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# Puts what a function gives now into tests/full/expected/native_<function>.rds
# (native_stored.r), in those of its cases where it gives something else, beyond
# 1e-9 of a number's size: for a change that is meant to be one, after looking
# at each of them (it prints them). Run with the package installed, from the package
# root, and the libraries that native_stored.r needs:
#
#   Rscript data-raw/expected/native_stored_again.r <function> ...
#
# So far:
#   2026-12-26  alpha_lm, 19 cases: the correlation of random effects one of which has
#               no variance is NaN; a metric with nothing left within subjects, or
#               of one value, has no fit; and a time in seconds, whose fits were right to 1e-7. backward_select,
#               4 cases: the same, and a likelihood ratio that is 0 but for rounding.
#               (plans/maaslin3.md, "The random-effects fit")

library(mieco)
attach(loadNamespace('mieco'), name = 'all_mieco')
rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))
source(file.path('tests', 'full', 'helper.r'))
root <- normalizePath('.')

for (fn in commandArgs(TRUE)) {
  setwd(file.path(root, 'tests', 'full', 'build'))   # (Where native_stored_differ() finds the file.)
  i    <- native_stored_differ(fn, 1e-9)
  file <- file.path(root, 'tests', 'full', 'expected', paste0('native_', fn, '.rds'))
  ref  <- readRDS(file)
  for (k in i) {
    case <- ref$cases[[k]]
    args <- lapply(case$args, function (j) ref$pool[[j]])
    ref$cases[[k]] <- c(call_outcome(do.call(fn, args, quote = TRUE)), case['args'])[names(case)]
  }
  cat(fn, ':', length(i), 'of', length(ref$cases), 'cases:', i, '\n')
  saveRDS(ref, file, version = 2, compress = 'xz')
}
