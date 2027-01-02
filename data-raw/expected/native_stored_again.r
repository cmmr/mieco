# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# Puts what the functions of a family give now into tests/full/expected/native_<family>.rds
# (native_stored.r), in those of its cases where they give something else, beyond 1e-9 of a
# number's size: for a change that is meant to be one, after looking at each of them (it
# prints the first, and says which). A new case goes in as `more` does in native_stored.r: with the argument
# `add`, a file of R that makes `cases`, a list of list(<function>, <argument> = ...).
# Run with the package installed, from the package root:
#
#   Rscript data-raw/expected/native_stored_again.r <family> ... [add=<file.r>]
#
# So far:
#   2026-12-26  alpha_lm, 19 cases: the correlation of random effects one of which has
#               no variance is NaN; a metric with nothing left within subjects, or
#               of one value, has no fit; and a time in seconds, whose fits were right to 1e-7. backward_select,
#               4 cases: the same, and a likelihood ratio that is 0 but for rounding.
#               (plans/maaslin3.md, "The random-effects fit")
#   2026-12-27  tables, 778 cases, and rpca, 3: no other result; the digest no longer tells the
#               order of an S4 object's slots. (The R code of ee46c41 gives the same new digests.)
#   2026-12-29  assoc 5, batch 43, beta 27, cross 24, da_models 548, da_tests 19, embed 65, forest 371,
#               lm 10, neutral 21, rpca 1, tables 37, types 2, varpart 2, wrappers 26 cases: results that hung
#               on a last bit (plans/perturbation.md, "Mended").
#   2026-12-30  partition, 17 cases: a sample with a missing count has no partition (NA wins, as in
#               beta_div()); sensitivity, 1: limma's warning of residual variances that are zero.
#               The two families were stored before those rules were merged.
#   2026-12-30  space, 25 cases, and ord, 7: the axes of tied eigenvalues, which rounding chose (and, of
#               ord, 2: axes of 1e-15 of the inertia); learn, 3: features that tie in sPLS-DA; rpca, 1: a table
#               of ones, whose axes tie at 0 (plans/perturbation.md, "Tied eigenvalues").
#   2026-12-30  embed, 98 cases (isomap 42, pacmap 38, largevis 8, umap 5, tsne 3, diffusion_map 2): which of
#               several neighbours at one distance, which rounding chose ("Tied neighbours", there).
#   2026-12-30  beta, 3 cases (jaccard 1810 and 1943, sorensen_nestedness 2053), and longitudinal, 1 (nmit 1460):
#               the leaf order of `clust` where distances tie, by the rule and not by hclust()'s last bit
#               (plans/core_hclust.md, "Ties"). Each of the four was seen to have ties.
#   2026-12-30  embed, 115 cases of tsne(), and wrappers, 5 of dist_ord(method = "tsne") and its other names: the
#               distances are rounded to single precision ("t-SNE's distances", there).
#   2026-12-31  reread, 1 case: alpha_table() of a result without rows is a table without rows (an error of
#               data.frame()'s before).
#   2026-12-31  match, 1 case: match_metric("Chao1", ...) finds chao1, whose own name it is.
#   2026-12-31  match, 2 cases, taxa 4, curves 2, drawn 2: a missing `metric` is an input error that says so.
#   2026-12-31  embed, 183 cases (umap 128, phate 55), and wrappers, 4 of dist_ord() by umap's names: umap()'s start
#               and phate()'s potential distances are taken in steps, so that their last bits don't choose the
#               layout (plans/perturbation.md, "UMAP's start and PHATE's saddles").
#   2026-12-31  embed, 103 cases of largevis(), and wrappers, 3 of dist_ord() by its names: its PCoA start is taken in
#               steps, as umap()'s ("LargeVis's start", there).
#   2027-01-02  taxa, 19 cases, and call, 1: of an object with two trees, neither called "phylogeny", the first is
#               used, with a warning; none was, and most had no result (plans/core_moxi.md, 9).

library(mieco)
attach(loadNamespace('mieco'), name = 'all_mieco')
rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))
source(file.path('tests', 'full', 'helper.r'))
arg <- commandArgs(TRUE)
add <- sub('^add=', '', grep('^add=', arg, value = TRUE))
own <- new.env(parent = globalenv())
if (length(add)) source(add, local = own)

# Where `x` is in `all`, added if it isn't.
place <- function (x, all) {
  for (i in seq_along(all)) if (identical(all[[i]], x)) return (list(at = i, all = all))
  all[length(all) + 1L] <- list(x)
  list(at = length(all), all = all)
}

for (family in setdiff(arg, grep('^add=', arg, value = TRUE))) {
  file <- file.path('tests', 'full', 'expected', paste0('native_', family, '.rds'))
  ref  <- readRDS(file)
  bad  <- as.integer(sub('.* ', '', native_stored_differ(family, tol = 1e-9, path = file)))
  for (case in if (length(add)) own$cases) {
    k <- place(case[[1L]], ref$fns);           ref$fns   <- unlist(k$all); ref$fn    <- c(ref$fn, k$at)
    k <- place(names(case)[-1L], ref$names);   ref$names <- k$all;         ref$named <- c(ref$named, k$at)
    at <- integer(0)
    for (a in case[-1L]) { k <- place(a, ref$pool); ref$pool <- k$all; at <- c(at, k$at) }
    ref$args  <- c(ref$args, list(at))
    ref$value <- cbind(ref$value, NA_real_)
    ref$heard <- c(ref$heard, NA_integer_)
    bad <- c(bad, length(ref$fn))
  }
  for (i in bad) {
    args <- stats::setNames(lapply(ref$args[[i]], function (k) ref$pool[[k]]), ref$names[[ref$named[[i]]]])
    now  <- native_digest(call_outcome(value_of(ref$fns[[ref$fn[[i]]]], args)))
    k    <- place(now$said, ref$said)
    ref$said       <- k$all
    ref$heard[[i]] <- k$at
    ref$value[, i] <- now$value
  }
  cat(family, ':', length(bad), 'of', length(ref$fn), 'cases:', utils::head(bad, 50L), '\n')
  saveRDS(ref, file, version = 2, compress = 'xz')
}
