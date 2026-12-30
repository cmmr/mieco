# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# Whether the order that `clust` gives depends on the last bits, on tables whose distances
# tie: every metric but UniFrac, every linkage, under every perturbation; and how many of
# the same distances R's hclust() orders otherwise.
#
#   Rscript data-raw/perturb/trees.r <dir of build.sh>
#
# From the root of the repository. 2026-12-30: see plans/core_hclust.md, "Ties".

source('data-raw/perturb/perturb.r')
perturb_load(commandArgs(TRUE)[[1L]])
set.seed(1)
METHODS <- c('single', 'complete', 'average', 'mcquitty', 'ward.D', 'ward.D2', 'centroid', 'median')
metrics <- grep('unifrac', list_metrics('beta', 'id'), value = TRUE, invert = TRUE)
base    <- rpois(24, 6) + 1
tables  <- list(
  few    = matrix(sample(0:2, 20 * 12, TRUE), 20),
  same   = matrix(rpois(8 * 24, 4), 8)[rep(1:8, 3L), ],
  turned = t(vapply(1:20, function (k) base[(k + 0:23) %% 24 + 1], base)),
  apart  = diag(1:15),
  iris   = as.matrix(iris[1:50, 1:4]) * 10 )
n <- c(calls = 0L, core = 0L, hclust = 0L)
quiet <- function (e) suppressMessages(suppressWarnings(tryCatch(e, error = function (e) NULL)))
for (t in names(tables)) for (m in metrics) {
  x <- tables[[t]]
  x <- x[rowSums(x) > 0, ]
  dimnames(x) <- list(paste0('s', seq_len(nrow(x))), paste0('f', seq_len(ncol(x))))
  d <- lapply(stats::setNames(nm = setdiff(names(VARIANTS), c('contract', 'x87'))), function (v) perturbed(v, quiet(beta_div(x, m))))
  if (is.null(d$again) || !all(is.finite(d$again)) || max(abs(d$again)) == 0) next
  for (method in METHODS) {
    core <- lapply(names(d), function (v) perturbed(v, hclust_core(d[[v]], method)$merge))
    r    <- lapply(names(d), function (v) quiet(unname(stats::hclust(structure(as.double(d[[v]]), Size = nrow(x), class = 'dist'), method)$merge)))
    n    <- n + c(length(d), sum(!vapply(core, identical, NA, core[[1L]])), sum(!vapply(r, identical, NA, r[[1L]])))
    if (!all(vapply(core, identical, NA, core[[1L]]))) cat('moved:', t, m, method, '\n')
  }
}
print(n)
