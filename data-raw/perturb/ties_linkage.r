# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# How far rounding parts distances that ought to be the same, and the heights of the trees of
# them: what HC_TIED (src/core/hclust.c) must be above. Each table's features are put in
# another order, which changes nothing but the order of the sums.
#
#   Rscript data-raw/perturb/ties_linkage.r
#
# with mieco installed. 2026-12-30: 3.4e-14 of the largest distance (aitchison of 30,000
# features), 1.0e-13 for heights (ward.D of 400 samples, ten of each), and no tree
# with another order of merges.

library(mieco)
set.seed(1)
tree    <- asNamespace('mieco')$hclust_core
metrics <- grep('unifrac', list_metrics('beta', 'id'), value = TRUE, invert = TRUE)
tables  <- list(
  iris   = as.matrix(iris[1:60, 1:4]) * 10,
  few    = matrix(rpois(30 * 300, 1), 30),
  binary = matrix(rbinom(500 * 12, 2, 0.4), 500),
  none   = diag(12),
  wide   = matrix(rnbinom(20 * 30000, size = 0.2, mu = 5), 20),
  same   = matrix(rpois(40 * 200, 3), 40)[rep(1:40, 10L), ],
  turned = t(vapply(1:200, function (k) replace(rep(1, 200), (k + 0:20) %% 200 + 1, 5), numeric(200))) )

far <- c(distance = 0, height = 0)
of  <- c(distance = '', height = '')
trees <- 0L
for (t in names(tables)) for (m in metrics) {
  x <- tables[[t]]
  x <- x[rowSums(x) > 0, ]
  dimnames(x) <- list(paste0('s', seq_len(nrow(x))), paste0('f', seq_len(ncol(x))))
  dist <- function (x) tryCatch(suppressMessages(suppressWarnings(beta_div(x, m))), error = function (e) NA)
  for (k in 1:3) {
    a <- dist(x)
    b <- dist(x[, sample(ncol(x))])
    if (!all(is.finite(a)) || max(abs(a)) == 0) break
    see <- function (what, e, name) if (e > far[[what]]) { far[[what]] <<- e; of[[what]] <<- name }
    see('distance', max(abs(a - b)) / max(abs(a)), paste(t, m))
    for (method in c('single', 'complete', 'average', 'mcquitty', 'ward.D', 'ward.D2', 'centroid', 'median')) {
      u <- tree(a, method)
      v <- tree(b, method)
      if (identical(u$merge, v$merge)) see('height', max(abs(u$height - v$height)) / max(abs(a)), paste(t, m, method))
      else { trees <- trees + 1L; cat('another tree:', t, m, method, '\n') }
    }
  }
}
print(data.frame(far = far, of = of))
cat(trees, 'trees with other merges\n')
