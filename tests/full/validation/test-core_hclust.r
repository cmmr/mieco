# The core's hierarchical clustering against stats::hclust() where no distances tie,
# and the rule for ties done by hand (hc_rule()) where some do, over many
# random distances: identical() merges, heights and orders
# (tests/full/build/test-core_hclust.r has the edge cases; hc_all() is in
# core_hclust.r).

source('../core_hclust.r')
set.seed(20261225)

# Distances of n points, or of their pairs. `plain`: no ties.
draws <- list(
  plain     = function (n) stats::runif(n * (n - 1) / 2),
  points    = function (n) stats::dist(matrix(stats::rnorm(3 * n), n)),
  two       = function (n) sample(1:2, n * (n - 1) / 2, TRUE),
  few       = function (n) sample(0:4, n * (n - 1) / 2, TRUE),
  some      = function (n) sample(0:50, n * (n - 1) / 2, TRUE),
  tenths    = function (n) sample(1:9, n * (n - 1) / 2, TRUE) / 10,
  sevenths  = function (n) sample(1:20, n * (n - 1) / 2, TRUE) / 7,
  same      = function (n) rep(stats::runif(1), n * (n - 1) / 2),
  negative  = function (n) round(stats::rnorm(n * (n - 1) / 2), 1),
  grid      = function (n) stats::dist(cbind(sample(1:4, n, TRUE), sample(1:4, n, TRUE))),
  manhattan = function (n) stats::dist(cbind(sample(1:9, n, TRUE), sample(1:9, n, TRUE)), 'manhattan'),
  twice     = function (n) { x <- matrix(stats::rnorm(2 * n), n); stats::dist(x[sample(ceiling(n / 2), n, TRUE), ]) },
  nearly    = function (n) 1 + sample(0:3, n * (n - 1) / 2, TRUE) * .Machine$double.eps,
  binary    = function (n) as.vector(jaccard(matrix(sample(0:1, 6 * n, TRUE), n) + cbind(1, matrix(0, n, 5)), cpus = 1L)),
  counts    = function (n) as.vector(bray(matrix(stats::rpois(8 * n, 2), n) + cbind(1, matrix(0, n, 7)), cpus = 1L)) )

sizes <- c(2:12, 15, 20, 33, 64, 100)
for (nm in names(draws)) {
  bad <- character(0)
  for (n in rep(sizes, 12L)) {
    d       <- hc_dist(draws[[nm]](n))
    members <- switch(sample.int(3L, 1L), NULL, as.double(sample.int(9L, n, TRUE)), stats::runif(n, 0.1, 5))
    bad     <- c(bad, hc_all(d, members, plain = nm %in% c('plain', 'points')))
  }
  # (The first is printed: nothing should differ at all on x86-64.)
  bad <- c(bad, unlist(lapply(rep(sizes, 4L), function (n) hc_moved(hc_dist(draws[[nm]](n))))))
  expect_identical(utils::head(bad, 3L), character(0), info = nm)
}

# Large ones.
for (n in c(700L, 1500L)) {
  expect_identical(hc_all(hc_dist(stats::dist(matrix(stats::rnorm(4 * n), n))), plain = TRUE), character(0))
  expect_identical(hc_moved(hc_dist(sample(1:30, n * (n - 1) / 2, TRUE))), character(0))
}

# Cutting, cophenetic distances and leaves by weight: weights that tie, and not.
for (nm in names(draws)) {
  bad <- character(0)
  for (n in rep(sizes[sizes <= 33], 4L)) {
    w   <- if (sample.int(2L, 1L) == 1L) as.double(sample(0:4, n, TRUE)) else stats::rnorm(n)
    bad <- c(bad, hc_all_uses(hc_dist(draws[[nm]](n)), w))
  }
  expect_identical(utils::head(bad, 3L), character(0), info = nm)
}
expect_identical(hc_all_uses(hc_dist(stats::dist(matrix(stats::rnorm(600), 200))), stats::rnorm(200)), character(0))

# `clust` puts the samples in the tree's order, whatever the metric.
for (id in setdiff(METRICS$id[METRICS$div == 'beta' & !METRICS$phylo], 'mahalanobis_distance')) {
  x <- matrix(stats::rpois(25 * 8, 3), 25) + 1
  f <- get(id)
  d <- f(x, cpus = 1L)
  if (any(!is.finite(d))) next
  for (m in HC_METHODS)
    expect_identical(attr(f(x, clust = m, cpus = 1L), 'order'), hc_rule(hc_dist(d), m)$order, info = paste(id, m))
}
