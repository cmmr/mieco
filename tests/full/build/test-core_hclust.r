# The core's hierarchical clustering (src/core/hclust.c), which `clust` uses in
# every binding, against stats::hclust(): the same merges, heights and order,
# to the last bit, where no distances tie; and where some do, against the rule for
# ties done by hand. And cutting a tree, its cophenetic distances and its leaves
# by weight, against stats::cutree(), cophenetic() and reorder().
# tests/full/validation/test-core_hclust.r has many more; hc_core(), hc_r(),
# hc_all() and hc_all_uses() are in core_hclust.r.

source('../core_hclust.r')

expect_identical(HC_METHODS, c('average', 'complete', 'single', 'ward.D', 'ward.D2', 'mcquitty', 'median', 'centroid'))

# The smallest: 2 points, and 3 in every order of their distances.
expect_identical(hc_all(hc_dist(0.7)), character(0))
expect_identical(hc_core(hc_dist(0.7), 'average'), list(merge = matrix(c(-1L, -2L), 1), height = 0.7, order = 1:2))
three <- expand.grid(a = 1:3, b = 1:3, c = 1:3)
expect_identical(unlist(lapply(seq_len(27L), function (i) hc_all(hc_dist(unlist(three[i, ]))))), character(0))

# Every set of distances of 1 and 2 among 4 points; 0 and 1 is the same but
# for heights of 0.
four <- expand.grid(rep(list(0:1), 6L))
expect_identical(unlist(lapply(seq_len(64L), function (i) {
  x <- unlist(four[i, ])
  c(hc_all(hc_dist(x + 1)), hc_all(hc_dist(x)))
})), character(0))

# Fixed numbers with and without ties; the same points twice; all the same.
k     <- 1:190
cases <- list(
  plain  = sin(k)^2 + k / 1000,
  few    = (k * 7919) %% 3,
  some   = (k * 7919) %% 17,
  tenths = ((k * 7919) %% 9) / 10,
  same   = rep(0.7, 190),
  zero   = rep(0, 190),
  minus  = round(cos(k), 1),
  tiny   = ((k * 7919) %% 5) * 1e-300,
  large  = (sin(k)^2 + 0.1) * 1e140,
  twice  = stats::dist(scale(as.matrix(iris[c(1:10, 1:10), 1:4]))),
  equal  = stats::dist(expand.grid(1:5, 1:4)) )
for (nm in names(cases)) {
  d <- hc_dist(cases[[nm]])
  p <- nm %in% c('plain', 'large')
  expect_identical(hc_all(d, plain = p), character(0), info = nm)
  expect_identical(hc_all(d, members = as.double(1 + (1:20 * 7) %% 5), plain = p), character(0), info = nm)
  expect_identical(hc_all(d, members = 0.3 + (1:20 * 7) %% 5 / 7, plain = p), character(0), info = nm)
}

# Ties hold when the distances are moved by their last bits, and heights that tie are
# the same number, so that a cut at one of them keeps all of its merges.
set.seed(3)
for (nm in names(cases)) for (i in 1:5) expect_identical(hc_moved(hc_dist(cases[[nm]])), character(0), info = nm)
nearly <- hc_dist(1 + ((k * 7919) %% 4) * .Machine$double.eps)
for (m in HC_METHODS) expect_identical(hc_core(nearly, m)[-2L], hc_core(hc_dist(rep(1, 190)), m)[-2L], info = m)
expect_identical(unique(hc_core(nearly, 'average')$height), 1 + .Machine$double.eps * ((1:1 * 7919) %% 4))
# The lowest first point goes first, whatever the pairs' own order: 1-4, 2-3 and 2-5 tie.
tie <- matrix(9, 5, 5); tie[cbind(c(4, 3, 5), c(1, 2, 2))] <- 1
expect_identical(hc_core(hc_dist(tie[lower.tri(tie)]), 'single')$merge, matrix(c(-1L, -2L, -5L, 1L, -4L, -3L, 2L, 3L), 4))

# Cut at every number of groups and at, between and beyond the heights; and
# turned by weights, equal ones among them.
w <- c(2, 1, 0, 3, 1, 1, 3, 2.5, 0, 0, 5, 1, -1, 2, 2, 7, 1, 0.5, 3, 1)
expect_identical(unlist(lapply(cases[c('plain', 'few', 'same', 'minus', 'twice')], function (x) hc_all_uses(hc_dist(x), w)), use.names = FALSE), character(0))
expect_identical(hc_all_uses(hc_dist(cases$some), sin(1:20)), character(0))
expect_identical(hc_all_uses(hc_dist(0.7), c(2, 1)), character(0))
expect_identical(hc_all_uses(hc_dist(1:3), c(1, NA, 0)), character(0))   # A missing weight is the highest.
# At an infinite height, one group. (Of cutree(h = Inf), each point is its own.)
expect_identical(.Call(C_core_hclust_cut, matrix(c(-1L, -3L, -2L, 1L), 2L), c(1, 2), 0L, Inf), c(1L, 1L, 1L))
line <- list(merge = matrix(c(-1L, -3L, -2L, 1L), 2L), falls = c(2, 1))
expect_identical(.Call(C_core_hclust_cut, line$merge, line$falls, 2L, 0), c(1L, 1L, 2L))
expect_error(.Call(C_core_hclust_cut, line$merge, line$falls, 0L, 1), 'a merge lower than the one before it')
expect_error(.Call(C_core_hclust_cut, line$merge, line$falls, 4L, 0), 'is cut into 1 to as many groups')
expect_error(.Call(C_core_hclust_cut, line$merge, line$falls, 0L, NA_real_), 'or at a height')

# The order is one that a plot of the tree can have.
expect_silent(stats::order.dendrogram(stats::as.dendrogram(structure(
  c(hc_core(d, 'average'), list(labels = NULL, method = 'average', call = quote(f()))), class = 'hclust' ))))

# What has no tree is an error. (Of distances from 1e300 on, hclust() makes a
# tree with points that aren't there.)
expect_error(hc_core(hc_dist(c(1, NA, 2)), 'average'), 'missing or infinite')
expect_error(hc_core(hc_dist(c(1, Inf, 2)), 'single'), 'missing or infinite')
expect_error(hc_core(hc_dist(c(1e200, 1e200, 1e200)), 'ward.D2'), 'too large to cluster')
expect_error(hc_core(hc_dist(1:3), 'ward'), 'invalid clustering method ward')
expect_identical(hc_core(hc_dist(c(2e300, 1e300, 3e300)), 'complete')$order, c(2L, 1L, 3L))

# dist_clust_order(), in R, takes it: also distances that are whole numbers.
expect_identical(dist_clust_order(structure(as.integer(cases$some), Size = 20L, class = 'dist'), 'ward.D2'), hc_core(hc_dist(cases$some), 'ward.D2')$order)
expect_error(bray(counts, clust = c(a = 'none')), 'invalid clustering method none')
