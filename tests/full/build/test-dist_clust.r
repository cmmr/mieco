# (Build tier. The validation tier's tests/full/validation/test-dist_clust.r has the rest.)
source('../figure_parts.r', local = TRUE)


#test_that("clust", {

  # The `clust` argument of the functions that return a distance matrix:
  # it reorders the samples by a clustering, and records itself and the
  # order in attributes.

  cpus <- 1L
  x    <- iris[, 1:4]
  rownames(x) <- paste0('s', 1:150)
  d0   <- bray(x, cpus = cpus)
  m0   <- as.matrix(d0)

  # NULL, the default, changes nothing.
  expect_null(attr(d0, '.mieco')$clust)
  expect_null(attr(d0, 'order'))
  expect_identical(bray(x, clust = NULL, cpus = cpus), d0)

  # FALSE and 'none' keep the order, and record 'none'.
  for (cl in list(FALSE, 'none')) {
    d <- bray(x, clust = cl, cpus = cpus)
    expect_identical(attr(d, '.mieco')$clust, 'none')
    expect_null(attr(d, 'order'))
    expect_identical(as.vector(d), as.vector(d0))
    expect_identical(labels(d), labels(d0))
  }

  # 'pcoa': along the first axis of pcoa().
  d <- bray(x, clust = 'pcoa', cpus = cpus)
  expect_identical(attr(d, 'order'), order(pcoa(d0, n_axes = 1, cpus = cpus)[, 1]))
  expect_equal(unname(as.matrix(d)), unname(m0[attr(d, 'order'), attr(d, 'order')]))

  # Not by rounding errors: samples at one place on the axis keep their input
  # order, and where no axis is the first (distances all the same, or groups
  # equally far apart), it is the one nearest to the input order.
  noisy <- function (m, k) stats::as.dist(m * (1 + k * .Machine$double.eps * outer(1:12, 1:12, function (i, j) (i * j) %% 5 - 2)))
  g     <- rep(1:3, 4)
  same  <- matrix(1, 12, 12)
  pair  <- replace(same, cbind(c(4, 8), c(8, 4)), 0.5)
  for (k in 0:3) {
    expect_identical(dist_clust_order(noisy(same, k), 'pcoa'), 1:12)
    expect_identical(dist_clust_order(noisy(ifelse(outer(g, g, '=='), 0.2, 1), k), 'pcoa'), order(g))
    expect_identical(dist_clust_order(noisy(pair, k), 'pcoa'), c(1:3, 5:7, 9:12, 4L, 8L))
  }

  # The same for any number of threads.
  expect_identical(bray(x, clust = 'pcoa', cpus = 1L), bray(x, clust = 'pcoa', cpus = 2L))

  # The order can be undone, and lines metadata up.
  d  <- bray(x, clust = 'average', cpus = cpus)
  o  <- attr(d, 'order')
  dr <- dist_reorder(d, order(o))
  expect_identical(as.vector(dr), as.vector(d0))
  expect_identical(labels(dr), labels(d0))
  expect_identical(rownames(x[o, ]), labels(d))
  # Tests match named samples to `data` by name, whatever their order.
  meta <- data.frame(Species = iris$Species, row.names = rownames(x))
  expect_equal(
    permanova(d, 'Species', meta, permutations = 0, cpus = cpus)$statistic,
    permanova(d0, 'Species', meta, permutations = 0, cpus = cpus)$statistic )

  # Analyses put a clustered matrix's samples back in their input order, so
  # that metadata lines up by position too, and results match.
  cases <- list(
    list(dd = bray(iris[, 1:4], clust = 'average', cpus = cpus), ref = bray(iris[, 1:4], cpus = cpus)),
    list(dd = d, ref = d0) )
  for (cs in cases) {
    dd  <- cs$dd
    ref <- cs$ref
    expect_equal(unclass(no_mieco(pcoa(dd, cpus = cpus)))[, ], unclass(no_mieco(pcoa(ref, cpus = cpus)))[, ])
    expect_identical(rownames(pcoa(dd, cpus = cpus)), labels(ref))
    expect_identical(
      permanova(dd, iris$Species, permutations = 0, cpus = cpus)$statistic,
      permanova(ref, iris$Species, permutations = 0, cpus = cpus)$statistic )
  }
  expect_identical(attr(pcoa(d, cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity')

  # The heatmap finds the groups of a clustered matrix's samples by their
  # input positions.
  dc <- bray(iris[, 1:4], clust = 'average', cpus = cpus)
  # (The cells are those of the samples in that order, within their groups.)
  cells <- function (d, ...) matrix(figure_marks(figure_of(d, 'heatmap', ...), 'cells', 'image')[[1]]$cells, 150)[, 150:1]
  own   <- function (d, by) { m <- as.matrix(d)[by, by]; diag(m) <- NA; matrix(findInterval(m, seq(0, max(d), length.out = 65), rightmost.closed = TRUE, left.open = TRUE), 150) }
  o     <- attr(dc, 'order')
  expect_identical(max(abs(cells(dc, groups = 'Species', data = iris) - own(dc, order(as.integer(iris$Species[o])))), na.rm = TRUE), 0L)
  o     <- attr(d, 'order')
  expect_identical(max(abs(cells(d, groups = iris$Species) - own(d, order(as.integer(iris$Species[o])))), na.rm = TRUE), 0L)

  # Samples without names are labelled with their input positions.
  d <- bray(iris[, 1:4], clust = 'average', cpus = cpus)
  expect_identical(labels(d), as.character(attr(d, 'order')))
  expect_null(labels(bray(iris[, 1:4], cpus = cpus)))

  # The wrapper and the other functions pass it on.
  d <- beta_div(x, 'jaccard', clust = 'complete', cpus = cpus)
  expect_identical(attr(d, '.mieco')$clust, 'complete')
  expect_identical(attr(d, 'order'), stats::hclust(stats::as.dist(as.matrix(jaccard(x, cpus = cpus))), 'complete')$order)
  ex <- mieco::ex_counts
  for (f in list(unweighted_unifrac, weighted_unifrac, normalized_unifrac, generalized_unifrac, variance_adjusted_unifrac)) {
    d <- f(ex, tree = mieco::ex_tree, clust = 'average', cpus = cpus)
    expect_identical(attr(d, '.mieco')$clust, 'average')
    expect_identical(sort(attr(d, 'order')), 1:4)
  }
  for (f in list(hellinger, jensen, matusita, psym_chisq, squared_euclidean, topsoe)) {
    d <- f(x, clust = 'single', cpus = cpus)
    expect_identical(attr(d, '.mieco')$clust, 'single')
    expect_identical(class(d), c('mieco', 'dist'))
  }

  # Proportionality: over the features; rho_p as the dissimilarity 1 - rho.
  for (f in list(vlr, phi_s)) {
    d0f <- f(ex + 1, cpus = cpus)
    d   <- f(ex + 1, clust = 'average', cpus = cpus)
    expect_identical(attr(d, 'order'), stats::hclust(stats::as.dist(as.matrix(d0f)), 'average')$order)
    expect_identical(labels(d), labels(d0f)[attr(d, 'order')])
    expect_identical(attr(d, 'method'), attr(d0f, 'method'))
  }
  r0 <- rho_p(ex + 1, cpus = cpus)
  r  <- rho_p(ex + 1, clust = 'average', cpus = cpus)
  expect_identical(attr(r, 'order'), stats::hclust(stats::as.dist(1 - as.matrix(r0)), 'average')$order)
  expect_equal(unname(as.matrix(r)), unname(as.matrix(r0)[attr(r, 'order'), attr(r, 'order')]))

  # Two samples: nothing to cluster.
  d <- bray(x[1:2, ], clust = 'average', cpus = cpus)
  expect_identical(attr(d, 'order'), 1:2)

  # Errors.
  expect_error(bray(x, clust = 'ward'), '`clust` must be NULL, FALSE, or one of')
  expect_error(bray(x, clust = TRUE), '`clust` must be NULL, FALSE, or one of')
  expect_error(bray(x, clust = c('average', 'single')), '`clust` must be NULL, FALSE, or one of')
  expect_error(vlr(ex + 1, clust = 1), '`clust` must be NULL, FALSE, or one of')
  expect_error(bray(x, pairs = 1:10, clust = 'average'), 'cannot be used with `pairs`')
  expect_silent(bray(x, pairs = 1:10, clust = FALSE))


  # Each matrix's metric: its ID as `method`, and its display name as its
  # title (?mieco). Each is a mieco result of kind 'dist', made by the
  # metric's function, with a heatmap. ====

  d <- bray(x, norm = 'percent', cpus = cpus)
  expect_identical(names(attributes(d)), c('class', 'Size', 'Diag', 'Upper', 'Labels', 'method', '.mieco'))
  expect_identical(names(attr(d, '.mieco')), c('fn', 'kind', 'title', 'plots', 'norm', 'history'))

  # A metric function's own `norm`, when not 'none', is recorded; a metric
  # that transforms the counts by definition (aitchison()) records nothing.
  expect_identical(attr(d, '.mieco')$norm, 'percent')
  expect_identical(attr(d, '.mieco')$history[[1]]$args, list(norm = 'percent'))
  expect_identical(attr(bray(x, norm = 'Hell', cpus = cpus), '.mieco')$norm, 'hellinger')
  expect_identical(attr(beta_div(x, 'bray', norm = 'percent', cpus = cpus), '.mieco')$norm, 'percent')
  expect_identical(attr(kulczynski(x, norm = 'binary', cpus = cpus), '.mieco')$norm, 'binary')
  expect_null(attr(d0, '.mieco')$norm)
  expect_null(attr(bray(x, norm = 'none', cpus = cpus), '.mieco')$norm)
  expect_null(attr(aitchison(x, pseudocount = 1, cpus = cpus), '.mieco')$norm)
  expect_null(attr(hellinger(x, cpus = cpus), '.mieco')$norm)

  # A metric that transforms the counts itself gives dist_result() its id.
  f <- function (clust = NULL, cpus = 1L)
    dist_result(stats::dist(x[1:5, ]), 'euclidean', norm = 'philr')
  expect_identical(attr(f(), '.mieco')$norm, 'philr')
  expect_identical(labels(f()), rownames(x)[1:5])

  # beta_div() runs the metric's own function, which makes the result.
  d <- beta_div(x, 'bray', clust = 'average', cpus = cpus)
  expect_identical(attr(d, '.mieco')$fn, 'bray')
  expect_identical(attr(d, '.mieco')$history[[1]]$args$clust, 'average')
  expect_identical(names(attr(d, '.mieco')), c('fn', 'kind', 'title', 'plots', 'history', 'clust'))

  # `pairs`: the same kind of result, with NAs.
  d <- bray(x, pairs = 1:10, cpus = cpus)
  expect_true(is_mieco(d, 'dist'))
  expect_identical(attr(d, '.mieco')$title, 'Bray-Curtis Dissimilarity')
  expect_identical(labels(d), rownames(x))

  # Arithmetic: new values, so no title or `method`; `clust` and `order`
  # stay.
  d <- bray(x, clust = 'average', cpus = cpus)
  s <- sqrt(d)
  expect_true(is_mieco(s, 'dist'))
  expect_null(attr(s, '.mieco')$title)
  expect_null(attr(s, 'method'))
  expect_identical(attr(s, '.mieco')$clust, 'average')
  expect_identical(attr(s, 'order'), attr(d, 'order'))
  expect_identical(labels(s), labels(d))

  # An ordination of it carries the history on.
  h <- attr(pcoa(bray(x, norm = 'percent', cpus = cpus), n_axes = 2, cpus = cpus), '.mieco')
  expect_identical(vapply(h$history, function (s) s$fn, ''), c('bray', 'pcoa'))
  expect_identical(h$norm, 'percent')
  expect_identical(h$history[[2]]$args, list(n_axes = 2))
  expect_identical(attr(beta_div(x, 'Bray-Curtis', cpus = cpus), 'method'), 'bray')
  # Clustering keeps them.
  d <- bray(x, clust = 'average', cpus = cpus)
  expect_identical(attr(d, '.mieco')$title, 'Bray-Curtis Dissimilarity')
  for (f in c('vlr', 'rho_p', 'phi_s')) {
    d <- get(f)(ex + 1, cpus = cpus)
    expect_identical(attr(d, 'method'), f)
    expect_true(is.character(attr(d, '.mieco')$title) && nzchar(attr(d, '.mieco')$title))
  }
  d <- attr(rpca(cnt <- round(x * 10), distances = TRUE, cpus = cpus), 'dm')
  expect_identical(attr(d, 'method'), 'rpca')
  expect_identical(attr(d, '.mieco')$title, 'Robust Aitchison Distance (RPCA)')
  expect_identical(class(d), c('mieco', 'dist'))
  expect_identical(attr(d, '.mieco')$kind, 'dist')
  expect_identical(attr(d, '.mieco')$fn, 'rpca')
  expect_identical(names(attributes(d))[length(attributes(d))], '.mieco')
  expect_identical(labels(d), rownames(cnt))



  # plot(): clusters by average linkage when `clust` isn't set; keeps the
  # order otherwise. ====

  expect_identical(dist_clust_order(d0, 'average'), stats::hclust(stats::as.dist(m0), 'average')$order)
  expect_identical(dist_plot_order_name(NULL), NULL)
  expect_identical(dist_plot_order_name('none'), NULL)
  expect_identical(dist_plot_order_name('average'), 'clustered (average linkage)')
  expect_identical(dist_plot_order_name('pcoa'), 'ordered by PCoA axis 1')

  grDevices::pdf(NULL)
  for (d in list(d0, bray(x, clust = FALSE), bray(x, clust = 'ward.D2'), bray(x, pairs = 1:10))) {
    v <- withVisible(plot(d, 'Species', meta))
    expect_false(v$visible)
    expect_identical(v$value, d)
  }
  expect_identical(plot_heatmap(d0, 'Species', meta), d0)
  expect_identical(plot(d0, type = 'heatmap'), d0)
  expect_identical(formals(plot_mieco_dist)$type, quote(c('heatmap', 'curve')))
  expect_error(plot_scatter(d0), 'cannot draw')
  expect_error(plot_curve(d0), 'cannot draw')
  expect_error(plot(d0, type = 'curve'), 'cannot draw')
  # A plain dist is drawn as one.
  expect_silent(plot_heatmap(stats::dist(x[1:10, ])))
  grDevices::dev.off()

#})
