# (Validation tier. The build tier's tests/full/build/test-dist_clust.r has the rest.)

#test_that("clust", {

  # The `clust` argument of the functions that return a distance matrix:
  # it reorders the samples by a clustering, and records itself and the
  # order in attributes.

  cpus <- 1L
  x    <- iris[, 1:4]
  rownames(x) <- paste0('s', 1:150)
  d0   <- bray(x, cpus = cpus)
  m0   <- as.matrix(d0)

  # Every metric function, and the wrapper, takes `clust`, before `cpus`.
  for (f in c(list_metrics('beta', 'func'), list(beta_div = beta_div, vlr = vlr, rho_p = rho_p, phi_s = phi_s))) {
    a <- names(formals(f))
    expect_true('clust' %in% a)
    expect_identical(a[[length(a)]], 'cpus')
    expect_null(formals(f)$clust)
  }

  # Each linkage: the samples in hclust()'s leaf order, with their labels.
  for (cl in c('average', 'complete', 'single', 'ward.D', 'ward.D2', 'mcquitty', 'median', 'centroid')) {
    d <- bray(x, clust = cl, cpus = cpus)
    o <- attr(d, 'order')
    expect_identical(o, stats::hclust(stats::as.dist(m0), method = cl)$order, info = cl)
    expect_identical(attr(d, '.mieco')$clust, cl, info = cl)
    expect_identical(class(d), c('mieco', 'dist'), info = cl)
    expect_identical(labels(d), labels(d0)[o], info = cl)
    expect_equal(unname(as.matrix(d)), unname(m0[o, o]), info = cl)
    expect_identical(attr(d, 'Size'), 150L, info = cl)
  }
  # Tests match named samples to `data` by name, whatever their order.
  meta <- data.frame(Species = iris$Species, row.names = rownames(x))
  ex <- mieco::ex_counts



  # Each matrix's metric: its ID as `method`, and its display name as its
  # title (?mieco). Each is a mieco result of kind 'dist', made by the
  # metric's function, with a heatmap. ====

  for (f in list_metrics('beta', 'func')) {
    id <- names(which(vapply(list_metrics('beta', 'func'), identical, TRUE, f)))
    d  <- if (id %in% list_metrics('beta', 'id', phylo = TRUE))
      f(ex + 1, tree = mieco::ex_tree, cpus = cpus)
    else if (id == 'mahalanobis_distance')
      f(x, cpus = cpus)  # needs more samples than features
    else f(ex + 1, cpus = cpus)
    expect_identical(attr(d, 'method'), id, info = id)
    expect_identical(attr(d, '.mieco')$title, match_metric(id)$name, info = id)
    expect_identical(class(d), c('mieco', 'dist'), info = id)
    expect_true(is_mieco(d, 'dist'), info = id)
    expect_identical(attr(d, '.mieco')$fn, id, info = id)
    expect_identical(attr(d, '.mieco')$plots, 'heatmap', info = id)
    expect_identical(attr(d, '.mieco')$history[[1]]$fn, id, info = id)
    expect_identical(labels(d), if (id == 'mahalanobis_distance') rownames(x) else rownames(ex), info = id)
  }

  # `pairs`: the same kind of result, with NAs.
  d <- bray(x, pairs = 1:10, cpus = cpus)
  expect_identical(attr(d, '.mieco')$title, 'Bray-Curtis Dissimilarity')

  # Arithmetic: new values, so no title or `method`; `clust` and `order`
  # stay.
  d <- bray(x, clust = 'average', cpus = cpus)
  s <- sqrt(d)
  expect_null(attr(s, '.mieco')$title)
  # Clustering keeps them.
  d <- bray(x, clust = 'average', cpus = cpus)
  expect_identical(attr(d, '.mieco')$title, 'Bray-Curtis Dissimilarity')
  for (f in c('vlr', 'rho_p', 'phi_s')) {
    d <- get(f)(ex + 1, cpus = cpus)
    expect_identical(attr(d, 'method'), f)
    expect_true(is.character(attr(d, '.mieco')$title) && nzchar(attr(d, '.mieco')$title))
  }
  d <- attr(rpca(cnt <- round(x * 10), distances = TRUE, cpus = cpus), 'dm')
  expect_identical(attr(d, '.mieco')$title, 'Robust Aitchison Distance (RPCA)')


  # plot(): clusters by average linkage when `clust` isn't set; keeps the
  # order otherwise. ====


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

#})
