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

  # Each linkage: the samples in the tree's leaf order, with their labels. (These
  # distances tie, for which mieco has a rule: ?mieco_clustering.)
  source('../core_hclust.r', local = TRUE)
  for (cl in c('average', 'complete', 'single', 'ward.D', 'ward.D2', 'mcquitty', 'median', 'centroid')) {
    d <- bray(x, clust = cl, cpus = cpus)
    o <- attr(d, 'order')
    expect_identical(o, hc_rule(stats::as.dist(m0), cl)$order, info = cl)
    expect_identical(attr(d, '.mieco')$clust, cl, info = cl)
    expect_identical(class(d), c('mieco', 'dist'), info = cl)
    expect_identical(labels(d), labels(d0)[o], info = cl)
    expect_equal(unname(as.matrix(d)), unname(m0[o, o]), info = cl)
    expect_identical(attr(d, 'Size'), 150L, info = cl)
  }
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

#})
