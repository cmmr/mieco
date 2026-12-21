# (Validation tier. The build tier's tests/full/build/test-count_ord.r has the rest.)

#test_that("count_ord", {

  set.seed(1)
  m <- matrix(rpois(30 * 20, 3), 30, 20, dimnames = list(paste0('S', 1:30), paste0('F', 1:20)))
  m[, 1] <- m[, 1] + 1L
  tr <- read_tree(paste0('((', paste0('F', 1:10, ':1', collapse = ','), '):0.5,(',
                         paste0('F', 11:20, ':0.5', collapse = ','), '):1);'))


  # Same as calling the method's function. ====


  # Every method returns the common attributes first, in the same order.
  # lda() and plsda() need groups; the others run without them. oplsda()
  # needs two groups, and takes `n_orthogonal` rather than `n_axes`.
  # rpca_phylo() and dpcoa() need a tree.
  grp <- rep(c('a', 'b', 'c'), 10)
  for (id in list_count_ords(val = 'id')) {
    ord <- if (id %in% c('lda', 'plsda', 'splsda')) count_ord(m, id, grp, n_axes = 2, seed = 1, cpus = 1)
           else if (id == 'oplsda') count_ord(m, id, rep(c('a', 'b'), 15), n_orthogonal = 1, cpus = 1)
           else if (id %in% c('rpca_phylo', 'dpcoa')) count_ord(m, id, tree = tr, n_axes = 2, seed = 1, cpus = 1)
           else count_ord(m, id, n_axes = 2, seed = 1, cpus = 1)
    expect_true(is.matrix(ord) && is.double(ord), info = id)
    expect_identical(rownames(ord), rownames(m), info = id)
    expect_identical(names(attributes(ord))[1:5], c('dim', 'dimnames', 'method', 'eig', 'prop'), info = id)
    expect_identical(attr(ord, 'method'), id, info = id)
    expect_identical(class(ord), c('mieco', 'matrix', 'array'), info = id)
    expect_true(is_mieco(ord, 'ord'), info = id)
    if (id == 'splsda') expect_true(is_mieco(ord, 'model'), info = id)
    expect_identical(attr(ord, '.mieco')$fn, id, info = id)
    expect_identical(names(attributes(ord))[length(attributes(ord))], '.mieco', info = id)
    expect_identical(ncol(ord), 2L, info = id)
    # A rank plot only for an ordination with loadings.
    load <- attr(ord, 'loadings')
    expect_identical(
      attr(ord, '.mieco')$plots,
      c('scatter', if (is.matrix(load) && nrow(load) && ncol(load)) 'rank'), info = id )
  }
  expect_identical(attr(count_ord(m, 'pca', n_axes = 2, cpus = 1), '.mieco')$plots, c('scatter', 'rank'))
  expect_identical(attr(count_ord(m, 'dpcoa', tree = tr, n_axes = 2, cpus = 1), '.mieco')$plots, 'scatter')

#})
