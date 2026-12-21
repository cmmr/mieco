# (Validation tier. The build tier's tests/full/build/test-dist_ord.r has the rest.)

#test_that("ordination", {

  set.seed(1)
  m30 <- matrix(rpois(30 * 20, 3), 30, 20, dimnames = list(paste0('S', 1:30), NULL))
  d   <- bray(m30)


  # Every method returns the common attributes first, in the same order. ====

  # Sample metadata, for methods that need it.
  meta <- data.frame(row.names = rownames(m30), g = rep(c('a', 'b', 'c'), 10))
  args <- list(
    capda    = list(groups = 'g', data = meta),
    capscale = list(groups = 'g', data = meta),
    dbrda    = list(groups = 'g', data = meta) )

  for (id in list_dist_ords(val = 'id')) {
    # The same arguments, `seed` included, work for every method.
    ord <- do.call(dist_ord, c(list(d, id, n_axes = 2, seed = 1, cpus = 1), args[[id]]))
    expect_true(is.matrix(ord) && is.double(ord))
    expect_identical(rownames(ord), attr(d, 'Labels'))
    expect_identical(names(attributes(ord))[1:5], c('dim', 'dimnames', 'method', 'eig', 'prop'))
    expect_identical(attr(ord, 'method'), id)
    expect_identical(class(ord), c('mieco', 'matrix', 'array'))
    expect_identical(ncol(ord), 2L)
    expect_identical(length(attr(ord, 'eig')),  ncol(ord))
    expect_identical(length(attr(ord, 'prop')), ncol(ord))
    expect_true(is.double(attr(ord, 'eig')) && is.double(attr(ord, 'prop')))
    expect_identical(names(attributes(unclass(ord)[, ])), c('dim', 'dimnames'))
  }

#})
