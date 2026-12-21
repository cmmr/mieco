# (Validation tier. The build tier's tests/full/build/test-procrustes.r has the rest.)

#test_that("procrustes", {

  ex <- readRDS('../expected/procrustes.rds')
  cf <- ex$configs
  X  <- cf$X

  target_of <- function (cs) {
    x <- cf[[cs$target]]
    if (!is.null(cs$tk)) x <- x[, seq_len(cs$tk), drop = FALSE]
    x
  }



  # Same results as vegan::procrustes(): vegan's procrustes(X, Y) is
  # mieco's procrustes(Y, X). ====

  for (cs in ex$cases) {

    res <- procrustes(
      cf[[cs$ord]], target_of(cs), axes = cs$axes,
      symmetric = cs$symmetric, dilate = cs$dilate, cpus = 1 )

    info <- paste(cs$ord, cs$target, cs$symmetric, cs$dilate)
    tol  <- 1e-10

    # Absolute differences, relative to the coordinates' size: an exact
    # fit has ss and residuals of 0, up to rounding.
    size <- max(abs(cs$X))
    expect_equal(unname(unclass(res)[, ]), cs$Yrot, tolerance = tol, info = info)
    expect_equal(unname(attr(res, 'target')), cs$X, tolerance = tol, info = info)
    expect_true(abs(attr(res, 'ss') - cs$ss) <= tol * max(cs$ss, size^2), info = info)
    expect_true(max(abs(attr(res, 'residuals') - cs$residuals)) <= tol * size, info = info)
    expect_true(max(abs(attr(res, 'translation') - cs$translation)) <= tol * max(1, abs(cs$translation)), info = info)
    expect_equal(attr(res, 'dilation'), cs$scale, tolerance = tol, info = info)

    # vegan's rotation has one row per axis of ord, before padding; the
    # zero-padded axes' rows of mieco's are arbitrary.
    rot <- unname(attr(res, 'rotation'))[seq_len(nrow(cs$rotation)), , drop = FALSE]
    if (cs$ord != 'X')  # an exact match's rotation is any for a zero singular value
      expect_true(max(abs(rot - cs$rotation)) <= tol, info = info)
  }



  # dist input: the same as running pcoa() first. ====

  d1 <- dist(X)
  d2 <- dist(cf$N)


  # Result format: procrustes_test(). ====

  grDevices::pdf(NULL)
  grDevices::dev.off()



  # Reproducible, and identical for any number of threads. ====

  a <- procrustes_test(cf$N, X[, 1:2], permutations = 199, seed = 3, cpus = 1)
  for (cpus in c(2, 4, 8))
    expect_identical(procrustes_test(cf$N, X[, 1:2], permutations = 199, seed = 3, cpus = cpus), a, info = cpus)
  expect_identical(procrustes(d1, d2, n_axes = 2, cpus = 1), procrustes(d1, d2, n_axes = 2, cpus = 4))

#})
