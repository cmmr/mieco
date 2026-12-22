# (Validation tier. The build tier's tests/full/build/test-normalize.r has the rest.)

#test_that("normalize", {

  set.seed(1)
  x <- matrix(rpois(12 * 9, 2) * rbinom(12 * 9, 1, 0.6), 12, 9)
  x[, 1] <- x[, 1] + 1L  # no empty samples
  dimnames(x) <- list(paste0('S', 1:12), paste0('F', 1:9))

  # The values of a table, without the class and the record (?mieco_norm)
  # that normalize() adds.
  plain <- function (m) table_plain(m)
  nrm <- function (...) plain(normalize(...))



  # Values, against their definitions. ====

  pct <- x / rowSums(x)

  clr <- log(x + 1)
  clr <- clr - rowMeans(clr)

  rclr <- t(apply(x, 1, function (r) {
    nz <- r > 0
    r[nz] <- log(r[nz]) - mean(log(r[nz]))
    r }))

  # 'log': the log of each sample's proportions after the pseudocount, which
  # is the clr shifted by a constant per sample.
  lg <- log((x + 1) / rowSums(x + 1))


  # Output form: orientation, dimnames, and class kept. ====


  if (requireNamespace('Matrix', quietly = TRUE)) {

    sp <- Matrix::Matrix(x, sparse = TRUE)
    r  <- normalize(sp, 'percent', cpus = 1)
    expect_inherits(r, 'dgCMatrix')
    expect_true(methods::validObject(r))
    expect_identical(dimnames(r), dimnames(x))
    expect_equal(as.matrix(r), pct)
    expect_identical(length(r@x), sum(x > 0))

    r2 <- normalize(Matrix::t(sp), 'rclr', margin = 2, cpus = 1)
    expect_inherits(r2, 'dgCMatrix')
    expect_true(methods::validObject(r2))
    expect_equal(as.matrix(r2), t(rclr))

    tr <- normalize(methods::as(sp, 'TsparseMatrix'), 'chord', cpus = 1)
    expect_inherits(tr, 'dgTMatrix')
    expect_true(methods::validObject(tr))
    expect_equal(as.matrix(tr), x / sqrt(rowSums(x^2)))

    de <- normalize(Matrix::Matrix(x, sparse = FALSE), 'binary', cpus = 1)
    expect_inherits(de, 'dgeMatrix')
    expect_equal(as.matrix(de), (x > 0) * 1)

    # CLR is dense.
    cl <- nrm(sp, 'clr', pseudocount = 1, cpus = 1)
    expect_true(is.matrix(cl) && is.double(cl))
    expect_equal(cl, clr)
    lgs <- nrm(sp, 'log', pseudocount = 1, cpus = 1)
    expect_true(is.matrix(lgs) && is.double(lgs))
    expect_equal(lgs, lg, tolerance = 1e-14)

    # The input isn't changed.
    expect_identical(sp, Matrix::Matrix(x, sparse = TRUE))
  }

#})
