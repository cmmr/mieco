# (Validation tier. The build tier's tests/full/build/test-pca.r has the rest.)

#test_that("pca", {

  # Largest absolute difference between two matrices, relative to the
  # largest value of `y`, after matching each column's sign.
  axis_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # Reproducible test data.
  set.seed(1)



  # Same as prcomp() on the normalized table, up to sign: stored results. ====


  # Expected values: data-raw/expected/pca.r
  expected <- readRDS('../expected/pca.rds')$cases

  for (cs in expected) {

    ord <- pca(
      counts      = cs$counts,
      norm        = cs$norm,
      pseudocount = cs$pseudocount,
      scale       = cs$scale,
      n_axes           = cs$k,
      cpus        = 1 )

    ex   <- cs$expected
    k    <- cs$k
    feat <- rownames(ex$rotation)
    load <- attr(ord, 'loadings')

    expect_identical(dim(ord), c(nrow(cs$counts), k))
    expect_identical(dimnames(ord), list(rownames(cs$counts), paste0('PC', 1:k)))
    expect_identical(dimnames(load), list(colnames(cs$counts), paste0('PC', 1:k)))

    expect_true(axis_diff(ord, ex$x) < 1e-10)
    expect_true(axis_diff(load[feat, ], ex$rotation) < 1e-10)
    expect_equal(attr(ord, 'eig'),   ex$sdev[1:k]^2,                tolerance = 1e-10)
    expect_equal(attr(ord, 'prop'),  ex$sdev[1:k]^2 / sum(ex$sdev^2), tolerance = 1e-10)
    expect_equal(attr(ord, 'trace'), sum(ex$sdev^2),                tolerance = 1e-10)

    # Loadings and scores are signed alike: scores = centered data %*% loadings.
    expect_true(all(sign(colSums(ord * ex$x)) == sign(colSums(load[feat, ] * ex$rotation))))

    # Constant features, left out with `scale = TRUE`, have no loading.
    expect_true(all(load[setdiff(colnames(cs$counts), feat), ] == 0))
  }

  # Sparse input with samples in columns, constant features with
  # `scale = TRUE` on both solver sides, and k larger than the rank.
  for (cs in readRDS('../expected/pca.rds')$more_cases) {

    counts <- cs$counts
    margin <- 1L
    if (cs$sparse) {
      if (!requireNamespace('Matrix', quietly = TRUE)) next
      counts <- Matrix::Matrix(t(counts), sparse = TRUE)
      margin <- 2L
    }

    run <- function () pca(
      counts      = counts,
      margin      = margin,
      norm        = cs$norm,
      pseudocount = cs$pseudocount,
      scale       = cs$scale,
      n_axes           = cs$k,
      cpus        = 2 )

    info <- paste(dim(cs$counts), cs$norm, cs$scale, cs$k, cs$sparse, collapse = ' ')
    if (is.null(cs$warn)) {
      ord <- run()
    } else {
      expect_warning(ord <- run(), cs$warn, info = info)
    }

    ex   <- cs$expected
    k    <- cs$k_ret
    feat <- rownames(ex$rotation)
    load <- attr(ord, 'loadings')

    expect_identical(dim(ord), c(nrow(cs$counts), k), info = info)
    expect_identical(dimnames(ord), list(rownames(cs$counts), paste0('PC', seq_len(k))), info = info)
    expect_identical(dimnames(load), list(colnames(cs$counts), paste0('PC', seq_len(k))), info = info)

    expect_true(axis_diff(ord, ex$x) < 1e-10, info = info)
    expect_true(axis_diff(load[feat, , drop = FALSE], ex$rotation) < 1e-10, info = info)
    expect_equal(attr(ord, 'eig'),   ex$sdev[1:k]^2,                  tolerance = 1e-10, info = info)
    expect_equal(attr(ord, 'prop'),  ex$sdev[1:k]^2 / sum(ex$sdev^2), tolerance = 1e-10, info = info)
    expect_equal(attr(ord, 'trace'), sum(ex$sdev^2),                  tolerance = 1e-10, info = info)
    expect_true(all(sign(colSums(ord * ex$x)) == sign(colSums(load[feat, , drop = FALSE] * ex$rotation))), info = info)
    expect_true(all(load[setdiff(colnames(cs$counts), feat), ] == 0), info = info)
  }

#})
