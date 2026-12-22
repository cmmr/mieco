# (Validation tier. The build tier's tests/full/build/test-replace_zeros.r has the rest.)

#test_that("replace_zeros", {

  ref <- readRDS(file.path('..', 'expected', 'replace_zeros.rds'))

  plain <- function (x) { attributes(x) <- list(dim = dim(x)); x }


  # -----------------------------------------------------------------------
  # scikit-bio 0.7.4 multi_replace(): bit-identical
  # -----------------------------------------------------------------------

  for (cs in ref$skbio) {
    r <- replace_zeros_mult(cs$x, delta = cs$delta)
    expect_identical(plain(r), cs$result, info = cs$id)
    expect_identical(attr(r, 'n_replaced'), as.double(sum(cs$x == 0)), info = cs$id)

    # Features x samples gives the transpose.
    r2 <- replace_zeros_mult(t(cs$x), margin = 2L, delta = cs$delta)
    expect_identical(plain(r2), t(cs$result), info = cs$id)
  }


  # -----------------------------------------------------------------------
  # Properties
  # -----------------------------------------------------------------------

  set.seed(1)
  m <- matrix(rpois(30 * 20, 2), 30, 20, dimnames = list(paste0('S', 1:30), paste0('F', 1:20)))
  m[m > 0 & runif(length(m)) < 0.3] <- 0
  m[rowSums(m) == 0, 1] <- 1

  r <- replace_zeros_mult(m)


  # -----------------------------------------------------------------------
  # Input types
  # -----------------------------------------------------------------------


  # Sparse tables give the same (dense) result.
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(m, sparse = TRUE)
    expect_identical(replace_zeros_mult(sp), r)
    r2 <- replace_zeros_mult(Matrix::t(sp), margin = 2L)
    expect_identical(plain(r2), t(plain(r)))
    expect_identical(dimnames(r2), rev(dimnames(r)))
    expect_identical(replace_zeros_mult(methods::as(sp, 'TsparseMatrix')), r)
    # Explicitly stored zeros are zeros.
    sp0 <- sp; sp0@x[1] <- 0
    m0 <- m; m0[cbind(sp@i[1] + 1L, 1L)] <- 0
    expect_identical(replace_zeros_mult(sp0), replace_zeros_mult(m0))
  }

#})
