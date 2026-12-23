# (Validation tier. The build tier's tests/full/build/test-pcoa_biplot.r has the rest.)

#test_that("pcoa_biplot", {

  # ord_biplot()'s path for a pcoa() result: the internal pcoa_biplot(),
  # scikit-bio's pcoa_biplot() scores. What a user gets is tested through
  # ord_biplot() (`ob()`); the internal function's own contract (a plain
  # matrix; refusing anything but a pcoa() result) through it directly.

  set.seed(1)
  m <- matrix(rpois(40 * 15, 3) * rbinom(40 * 15, 1, 0.5), 40, 15)
  m[, 1] <- m[, 1] + 1
  dimnames(m) <- list(paste0('S', 1:40), paste0('OTU', 1:15))

  ord <- pcoa(bray(m), n_axes = 4)


  # Against base R, for each transformation. ====


  norms <- c('none', 'percent', 'binary', 'chord', 'clr', 'rclr')
  pc    <- function (norm, value = 1) if (norm == 'clr') value


  # Every input type, margin, and thread count gives the same scores. ====


  # Threads.
  set.seed(4)
  big  <- matrix(rpois(40 * 300, 1), 40, 300, dimnames = list(rownames(m), paste0('F', 1:300)))
  xb   <- lapply(norms, function (nm) pcoa_biplot(ord, big, norm = nm, pseudocount = pc(nm, 0.5), cpus = 1))

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(big, sparse = TRUE)
    for (i in seq_along(norms)) {
      nm <- norms[[i]]
      f  <- function (y, ...) pcoa_biplot(ord, y, norm = nm, pseudocount = pc(nm, 0.5), ...)
      expect_identical(f(sp),                                 xb[[i]], info = nm)
      expect_identical(f(Matrix::t(sp), margin = 2),          xb[[i]], info = nm)
      expect_identical(f(methods::as(sp, 'TsparseMatrix')),   xb[[i]], info = nm)
    }
  }

#})
