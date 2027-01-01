# (Build tier. The validation tier's tests/full/validation/test-pcoa.r has the rest.)

#test_that("pcoa", {

  # Largest absolute difference between two coordinate matrices, relative to
  # the largest coordinate, after matching each axis's sign. `y` can have
  # extra axes.
  coord_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))[, seq_len(ncol(x)), drop = FALSE]
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # Reproducible test data.
  set.seed(1)
  rand_counts <- function (n, p = 40) {
    m <- matrix(rpois(n * p, 3) * rbinom(n * p, 1, 0.4), n, p)
    m[, 1] <- m[, 1] + 1
    dimnames(m) <- list(paste0('S', seq_len(n)), paste0('OTU', seq_len(p)))
    m
  }
  m150 <- rand_counts(150)
  m30  <- rand_counts(30)



  # Same as cmdscale(), up to sign. ====

  for (d in list(bray(m150), euclidean(m150), jaccard(m150), bray(m30), bray(mieco::ex_counts))) {

    k   <- min(3L, attr(d, 'Size') - 1L)
    ord <- pcoa(d, cpus = 1)
    cm  <- cmdscale(d, k = k, eig = TRUE)

    expect_identical(dim(ord), c(attr(d, 'Size'), k))
    expect_identical(dimnames(ord), list(attr(d, 'Labels'), paste0('PCoA', 1:k)))
    expect_true(coord_diff(ord, cm$points) < 1e-9)
    expect_equal(attr(ord, 'eig'),   cm$eig[1:k],     tolerance = 1e-10)
    expect_equal(attr(ord, 'trace'), sum(cm$eig),     tolerance = 1e-10)
    expect_equal(attr(ord, 'prop'),  cm$eig[1:k] / sum(cm$eig), tolerance = 1e-10)
  }

  # More axes than one pass over `dm` computes at a time.
  d   <- bray(m150)
  ord <- pcoa(d, n_axes = 6, cpus = 1)
  cm  <- cmdscale(d, k = 6, eig = TRUE)
  expect_true(coord_diff(ord, cm$points) < 1e-9)
  expect_equal(attr(ord, 'eig'), cm$eig[1:6], tolerance = 1e-10)

  # More than four axes: Lanczos's blocks are wider than four vectors,
  # and orthonormalized by block Gram-Schmidt.
  ord <- pcoa(d, n_axes = 12, cpus = 1)
  cm  <- cmdscale(d, k = 12, eig = TRUE)
  expect_true(coord_diff(ord, cm$points) < 1e-9)
  expect_equal(attr(ord, 'eig'), cm$eig[1:12], tolerance = 1e-10)

  # A symmetric matrix gives the same result as a dist.
  m <- as.matrix(d)
  expect_identical(no_mieco(pcoa(m)), no_mieco(pcoa(d)))
  
  # Labels come from row names, else column names.
  rownames(m) <- NULL
  expect_identical(rownames(pcoa(m)), colnames(m))



  # Identical across runs and thread counts. ====

  d <- bray(m150)
  x <- pcoa(d, cpus = 1)
  expect_identical(pcoa(d, cpus = 1), x)
  expect_identical(pcoa(d, cpus = 2), x)
  expect_identical(pcoa(d, cpus = 4), x)
  x12 <- pcoa(d, n_axes = 12, cpus = 1)
  expect_identical(pcoa(d, n_axes = 12, cpus = 2), x12)

  # The shared ordination result format.
  expect_identical(
    names(attributes(no_mieco(x))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'correction', 'constant', 'class') )
  expect_identical(attr(x, 'correction'), 'none')
  expect_identical(attr(x, 'constant'), 0)
  expect_identical(attr(x, 'method'), 'pcoa')
  expect_identical(class(x), c('mieco', 'matrix', 'array'))
  expect_true(is.matrix(x) && is.numeric(x))

  # `.mieco`, last: made by pcoa() from bray(), titled with both, and drawn
  # by plot_scatter() alone (no loadings, so no rank plot).
  expect_identical(names(attributes(x))[length(attributes(x))], '.mieco')
  expect_true(is_mieco(x, 'ord'))
  expect_identical(
    attr(x, '.mieco')[c('fn', 'kind', 'title', 'plots')],
    list(fn = 'pcoa', kind = 'ord', title = 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity', plots = 'scatter') )
  expect_identical(vapply(attr(x, '.mieco')$history, function (s) s$fn, ''), c('bray', 'pcoa'))
  expect_null(attr(x, '.mieco')$history[[2]]$args)
  expect_identical(attr(x12, '.mieco')$history[[2]]$args, list(n_axes = 12))
  expect_identical(
    attr(pcoa(d, correction = 'lingoes', cpus = 1), '.mieco')$history[[2]]$args,
    list(correction = 'lingoes') )
  expect_identical(rownames(x), labels(d))
  # Through dist_ord(): the same result, made by pcoa().
  expect_identical(dist_ord(d, 'pcoa', cpus = 1), x)
  # A plain matrix of distances: no title from it, and its names carried.
  xm <- pcoa(as.matrix(d), cpus = 1)
  expect_identical(attr(xm, '.mieco')$title, 'Principal Coordinates Analysis')
  expect_identical(rownames(xm), labels(d))
  expect_null(attr(xm, '.mieco')$history[[1]]$args)

  # Subsetting and data frames give plain objects; print() names the
  # attributes instead of showing them.
  expect_identical(attributes(x[, 1:2]), list(dim = c(150L, 2L), dimnames = list(rownames(x), c('PCoA1', 'PCoA2'))))
  expect_identical(class(as.data.frame(x)), 'data.frame')
  expect_identical(dim(as.data.frame(x)), c(150L, 4L))
  expect_identical(names(as.data.frame(x))[[1]], 'sample')
  out <- capture.output(print(x))
  expect_true(any(grepl('^# A matrix: 150 samples . 3 axes$', out)))
  expect_true(any(grepl('^# % of variance: ', out)))
  expect_true(length(out) < 20)
  expect_true(any(grepl('^# Attributes: method, eig, prop, trace, correction, constant$', out)))
  expect_identical(capture.output(print(x)), out)
  invisible(capture.output(v <- withVisible(print(x))))
  expect_identical(v$visible, FALSE)
  expect_identical(v$value, x)

  # Each axis's largest absolute coordinate is positive.
  expect_true(all(apply(x, 2, function (v) v[which.max(abs(v))] > 0)))



  # Close and tied eigenvalues. ====

  # Points in 6 dimensions with chosen eigenvalues (squared spreads).
  config <- function (n, s) {
    set.seed(2)
    u <- qr.Q(qr(scale(matrix(rnorm(n * length(s)), n), scale = FALSE)))
    dist(u %*% diag(s))
  }

  # lambda3 and lambda4 within 0.02%.
  d   <- config(150, c(10, 5, 2, 2 * (1 - 1e-4), 1, 0.5))
  ord <- pcoa(d)
  cm  <- cmdscale(d, k = 3, eig = TRUE)
  expect_equal(attr(ord, 'eig'), c(100, 25, 4), tolerance = 1e-12)
  expect_true(coord_diff(ord, cm$points) < 1e-9)

  # lambda3 = lambda4 = lambda5: any basis of their space is right.
  d   <- config(150, c(10, 5, 2, 2, 2, 1))
  ord <- pcoa(d, n_axes = 5)
  expect_equal(attr(ord, 'eig'), c(100, 25, 4, 4, 4), tolerance = 1e-12)
  expect_equal(crossprod(unclass(ord)), diag(c(100, 25, 4, 4, 4)), tolerance = 1e-10, check.attributes = FALSE)

  # Equidistant points: all n - 1 eigenvalues are 1/2.
  d   <- as.dist(matrix(1, 200, 200))
  ord <- pcoa(d)
  expect_equal(attr(ord, 'eig'), rep(0.5, 3), tolerance = 1e-12)
  expect_equal(attr(ord, 'trace'), 199 / 2)



  # Edge cases. ====

  # Points on a plane have only two positive eigenvalues.
  pts <- cbind(x = sin(1:120), y = cos(1:120 / 2) * 3)
  expect_warning(ord <- pcoa(dist(pts)), '`n_axes` reduced from 3 to 2')
  expect_identical(ncol(ord), 2L)
  expect_true(coord_diff(ord, cmdscale(dist(pts), k = 2)) < 1e-9)

  # All distances zero.
  expect_warning(ord <- pcoa(as.dist(matrix(0, 5, 5))), 'The result has no axes')
  expect_identical(dim(ord), c(5L, 0L))
  expect_identical(attr(ord, 'trace'), 0)

  # One, two, and three samples.
  ord <- pcoa(dist(matrix(1:3, 1, dimnames = list('A', NULL))))
  expect_identical(dim(ord), c(1L, 0L))
  expect_identical(rownames(ord), 'A')
  expect_identical(attr(ord, 'eig'), numeric(0))

  ord <- pcoa(dist(c(a = 1, b = 3)))
  expect_equal(unclass(ord), matrix(c(1, -1), 2, dimnames = list(c('a', 'b'), 'PCoA1')), check.attributes = FALSE)
  expect_identical(dimnames(ord), list(c('a', 'b'), 'PCoA1'))
  expect_equal(attr(ord, 'eig'), 2)
  expect_equal(attr(ord, 'prop'), 1)

  d   <- bray(counts[1:3, ])
  ord <- pcoa(d)
  expect_identical(ncol(ord), 2L)
  expect_true(coord_diff(ord, cmdscale(d, k = 2)) < 1e-9)

  # k larger than n - 1, and integer storage.
  d <- as.dist(matrix(c(0L, 3L, 4L, 3L, 0L, 5L, 4L, 5L, 0L), 3))
  expect_identical(no_mieco(pcoa(d, n_axes = 10)), no_mieco(pcoa(d, n_axes = 2)))
  expect_equal(attr(pcoa(d), 'eig'), cmdscale(d, k = 2, eig = TRUE)$eig[1:2])



  # Invalid input. ====

  d <- bray(counts)

  d_na <- d; d_na[2] <- NA
  expect_error(pcoa(d_na), 'NA')
  d_na[2] <- Inf
  expect_error(pcoa(d_na), 'infinite')

  expect_error(pcoa(d, n_axes = 0))
  expect_error(pcoa(d, n_axes = 1.5))
  expect_error(pcoa(d, n_axes = NA))
  expect_error(pcoa(d, n_axes = 'a'))
  expect_error(pcoa(d, cpus = 0))

  expect_error(pcoa(matrix(1:6, 2)),               'symmetric')
  expect_error(pcoa(matrix(c(0, 1, 2, 0), 2)),     'symmetric')
  expect_error(pcoa(matrix(letters[1:4], 2)),      'symmetric')
  expect_error(pcoa(structure(1:2, class = 'dist', Size = 3L)), 'valid dist')
  expect_error(pcoa(structure(1, class = 'dist', Size = -1L)),  'valid dist')
  # n * (n - 1) / 2 overflowed an integer from n = 46342.
  expect_error(pcoa(structure(1:2, class = "dist", Size = 46342L)), "valid dist")

  # Negative distances: an error, beyond rounding error, which is set to 0.
  d_neg <- d; d_neg[2] <- -0.1
  expect_error(pcoa(d_neg), 'must not contain negative distances')
  d_neg[2] <- -1e-15
  d_0 <- d; d_0[2] <- 0
  expect_identical(pcoa(d_neg, n_axes = 2, cpus = 1), pcoa(d_0, n_axes = 2, cpus = 1))

  # Distances too large to square.
  expect_error(pcoa(d * 1e160), 'too large to square')

  # A formula is not distances.
  expect_error(pcoa(d ~ x), 'not a formula')


  # Distances of low rank with noise of 1e-9, as of points in a plane that a text file has
  # with 9 or 10 digits: the solver took its 10,000 steps, and a warning said that it had
  # not converged (LZ_SMALL, src/core/lanczos.c). ====

  axes <- function (d, k, cpus = 1L) .Call(C_pcoa, as.double(d), attr(d, 'Size'), k, cpus)
  set.seed(11)
  for (dims in c(1L, 2L, 3L, 5L)) for (digits in 6:12) {
    d   <- dist(matrix(rnorm(90L * dims), 90L))
    few <- d
    few[] <- signif(as.vector(d), digits)
    for (k in unique(c(1L, dims))) {
      x <- axes(few, k)
      expect_true(x$converged && x$steps <= 20L, info = paste(dims, 'dimensions,', digits, 'digits,', k, 'axes:', x$steps, 'steps'))
      expect_true(coord_diff(x$points, axes(d, k)$points) < 1000 * 10^-digits, info = paste(dims, digits, k))
    }
    expect_identical(axes(few, 6L, 3L), axes(few, 6L), info = paste(dims, digits))
  }
  few   <- dist(matrix(rnorm(300L), 150L))
  few[] <- signif(as.vector(few), 9L)
  said  <- character(0)
  withCallingHandlers(x <- pcoa(few), message = function (m) invokeRestart('muffleMessage'), warning = function (w) { said <<- c(said, conditionMessage(w)); invokeRestart('muffleWarning') })
  expect_false(any(grepl('converge', said)))
  expect_equal(as.vector(dist(unclass(x)[, 1:2])), as.vector(few), tolerance = 1e-8)

#})
