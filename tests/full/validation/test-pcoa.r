# (Validation tier. The build tier's tests/full/build/test-pcoa.r has the rest.)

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



  # Same as ape and vegan, up to sign: stored results, so at home only. ====

  if (at_home()) {

    # Expected results from data-raw/expected/pcoa.r.
    ex <- readRDS('../expected/pcoa.rds')
    ord <- pcoa(bray(ex$counts))

    # ape::pcoa(). Bray-Curtis has negative eigenvalues; prop matches
    # Relative_eig.
    expect_true(ex$ape$min_eig < 0)
    expect_true(coord_diff(ord, ex$ape$vectors) < 1e-9)
    expect_equal(attr(ord, 'eig'),   ex$ape$eig,          tolerance = 1e-10)
    expect_equal(attr(ord, 'prop'),  ex$ape$relative_eig, tolerance = 1e-10)
    expect_equal(attr(ord, 'trace'), ex$ape$trace,        tolerance = 1e-10)

    # vegan::wcmdscale() and its "Proportion Explained".
    expect_true(coord_diff(ord, ex$vegan$points) < 1e-9)
    expect_equal(attr(ord, 'eig'),  ex$vegan$eig,  tolerance = 1e-10)
    expect_equal(attr(ord, 'prop'), ex$vegan$prop, tolerance = 1e-10)

    # More axes than positive eigenvalues, Euclidean distances, two and
    # three samples, duplicate samples, and 300 samples.
    for (cs in ex$cases) {

      d <- if (is.null(cs$pts)) bray(cs$counts) else dist(cs$pts)

      if (is.null(cs$warn)) {
        ord <- pcoa(d, n_axes = cs$k, cpus = 2)
      } else {
        expect_warning(ord <- pcoa(d, n_axes = cs$k, cpus = 2), cs$warn, info = cs$name)
      }

      k <- length(cs$ape$eig)
      expect_identical(dim(ord), c(attr(d, 'Size'), k), info = cs$name)
      expect_true(coord_diff(ord, cs$ape$vectors) < 1e-9, info = cs$name)
      expect_equal(attr(ord, 'eig'),   cs$ape$eig,          tolerance = 1e-10, info = cs$name)
      expect_equal(attr(ord, 'prop'),  cs$ape$relative_eig, tolerance = 1e-10, info = cs$name)
      expect_equal(attr(ord, 'trace'), cs$ape$trace,        tolerance = 1e-10, info = cs$name)
      expect_true(coord_diff(ord, cs$vegan$points) < 1e-9, info = cs$name)
      expect_equal(attr(ord, 'eig'),   cs$vegan$eig,        tolerance = 1e-10, info = cs$name)
      expect_equal(attr(ord, 'prop'),  cs$vegan$prop,       tolerance = 1e-10, info = cs$name)
    }
  }



  # Identical across runs and thread counts. ====

  d <- bray(m150)
  x12 <- pcoa(d, n_axes = 12, cpus = 1)
  expect_identical(pcoa(d, n_axes = 12, cpus = 4), x12)

  # Large enough for lanczos() to split its own steps among threads, as
  # well as the products: still identical. At home only (a few seconds).
  if (at_home()) {
    d_big <- bray(rand_counts(1300))
    x_big <- pcoa(d_big, n_axes = 20, cpus = 1)
    expect_identical(pcoa(d_big, n_axes = 20, cpus = 2), x_big)
    expect_identical(pcoa(d_big, n_axes = 20, cpus = 4), x_big)
    expect_equal(attr(x_big, 'eig'), cmdscale(d_big, k = 20, eig = TRUE)$eig[1:20], tolerance = 1e-10)
  }
  # A plain matrix of distances: no title from it, and its names carried.
  xm <- pcoa(as.matrix(d), cpus = 1)
  expect_identical(attr(xm, '.mieco')$title, 'Principal Coordinates Analysis')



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
  expect_true(coord_diff(ord, cm$points) < 1e-9)

#})
