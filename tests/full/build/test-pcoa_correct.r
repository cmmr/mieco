# (Build tier. The validation tier's tests/full/validation/test-pcoa_correct.r has the rest.)

#test_that("pcoa corrections", {

  # Largest absolute difference between two coordinate matrices, relative to
  # the largest coordinate, after matching each axis's sign.
  coord_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))[, seq_len(ncol(x)), drop = FALSE]
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # Each correction computed in full from its formula, with base R's eigen().
  dense <- function (d, correction) {
    D  <- as.matrix(d)
    n  <- nrow(D)
    J  <- diag(n) - 1 / n
    B  <- -0.5 * J %*% (D^2) %*% J
    B2 <- -0.5 * J %*% D %*% J
    if (correction == 'lingoes') {
      const <- -min(eigen(B, symmetric = TRUE, only.values = TRUE)$values)
      D2    <- D^2 + 2 * const
    } else {
      M     <- rbind(cbind(matrix(0, n, n), 2 * B), cbind(-diag(n), -4 * B2))
      ev    <- eigen(M, only.values = TRUE)$values
      const <- max(Re(ev[abs(Im(ev)) < 1e-8 * max(Mod(ev))]))
      D2    <- (D + const)^2
    }
    diag(D2) <- 0
    Bc <- -0.5 * J %*% D2 %*% J
    e  <- eigen(Bc, symmetric = TRUE)
    list(const = const, eig = e$values, vec = e$vectors, trace = sum(diag(Bc)))
  }

  # The smallest eigenvalue of the corrected matrix, built from pcoa()'s own
  # constant, relative to the largest.
  corrected_min <- function (d, o) {
    D <- as.matrix(d)
    D <- if (attr(o, 'correction') == 'lingoes') D^2 + 2 * attr(o, 'constant') else (D + attr(o, 'constant'))^2
    diag(D) <- 0
    J <- diag(nrow(D)) - 1 / nrow(D)
    e <- eigen(-0.5 * J %*% D %*% J, symmetric = TRUE, only.values = TRUE)$values
    min(e) / max(e)
  }

  # The second-smallest eigenvalue of the corrected matrix, relative to the
  # largest. The correction's constant is the smallest that makes the
  # distances Euclidean, so besides the ones vector's 0 there is a second 0;
  # a larger constant (also Euclidean) leaves it positive.
  corrected_gap <- function (d, correction, constant) {
    D <- as.matrix(d)
    D <- if (correction == 'lingoes') D^2 + 2 * constant else (D + constant)^2
    diag(D) <- 0
    J <- diag(nrow(D)) - 1 / nrow(D)
    e <- sort(eigen(-0.5 * J %*% D %*% J, symmetric = TRUE, only.values = TRUE)$values)
    e[[2]] / e[[length(e)]]
  }

  # Without the correction's attributes.
  strip <- function (x) {
    attr(x, 'correction') <- NULL
    attr(x, 'constant')   <- NULL
    x
  }

  set.seed(1)
  rand_counts <- function (n, p = 40) {
    m <- matrix(rpois(n * p, 3) * rbinom(n * p, 1, 0.4), n, p)
    m[, 1] <- m[, 1] + 1
    dimnames(m) <- list(paste0('S', seq_len(n)), paste0('OTU', seq_len(p)))
    m
  }

  cpus <- if (at_home()) 4L else 2L

  m60  <- rand_counts(60)
  d100 <- bray(rand_counts(100, 30))
  ds   <- list(
    bray    = bray(m60),                              # many negative eigenvalues
    jaccard = jaccard(rand_counts(30)),
    ties    = jaccard(rand_counts(80, 6) > 0),        # heavily tied distances
    unifrac = unweighted_unifrac(mieco::ex_counts, tree = mieco::ex_tree),
    tri     = as.dist(matrix(c(0, 1, 3, 1, 0, 1, 3, 1, 0), 3)) ) # breaks the triangle inequality


  # Against the formulas. ====


  # The same constant as cmdscale(add = TRUE), base R's Cailliez correction,
  # where cmdscale()'s constant (from the platform's non-symmetric eigen())
  # passes the test above.
  for (d in list(ds$bray, ds$ties, d100, ds$jaccard)) {
    oC <- pcoa(d, correction = 'cailliez', cpus = cpus)
    cm <- cmdscale(d, k = 3, add = TRUE, eig = TRUE)
    cm_ok <- abs(corrected_gap(d, 'cailliez', cm$ac)) < 1e-10
    if (cm_ok) {
      expect_equal(attr(oC, 'constant'), cm$ac, tolerance = 1e-10)
      expect_true(coord_diff(oC, cm$points) < 1e-8)
    }
  }


  # Lingoes keeps the eigenvectors: same axes as no correction, each
  # eigenvalue plus c1, and trace plus (n - 1) c1.
  d  <- ds$bray
  o0 <- pcoa(d, n_axes = 5, cpus = 1)
  o1 <- pcoa(d, n_axes = 5, correction = 'lingoes', cpus = 1)
  c1 <- attr(o1, 'constant')
  expect_equal(attr(o1, 'eig'), attr(o0, 'eig') + c1, tolerance = 1e-12)
  expect_equal(attr(o1, 'trace'), attr(o0, 'trace') + 59 * c1, tolerance = 1e-12)
  expect_equal(
    sweep(unclass(o1), 2, sqrt(attr(o1, 'eig')), '/'),
    sweep(unclass(o0), 2, sqrt(attr(o0, 'eig')), '/'),
    tolerance = 1e-12, check.attributes = FALSE )

  # Axes whose eigenvalue was negative are kept, but for the most negative,
  # which becomes 0 and, with k = n - 1, is dropped as expected: no warning.
  # With fewer axes than the correction can make positive, there is one.
  d <- ds$jaccard
  expect_warning(o0 <- pcoa(d, n_axes = 29), '`n_axes` reduced from 29 to ')
  expect_silent(o1 <- pcoa(d, n_axes = 29, correction = 'lingoes'))
  expect_silent(o2 <- pcoa(d, n_axes = 29, correction = 'cailliez'))
  expect_true(ncol(o0) < 28)
  expect_identical(c(ncol(o1), ncol(o2)), c(28L, 28L))
  expect_equal(attr(o1, 'eig'), dense(d, 'lingoes')$eig[1:28],  tolerance = 1e-10)
  expect_equal(attr(o2, 'eig'), dense(d, 'cailliez')$eig[1:28], tolerance = 1e-10)
  pts <- dist(cbind(x = sin(1:40), y = cos(1:40 / 2) * 3))
  expect_warning(pcoa(pts, n_axes = 39, correction = 'lingoes'), '`n_axes` reduced from 39 to 2')

  # Through dist_ord().
  expect_identical(dist_ord(ds$bray, 'pcoa', correction = 'lingoes'), pcoa(ds$bray, correction = 'lingoes'))



  # The corrected matrix has no negative eigenvalue. ====

  # Samples on a circular gradient: an exactly symmetric design, on which
  # the Cailliez iteration can settle on a root below the largest, which
  # the check afterwards catches.
  circular <- function (n, s, w) {
    th <- 2 * pi * (0:(n - 1)) / n
    mu <- 2 * pi * (0:(s - 1)) / s
    m  <- outer(th, mu, function (a, b) round(100 * exp((cos(a - b) - 1) / w^2)))
    dimnames(m) <- list(paste0('S', 1:n), paste0('F', 1:s))
    jaccard(m)
  }

  d <- circular(48, 10, 0.2)
  o <- pcoa(d, correction = 'cailliez', cpus = cpus)
  expect_equal(attr(o, 'constant'), cmdscale(d, add = TRUE)$ac, tolerance = 1e-10)
  expect_true(corrected_min(d, o) > -1e-10)

  for (d in c(ds, list(d100)))
    for (corr in c('lingoes', 'cailliez')) {
      o <- pcoa(d, correction = corr, cpus = cpus)
      expect_true(corrected_min(d, o) > -1e-10)
    }



  # No negative eigenvalues: no correction, same results. ====

  for (d in list(euclidean(m60), dist(c(a = 1, b = 3)), as.dist(matrix(1, 50, 50)),
                 dist(cbind(sin(1:40), cos(1:40))))) {
    o0 <- suppressWarnings(pcoa(d, cpus = 1))
    expect_identical(attr(o0, 'correction'), 'none')
    expect_identical(attr(o0, 'constant'), 0)
    for (corr in c('lingoes', 'cailliez')) {
      o <- suppressWarnings(pcoa(d, correction = corr, cpus = 1))
      expect_identical(attr(o, 'constant'), 0)
      expect_identical(attr(o, 'correction'), corr)
      expect_identical(no_mieco(strip(o)), no_mieco(strip(o0)))
    }
  }

  # One sample, and all distances zero.
  for (corr in c('lingoes', 'cailliez')) {
    o <- pcoa(dist(matrix(1:3, 1, dimnames = list('A', NULL))), correction = corr)
    expect_identical(dim(o), c(1L, 0L))
    expect_identical(attr(o, 'constant'), 0)
    expect_identical(attr(o, 'correction'), corr)
    expect_warning(o <- pcoa(as.dist(matrix(0, 5, 5)), correction = corr), 'The result has no axes')
    expect_identical(attr(o, 'trace'), 0)
    expect_identical(attr(o, 'constant'), 0)
  }



  # Any scale of distances: a power of two apart, exactly the same,
  # scaled. ====

  d <- ds$bray
  for (corr in c('none', 'lingoes', 'cailliez')) {
    r <- pcoa(d, correction = corr, cpus = 1)
    for (e in c(-100, 100)) {
      o <- pcoa(d * 2^e, correction = corr, cpus = 1)
      expect_identical(as.vector(o) * 2^-e,     as.vector(r), info = e)
      expect_identical(attr(o, 'eig') * 2^-(2 * e),   attr(r, 'eig'), info = e)
      expect_identical(attr(o, 'trace') * 2^-(2 * e), attr(r, 'trace'), info = e)
      expect_identical(attr(o, 'prop'), attr(r, 'prop'), info = e)
      expect_identical(
        attr(o, 'constant') * 2^-(if (corr == 'cailliez') e else 2 * e),
        attr(r, 'constant'), info = e )
    }
  }



  # Invalid input. ====

  d <- ds$bray
  expect_error(pcoa(d, correction = 'xyz'),                    '`correction` must be')
  expect_error(pcoa(d, correction = NA),                       '`correction` must be')
  expect_error(pcoa(d, correction = NA_character_),            '`correction` must be')
  expect_error(pcoa(d, correction = 1),                        '`correction` must be')
  expect_error(pcoa(d, correction = NULL),                     '`correction` must be')
  expect_error(pcoa(d, correction = ''),                       '`correction` must be')
  expect_error(pcoa(d, correction = c('lingoes', 'cailliez')), '`correction` must be')
  expect_identical(no_mieco(pcoa(d, correction = 'ling')), no_mieco(pcoa(d, correction = 'lingoes')))

  d_neg <- d; d_neg[2] <- -0.1
  expect_error(pcoa(d_neg, correction = 'lingoes'),  'negative distances')
  expect_error(pcoa(d_neg, correction = 'cailliez'), 'negative distances')

  d_na <- d; d_na[2] <- NA
  expect_error(pcoa(d_na, correction = 'cailliez'), 'NA')
  d_na[2] <- Inf
  expect_error(pcoa(d_na, correction = 'lingoes'), 'infinite')

#})
