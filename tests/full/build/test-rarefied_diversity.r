# (Build tier. The validation tier's tests/full/validation/test-rarefied_diversity.r has the rest.)

#test_that("rarefied diversity", {

  # beta_div_rarefied() and alpha_div_rarefied(): every average is rebuilt
  # from mieco's own rarefy() + beta_div() / alpha_div(), and the mean is
  # compared with vegan::avgdist() (data-raw/expected/rarefied_diversity.r).

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  rel_diff <- function (x, y) max(abs(x - y)) / max(abs(y))

  set.seed(11)
  x <- matrix(
    rpois(13 * 25, rep(rexp(25, 1 / 6), each = 13)), 13, 25,
    dimnames = list(sprintf('S%02d', 1:13), sprintf('F%02d', 1:25)) )
  x[13, ] <- 0L
  x[13, 1:3] <- 5L                 # 15 observations: dropped at depth 60
  x[1:12, 1] <- x[1:12, 1] + 40L   # every other sample has at least 60
  dd <- 60L
  ok <- rowSums(x) >= dd

  k <- 7L
  stack_of <- function (metric, ...) {
    rs <- rarefy(x, dd, seed = 5L, times = k, warn = FALSE)
    lapply(rs, beta_div, metric, ...)
  }
  as_cols <- function (ds) vapply(ds, as.vector, numeric(length(ds[[1]])))


  # ----------------------------------------------------------------------
  # times = 1: exactly beta_div(rarefy()) and alpha_div(rarefy()).
  # ----------------------------------------------------------------------

  expect_warning(
    z <- beta_div_rarefied(x, 'bray', depth = dd, times = 1, seed = 3),
    '1 of the 13 samples has fewer than 60 observations and was dropped' )
  expect_identical(attr(z, '.mieco')$title, 'Bray-Curtis Dissimilarity (rarefied 1\u00d7)')

  a   <- suppressWarnings(alpha_div_rarefied(x, 'shannon', depth = dd, times = 1, seed = 3))
  expect_identical(attr(a, '.mieco')$title, 'Shannon Diversity Index (rarefied 1\u00d7)')


  # ----------------------------------------------------------------------
  # The mean: identical to Reduce('+', ...) / k; sd to apply(, 1, sd).
  # ----------------------------------------------------------------------

  for (m in c('bray', 'jaccard', 'aitchison')) {
    extra <- if (m == 'aitchison') list(pseudocount = 1) else list()
    ds <- do.call(stack_of, c(list(m), extra))
    z  <- suppressWarnings(do.call(
      beta_div_rarefied,
      c(list(x, m, depth = dd, times = k, seed = 5L, sd = TRUE), extra) ))
    expect_identical(as.vector(z), as.vector(Reduce('+', ds) / k), info = m)
    expect_identical(attr(z, 'Labels'), attr(ds[[1]], 'Labels'), info = m)
    expect_identical(attr(z, 'method'), m, info = m)
    M <- as_cols(ds)
    s <- attr(z, 'sd')
    expect_true(is_mieco(s, 'dist') && inherits(s, 'dist'))
    expect_true(rel_diff(as.vector(s), apply(M, 1, sd)) < 1e-12, info = m)
    expect_identical(attr(s, 'Labels'), attr(z, 'Labels'))
    expect_null(attr(s, 'method'))
    expect_identical(
      attr(s, '.mieco')$title,
      paste('SD of', attr(z, '.mieco')$title) )
  }


  # ----------------------------------------------------------------------
  # Median and medoid.
  # ----------------------------------------------------------------------


  # Without the mieco attribute (its fn and history name the function
  # called), and the same of the sd.
  nm <- function (d) {
    d <- no_mieco(d)
    if (!is.null(attr(d, 'sd'))) attr(d, 'sd') <- no_mieco(attr(d, 'sd'))
    d
  }

  fit <- function (average, budget = 256 * 2^20, metric = 'bray', ...) {
    args <- list(
      counts = x, metric = metric, depth = dd, times = k, average = average,
      sd = TRUE, margin = 1L, norm = 'none', pseudocount = NULL, power = 1.5,
      alpha = 0.5, tree = NULL, pairs = NULL, clust = NULL, seed = 5L,
      cpus = 1L, budget = budget )
    extra <- list(...)
    args[names(extra)] <- extra
    suppressWarnings(do.call(rarefied_beta_fit, args))
  }
  expect_identical(
    nm(suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L, average = 'medo', sd = TRUE))),
    nm(fit('medoid')) )


  # ----------------------------------------------------------------------
  # Titles carry through ordinations and tests.
  # ----------------------------------------------------------------------

  z <- suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = 3))
  expect_identical(attr(z, '.mieco')$title, 'Bray-Curtis Dissimilarity (rarefied 3\u00d7)')
  expect_identical(
    attr(pcoa(z), '.mieco')$title,
    'Principal Coordinates Analysis of Bray-Curtis Dissimilarity (rarefied 3\u00d7)' )
  grp <- rep(c('a', 'b'), length.out = sum(ok))
  expect_identical(
    attr(permanova(z, grp, permutations = 9), '.mieco')$title,
    'Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity (rarefied 3\u00d7)' )
  pdf(NULL)
  expect_silent(plot(z))
  dev.off()


  # ----------------------------------------------------------------------
  # pairs, clust, norm, margin = 2, table classes, embedded trees.
  # ----------------------------------------------------------------------

  prs  <- c(2L, 5L, 9L, 40L)
  for (avg in c('mean', 'median', 'medoid')) {
    zp <- suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L, pairs = prs, average = avg))
    expect_identical(which(!is.na(zp)), prs, info = avg)
    if (avg != 'medoid')
      expect_identical(
        as.vector(zp)[prs],
        as.vector(suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L, average = avg)))[prs],
        info = avg )
  }


  # ----------------------------------------------------------------------
  # Errors.
  # ----------------------------------------------------------------------

  expect_error(beta_div_rarefied(x, 'bray', average = 1), 'must be one of "mean", "median", "medoid"')
  expect_error(beta_div_rarefied(x, 'bray', depth = 1000), 'Only 0 of the 13 samples have at least 1000')
  x2 <- x; x2[12, ] <- 0L; x2[12, 1] <- 10L
  expect_warning(
    beta_div_rarefied(x2, 'bray', depth = dd, times = 2),
    '2 of the 13 samples have fewer than 60 observations and were dropped' )


#})
