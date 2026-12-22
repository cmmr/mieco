# (Build tier. The validation tier's tests/full/validation/test-rarefied_diversity.r has the rest.)

#test_that("rarefied diversity", {

  # beta_div_rarefied() and alpha_div_rarefied(): every average is rebuilt
  # from mieco's own rarefy() + beta_div() / alpha_div(), and the mean is
  # compared with vegan::avgdist() (data-raw/expected/rarefied_diversity.r).

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  set.seed(11)
  x <- matrix(
    rpois(13 * 25, rep(rexp(25, 1 / 6), each = 13)), 13, 25,
    dimnames = list(sprintf('S%02d', 1:13), sprintf('F%02d', 1:25)) )
  x[13, ] <- 0L
  x[13, 1:3] <- 5L                 # 15 observations: dropped at depth 60
  x[1:12, 1] <- x[1:12, 1] + 40L   # every other sample has at least 60
  dd <- 60L

  k <- 7L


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


  # ----------------------------------------------------------------------
  # Titles carry through ordinations and tests.
  # ----------------------------------------------------------------------

  pdf(NULL)
  dev.off()


  # ----------------------------------------------------------------------
  # pairs, clust, norm, margin = 2, table classes, embedded trees.
  # ----------------------------------------------------------------------

  full <- suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L))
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
  expect_identical(as.vector(full)[prs], as.vector(suppressWarnings(
    beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L, pairs = prs)))[prs])
  expect_error(
    suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = 2, pairs = 67)),
    'between 1 and 66' )

  # margin = 2, and every table class: the same result.
  classes <- list(
    dgC  = function (m) as(m, 'CsparseMatrix'),
    dgT  = function (m) as(m, 'TsparseMatrix'),
    slam = slam::as.simple_triplet_matrix )
  for (avg in c('mean', 'median', 'medoid')) {
    zb <- nm(suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = k, seed = 5L, average = avg, sd = TRUE)))
    ab <- nm(suppressWarnings(alpha_div_rarefied(x, 'shannon', depth = dd, times = k, seed = 5L, average = if (avg == 'medoid') 'mean' else avg)))
    expect_identical(
      nm(suppressWarnings(beta_div_rarefied(t(x), 'bray', depth = dd, times = k, seed = 5L, average = avg, sd = TRUE, margin = 2))),
      zb, info = avg )
    for (cl in names(classes)) {
      for (margin in 1:2) {
        m <- classes[[cl]](if (margin == 1L) x else t(x))
        expect_identical(
          nm(suppressWarnings(beta_div_rarefied(m, 'bray', depth = dd, times = k, seed = 5L, average = avg, sd = TRUE, margin = margin))),
          zb, info = paste(cl, margin, avg) )
        expect_identical(
          nm(suppressWarnings(alpha_div_rarefied(m, 'shannon', depth = dd, times = k, seed = 5L, average = if (avg == 'medoid') 'mean' else avg, margin = margin))),
          ab, info = paste(cl, margin, avg) )
      }
    }
  }


  # ----------------------------------------------------------------------
  # Errors.
  # ----------------------------------------------------------------------

  expect_error(beta_div_rarefied(x, 'bray', depth = 0), 'single whole number of at least 1')
  expect_error(beta_div_rarefied(x, 'bray', depth = c(50, 60)), 'use rarefy')
  expect_error(beta_div_rarefied(x, 'bray', average = 1), 'must be one of "mean", "median", "medoid"')
  expect_error(beta_div_rarefied(x, 'bray', average = 'me'), 'matches several')
  expect_error(beta_div_rarefied(x, 'bray', sd = NA), '`sd` must be TRUE or FALSE')
  expect_error(beta_div_rarefied(x, 'bray', depth = 1000), 'Only 0 of the 13 samples have at least 1000')
  expect_error(
    suppressWarnings(beta_div_rarefied(x, 'bray', depth = max(rowSums(x)))),
    'at least two are needed' )
  expect_error(alpha_div_rarefied(x, 'shannon', depth = 1000), 'at least one is needed')

  # sd = TRUE for alpha diversity; one draw (no sd); clustered distances
  # with their sd in the same order; the default depth; unnamed samples.
  sa <- suppressWarnings(alpha_div_rarefied(x, 'shannon', depth = dd, times = 3, seed = 5L, sd = TRUE))
  expect_identical(names(attr(sa, 'sd')), names(sa))
  s1 <- suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = 1, seed = 5L, sd = TRUE))
  expect_true(all(is.na(attr(s1, 'sd'))))
  sc <- suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = 2, seed = 5L, sd = TRUE, clust = 'average'))
  expect_identical(attr(attr(sc, 'sd'), 'order'), attr(sc, 'order'))
  expect_true(is.numeric(attr(suppressMessages(suppressWarnings(alpha_div_rarefied(x, 'shannon', times = 2, seed = 5L))), 'depth')))
  x0 <- unname(x); x0[1, ] <- 0L; x0[1, 1] <- 1L
  expect_true(1L %in% attr(suppressWarnings(alpha_div_rarefied(x0, 'shannon', depth = dd, times = 2)), 'dropped'))
  # A table with no pair left to compute: none asked for.
  expect_true(all(is.na(suppressWarnings(beta_div_rarefied(x, 'bray', depth = dd, times = 2, average = 'median', pairs = integer(0))))))
  x2 <- x; x2[12, ] <- 0L; x2[12, 1] <- 10L
  expect_warning(
    beta_div_rarefied(x2, 'bray', depth = dd, times = 2),
    '2 of the 13 samples have fewer than 60 observations and were dropped' )

# Row medians (C_row_medians(), which the rarefied averages use) as
# apply(M, 1, median) gives them, with an odd and an even number of draws.
M <- matrix(c(3, 1, 2, 9, 5, 4, 8, 6, 7, 0, 2, 1), 3)
for (k in 3:4) expect_identical(.Call(C_row_medians, M[, seq_len(k), drop = FALSE], 1L), apply(M[, seq_len(k), drop = FALSE], 1, stats::median))

#})
