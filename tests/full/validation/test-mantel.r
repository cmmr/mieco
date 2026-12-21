# (Validation tier. The build tier's tests/full/build/test-mantel.r has the rest.)

#test_that("mantel", {

  ex <- readRDS('../expected/mantel.rds')
  x  <- ex$x
  n  <- attr(x, 'Size')


  # The statistic is stats::cor() of the distances, for every method, with
  # and without ties (dist(age) is heavily tied). ====


  # Kendall, both counting paths: a target with more than 4096 distinct
  # values (merge sort), and an x with ties within its tie groups.
  set.seed(2)
  m  <- 100
  xb <- dist(round(rnorm(m), 1))      # many ties
  yb <- dist(rnorm(m))                # no ties
  zb <- dist(sample(1:4, m, TRUE))    # few values
  for (pair in list(list(xb, yb), list(yb, xb), list(xb, zb), list(yb, zb))) {
    expect_equal(
      mantel(pair[[1]], pair[[2]], method = 'kendall', permutations = 0)$statistic[["r"]],
      stats::cor(as.vector(pair[[1]]), as.vector(pair[[2]]), method = 'kendall'),
      tolerance = 1e-12 )
  }



  # Each permutation relabels dm's samples, as in vegan. ====

  set.seed(3)
  perms <- t(replicate(5, sample(n)))


  # Inputs: matched by sample name; numeric vectors; matrices. ====

  shf <- sample(n)



  # -----------------------------------------------------------------------
  # Inputs at the edges: overflowing differences, duplicate names, tiny
  # distances, and Kendall's tau with more distinct distances than its
  # small-alphabet counter takes.
  # -----------------------------------------------------------------------

  set.seed(1)
  xy6 <- matrix(stats::runif(12), 6, dimnames = list(letters[1:6], NULL))

  # 4,950 distinct distances among 100 samples.
  set.seed(2)
  big <- stats::dist(matrix(stats::runif(200), 100))
  yb  <- stats::dist(matrix(stats::runif(200), 100))
  kb  <- mantel(big, yb, method = 'kendall', permutations = 3, cpus = 1)
  expect_equal(kb$statistic[[1]], stats::cor(as.vector(big), as.vector(yb), method = 'kendall'), tolerance = 1e-12)

#})
