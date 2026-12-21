# (Validation tier. The build tier's tests/full/build/test-beta_div.r has the rest.)

#test_that("beta diversity", {
  
  
  # # Hand columns to an abdiv function in pairs.
  # abdiv        <- function (x, metric, ...) apply(combn(seq_len(nrow(x)), 2), 2L, \(i) do.call(`::`, list('abdiv', metric))(x[i[1],], x[i[2],], ...))
  # parallelDist <- function (x, metric, ...) as.vector(parallelDist::parallelDist(x, metric, ...))
  # philentropy  <- function (x, metric, ...) suppressMessages(as.vector(as.dist(philentropy::distance(x, metric, ...))))
  # vegan        <- function (x, metric, ...) as.vector(vegan::vegdist(x, metric, ...))
  
  
  
  # beta_div wrapper ====
  


  # Aitchison vs hand-computed CLR + Euclidean ====
  # Regression: 2.3.1 and earlier returned NaN when there were no
  # zeros, and truncated non-integer pseudocounts (0.5 -> 0).

  hand_clr <- function (x, pseudocount = 0, margin = 1L) {
    if (margin == 2L) x <- t(x)
    clr <- log(x + pseudocount)
    clr - rowMeans(clr)
  }
  hand_aitchison <- function (...) as.vector(dist(hand_clr(...)))

  # Sparse input
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_equal(
      current = as.vector(aitchison(Matrix::Matrix(counts, sparse = TRUE), pseudocount = 0.5)),
      target  = hand_aitchison(counts, 0.5) )
  }

#})
