# (Build tier. The validation tier's tests/full/validation/test-count_rollup.r has the rest.)

# count_rollup(): features summed into groups.


# A plain double matrix, without the result's class and record.
plain <- function (x) {
  x <- as.matrix(x)
  attr(x, '.mieco') <- NULL
  x <- unclass(x)
  storage.mode(x) <- 'double'
  x
}

# The reference: base R's rowsum() over the features.
by_rowsum <- function (x, g, labels) {
  g   <- ifelse(is.na(g), 'Unassigned', as.character(g))
  ref <- t(rowsum(t(x), g, reorder = FALSE))
  ref <- ref[, labels, drop = FALSE]
  storage.mode(ref) <- 'double'
  ref
}


#test_that("rbiom's taxa_matrix() sums, names and order", {

  ex <- readRDS('../expected/count_rollup.rds')

  for (rank in names(ex$sums)) {
    res <- count_rollup(ex$counts, ex$groups[[rank]], margin = 2)
    ref <- ex$sums[[rank]]
    storage.mode(ref) <- 'double'
    expect_identical(plain(res), ref, info = rank)
  }

  # Matched by name, so the order of `feature_groups` doesn't matter.
  g <- ex$groups$Genus
  o <- rev(seq_along(g))
  expect_identical(
    plain(count_rollup(ex$counts, g[o], margin = 2)),
    plain(count_rollup(ex$counts, g,    margin = 2)) )

  # Same with samples as rows, and for any number of threads.
  expect_identical(
    plain(count_rollup(t(ex$counts), g, cpus = 3)),
    t(plain(count_rollup(ex$counts, g, margin = 2, cpus = 1))) )
#})


#test_that("result class, names and record", {

  g   <- c('x', 'y', 'x', 'z', 'y')
  res <- count_rollup(counts, g)

  expect_identical(class(res), c('mieco', 'matrix', 'array'))
  expect_identical(dimnames(res), list(LETTERS[1:4], c('x', 'y', 'z')))
  expect_identical(plain(res), by_rowsum(counts, g, c('x', 'y', 'z')))
  expect_identical(attr(res, '.mieco')$fn, 'count_rollup')
  expect_identical(attr(res, '.mieco')$kind, 'table')
  expect_null(attr(res, '.mieco')$norm)

  # Each sample keeps its total.
  expect_identical(rowSums(plain(res)), rowSums(counts))

  # Integer counts give doubles; no dimnames give unnamed samples.
  expect_identical(plain(count_rollup(counts_int, g)), plain(res))
  un <- count_rollup(unname(counts), g)
  expect_identical(dimnames(un), list(NULL, c('x', 'y', 'z')))

  # A tree doesn't follow the table.
  x <- counts
  attr(x, 'tree') <- tree
  expect_null(attr(count_rollup(x, g), 'tree'))

  # One group, and one group per feature.
  expect_identical(plain(count_rollup(counts, rep('all', 5))),
                   matrix(rowSums(counts), dimnames = list(LETTERS[1:4], 'all')))
  expect_identical(plain(count_rollup(counts, colnames(counts))), plain(counts))
#})


#test_that("the order of the groups", {

  # Characters: alphabetical, ignoring case (upper case first in a tie),
  # the same in every locale.
  g <- c('beta', 'Alpha', 'alpha', '_x', 'Beta')
  expect_identical(colnames(count_rollup(counts, g)), c('_x', 'Alpha', 'alpha', 'Beta', 'beta'))

  # Numbers: increasing.
  expect_identical(colnames(count_rollup(counts, c(10, 2, 1, 2, 10))), c('1', '2', '10'))
  expect_identical(colnames(count_rollup(counts, c(10L, 2L, 1L, 2L, 10L))), c('1', '2', '10'))

  # Logicals.
  expect_identical(colnames(count_rollup(counts, c(TRUE, FALSE, TRUE, TRUE, FALSE))), c('FALSE', 'TRUE'))

  # Factors: their levels, unused ones included.
  f   <- factor(c('a', 'b', 'a', 'b', 'a'), levels = c('z', 'b', 'a'))
  res <- count_rollup(counts, f)
  expect_identical(colnames(res), c('z', 'b', 'a'))
  expect_identical(unname(plain(res)[, 'z']), rep(0, 4))
  expect_identical(plain(res)[, c('b', 'a')], by_rowsum(counts, f, c('b', 'a')))
#})


#test_that("NA is \"Unassigned\"", {

  g   <- c('x', NA, 'x', NA, 'y')
  res <- count_rollup(counts, g)
  expect_identical(colnames(res), c('x', 'y', 'Unassigned'))
  expect_identical(plain(res), by_rowsum(counts, g, c('x', 'y', 'Unassigned')))

  # Joins a group already called "Unassigned", in its place.
  g2 <- c('x', NA, 'Unassigned', NA, 'z')
  expect_identical(colnames(count_rollup(counts, g2)), c('Unassigned', 'x', 'z'))
  expect_identical(
    unname(plain(count_rollup(counts, g2))[, 'Unassigned']),
    unname(rowSums(counts[, c(2, 3, 4)])) )

  # Numbers and factors: last.
  expect_identical(colnames(count_rollup(counts, c(2, NA, 1, 1, NaN))), c('1', '2', 'Unassigned'))
  expect_identical(
    colnames(count_rollup(counts, factor(c('b', NA, 'a', 'a', 'b')))),
    c('a', 'b', 'Unassigned') )

  # NA in the counts: NA sums.
  x <- counts
  x[2, 2] <- NA
  res <- plain(count_rollup(x, c('x', 'y', 'x', 'y', 'y')))
  expect_true(is.na(res[2, 'y']))
  expect_identical(res[-2, ], by_rowsum(counts, c('x', 'y', 'x', 'y', 'y'), c('x', 'y'))[-2, ])
#})


#test_that("matching feature_groups to the features", {

  # By name, in any order, with extra names allowed.
  g <- c(OTU5 = 'b', OTU4 = 'a', OTU3 = 'b', OTU2 = 'a', OTU1 = 'a', OTU9 = 'c')
  expect_identical(
    plain(count_rollup(counts, g)),
    by_rowsum(counts, c('a', 'a', 'b', 'a', 'b'), c('a', 'b')) )

  # By position when the names don't cover every feature.
  g <- c(OTU1 = 'a', OTU2 = 'a', OTU3 = 'b', OTU4 = 'b', OTU6 = 'b')
  expect_identical(plain(count_rollup(counts, g)), by_rowsum(counts, unname(g), c('a', 'b')))

  expect_error(count_rollup(counts), '`feature_groups` is required')
  expect_error(count_rollup(counts, letters[1:4]), '`feature_groups` has 4 values, but `counts` has 5 features.')
  expect_error(count_rollup(counts, c(a = 1, b = 2)), 'Name its values by feature')
  expect_error(count_rollup(counts, list('a', 'b', 'c', 'd', 'e')), 'must be a vector with one value per feature')
  expect_error(count_rollup(counts, matrix('a', 5, 1)), 'must be a vector with one value per feature')
  expect_error(count_rollup(counts, character(0)), 'must be a vector with one value per feature')
  expect_error(count_rollup(counts, letters[1:5], margin = 3), '`margin` must be 1 or 2')
#})


#test_that("the norm record", {

  g <- c('x', 'y', 'x', 'z', 'y')

  # Rescaled samples can be summed, and keep their record.
  p   <- normalize(counts, 'percent')
  res <- count_rollup(p, g)
  expect_identical(attr(res, '.mieco')$norm, 'percent')
  expect_equal(unname(rowSums(plain(res))), rep(1, 4))

  r <- rarefy(counts, depth = 13, warn = FALSE)
  expect_identical(attr(count_rollup(r, g), '.mieco')$norm, 'rarefy')

  # Sums of logs, square roots, chi-square values and presences can't.
  for (norm in c('clr', 'hellinger', 'chisq', 'binary'))
    expect_error(
      count_rollup(normalize(nz_counts, norm), g),
      class = 'mieco_norm_error', info = norm )

  # The record continues.
  h <- attr(res, '.mieco')$history
  expect_identical(vapply(h, `[[`, '', 'fn'), c('normalize', 'count_rollup'))
#})


#test_that("a rank of an object's taxonomy; explicit zeros", {

  # An rbiom object (a stand-in, with its fields): features by samples, and
  # a taxonomy named by feature.
  tc  <- matrix(1:12, 4, 3, dimnames = list(paste0('F', 1:4), paste0('S', 1:3)))
  tax <- data.frame(Phylum = c('p1', 'p1', 'p2', 'p2'), Genus = c('g1', 'g2', 'g3', 'g4'), row.names = rownames(tc))
  rb  <- structure(list(counts = tc, taxonomy = tax), class = 'rbiom')
  expect_identical(plain(count_rollup(rb, 'phylum')), t(plain(count_rollup(tc, c(F1 = 'p1', F2 = 'p1', F3 = 'p2', F4 = 'p2'), margin = 2))))
  expect_error(count_rollup(rb, 'Order'), 'must name a rank of the taxonomy in `counts` ("Phylum", "Genus"), not "Order"', fixed = TRUE)
  rb$taxonomy <- NULL
  expect_error(count_rollup(rb, 'Phylum'), 'holds no taxonomy', fixed = TRUE)
  rb$taxonomy <- unname(as.matrix(tax))
  colnames(rb$taxonomy) <- names(tax)
  expect_error(count_rollup(rb, 'Phylum'), 'has no feature names', fixed = TRUE)

  # A slam table may store zeros: no zero sums are kept.
  if (requireNamespace('slam', quietly = TRUE)) {
    st <- slam::simple_triplet_matrix(c(1, 1, 2), c(1, 2, 2), c(0, 3, 4), 2, 2, dimnames = list(c('S1', 'S2'), c('F1', 'F2')))
    r  <- count_rollup(st, c(F1 = 'a', F2 = 'b'))
    expect_identical(length(r$v), 2L)
    expect_identical(plain(r), plain(count_rollup(as.matrix(st), c(F1 = 'a', F2 = 'b'))))
  }
#})


#test_that("objects and sparse classes", {

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  set.seed(1)
  x <- matrix(rpois(30 * 50, 2) * rbinom(30 * 50, 1, 0.4), 30, 50,
    dimnames = list(paste0('S', 1:30), paste0('F', 1:50)) )
  g      <- sample(c('b', 'A', 'c', NA, 'a'), 50, TRUE)
  labels <- c('A', 'a', 'b', 'c', 'Unassigned')
  ref    <- by_rowsum(x, g, labels)

  as_class <- function (m, cls) switch(
    cls,
    dgCMatrix = as(m, 'CsparseMatrix'),
    dgTMatrix = as(as(m, 'CsparseMatrix'), 'TsparseMatrix'),
    dgeMatrix = Matrix::Matrix(m, sparse = FALSE),
    slam      = slam::as.simple_triplet_matrix(m) )

  for (cls in c('dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'slam')) {
    for (margin in 1:2) {
      m   <- if (margin == 1) x else t(x)
      obj <- as_class(m, cls)
      res <- count_rollup(obj, g, margin = margin, cpus = 2)
      info <- paste(cls, margin)

      expect_identical(class(res), class(obj), info = info)
      if (isS4(res)) expect_true(methods::validObject(res), info = info)
      expect_identical(attr(res, '.mieco')$fn, 'count_rollup', info = info)

      d <- plain(res)
      if (margin == 2) d <- t(d)
      expect_identical(d, ref, info = info)
    }
  }
#})
