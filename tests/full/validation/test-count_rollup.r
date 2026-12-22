# (Validation tier. The build tier's tests/full/build/test-count_rollup.r has the rest.)

# count_rollup(): features summed into groups.


# A plain double matrix, without the result's class and record.
plain <- function (x) {
  x <- as.matrix(x)
  attr(x, '.mieco') <- NULL
  x <- unclass(x)
  storage.mode(x) <- 'double'
  x
}
#})


#test_that("objects and sparse classes", {

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  set.seed(1)
  x <- matrix(rpois(30 * 50, 2) * rbinom(30 * 50, 1, 0.4), 30, 50,
    dimnames = list(paste0('S', 1:30), paste0('F', 1:50)) )
  g      <- sample(c('b', 'A', 'c', NA, 'a'), 50, TRUE)

  # Sparse results store no zeros.
  res <- count_rollup(as(x, 'CsparseMatrix'), g)
  expect_true(all(res@x != 0))

  # An rbiom object (as validate_counts() reads one): its dgCMatrix of
  # OTUs x samples, rolled up with the samples in rows, as mieco's
  # functions take a table by default.
  ex  <- readRDS('../expected/count_rollup.rds')
  b   <- structure(list(counts = as(ex$counts, 'CsparseMatrix')), class = 'rbiom')
  res <- count_rollup(b, ex$groups$Phylum)
  expect_inherits(res, 'dgCMatrix')
  ref <- ex$sums$Phylum
  storage.mode(ref) <- 'double'
  expect_identical(plain(res), t(ref))
  # The matrix itself keeps its orientation (margin = 2).
  expect_identical(plain(count_rollup(as(ex$counts, 'CsparseMatrix'), ex$groups$Phylum, margin = 2)), ref)
#})
