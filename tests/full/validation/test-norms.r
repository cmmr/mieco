# (Validation tier. The build tier's tests/full/build/test-norms.r has the rest.)


# list_norms() and match_norm(): the registry of `norm` choices.

df <- list_norms()

# Every id but 'none' is one normalize() takes.
set.seed(3)
x <- matrix(rpois(6 * 12, 20) + 2, 6, 12, dimnames = list(paste0('s', 1:6), paste0('f', 1:12)))



# The record of normalizations, and its gate (?mieco_norm). ====

rec  <- function (m) attr(m, '.mieco', exact = TRUE)$norm
gate <- function (expr) expect_error(expr, class = 'mieco_norm_error')

set.seed(4)
cnt <- matrix(rpois(8 * 10, 30), 8, 10, dimnames = list(paste0('s', 1:8), paste0('f', 1:10)))
cnt[1, 2] <- 0

# normalize(): its id, after what the table recorded; nothing for 'none'.
for (id in setdiff(df$id, 'none')) {
  r <- suppressWarnings(normalize(cnt, id, cpus = 1))
  expect_identical(rec(r), id, info = id)
  expect_identical(class(r), c('mieco', 'matrix', 'array'), info = id)
  expect_identical(attr(r, '.mieco')$kind, 'table', info = id)
  expect_identical(attr(r, '.mieco')$fn, 'normalize', info = id)
  expect_identical(dimnames(r), dimnames(cnt), info = id)
}

# Sparse tables keep their class, and get the record.
if (requireNamespace('Matrix', quietly = TRUE)) {
  sp <- Matrix::Matrix(cnt, sparse = TRUE)
  rs <- rarefy(sp, depth = 100, cpus = 1)
  expect_inherits(rs, 'dgCMatrix')
  expect_true(methods::validObject(rs))
  expect_identical(rec(rs), 'rarefy')
  ps <- normalize(rs, 'percent', cpus = 1)
  expect_inherits(ps, 'dgCMatrix')
  expect_identical(rec(ps), c('rarefy', 'percent'))
  expect_identical(dimnames(ps), dimnames(cnt))
  gate(rarefy(ps, cpus = 1))
  hs <- normalize(sp, 'hellinger', cpus = 1)
  gate(normalize(hs, 'hellinger', cpus = 1))
  expect_identical(rec(normalize(methods::as(sp, 'TsparseMatrix'), 'chord', cpus = 1)), 'chord')
  de <- normalize(Matrix::Matrix(cnt, sparse = FALSE), 'percent', cpus = 1)
  expect_inherits(de, 'dgeMatrix')
  expect_identical(rec(de), 'percent')
  gate(normalize(de, 'css', cpus = 1))
  expect_identical(attr(bray(ps, cpus = 1), '.mieco')$norm, c('rarefy', 'percent'))
}
