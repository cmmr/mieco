# as.data.frame() of mieco results: the corners that test-probes.r's
# tables of every probe result don't reach.

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()
parent.env(fx) <- environment()

local(envir = fx, {

  expect_error(as.data.frame(ord, part = 1), '`part` must be the name of one of the result\'s tables.', fixed = TRUE)
  expect_error(as.data.frame(net, part = 'nope'), 'This result has no part "nope". Its parts: "nodes", "edges", "global".', fixed = TRUE)

  # `optional = TRUE` (as data.frame() asks of a column): the values alone.
  d <- as.data.frame(shan, optional = TRUE)
  expect_identical(dim(d), c(20L, 1L))
  expect_identical(d[[1]], unname(as.vector(unclass(shan))))

  # Rows without names are numbered; a result without its `method` names
  # its value column generically.
  o <- ord; rownames(o) <- NULL
  expect_identical(as.data.frame(o)$sample, as.character(1:20))
  o <- ord; attr(o, 'eig') <- NULL; attr(o, 'prop') <- NULL
  a <- as.data.frame(o, part = 'axes')
  expect_true(all(is.na(a$eigenvalue)) && all(is.na(a$proportion)) && nrow(a) == ncol(ord))
  s <- shan; attr(s, 'method') <- NULL
  expect_identical(names(as.data.frame(s)), c('sample', 'value'))
  l <- alr(counts, denominator = 'F1', cpus = 1L); attr(l, 'method') <- NULL
  expect_identical(dim(as.data.frame(l)), c(20L, 11L))
  # A distance matrix whose method is named like a pair's column.
  m <- dm; attr(m, 'method') <- 'item1'
  expect_identical(names(as.data.frame(m)), c('item1', 'item2', 'distance'))
  # One sample: no pairs.
  m1 <- dm; attr(m1, 'Size') <- 1L; attr(m1, 'Labels') <- 'S1'
  p1 <- as.data.frame(m1)
  expect_identical(nrow(p1), 0L)
  expect_identical(names(p1), c('item1', 'item2', 'bray'))

  # beta_partition_multi(): the value with the draws' means and sds, and the
  # draws.
  b <- beta_partition_multi(counts, n_sites = 5, n_draws = 5, cpus = 1L)
  expect_identical(result_parts(b), c('value', 'draws'))
  v <- as.data.frame(b)
  expect_identical(names(v), c('turnover', 'nestedness', 'total', 'turnover_mean', 'turnover_sd',
                               'nestedness_mean', 'nestedness_sd', 'total_mean', 'total_sd'))
  dr <- as.data.frame(b, part = 'draws')
  expect_identical(names(dr), c('draw', 'turnover', 'nestedness', 'total'))
  expect_identical(dr$draw, 1:5)
})
