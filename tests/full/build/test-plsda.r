# (Build tier. The validation tier's tests/full/validation/test-plsda.r has the rest.)

#test_that("plsda", {

  # Inputs and reference results, written by data-raw/expected/plsda.r.
  ref <- readRDS(file.path('..', 'expected', 'plsda.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...)
    plsda(counts, cs$groups, norm = cs$norm, pseudocount = cs$pseudocount,
          scale = cs$scale, n_axes = cs$k, cpus = cpus, ...)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }



  # Identical for any number of threads. ====

  for (nm in c('big_site', 'dune_clr')) {
    cs  <- case(nm)
    one <- fit_case(cs, cpus = 1)
    for (cpus in unique(c(2L, max_cpus)))
      expect_identical(fit_case(cs, cpus = cpus), one, info = paste(nm, cpus))
  }



  # The result. ====

  cs  <- case('dune_mgmt')
  ord <- fit_case(cs)
  lev <- levels(cs$groups)

  expect_identical(class(ord), c('mieco', 'matrix', 'array'))
  expect_identical(
    names(attributes(no_mieco(ord))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'loadings', 'weights',
      'y_loadings', 'vip', 'groups', 'centroids', 'class') )
  expect_identical(attr(ord, 'method'), 'plsda')
  expect_identical(dimnames(attr(ord, 'loadings')), list(colnames(cs$counts), colnames(ord)))
  expect_identical(dimnames(attr(ord, 'weights')),  list(colnames(cs$counts), colnames(ord)))
  expect_identical(dimnames(attr(ord, 'vip')),      list(colnames(cs$counts), colnames(ord)))
  expect_identical(dimnames(attr(ord, 'y_loadings')), list(lev, colnames(ord)))
  expect_identical(dimnames(attr(ord, 'centroids')),  list(lev, colnames(ord)))
  expect_identical(unname(attr(ord, 'groups')), cs$groups)
  expect_identical(names(attr(ord, 'groups')), rownames(cs$counts))

  # Unit weights; orthogonal scores; each score flipped so that its largest
  # absolute value is positive.
  expect_equal(unname(colSums(attr(ord, 'weights')^2)), rep(1, 3), tolerance = 1e-12)
  tt <- crossprod(unclass(ord)[, ])
  expect_equal(tt[upper.tri(tt)], rep(0, 3), tolerance = 1e-10)
  expect_true(all(apply(unclass(ord)[, ], 2, function (v) v[which.max(abs(v))] > 0)))

  # Centroids: the mean score of each group.
  expect_equal(
    attr(ord, 'centroids'),
    as.matrix(stats::aggregate(unclass(ord)[, ], list(cs$groups), mean)[, -1]),
    check.attributes = FALSE, tolerance = 1e-12 )

  # Mean squared VIP is 1.
  expect_equal(unname(colMeans(attr(ord, 'vip')^2)), rep(1, 3), tolerance = 1e-12)

  print_out <- capture.output(print(ord))
  expect_true(any(grepl('^# A matrix: 20 samples . 3 axes$', print_out)))
  expect_true(any(grepl('^# % of variance: ', print_out)))


  # Groups given as a column of `data`, a factor, characters, numbers, or
  # through count_ord(): all the same.
  meta <- data.frame(row.names = rownames(cs$counts), mgmt = cs$groups, num = as.integer(cs$groups))
  expect_identical(no_mieco(plsda(cs$counts, 'mgmt', meta, n_axes = 3, cpus = 1)), no_mieco(ord))
  expect_identical(plsda(cs$counts, meta$mgmt, n_axes = 3, cpus = 1), ord)
  expect_identical(no_mieco(count_ord(cs$counts, 'plsda', 'mgmt', meta, n_axes = 3, cpus = 1)), no_mieco(ord))
  by_chr <- plsda(cs$counts, as.character(cs$groups), n_axes = 3, cpus = 1)
  expect_equal(unclass(by_chr)[, ], unclass(ord)[, ])
  by_num <- plsda(cs$counts, 'num', meta, n_axes = 3, cpus = 1)
  expect_equal(unclass(by_num)[, ], unclass(ord)[, ])
  expect_identical(levels(attr(by_num, 'groups')), c('1', '2', '3', '4'))

  # Metadata rows are matched by name.
  shuffled <- meta[rev(seq_len(nrow(meta))), , drop = FALSE]
  expect_identical(no_mieco(plsda(cs$counts, 'mgmt', shuffled, n_axes = 3, cpus = 1)), no_mieco(ord))

  # Unused factor levels are dropped.
  extra <- factor(cs$groups, levels = c(lev, 'unused'))
  expect_identical(plsda(cs$counts, extra, n_axes = 3, cpus = 1), ord)

  # Default: two components.
  expect_identical(colnames(plsda(cs$counts, cs$groups, cpus = 1)), c('PLSDA1', 'PLSDA2'))
  expect_equal(unclass(plsda(cs$counts, cs$groups, cpus = 1))[, ], unclass(ord)[, 1:2])


  # Constant features with scale = TRUE: left out (weights, loadings and VIP
  # of 0), and the rest as without them.
  cs2 <- case('dune_const')
  ord2 <- fit_case(cs2)
  expect_identical(unname(attr(ord2, 'weights')[c('Const', 'Zero'), ]),  matrix(0, 2, 3))
  expect_identical(unname(attr(ord2, 'loadings')[c('Const', 'Zero'), ]), matrix(0, 2, 3))
  expect_identical(unname(attr(ord2, 'vip')[c('Const', 'Zero'), ]),      matrix(0, 2, 3))
  expect_equal(unclass(ord2)[, ], unclass(ord)[, ], tolerance = 1e-12)
  expect_equal(attr(ord2, 'trace'), attr(ord, 'trace'), tolerance = 1e-12)
  # VIP counts every feature, so the others' rise by sqrt(32 / 30).
  expect_equal(attr(ord2, 'vip')[colnames(cs$counts), ], attr(ord, 'vip') * sqrt(32 / 30), tolerance = 1e-12)



  # Edge cases. ====

  m <- matrix(c(1, 5, 2, 8, 3, 1, 4, 0, 2, 7, 6, 5), 4, 3, dimnames = list(LETTERS[1:4], c('x', 'y', 'z')))

  # Two samples, two groups: one component.
  o <- plsda(m[1:2, ], c('a', 'b'), n_axes = 3, cpus = 1)
  expect_identical(dim(o), c(2L, 1L))
  expect_equal(attr(o, 'prop'), 1)
  expect_equal(attr(o, 'vip')[, 1], sqrt(3 * attr(o, 'weights')[, 1]^2))

  # A singleton group.
  o <- plsda(m, c('a', 'a', 'b', 'c'), n_axes = 2, cpus = 1)
  expect_identical(dim(o), c(4L, 2L))
  expect_true(all(is.finite(unclass(o))))

  # More components than the table can fit: fewer, with a warning.
  dup <- cbind(x = m[, 'x'], x2 = m[, 'x'] * 2)
  expect_warning(o <- plsda(dup, c('a', 'a', 'b', 'b'), n_axes = 3, cpus = 1), '`n_axes` reduced from 2 to 1')
  expect_identical(ncol(o), 1L)
  expect_equal(attr(o, 'prop'), 1)

  # n_axes is capped at n - 1 and at the number of features, silently.
  expect_identical(ncol(plsda(m, c('a', 'b', 'a', 'b'), n_axes = 10, cpus = 1)), 3L)
  expect_identical(ncol(plsda(m[, 1:2], c('a', 'b', 'a', 'b'), n_axes = 10, cpus = 1)), 2L)

  # One feature.
  o <- plsda(m[, 1, drop = FALSE], c('a', 'b', 'a', 'b'), cpus = 1)
  expect_identical(dim(o), c(4L, 1L))
  expect_equal(unname(attr(o, 'weights')[1, 1]), 1)

  # Every feature constant, with scale = TRUE: no components.
  expect_warning(o <- plsda(matrix(3, 4, 2), c('a', 'b', 'a', 'b'), cpus = 1), '`n_axes` reduced from 2 to 0')
  expect_identical(dim(o), c(4L, 0L))
  expect_identical(attr(o, 'trace'), 0)

  # scale = FALSE: the unscaled table and dummy matrix.
  o <- plsda(m, c('a', 'b', 'a', 'b'), scale = FALSE, n_axes = 2, cpus = 1)
  expect_equal(attr(o, 'trace'), sum(apply(m, 2, stats::var)))
  w1 <- crossprod(scale(m, scale = FALSE), scale(outer(c(1, 2, 1, 2), 1:2, '==') + 0, scale = FALSE))
  w1 <- svd(w1)$u[, 1]
  expect_equal(abs(unname(attr(o, 'weights')[, 1])), abs(w1), tolerance = 1e-12)

  # Unnamed input.
  o <- plsda(unname(m), c('a', 'b', 'a', 'b'), cpus = 1)
  expect_null(rownames(o))
  expect_null(rownames(attr(o, 'loadings')))
  expect_null(names(attr(o, 'groups')))



  # Invalid input. ====

  expect_error(plsda(m),                                   '`groups` is required')
  expect_error(plsda(m, NULL),                             '`groups` is required')
  expect_error(plsda(m, rep('a', 4)),                      'at least two different values')
  expect_warning(plsda(m, c('a', 'b', NA, 'b')), class = 'mieco_na_dropped')
  expect_error(plsda(m, c('a', 'b')),                      'groups')

  # Wrong lengths name `counts`, the table the samples are in, not `dm`.
  expect_error(plsda(m, c('a', 'b')),
               '`groups` has 2 values, but `counts` has 4 samples.', fixed = TRUE)
  expect_error(plsda(m, 'g', data.frame(g = c('a', 'b', 'a'))),
               '`data` has 3 rows, but `counts` has 4 samples.', fixed = TRUE)
  expect_error(plsda(m, 'nope', data.frame(g = 1:4)),      'nope')
  expect_error(plsda(m, c('a', 'b', 'a', 'b'), scale = NA), '`scale` must be TRUE or FALSE')
  expect_error(plsda(m, c('a', 'b', 'a', 'b'), n_axes = 0), '`n_axes` must be a whole number')
  expect_error(plsda(m, c('a', 'b', 'a', 'b'), norm = 'nope'))
  expect_error(plsda(m, c('a', 'b', 'a', 'b'), cpus = 0), 'cpus')
  bad <- m; bad[1, 1] <- NA
  expect_error(plsda(bad, c('a', 'b', 'a', 'b'), cpus = 1), 'must not contain NA')

#})
