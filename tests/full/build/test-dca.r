# (Build tier. The validation tier's tests/full/validation/test-dca.r has the rest.)

#test_that("dca", {

source('../figure_parts.r', local = TRUE)

  # Inputs and vegan::decorana()'s results, written by data-raw/expected/dca.r.
  ref  <- readRDS(file.path('..', 'expected', 'dca.rds'))
  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }
  plain <- function (x) unclass(x)[, , drop = FALSE]

  x    <- case('dune')$counts
  ord  <- dca(x, cpus = 1)


  # Result format. ====

  expect_true(is.matrix(ord) && is.double(ord))
  expect_identical(class(ord), c('mieco', 'matrix', 'array'))
  expect_identical(
    names(attributes(no_mieco(ord))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'axis_lengths', 'loadings',
      'dispersion', 'origin', 'weights', 'class') )
  expect_identical(dimnames(ord), list(rownames(x), c('DCA1', 'DCA2', 'DCA3')))
  expect_identical(attr(ord, 'method'), 'dca')
  expect_identical(attr(ord, 'prop'), rep(NA_real_, 3))
  expect_identical(names(attr(ord, 'axis_lengths')), colnames(ord))
  expect_identical(dimnames(attr(ord, 'loadings')), list(colnames(x), colnames(ord)))
  expect_identical(attr(ord, '.mieco')$title, 'Detrended Correspondence Analysis')
  expect_identical(attr(ord, '.mieco')$plots, c('scatter', 'rank'))
  expect_true(grepl('Hill & Gauch 1980', methods_text(ord)[['text']], fixed = TRUE))


  # The same as decorana(), signs and all. ====

  for (nm in c('dune', 'dune, downweighted', 'empty segments')) {
    cs <- case(nm)
    o  <- do.call(dca, c(list(cs$counts, n_axes = 4, cpus = 1), cs$args))
    expect_true(max(abs(plain(o) - cs$sites)) < 1e-5, info = nm)
    expect_true(max(abs(attr(o, 'loadings') - cs$species)) < 3e-5, info = nm)
    expect_true(max(abs(attr(o, 'eig') - cs$decorana)) < 1e-9, info = nm)
    expect_true(max(abs(attr(o, 'dispersion') - cs$evals)) < 1e-6, info = nm)
    expect_true(max(abs(attr(o, 'axis_lengths') - cs$lengths)) < 1e-5, info = nm)
    expect_true(max(abs(attr(o, 'origin') - cs$origin)) < 1e-5, info = nm)
    if (is.null(cs$v)) expect_null(attr(o, 'downweights'), info = nm)
    else expect_equal(attr(o, 'downweights'), cs$v, check.attributes = FALSE, tolerance = 1e-8, info = nm)
  }


  # What the attributes mean. ====

  r <- rowSums(x) / sum(x)
  f <- colSums(x) / sum(x)
  u <- attr(ord, 'loadings')
  expect_equal(attr(ord, 'weights'), r, tolerance = 1e-12)
  expect_equal(plain(ord), (x / rowSums(x)) %*% u, tolerance = 1e-10)
  expect_true(max(abs(colSums(r * plain(ord)))) < 1e-12)
  expect_equal(attr(ord, 'axis_lengths'), apply(plain(ord), 2, function (y) diff(range(y))), tolerance = 1e-12)
  expect_equal(attr(ord, 'origin'), -apply(plain(ord), 2, min), tolerance = 1e-12)
  expect_equal(
    attr(ord, 'dispersion'),
    colSums(r * plain(ord) ^ 2) / colSums(f * sweep(u, 2, colSums(f * u)) ^ 2), tolerance = 1e-10 )

  # Without rescaling, the first axis is ca()'s, scaled so that the variance
  # of the species' scores within samples is 1.
  o0 <- dca(x, n_rescales = 0, n_axes = 1, cpus = 1)
  c1 <- ca(x, n_axes = 1, cpus = 1)
  expect_equal(attr(o0, 'eig'), attr(c1, 'eig'), tolerance = 1e-10)
  expect_equal(unname(attr(o0, 'dispersion')), attr(c1, 'eig'), tolerance = 1e-10)
  expect_equal(abs(cor(o0[, 1], c1[, 1])), 1, tolerance = 1e-10)
  expect_equal(
    sum(x * (outer(o0[, 1], attr(o0, 'loadings')[, 1], '-')) ^ 2) / sum(x), 1, tolerance = 1e-10 )

  # Axes don't depend on how many are asked for.
  expect_identical(plain(dca(x, n_axes = 2, cpus = 1)), plain(ord)[, 1:2])


  # print(), as.data.frame(), plots. ====

  out <- capture.output(print(ord))
  expect_true(any(grepl('Gradient lengths: 3.70, 3.12, 1.30 SD', out, fixed = TRUE)))
  expect_false(any(grepl('% of variance', out, fixed = TRUE)))

  ax <- as.data.frame(ord, part = 'axes')
  expect_identical(names(ax), c('axis', 'eigenvalue', 'proportion', 'dispersion', 'length'))
  expect_identical(ax$length, unname(attr(ord, 'axis_lengths')))
  expect_identical(names(as.data.frame(ca(x, cpus = 1), part = 'axes')), c('axis', 'eigenvalue', 'proportion'))
  expect_identical(dim(as.data.frame(ord, part = 'loadings')), c(ncol(x), 4L))

  pdf(NULL)
  grp <- rep(c('a', 'b'), length.out = nrow(x))
  expect_silent(plot_scatter(ord, grp, ellipses = 'sd', spiders = TRUE))
  expect_silent(plot_scatter(dca(x, downweight = TRUE, cpus = 1)))
  expect_silent(plot_rank(ord))
  expect_error(plot_scatter(ord, scaling = 1), 'not dca()', fixed = TRUE)
  dev.off()

  # Species are drawn where they are, as points.
  sc <- ord_scaled(ord, c(1, 2), n_load = 5)
  expect_identical(sc$style, 'points')
  expect_equal(sc$cols, u[rownames(sc$cols), 1:2], check.attributes = FALSE)
  expect_identical(ord_subtitle(ord), 'Gradient lengths = 3.70, 3.12, 1.30 SD')


  # Table types, the wrapper, and arguments. ====

  expect_identical(count_ord(x, 'decorana', cpus = 1), ord)
  expect_identical(count_ord(x, 'dca', seed = 3L, cpus = 1), ord)  # seed is dropped
  expect_identical(no_mieco(dca(t(x), margin = 2, cpus = 1)), no_mieco(ord))
  expect_equal(dca(x / 7, cpus = 1), ord, tolerance = 1e-9)
  if (requireNamespace('slam', quietly = TRUE))
    expect_equal(dca(slam::as.simple_triplet_matrix(x), downweight = TRUE, cpus = 1),
                 dca(x, downweight = TRUE, cpus = 1), tolerance = 1e-9)

  expect_error(dca(x, n_axes = 0),          '`n_axes`')
  expect_error(dca(x, n_segments = 9),      '`n_segments` must be a whole number from 10 to 46.')
  expect_error(dca(x, n_segments = 47),     '`n_segments`')
  expect_error(dca(x, n_rescales = -1),     '`n_rescales` must be a whole number from 0 to 20.')
  expect_error(dca(x, n_rescales = 1.5),    '`n_rescales`')
  expect_error(dca(x, downweight = NA),     '`downweight` must be TRUE or FALSE.')
  expect_error(dca(x, cpus = 0),            '`cpus`')
  bad <- x; bad[3, ] <- 0
  expect_error(dca(bad), '1 sample with no observations \\(all zero\\), which DCA cannot place: 3')
  bad <- x; bad[1, 1] <- -1
  expect_error(dca(bad), 'negative')
  expect_silent(mieco_check('dca', list(n_segments = 30, n_rescales = 0, downweight = TRUE)))
  expect_error(mieco_check('dca', list(n_segments = 5)), '`n_segments`')


  # Threads: 104 samples and more give the same results for any number. ====

  expect_identical(suppressWarnings(dca(big_mtx, cpus = 1)), suppressWarnings(dca(big_mtx, cpus = 2)))


  # Slow convergence: noise alone, whose eigenvalues are close together, for
  # which the solver restarts. The first axis is still ca()'s. ====

  set.seed(4)
  y2 <- matrix(rpois(300 * 200, 2), 300)
  o2 <- dca(y2, n_axes = 3, cpus = 1)
  c2 <- ca(y2, n_axes = 1, cpus = 1)
  expect_equal(attr(o2, 'eig')[[1]], attr(c2, 'eig'), tolerance = 1e-10)
  expect_true(all(diff(attr(o2, 'eig')) < 0))
  expect_equal(plain(o2), (y2 / rowSums(y2)) %*% attr(o2, 'loadings'), tolerance = 1e-9)


  # Edge cases. ====

  # A feature with no observations changes nothing.
  oz <- dca(cbind(x, Zero = 0), cpus = 1)
  expect_true(all(attr(oz, 'loadings')['Zero', ] == 0))
  expect_equal(plain(oz), plain(ord), tolerance = 1e-10)
  oz <- dca(cbind(x, Zero = 0), downweight = TRUE, cpus = 1)
  expect_identical(attr(oz, 'downweights')[['Zero']], 0)

  # Few samples: those with a segment to themselves are left without a trend
  # to follow, so there are fewer axes than n - 1.
  expect_warning(o4 <- dca(mieco::ex_counts, cpus = 1), '`n_axes` reduced from 3 to 2: the other axes show no variation')
  expect_identical(colnames(o4), c('DCA1', 'DCA2'))
  o2 <- dca(x[1:2, ], cpus = 1)
  expect_identical(dim(o2), c(2L, 1L))
  o1 <- dca(x[1, , drop = FALSE], cpus = 1)
  expect_identical(dim(o1), c(1L, 0L))
  expect_identical(length(attr(o1, 'axis_lengths')), 0L)
  expect_identical(unname(attr(dca(x[1, , drop = FALSE], downweight = TRUE), 'downweights')), rep(1, ncol(x)))
  expect_error(dca(x[1, , drop = FALSE] * 0), 'which DCA cannot place')
  expect_warning(oc <- dca(matrix(1, 5, 3), cpus = 1), 'The result has no axes')
  expect_identical(dim(oc), c(5L, 0L))

  # Two features have one axis between them.
  expect_warning(o3 <- dca(x[1:8, c('Lolipere', 'Poatriv')] + 1, cpus = 1), '`n_axes` reduced from 3 to 1')

  # Samples in groups that share no features: the first axis tells them
  # apart, and has no length.
  sp <- matrix(0, 12, 60)
  sp[1:6, 1:30]   <- x[1:6, ] + 1
  sp[7:12, 31:60] <- x[12:17, ] + 1
  expect_warning(os <- dca(sp, n_axes = 2, cpus = 1), 'DCA1 only separates groups of samples that share no features')
  expect_equal(attr(os, 'eig')[[1]], 1, tolerance = 1e-10)
  expect_true(is.na(attr(os, 'axis_lengths')[[1]]))
  expect_true(diff(range(os[1:6, 1])) < 1e-9 && diff(range(os[7:12, 1])) < 1e-9)
  expect_true(is.finite(attr(os, 'axis_lengths')[[2]]))

  # Samples of a single feature, alone at the end of the axis: the same
  # in any units.
  cs <- case('a sample of one species')
  o1 <- dca(cs$counts, cpus = 1)
  expect_true(max(abs(plain(o1) - cs$sites[, 1:3])) < 1e-5)
  expect_equal(plain(dca(cs$counts / sum(cs$counts), cpus = 1)), plain(o1), tolerance = 1e-8)

  # A sample midway along a symmetric gradient is on the edge of two
  # segments, whichever way it is rounded.
  sy <- outer(1:21, 1:21, function (i, j) round(100 * exp(-(i - j) ^ 2 / 18)))
  oy <- dca(sy, n_axes = 1, cpus = 1)
  expect_true(all(diff(oy[, 1]) > 0) || all(diff(oy[, 1]) < 0))
  expect_true(attr(oy, 'axis_lengths')[[1]] > 3)


  # The same with R's garbage collector running at every allocation: the
  # products' scratch outlives the memory that each axis releases. ====

  gc_x <- outer(1:40, 1:40, function (i, j) (7 * i + 11 * j + i * j) %% 13 * ((3 * i + 5 * j) %% 7 < 3))
  gc_f <- function (torture) {
    if (torture) { gctorture(TRUE); on.exit(gctorture(FALSE)) }
    .Call(C_dca, gc_x, 1L, 3L, 26L, 4L, FALSE, 1L)
  }
  expect_identical(gc_f(TRUE), gc_f(FALSE))

#})
