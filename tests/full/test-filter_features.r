# filter_features(): features kept by abundance and prevalence.


# A plain double matrix, without the result's class, record and attributes.
plain <- function (x) {
  x <- as.matrix(x)
  attributes(x) <- attributes(x)[c('dim', 'dimnames')]
  storage.mode(x) <- 'double'
  x
}

# Without the warning that nothing was kept.
quiet <- function (...) suppressWarnings(filter_features(...))

ex  <- readRDS('expected/filter_features.rds')
x   <- ex$counts
props <- x / rowSums(x)

# The calls of a case, applied in turn (two calls: two conditions).
run_calls <- function (tab, calls, ...) {
  for (a in calls) tab <- do.call(quiet, c(list(tab), a, list(...)))
  tab
}


#test_that("the references' rules: microViz, phyloseq / genefilter, microbiome", {

  for (nm in names(ex$cases)) {
    cs  <- ex$cases[[nm]]
    tab <- ex[[cs$table]]
    one <- length(cs$calls) == 1L

    res <- run_calls(tab, cs$calls)
    expect_identical(colnames(res), names(cs$keep)[cs$keep], info = nm)
    if (!is.null(cs$pruned))
      expect_identical(plain(res), plain(cs$pruned), info = nm)

    if (one) {
      keep <- do.call(quiet, c(list(tab, value = 'logical'), cs$calls[[1]]))
      expect_identical(keep, cs$keep, info = nm)
      nms  <- do.call(quiet, c(list(tab, value = 'names'), cs$calls[[1]]))
      expect_identical(nms, names(cs$keep)[cs$keep], info = nm)
      expect_identical(attr(res, 'n_kept'), sum(cs$keep), info = nm)
      expect_identical(attr(res, 'n_dropped'), sum(!cs$keep), info = nm)
    }

    # Samples as columns, and sparse tables (which store no zeros).
    r2 <- run_calls(t(tab), cs$calls, margin = 2L)
    expect_identical(rownames(r2), names(cs$keep)[cs$keep], info = paste(nm, 'margin 2'))
    if (requireNamespace('Matrix', quietly = TRUE)) {
      sp <- methods::as(Matrix::Matrix(tab, sparse = TRUE), 'CsparseMatrix')
      r3 <- run_calls(sp, cs$calls)
      expect_identical(colnames(r3), names(cs$keep)[cs$keep], info = paste(nm, 'dgCMatrix'))
      expect_identical(plain(r3), plain(res), info = paste(nm, 'dgCMatrix'))
      r4 <- run_calls(Matrix::t(sp), cs$calls, margin = 2L)
      expect_identical(rownames(r4), names(cs$keep)[cs$keep], info = paste(nm, 'dgCMatrix margin 2'))
    }
    if (requireNamespace('slam', quietly = TRUE)) {
      r5 <- run_calls(slam::as.simple_triplet_matrix(tab), cs$calls)
      expect_identical(colnames(r5), names(cs$keep)[cs$keep], info = paste(nm, 'slam'))
    }
  }

  # A table of relative abundances: a fraction is the same share of it.
  for (nm in grep('^mv_(owner_d|d0)', names(ex$cases), value = TRUE)) {
    cs <- ex$cases[[nm]]
    expect_identical(do.call(quiet, c(list(props, value = 'logical'), cs$calls[[1]])), cs$keep, info = nm)
    expect_identical(do.call(quiet, c(list(normalize(x, 'percent'), value = 'logical'), cs$calls[[1]])),
                     cs$keep, info = nm)
  }
#})


#test_that("the owner's examples and the documented translations", {

  rel <- function (d) colSums(props >= d)
  # At least 10% of the community in any sample.
  expect_identical(quiet(x, detection = 0.1, value = 'logical'), rel(0.1) >= 1)
  # Non-zero in at least 10% of the samples.
  expect_identical(quiet(x, prevalence = 0.1, value = 'logical'), colSums(x > 0) >= 3)
  # At least 10% of the community in at least 4 samples.
  expect_identical(quiet(x, detection = 0.1, prevalence = 4, value = 'logical'), rel(0.1) >= 4)
  expect_true(quiet(x, detection = 0.1, prevalence = 4, value = 'logical')[['F66']])     # exactly 10%, 4 samples
  expect_false(quiet(x, detection = 0.1, prevalence = 4, value = 'logical')[['F67']])    # 3, and 9.96%
  # At least 5 reads in at least 3 samples; 0.1% in 5% of samples.
  expect_identical(quiet(x, detection = 5, prevalence = 3, value = 'logical'), colSums(x >= 5) >= 3)
  expect_identical(quiet(x, detection = 0.001, prevalence = 0.05, value = 'logical'), rel(0.001) >= 2)
  # The bare call drops the features absent everywhere.
  expect_identical(plain(filter_features(x)), plain(x[, colSums(x) > 0]))
  # "More than x reads" is detection = x + 1; "in more than k samples",
  # prevalence = k + 1.
  expect_identical(quiet(x, detection = 26, value = 'logical'), colSums(x > 25) >= 1)
  expect_identical(quiet(x, prevalence = 4, value = 'logical'), colSums(x > 0) > 3)
#})


#test_that("the case studies' base-R filters", {

  # aquatic_saline_lakes: more than 25 reads in a sample, present in at least 3.
  expect_identical(
    plain(filter_features(filter_features(x, detection = 26), prevalence = 3)),
    plain(x[, colSums(x > 25) >= 1 & colSums(x > 0) >= 3]) )
  # human_macs_hiv: ANCOM-BC's prv_cut = 0.1.
  expect_identical(
    plain(filter_features(x, prevalence = 0.1)),
    plain(x[, colMeans(x > 0) >= 0.1]) )
#})


#test_that("thresholds: 0, fractions, counts, exactly 1, ties", {

  m <- matrix(c(25, 26, 0, 0,
                 0, 25, 0, 1,
                 0,  0, 0, 3,
                 1,  0, 0, 0), 4, 4, byrow = TRUE,
              dimnames = list(paste0('s', 1:4), c('a', 'b', 'c', 'd')))
  # a: 25, 1;  b: 26, 25;  c: absent;  d: 1, 3.
  ff <- function (...) quiet(m, ..., value = 'names')
  expect_identical(ff(), c('a', 'b', 'd'))
  expect_identical(ff(detection = 0), c('a', 'b', 'd'))
  expect_identical(ff(detection = 1), c('a', 'b', 'd'))      # 1 is one read
  expect_identical(ff(detection = 25), c('a', 'b'))          # inclusive
  expect_identical(ff(detection = 25.5), 'b')                # a count need not be whole
  expect_identical(ff(detection = 26), 'b')
  expect_identical(ff(detection = 25, prevalence = 2), 'b')
  expect_identical(ff(detection = 26, prevalence = 2), character(0))
  expect_identical(ff(prevalence = 2), c('a', 'b', 'd'))
  expect_identical(ff(prevalence = 3), character(0))
  expect_identical(ff(prevalence = 0.5), c('a', 'b', 'd'))   # 2 of 4
  expect_identical(ff(prevalence = 0.51), character(0))      # 3 of 4
  expect_identical(ff(prevalence = 0), c('a', 'b', 'c', 'd'))
  expect_identical(ff(prevalence = 0, detection = 0.5), c('a', 'b', 'c', 'd'))
  expect_identical(ff(prevalence = 4), character(0))

  # A fraction asks for ceiling(p n) samples, rounded: 0.1 of 30 is 3, of 31 is 4.
  y <- cbind(f3 = rep(c(1, 0), c(3, 27)), f4 = rep(c(1, 0), c(4, 26)))
  expect_identical(quiet(y, prevalence = 0.1, value = 'names'), c('f3', 'f4'))
  expect_identical(quiet(rbind(y, 0), prevalence = 0.1, value = 'names'), 'f4')
  expect_identical(quiet(rbind(y, 0), prevalence = 0.7, value = 'names'), character(0))
  y10 <- cbind(f7 = rep(c(1, 0), c(7, 3)))
  expect_identical(quiet(y10, prevalence = 0.7, value = 'names'), 'f7')
  expect_identical(quiet(y10, prevalence = 0.71, value = 'names'), character(0))
  expect_identical(quiet(y10, prevalence = 1e-12, value = 'names'), 'f7')    # at least one sample

  # Relative abundances: of each sample's total over every feature.
  expect_identical(ff(detection = 0.9), c('a', 'b', 'd'))    # s4: a 100%; s2: b 96%; s3: d 100%
  expect_identical(ff(detection = 0.5, prevalence = 2), 'b')
  expect_identical(ff(detection = 26 / 51, prevalence = 2), 'b')   # s1: exactly 26 of 51 reads
  expect_identical(ff(detection = 26 / 51 + 1e-12, prevalence = 2), character(0))
  # Exactly at 1/3 (a share that is not a finite binary fraction).
  t3 <- matrix(c(1, 2, 0, 1, 1, 1), 2, 3, byrow = TRUE, dimnames = list(NULL, c('u', 'v', 'w')))
  expect_identical(quiet(t3, detection = 1 / 3, value = 'names'), c('u', 'v', 'w'))
  expect_identical(quiet(t3, detection = 1 / 3, prevalence = 2, value = 'names'), c('u', 'v'))

  # A table of relative abundances, and the hint when a count is given to one.
  expect_identical(quiet(m / rowSums(m), detection = 0.5, prevalence = 2, value = 'names'), 'b')
  expect_warning(filter_features(m / rowSums(m), detection = 5), 'in the table\'s units')
  expect_warning(filter_features(m, detection = 50), '^No feature of `counts` passes the filter \\(>= 50 in >= 1 sample\\)\\.$')
#})


#test_that("total: a count, or a share of the table's total; AND", {

  tot <- colSums(x)
  ff  <- function (...) quiet(x, ..., value = 'logical')
  # A count: the feature's sum, inclusive (F81 sums to exactly 10).
  expect_identical(ff(total = 10), tot >= 10)
  expect_true(ff(total = 10)[['F81']])
  expect_false(ff(total = 10)[['F82']])                       # 9
  expect_identical(ff(total = 2), tot >= 2)                    # singletons removed
  expect_false(ff(total = 2)[['F85']])
  expect_true(ff(total = 2)[['F86']])
  expect_identical(ff(total = 1), tot > 0)                     # 1 is one read
  expect_identical(ff(total = 9.5), tot >= 9.5)                # need not be whole
  # A fraction: of the table's total, 75,000 reads; ties kept (30 and 15 reads).
  expect_identical(sum(x), 75000)
  expect_identical(ff(total = 0.0004), tot >= 30)
  expect_true(ff(total = 0.0004)[['F83']])
  expect_false(ff(total = 0.0004)[['F84']])
  expect_identical(ff(total = 0.0002), tot >= 15)
  expect_true(ff(total = 0.0002)[['F87']])
  expect_identical(ff(total = 0.00005), tot >= 3.75)
  # AND with the other two.
  expect_identical(ff(total = 10, prevalence = 3), tot >= 10 & colSums(x > 0) >= 3)
  expect_identical(ff(total = 0.0004, detection = 5, prevalence = 6), tot >= 30 & colSums(x >= 5) >= 6)
  expect_identical(ff(total = 0.0004, detection = 0.002, prevalence = 6),
                   tot >= 30 & colSums(props >= 0.002) >= 6)
  expect_identical(ff(total = 10, prevalence = 0), tot >= 10)
  expect_identical(ff(total = 0), ff())
  # The same rule in the table's own class and orientation; "Other".
  expect_identical(plain(filter_features(x, total = 0.0004)), plain(x[, tot >= 30]))
  expect_identical(rownames(filter_features(t(x), total = 0.0004, margin = 2)), colnames(x)[tot >= 30])
  oth <- filter_features(x, total = 10, other = TRUE)
  expect_identical(plain(oth)[, 'Other'], rowSums(x[, tot < 10]))

  # On relative abundances, a fraction of the table's total (n samples) is
  # a mean relative abundance; the elephants' "proportions summing to more
  # than 0.05" is total = 0.05 / n there (no feature is at the tie).
  expect_identical(quiet(props, total = 0.002, value = 'logical'), colMeans(props) >= 0.002)
  expect_identical(quiet(props, total = 0.05 / nrow(props), prevalence = 5, value = 'logical'),
                   colSums(props) > 0.05 & colSums(props > 0) >= 5)
  # On counts, the pooled share, not the mean of shares.
  y <- rbind(a = c(f = 1, g = 9), b = c(f = 90, g = 0))       # 100 reads: f 91%, g 9%
  expect_identical(quiet(y, total = 0.5, value = 'names'), 'f')
  expect_identical(quiet(y / rowSums(y), total = 0.5, value = 'names'), 'f')
  expect_identical(quiet(y / rowSums(y), total = 0.45, value = 'names'), c('f', 'g'))   # g: 0.9 + 0 of 2

  # NA adds nothing, to the feature's sum or the table's.
  m <- matrix(c(5, NA, 3, 4, 2, 1), 2, 3, dimnames = list(NULL, c('a', 'b', 'c')))
  # a: 5, NA; b: 3, 4; c: 2, 1.
  expect_identical(quiet(m, total = 7, value = 'names'), 'b')
  expect_identical(quiet(m, total = 5, value = 'names'), c('a', 'b'))
  expect_identical(quiet(m, total = 0.4, value = 'names'), 'b')     # 7 of 15
  expect_identical(quiet(m, total = 1 / 3, value = 'names'), c('a', 'b'))   # 5 of 15: exactly a third
  # A table of zeros keeps nothing for a fraction (no share), everything for 0.
  z <- matrix(0, 2, 2, dimnames = list(NULL, c('u', 'v')))
  expect_warning(filter_features(z, total = 0.1, prevalence = 0), 'No feature')
  expect_identical(quiet(z, total = 0, prevalence = 0, value = 'names'), c('u', 'v'))
  # Negative values: refused with a fractional total, summed with a count.
  xn <- x
  xn[1, 1] <- -1
  expect_error(filter_features(xn, total = 0.001), 'fractional `total`', class = 'mieco_input_error')
  expect_identical(quiet(xn, total = 10, value = 'logical'), colSums(xn) >= 10)
  # A fraction of a table of logs is refused; a count isn't.
  lg <- normalize(x + 1, 'log')
  expect_error(filter_features(lg, total = 0.001), class = 'mieco_norm_error')
  expect_identical(quiet(lg, total = 1, prevalence = 0, value = 'logical'), colSums(plain(lg)) >= 1)
  # The hint for a count given to proportions.
  expect_warning(filter_features(props, total = 31), 'in the table\'s units')
  expect_warning(filter_features(x, total = 1e6), '^No feature of `counts` passes the filter \\(> 0 in >= 1 sample, total >= 1e\\+06\\)\\.$')

  # The rule, and the methods text.
  r <- function (...) attr(suppressWarnings(filter_features(x, ...)), 'rule')
  expect_identical(r(total = 10), '> 0 in >= 1 sample, total >= 10')
  expect_identical(r(total = 0.00005, prevalence = 0.1), '> 0 in >= 10% of samples (3 of 30), total >= 0.005% of the table')
  expect_identical(r(total = 2, prevalence = 0), 'total >= 2')
  res <- filter_features(x, total = 10, prevalence = 3)
  expect_identical(attr(res, '.mieco')$history[[1]]$args, list(prevalence = 3, total = 10))
  expect_true(grepl('Features were kept by their abundance, prevalence and total abundance',
                    methods_text(res)[['text']], fixed = TRUE))

  # Threads.
  big <- do.call(rbind, rep(list(x), 10))
  expect_identical(filter_features(big, total = 0.0004, detection = 0.01, cpus = 1),
                   filter_features(big, total = 0.0004, detection = 0.01, cpus = 4))

  # Invalid.
  ie <- 'mieco_input_error'
  for (bad in list(-1, NA, Inf, c(1, 2), '1', matrix(1), NULL))
    expect_error(filter_features(x, total = bad), '`total` must be a single number of at least 0', class = ie,
                 info = deparse(bad))
#})


#test_that("the result: class, names, attributes, record, tree", {

  res <- filter_features(x, detection = 0.1, prevalence = 4)
  expect_identical(class(res), c('mieco', 'matrix', 'array'))
  expect_identical(rownames(res), rownames(x))
  expect_identical(attr(res, 'rule'), '>= 10% of the sample in >= 4 samples')
  expect_identical(attr(res, '.mieco')$fn, 'filter_features')
  expect_identical(attr(res, '.mieco')$kind, 'table')
  expect_null(attr(res, '.mieco')$norm)
  expect_identical(attr(res, '.mieco')$history[[1]]$args, list(detection = 0.1, prevalence = 4))
  expect_true(grepl('Features were kept by their abundance and prevalence (filter_features(detection = 0.1, prevalence = 4))',
                    methods_text(res)[['text']], fixed = TRUE))

  # print() and as.matrix() leave the filter's attributes out.
  out <- capture.output(print(res))
  expect_false(any(grepl('n_kept|rule|mieco', out)))
  expect_null(attr(as.matrix(res), 'n_kept'))

  # The rule, in each form.
  r <- function (...) attr(suppressWarnings(filter_features(x, ...)), 'rule')
  expect_identical(r(), '> 0 in >= 1 sample')
  expect_identical(r(detection = 0.1), '>= 10% of the sample in >= 1 sample')
  expect_identical(r(prevalence = 0.1), '> 0 in >= 10% of samples (3 of 30)')
  expect_identical(r(detection = 5, prevalence = 3), '>= 5 in >= 3 samples')
  expect_identical(r(detection = 0.001, prevalence = 0.05), '>= 0.1% of the sample in >= 5% of samples (2 of 30)')
  expect_identical(r(detection = 6.5), '>= 6.5 in >= 1 sample')
  expect_identical(r(prevalence = 0), 'none (prevalence = 0)')

  # The record of a transformed table is kept: filtering changes no value.
  pr  <- normalize(x, 'percent')
  res <- filter_features(pr, detection = 0.05, prevalence = 2)
  expect_identical(attr(res, '.mieco')$norm, 'percent')
  expect_identical(plain(res), plain(pr)[, colSums(props >= 0.05) >= 2])
  expect_identical(length(attr(res, '.mieco')$history), 2L)

  # A fraction of a table of logs is refused; a count isn't.
  lg <- normalize(x + 1, 'log')
  expect_error(filter_features(lg, detection = 0.5), class = 'mieco_norm_error')
  expect_identical(dim(filter_features(lg, prevalence = 0)), dim(x))

  # A tree attribute follows the table, unchanged; not with "Other".
  tr <- read_tree('((F01:1,F02:1):1,(F03:1,F04:1):1);')
  xt <- x
  attr(xt, 'tree') <- tr
  expect_identical(attr(filter_features(xt, detection = 26), 'tree'), tr)
  expect_null(attr(filter_features(xt, detection = 26, other = TRUE), 'tree'))
  expect_false(any(grepl('tip.label', capture.output(print(filter_features(xt, detection = 26))))))

  # Integer and logical tables; unnamed features and samples.
  xi <- x
  storage.mode(xi) <- 'integer'
  expect_identical(plain(filter_features(xi, prevalence = 0.5)), plain(filter_features(x, prevalence = 0.5)))
  expect_identical(plain(filter_features(xi, detection = 0.1)), plain(filter_features(x, detection = 0.1)))
  xl <- x > 0
  expect_identical(plain(filter_features(xl, prevalence = 0.5)),
                   plain(xl[, colMeans(x > 0) >= 0.5]))
  un <- unname(x)
  res <- filter_features(un, prevalence = 0.5)
  expect_null(dimnames(res))
  expect_identical(plain(res), plain(un[, colMeans(x > 0) >= 0.5]))
  expect_identical(filter_features(un, prevalence = 0.5, value = 'logical'), unname(colMeans(x > 0) >= 0.5))
  expect_error(filter_features(un, value = 'names'), 'have no names', class = 'mieco_input_error')
  oth <- filter_features(un, prevalence = 0.5, other = TRUE)
  expect_identical(colnames(oth), c(rep('', sum(colMeans(x > 0) >= 0.5)), 'Other'))
#})


#test_that("other = TRUE: the features dropped, summed", {

  keep <- colSums(props >= 0.1) >= 1
  res  <- filter_features(x, detection = 0.1, other = TRUE)
  expect_identical(colnames(res), c(colnames(x)[keep], 'Other'))
  expect_identical(plain(res)[, 'Other'], rowSums(x[, !keep]))
  expect_identical(rowSums(plain(res)), rowSums(x))
  expect_identical(attr(res, 'n_kept'), sum(keep))
  expect_identical(attr(res, 'n_dropped'), sum(!keep))

  # Nothing dropped: no "Other". A kept feature named "Other": an error.
  expect_identical(colnames(filter_features(x, prevalence = 0, other = TRUE)), colnames(x))
  xo <- x
  colnames(xo)[1] <- 'Other'
  expect_error(filter_features(xo, detection = 26, other = TRUE), 'already named "Other"', class = 'mieco_input_error')
  # ... unless it is dropped too.
  xo2 <- x
  colnames(xo2)[80] <- 'Other'   # absent everywhere
  expect_identical(utils::tail(colnames(filter_features(xo2, other = TRUE)), 1), 'Other')
  expect_identical(sum(colnames(filter_features(xo2, other = TRUE)) == 'Other'), 1L)

  # Nothing kept: "Other" alone, with a warning.
  expect_warning(none <- filter_features(x, detection = 1e6, other = TRUE), 'No feature')
  expect_identical(plain(none), cbind(Other = rowSums(x)))
#})


#test_that("nothing kept, everything kept", {

  expect_warning(none <- filter_features(x, detection = 2501), 'No feature of `counts` passes the filter')
  expect_identical(dim(none), c(30L, 0L))
  expect_identical(rownames(none), rownames(x))
  expect_identical(attr(none, 'n_kept'), 0L)
  expect_warning(lg <- filter_features(x, detection = 2501, value = 'logical'), 'No feature')
  expect_false(any(lg))
  expect_warning(nm <- filter_features(x, detection = 2501, value = 'names'), 'No feature')
  expect_identical(nm, character(0))
  expect_warning(filter_features(x, prevalence = 31), 'No feature')

  all <- filter_features(x, prevalence = 0)
  expect_identical(plain(all), plain(x))
  expect_identical(attr(all, 'n_dropped'), 0L)
#})


#test_that("NA, zero-sum samples, one sample", {

  m <- matrix(c( 5, NA,  0, 2,
                 3,  4, NA, 0,
                 0,  0,  0, 0,
                NA,  1,  6, 0), 4, 4, byrow = TRUE,
              dimnames = list(paste0('s', 1:4), c('a', 'b', 'c', 'd')))
  m0 <- m
  m0[is.na(m0)] <- 0

  # NA is not detected and adds nothing to a total: as the table with zeros there.
  for (args in list(list(), list(prevalence = 2), list(detection = 4), list(detection = 0.5),
                    list(detection = 0.3, prevalence = 0.5), list(prevalence = 0.5), list(detection = 0.9)))
    expect_identical(
      do.call(quiet, c(list(m, value = 'logical'), args)),
      do.call(quiet, c(list(m0, value = 'logical'), args)), info = deparse(args) )
  expect_identical(quiet(m, detection = 0.5, value = 'names'), c('a', 'b', 'c'))   # s1 a: 5 of 7; s2 b: 4 of 7

  # The table keeps its NAs; "Other" is NA where a dropped value is.
  res <- filter_features(m, prevalence = 2, other = TRUE)
  expect_identical(colnames(res), c('a', 'b', 'Other'))
  expect_identical(plain(res)[, 1:2], m[, 1:2])
  expect_identical(unname(plain(res)[, 'Other']), c(2, NA, 0, 6))

  # A sample of zeros has no feature, also as fractions, and counts in the
  # fraction of samples.
  expect_identical(quiet(m0, detection = 0.2, prevalence = 0.5, value = 'names'), 'a')
  expect_identical(quiet(m0, detection = 0.2, prevalence = 0.6, value = 'names'), character(0))   # 3 of 4
  z <- matrix(0, 3, 2, dimnames = list(NULL, c('u', 'v')))
  expect_warning(r <- filter_features(z, detection = 0.5), 'No feature')
  expect_identical(dim(r), c(3L, 0L))

  # One sample.
  one <- x[1, , drop = FALSE]
  expect_identical(plain(filter_features(one, detection = 26)), plain(one[, one > 25, drop = FALSE]))
  expect_identical(plain(filter_features(one, prevalence = 0.5)), plain(one[, one > 0, drop = FALSE]))
#})


#test_that("every table class, both margins", {

  keep <- colSums(props >= 0.01) >= 3
  xx   <- x
  xx[3, 5] <- NA      # a stored NA in the sparse tables
  keep <- colSums(xx / rowSums(xx, na.rm = TRUE) >= 0.01, na.rm = TRUE) >= 3
  oth  <- rowSums(xx[, !keep])
  ref1 <- cbind(xx[, keep], Other = oth)

  tables <- list(base = xx)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    tables$dgCMatrix <- methods::as(Matrix::Matrix(xx, sparse = TRUE), 'CsparseMatrix')
    tables$dgTMatrix <- methods::as(tables$dgCMatrix, 'TsparseMatrix')
    tables$dgeMatrix <- Matrix::Matrix(xx, sparse = FALSE)
  }
  if (requireNamespace('slam', quietly = TRUE))
    tables$slam <- slam::as.simple_triplet_matrix(xx)
  tables$data.frame <- as.data.frame(xx)

  tr <- function (t) {
    if (is.data.frame(t)) as.data.frame(t(as.matrix(t)))
    else if (inherits(t, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(t)))
    else if (isS4(t)) Matrix::t(t)
    else t(t)
  }

  for (cls in names(tables)) {
    t1 <- tables[[cls]]
    for (margin in 1:2) {
      tab <- if (margin == 1L) t1 else tr(t1)
      res <- filter_features(tab, detection = 0.01, prevalence = 3, margin = margin)
      oth <- filter_features(tab, detection = 0.01, prevalence = 3, margin = margin, other = TRUE)
      lab <- paste(cls, margin)

      expect_identical(class(res)[[length(class(res))]], class(tab)[[length(class(tab))]], info = lab)
      expect_identical(filter_features(tab, detection = 0.01, prevalence = 3, margin = margin, value = 'logical'),
                       keep, info = lab)
      m  <- plain(if (margin == 1L) res else tr(res))
      mo <- plain(if (margin == 1L) oth else tr(oth))
      expect_identical(m, ref1[, -ncol(ref1)], info = lab)
      expect_identical(mo, ref1, info = lab)
      if (cls %in% c('dgCMatrix', 'dgTMatrix')) {
        expect_true(methods::validObject(res), info = lab)
        expect_true(methods::validObject(oth), info = lab)
        expect_identical(length(res@x), sum(is.na(xx[, keep]) | xx[, keep] != 0), info = lab)
      }
      if (cls == 'slam') expect_identical(length(res$v), sum(is.na(xx[, keep]) | xx[, keep] != 0), info = lab)
      expect_identical(attr(res, 'n_kept'), sum(keep), info = lab)
    }
  }

  # A data frame stays a data frame.
  dfr <- filter_features(as.data.frame(x), prevalence = 0.5)
  expect_inherits(dfr, 'data.frame')
  expect_identical(dfr, structure(as.data.frame(x)[, colMeans(x > 0) >= 0.5], .mieco = attr(dfr, '.mieco'),
                                  n_kept = attr(dfr, 'n_kept'), n_dropped = attr(dfr, 'n_dropped'),
                                  rule = attr(dfr, 'rule')))

  # An rbiom object (as validate_counts() reads one): its table, samples in rows.
  if (requireNamespace('Matrix', quietly = TRUE)) {
    k2  <- colSums(x >= 26) >= 1
    b   <- structure(list(counts = methods::as(Matrix::Matrix(t(x), sparse = TRUE), 'CsparseMatrix')),
                     class = 'rbiom')
    res <- filter_features(b, detection = 26)
    expect_inherits(res, 'dgCMatrix')
    expect_identical(plain(res), plain(x[, k2]))
    expect_identical(filter_features(b, detection = 26, value = 'names'), colnames(x)[k2])
  }
#})


#test_that("the same for any number of threads", {

  big <- do.call(rbind, rep(list(x), 20))
  rownames(big) <- paste0('S', seq_len(nrow(big)))
  for (args in list(list(detection = 26, prevalence = 3), list(detection = 0.01, prevalence = 0.2),
                    list(prevalence = 0.5, other = TRUE)))
    expect_identical(
      do.call(filter_features, c(list(big, cpus = 1), args)),
      do.call(filter_features, c(list(big, cpus = 4), args)) )
  expect_identical(
    filter_features(big, prevalence = 0.2, cpus = 2),
    filter_features(big, prevalence = 0.2, cpus = 3) )
#})


#test_that("invalid arguments", {

  ie <- 'mieco_input_error'
  expect_error(filter_features(x, detection = -1), '`detection` must be a single number of at least 0', class = ie)
  expect_error(filter_features(x, detection = c(1, 2)), '`detection`', class = ie)
  expect_error(filter_features(x, detection = NA), '`detection`', class = ie)
  expect_error(filter_features(x, detection = Inf), '`detection`', class = ie)
  expect_error(filter_features(x, detection = '1'), '`detection`', class = ie)
  expect_error(filter_features(x, detection = matrix(0.1)), '`detection`', class = ie)
  expect_error(filter_features(x, prevalence = 2.5), '`prevalence` must be a single number of at least 0', class = ie)
  expect_error(filter_features(x, prevalence = 1.5), 'whole number of samples', class = ie)
  expect_error(filter_features(x, prevalence = -0.1), '`prevalence`', class = ie)
  expect_error(filter_features(x, prevalence = NA), '`prevalence`', class = ie)
  expect_error(filter_features(x, prevalence = c(0.1, 0.2)), '`prevalence`', class = ie)
  expect_error(filter_features(x, value = 'table2'), '`value` must be one of', class = ie)
  expect_error(filter_features(x, other = NA), '`other` must be TRUE or FALSE', class = ie)
  xi <- x
  xi[1, 1] <- Inf
  expect_error(filter_features(xi), 'infinite', class = ie)
  xn <- x
  xn[1, 1] <- -1
  expect_error(filter_features(xn, detection = 0.1), 'negative', class = ie)
  expect_identical(filter_features(xn, value = 'logical'), filter_features(x, value = 'logical'))
  expect_error(filter_features(matrix(letters[1:4], 2)), 'numeric', class = ie)
  expect_error(filter_features(x, margin = 3), class = ie)

  # Prefixes of the choices.
  expect_identical(filter_features(x, value = 'n', prevalence = 0.5),
                   filter_features(x, value = 'names', prevalence = 0.5))
#})
