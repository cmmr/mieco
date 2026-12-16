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
grp <- ex$groups
props <- x / rowSums(x)


#test_that("the references' rules: phyloseq / genefilter, microbiome, microViz", {

  for (nm in names(ex$cases)) {
    cs  <- ex$cases[[nm]]
    tab <- if (nm == 'elephants_props') props else x

    keep <- do.call(filter_features, c(list(tab, value = 'logical'), cs$args))
    expect_identical(keep, cs$keep, info = nm)

    if (!is.null(cs$table)) {
      res <- do.call(filter_features, c(list(tab), cs$args))
      expect_identical(plain(res), plain(cs$table), info = nm)
      expect_identical(attr(res, 'n_kept'), sum(cs$keep), info = nm)
      expect_identical(attr(res, 'n_dropped'), sum(!cs$keep), info = nm)
    }

    nms <- do.call(filter_features, c(list(tab, value = 'names'), cs$args))
    expect_identical(nms, names(cs$keep)[cs$keep], info = nm)
  }

  # Groups given as a column of `data`, or as values matched by name.
  meta <- data.frame(site = grp, row.names = rownames(x))
  cs   <- ex$cases$groups_0_0.45
  expect_identical(
    filter_features(x, prevalence = 0.45, groups = 'site', data = meta, value = 'logical'),
    cs$keep )
  o <- rev(seq_len(nrow(x)))
  expect_identical(
    filter_features(x, prevalence = 0.45, groups = setNames(grp, rownames(x))[o], value = 'logical'),
    cs$keep )
#})


#test_that("the case studies' base-R filters", {

  # aquatic_saline_lakes: more than 25 reads in a sample, in at least 3.
  expect_identical(
    plain(filter_features(x, peak = 25, min_samples = 3)),
    plain(x[, colSums(x > 25) >= 1 & colSums(x > 0) >= 3]) )
  # The same as relative abundances, at 2,500 reads: 1%.
  expect_identical(
    filter_features(x, peak = 0.01, min_samples = 3, norm = 'percent', value = 'logical'),
    filter_features(x, peak = 25, min_samples = 3, value = 'logical') )

  # human_macs_hiv: ANCOM-BC's prv_cut = 0.1.
  expect_identical(
    plain(filter_features(x, prevalence = 0.1)),
    plain(x[, colMeans(x > 0) >= 0.1]) )

  # animal_elephants: proportions summing to more than 0.05, in 5 samples.
  expect_identical(
    plain(filter_features(props, total = 0.05, min_samples = 5)),
    plain(props[, colSums(props) > 0.05 & colSums(props > 0) >= 5]) )

  # Absent features dropped: the default.
  expect_identical(plain(filter_features(x)), plain(x[, colSums(x) > 0]))
#})


#test_that("thresholds: strict abundances, inclusive samples", {

  m <- matrix(c(25, 26, 0, 0,
                 0, 25, 0, 1,
                 0,  0, 0, 3,
                 1,  0, 0, 0), 4, 4, byrow = TRUE,
              dimnames = list(paste0('s', 1:4), c('a', 'b', 'c', 'd')))
  # a: max 25, total 26, in 2;  b: max 26, total 51, in 2;  c: absent;  d: total 4, in 2.
  ff <- function (...) quiet(m, ..., value = 'names')
  expect_identical(ff(), c('a', 'b', 'd'))
  expect_identical(ff(peak = 25), 'b')
  expect_identical(ff(peak = 24), c('a', 'b'))
  expect_identical(ff(total = 26), c('b'))
  expect_identical(ff(total = 25), c('a', 'b'))
  expect_identical(ff(detection = 25), 'b')
  expect_identical(ff(min_samples = 2), c('a', 'b', 'd'))
  expect_identical(ff(min_samples = 3), character(0))
  expect_identical(ff(prevalence = 0.5), c('a', 'b', 'd'))
  expect_identical(ff(prevalence = 0.51), character(0))
  expect_identical(ff(min_samples = 0), c('a', 'b', 'c', 'd'))
  expect_identical(ff(min_samples = 0, total = 0), c('a', 'b', 'd'))
  expect_identical(ff(detection = 1, min_samples = 2), 'b')

  # A fraction asks for ceiling(p n) samples, rounded: 0.1 of 30 is 3, of 31 is 4.
  y <- cbind(f3 = rep(c(1, 0), c(3, 27)), f4 = rep(c(1, 0), c(4, 26)))
  expect_identical(quiet(y, prevalence = 0.1, value = 'names'), c('f3', 'f4'))
  expect_identical(quiet(rbind(y, 0), prevalence = 0.1, value = 'names'), 'f4')
  expect_identical(quiet(rbind(y, 0), prevalence = 0.7, value = 'names'), character(0))
  y10 <- cbind(f7 = rep(c(1, 0), c(7, 3)))
  expect_identical(quiet(y10, prevalence = 0.7, value = 'names'), 'f7')
  expect_identical(quiet(y10, prevalence = 0.7, min_samples = 8, value = 'names'), character(0))

  # Relative abundances: of each sample's total over every feature.
  p <- quiet(m, peak = 0.9, norm = 'percent', value = 'names')
  expect_identical(p, c('a', 'b', 'd'))           # s4: a is 100%; s2: b 96%; s3: d 100%
  expect_identical(quiet(m, total = 1.48, norm = 'percent', value = 'names'), 'a')   # a 1.49, b 1.47
  expect_identical(quiet(m, detection = 0.5, norm = 'percent', value = 'names'),
                   c('a', 'b', 'd'))
  expect_identical(quiet(m, detection = 0.5, min_samples = 2, norm = 'per', value = 'names'), 'b')
#})


#test_that("the result: class, names, attributes, record, tree", {

  res <- filter_features(x, peak = 25, min_samples = 3)
  expect_identical(class(res), c('mieco', 'matrix', 'array'))
  expect_identical(rownames(res), rownames(x))
  expect_identical(attr(res, 'rule'), '> 0 in >= 3 samples; peak > 25')
  expect_identical(attr(res, '.mieco')$fn, 'filter_features')
  expect_identical(attr(res, '.mieco')$kind, 'table')
  expect_null(attr(res, '.mieco')$norm)
  expect_identical(attr(res, '.mieco')$history[[1]]$args, list(min_samples = 3, peak = 25))
  expect_true(grepl('Features were kept by their abundance and prevalence (filter_features(min_samples = 3, peak = 25))',
                    methods_text(res)[['text']], fixed = TRUE))

  # print() and as.matrix() leave the filter's attributes out.
  out <- capture.output(print(res))
  expect_false(any(grepl('n_kept|rule|mieco', out)))
  expect_null(attr(as.matrix(res), 'n_kept'))

  # The rule, in each form.
  r <- function (...) attr(suppressWarnings(filter_features(x, ...)), 'rule')
  expect_identical(r(), '> 0 in >= 1 sample')
  expect_identical(r(min_samples = 0), 'none')
  expect_identical(r(min_samples = 0, total = 99), 'total > 99')
  expect_identical(r(detection = 0.001, prevalence = 0.25, min_samples = 2, norm = 'percent'),
                   '> 0.001 in >= 2 samples and >= 25% of samples (relative abundances)')
  expect_identical(r(prevalence = 0.5, min_samples = 0, groups = grp),
                   '> 0 in >= 50% of samples of a group')

  # The record of a transformed table is kept: filtering changes no value.
  pr  <- normalize(x, 'percent')
  res <- filter_features(pr, total = 0.05, min_samples = 5)
  expect_identical(attr(res, '.mieco')$norm, 'percent')
  expect_identical(plain(res), plain(pr)[, colSums(props) > 0.05 & colSums(props > 0) >= 5])
  expect_identical(length(attr(res, '.mieco')$history), 2L)

  # Percent of a table of logs is refused; norm = "none" isn't.
  lg <- normalize(x + 1, 'log')
  expect_error(filter_features(lg, peak = 0.5, norm = 'percent'), class = 'mieco_norm_error')
  expect_identical(dim(filter_features(lg, min_samples = 0)), dim(x))

  # A tree attribute follows the table, unchanged; not with "Other".
  tr <- read_tree('((F01:1,F02:1):1,(F03:1,F04:1):1);')
  xt <- x
  attr(xt, 'tree') <- tr
  expect_identical(attr(filter_features(xt, peak = 25), 'tree'), tr)
  expect_null(attr(filter_features(xt, peak = 25, other = TRUE), 'tree'))
  expect_false(any(grepl('tip.label', capture.output(print(filter_features(xt, peak = 25))))))

  # Integer and logical tables; unnamed features and samples.
  xi <- x
  storage.mode(xi) <- 'integer'
  expect_identical(plain(filter_features(xi, prevalence = 0.5)), plain(filter_features(x, prevalence = 0.5)))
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

  keep <- colSums(x > 25) >= 1 & colSums(x > 0) >= 3
  res  <- filter_features(x, peak = 25, min_samples = 3, other = TRUE)
  expect_identical(colnames(res), c(colnames(x)[keep], 'Other'))
  expect_identical(plain(res)[, 'Other'], rowSums(x[, !keep]))
  expect_identical(rowSums(plain(res)), rowSums(x))
  expect_identical(attr(res, 'n_kept'), sum(keep))
  expect_identical(attr(res, 'n_dropped'), sum(!keep))

  # Nothing dropped: no "Other". A kept feature named "Other": an error.
  expect_identical(colnames(filter_features(x, min_samples = 0, other = TRUE)), colnames(x))
  xo <- x
  colnames(xo)[1] <- 'Other'
  expect_error(filter_features(xo, peak = 25, other = TRUE), 'already named "Other"', class = 'mieco_input_error')
  # ... unless it is dropped too.
  xo2 <- x
  colnames(xo2)[80] <- 'Other'
  expect_identical(colnames(filter_features(xo2, other = TRUE))[[80]], 'Other')

  # Nothing kept: "Other" alone, with a warning.
  expect_warning(none <- filter_features(x, peak = 1e6, other = TRUE), 'No feature')
  expect_identical(plain(none), cbind(Other = rowSums(x)))
#})


#test_that("nothing kept, everything kept", {

  expect_warning(none <- filter_features(x, peak = 2500), 'No feature of `counts` passes the filter')
  expect_identical(dim(none), c(30L, 0L))
  expect_identical(rownames(none), rownames(x))
  expect_identical(attr(none, 'n_kept'), 0L)
  expect_warning(lg <- filter_features(x, peak = 2500, value = 'logical'), 'No feature')
  expect_false(any(lg))
  expect_warning(nm <- filter_features(x, peak = 2500, value = 'names'), 'No feature')
  expect_identical(nm, character(0))

  all <- filter_features(x, min_samples = 0)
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

  # NA counts as absent and adds nothing: as the table with zeros there.
  for (args in list(list(), list(min_samples = 2), list(peak = 4), list(total = 5),
                    list(detection = 0.5, norm = 'percent'), list(total = 1, norm = 'percent'),
                    list(prevalence = 0.5), list(peak = 0.9, norm = 'percent', min_samples = 0)))
    expect_identical(
      do.call(quiet, c(list(m, value = 'logical'), args)),
      do.call(quiet, c(list(m0, value = 'logical'), args)), info = deparse(args) )

  # The table keeps its NAs; "Other" is NA where a dropped value is.
  res <- filter_features(m, min_samples = 2, other = TRUE)
  expect_identical(colnames(res), c('a', 'b', 'Other'))
  expect_identical(plain(res)[, 1:2], m[, 1:2])
  expect_identical(unname(plain(res)[, 'Other']), c(2, NA, 0, 6))

  # A sample of zeros has no feature, also as relative abundances, and
  # counts in the fraction (2 of 4 samples here).
  expect_identical(quiet(m0, prevalence = 0.5, norm = 'percent', value = 'names'), c('a', 'b'))
  expect_identical(quiet(m0, prevalence = 0.75, norm = 'percent', value = 'names'), character(0))
  z <- matrix(0, 3, 2, dimnames = list(NULL, c('u', 'v')))
  expect_warning(r <- filter_features(z, norm = 'percent'), 'No feature')
  expect_identical(dim(r), c(3L, 0L))

  # One sample.
  one <- x[1, , drop = FALSE]
  expect_identical(plain(filter_features(one, peak = 25)), plain(one[, one > 25, drop = FALSE]))
#})


#test_that("every table class, both margins", {

  keep <- colSums(x > 25) >= 1 & colSums(x > 0) >= 3
  xx   <- x
  xx[3, 5] <- NA      # a stored NA in the sparse tables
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
      res <- filter_features(tab, peak = 25, min_samples = 3, margin = margin)
      oth <- filter_features(tab, peak = 25, min_samples = 3, margin = margin, other = TRUE)
      lab <- paste(cls, margin)

      expect_identical(class(res)[[length(class(res))]], class(tab)[[length(class(tab))]], info = lab)
      expect_identical(filter_features(tab, peak = 25, min_samples = 3, margin = margin, value = 'logical'),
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
    b   <- structure(list(counts = methods::as(Matrix::Matrix(t(x), sparse = TRUE), 'CsparseMatrix')),
                     class = 'rbiom')
    res <- filter_features(b, peak = 25, min_samples = 3)
    expect_inherits(res, 'dgCMatrix')
    expect_identical(plain(res), plain(x[, keep]))
    expect_identical(filter_features(b, peak = 25, min_samples = 3, value = 'names'), colnames(x)[keep])
  }
#})


#test_that("groups", {

  # One group is no group.
  for (args in list(list(prevalence = 0.3), list(min_samples = 5, detection = 3), list(peak = 25, min_samples = 3)))
    expect_identical(
      do.call(filter_features, c(list(x, groups = rep('g', 30), value = 'logical'), args)),
      do.call(filter_features, c(list(x, value = 'logical'), args)) )

  # Each group on its own, united; peak and total over every sample.
  each <- sapply(unique(grp), function (g)
    filter_features(x[grp == g, ], prevalence = 0.6, min_samples = 3, value = 'logical'))
  expect_identical(filter_features(x, prevalence = 0.6, min_samples = 3, groups = grp, value = 'logical'),
                   apply(each, 1, any))
  expect_identical(
    filter_features(x, prevalence = 0.6, total = 1000, groups = grp, value = 'logical'),
    apply(each, 1, any) & colSums(x) > 1000 )
  # A factor's unused levels don't matter.
  expect_identical(
    filter_features(x, prevalence = 0.6, min_samples = 3, groups = factor(grp, levels = c('z', 'c', 'b', 'a')), value = 'logical'),
    apply(each, 1, any) )

  # A missing group is an error: the result keeps every sample.
  g2 <- grp
  g2[c(2, 5)] <- NA
  e <- tryCatch(filter_features(x, groups = g2), error = function (e) e)
  expect_inherits(e, 'mieco_na_error')
  expect_identical(e$samples, c('S02', 'S05'))
  meta <- data.frame(site = g2, row.names = rownames(x))
  e <- tryCatch(filter_features(x, groups = 'site', data = meta), error = function (e) e)
  expect_inherits(e, 'mieco_na_error')
  expect_identical(e$columns, 'site')
  expect_error(filter_features(x, groups = grp[1:5]), class = 'mieco_input_error')
  expect_error(filter_features(x, groups = 'site', data = 'site'), 'must be a data.frame', class = 'mieco_input_error')
#})


#test_that("the same for any number of threads", {

  big <- do.call(rbind, rep(list(x), 20))
  rownames(big) <- paste0('S', seq_len(nrow(big)))
  for (args in list(list(peak = 25, min_samples = 3), list(prevalence = 0.2, norm = 'percent', total = 1),
                    list(prevalence = 0.5, groups = rep(1:4, 150), other = TRUE)))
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
  expect_error(filter_features(x, detection = 1, norm = 'percent'), 'from 0 to below 1', class = ie)
  expect_error(filter_features(x, peak = NA), '`peak` must be NULL or a single number', class = ie)
  expect_error(filter_features(x, peak = 1, norm = 'percent'), '`peak`', class = ie)
  expect_error(filter_features(x, total = -1), '`total` must be NULL or a single number', class = ie)
  expect_true(is.logical(filter_features(x, total = 2, norm = 'percent', value = 'logical')))
  expect_error(filter_features(x, min_samples = 1.5), '`min_samples` must be a whole number', class = ie)
  expect_error(filter_features(x, min_samples = -1), '`min_samples`', class = ie)
  expect_error(filter_features(x, prevalence = 1.1), '`prevalence` must be a single number from 0 to 1', class = ie)
  expect_error(filter_features(x, prevalence = NA), '`prevalence`', class = ie)
  expect_error(filter_features(x, norm = 'clr'), '`norm` must be one of "none", "percent"', class = ie)
  expect_error(filter_features(x, value = 'table2'), '`value` must be one of', class = ie)
  expect_error(filter_features(x, other = NA), '`other` must be TRUE or FALSE', class = ie)
  xi <- x
  xi[1, 1] <- Inf
  expect_error(filter_features(xi), 'infinite', class = ie)
  xn <- x
  xn[1, 1] <- -1
  expect_error(filter_features(xn, norm = 'percent'), 'negative', class = ie)
  expect_identical(filter_features(xn, value = 'logical'), filter_features(x, value = 'logical'))
  expect_error(filter_features(matrix(letters[1:4], 2)), 'numeric', class = ie)
  expect_error(filter_features(x, margin = 3), class = ie)

  # Prefixes of the choices.
  expect_identical(filter_features(x, value = 'n', prevalence = 0.5),
                   filter_features(x, value = 'names', prevalence = 0.5))
#})
