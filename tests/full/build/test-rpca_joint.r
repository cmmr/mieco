# (Build tier. The validation tier's tests/full/validation/test-rpca_joint.r has the rest.)

#test_that("rpca_joint", {

source('../figure_parts.r', local = TRUE)

  # Tables of the same samples in three planted groups, `ps` features each,
  # named <table><j>, zeros where a count was dropped.
  set.seed(1)
  joint_tables <- function (n, ps, depth = 3000, dropout = 0.25, names = c('a', 'b', 'c')) {
    g <- rep_len(1:3, n)
    out <- lapply(seq_along(ps), function (t) {
      p  <- ps[[t]]
      mu <- matrix(rnorm(3 * p, 0, 1.5), 3) + rep(rnorm(p, 0, 1.5), each = 3)
      x  <- t(vapply(seq_len(n), function (i) {
        l <- mu[g[[i]], ] + rnorm(p, 0, 0.5)
        v <- rpois(p, depth * exp(rnorm(1, 0, 0.5)) * exp(l) / sum(exp(l)))
        v * (runif(p) >= dropout)
      }, numeric(p)))
      dimnames(x) <- list(paste0('S', seq_len(n)), paste0(names[[t]], seq_len(p)))
      x
    })
    names(out) <- names[seq_along(ps)]
    out
  }
  # The robust clr, NA where the count is 0.
  rclr_na <- function (x) { l <- log(x); l[x == 0] <- NA; l - rowMeans(l, na.rm = TRUE) }
  plain <- function (x) {
    attr(x, '.mieco') <- NULL
    if (!is.null(attr(x, 'dm'))) attr(attr(x, 'dm'), '.mieco') <- NULL
    x
  }

  tabs <- joint_tables(24, c(15, 10))
  for (t in seq_along(tabs)) tabs[[t]][, 1] <- tabs[[t]][, 1] + 1   # no sample with < 2 counts
  test <- paste0('S', c(3, 8, 13, 18))



  # ====================================================================
  # The result.
  # ====================================================================

  ord <- rpca_joint(tabs, test_samples = test, distances = TRUE, cpus = 1)

  expect_identical(class(ord), c('mieco', 'matrix', 'array'))
  expect_identical(dim(ord), c(24L, 3L))
  expect_identical(rownames(ord), paste0('S', 1:24))
  expect_identical(colnames(ord), paste0('RPCA', 1:3))
  expect_identical(
    names(attributes(ord)),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'loadings', 'test',
      'cv_error', 'n_iters', 'dm', 'class', '.mieco') )
  expect_identical(attr(ord, 'method'), 'rpca_joint')
  expect_identical(attr(ord, 'test'), rownames(ord) %in% test)
  expect_identical(attr(ord, 'n_iters'), 5L)
  expect_equal(sum(attr(ord, 'prop')), 1, tolerance = 1e-12)
  expect_equal(attr(ord, 'trace'), sum(attr(ord, 'eig')), tolerance = 1e-12)
  expect_true(all(diff(attr(ord, 'eig')) <= 0))

  ld <- attr(ord, 'loadings')
  expect_identical(dimnames(ld), list(c(paste0('a', 1:15), paste0('b', 1:10)), paste0('RPCA', 1:3)))
  expect_identical(attr(ld, 'table'), factor(rep(c('a', 'b'), c(15, 10)), levels = c('a', 'b')))
  expect_equal(crossprod(unclass(ld)[, 1:3]), diag(3), tolerance = 1e-10, check.attributes = FALSE)

  # The training scores are the variances' u * s, centred; eig = s^2 / (n - 1).
  tr <- unclass(ord)[!attr(ord, 'test'), ]
  expect_equal(colSums(tr), rep(0, 3), tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(colSums(tr^2) / 19, attr(ord, 'eig'), tolerance = 1e-10, check.attributes = FALSE)

  cv <- attr(ord, 'cv_error')
  expect_identical(names(cv), c('iteration', 'mean', 'sd'))
  expect_identical(cv$iteration, 1:5)
  expect_true(all(is.finite(cv$mean)) && all(cv$sd >= 0))

  # gemelli's distances: between the scores divided by each axis's s.
  dm <- attr(ord, 'dm')
  s  <- sqrt(attr(ord, 'eig') * 19)
  expect_identical(class(dm), c('mieco', 'dist'))
  expect_identical(attr(dm, 'Labels'), rownames(ord))
  expect_identical(attr(dm, 'method'), 'rpca_joint')
  expect_identical(mieco_title(dm), 'Joint Robust Aitchison Distance (Joint-RPCA)')
  expect_equal(c(dm), c(dist(sweep(unclass(ord)[, 1:3], 2, s, '/'))), tolerance = 1e-12)

  # Kind, title, plots, history.
  expect_true(is_mieco(ord, 'ord'))
  expect_identical(mieco_title(ord), 'Joint Robust Aitchison PCA')
  expect_identical(attr(ord, '.mieco')$plots, c('scatter', 'rank', 'curve'))
  expect_true(grepl('Joint-RPCA', methods_text(ord)[['text']]))
  expect_true('cordazzovargas2026' %in% names(methods_text(ord)))
  # How each table was prepared is in the history, by table, and in the text.
  prep <- list(
    taxa  = rarefy(tabs$a, depth = 500, seed = 1),
    genes = normalize(rarefy(tabs$b, depth = 400, seed = 1), 'percent'),
    raw   = `colnames<-`(tabs$b, paste0('r', 1:10)) )
  op <- suppressWarnings(rpca_joint(prep, n_test_samples = 4, cpus = 1))   # (S20 has too few features left)
  js <- attr(op, '.mieco')$history
  expect_identical(length(js), 1L)
  expect_identical(js[[1]][c('fn', 'omitted', 'tables')], list(fn = 'rpca_joint', omitted = 'counts', tables = c('taxa', 'genes', 'raw')))
  expect_identical(js[[1]]$inputs, list(taxa = attr(prep$taxa, '.mieco')$history, genes = attr(prep$genes, '.mieco')$history))
  tx <- methods_text(op)[['text']]
  for (s in c('(rarefy(depth = 500, seed = 1)), for the table "taxa".', '(rarefy(depth = 400, seed = 1)), for the table "genes".',
              "(normalize(norm = 'percent')), for the table \"genes\".",
              'The tables "taxa", "genes" and "raw" were ordinated together by joint'))
    expect_true(grepl(s, tx, fixed = TRUE), info = paste(s, tx))
  expect_false(grepl('with `?taxa`? from', tx))
  # Two tables prepared alike: one sentence for both.
  both <- lapply(tabs, rarefy, depth = 400, seed = 1)
  tx <- methods_text(rpca_joint(unname(both), n_test_samples = 4, cpus = 1))[['text']]
  expect_true(grepl('for the tables "table1" and "table2".', tx, fixed = TRUE))
  # Names that hold commas, full stops or backticks, such as titles.
  odd <- stats::setNames(tabs, c('Gut, 2024. Pilot', 'the `B` set'))
  expect_true(grepl('The tables "Gut, 2024. Pilot" and "the `B` set" were ordinated', methods_text(rpca_joint(odd, n_test_samples = 4, cpus = 1))[['text']], fixed = TRUE))
  # diablo()'s blocks too.
  db <- methods_text(diablo(both, rep(c('x', 'y'), 12), norm = 'clr', pseudocount = 0.5, cpus = 1))[['text']]
  expect_true(grepl('for the tables "a" and "b". The data blocks "a" and "b" were integrated by DIABLO', db, fixed = TRUE))

  # Tables.
  df <- as.data.frame(ord)
  expect_identical(names(df), c('sample', 'test', 'RPCA1', 'RPCA2', 'RPCA3'))
  expect_identical(df$test, attr(ord, 'test'))
  df <- as.data.frame(ord, part = 'loadings')
  expect_identical(names(df), c('feature', 'table', 'RPCA1', 'RPCA2', 'RPCA3'))
  expect_identical(df$table, rep(c('a', 'b'), c(15, 10)))
  expect_identical(as.data.frame(ord, part = 'cv_error'), cv)
  expect_identical(as.data.frame(ord, part = 'axes')$eigenvalue, attr(ord, 'eig'))
  expect_false('test' %in% names(as.data.frame(pca(tabs$a, cpus = 1))))
  expect_error(as.data.frame(pca(tabs$a, cpus = 1), part = 'cv_error'), 'no part "cv_error"')

  out <- capture.output(print(ord))
  expect_true(any(grepl('Joint Robust Aitchison PCA', out)))



  # ====================================================================
  # Plots.
  # ====================================================================

  grDevices::pdf(NULL)
  expect_identical(plot_scatter(ord), ord)
  expect_identical(plot_scatter(ord, groups = rep(c('x', 'y'), 12), pch = 15), ord)
  expect_identical(plot_scatter(ord, groups = rep(c('x', 'y'), 12)), ord)
  expect_identical(plot_rank(ord), ord)
  expect_identical(plot_curve(ord), ord)
  expect_identical(plot(ord, type = 'curve', xaxt = 'n'), ord)
  one <- rpca_joint(tabs['a'], test_samples = test, cpus = 1)
  expect_true(grepl('The tables were ordinated together', methods_text(one)[['text']], fixed = TRUE))
  expect_identical(plot_scatter(one), one)   # one table: one line type
  # A line type per table of the arrows, which the caption names.
  arrows <- figure_marks(figure_of(ord, loadings = Inf), 'features', 'segments')[[1L]]
  expect_true(all(c('solid', 'dashed') %in% arrows$dash))
  expect_true(grepl('Arrows: a (solid), b (dashed)', ord_caption(ord), fixed = TRUE))
  expect_identical(plot_curve(one), one)     # one table: no bars
  expect_error(plot_curve(pca(tabs$a, cpus = 1)), 'cannot draw')
  none <- rpca_joint(tabs, n_test_samples = 0, cpus = 1)
  expect_error(plot_curve(none), 'no test samples')
  grDevices::dev.off()



  # ====================================================================
  # The same results from other forms of the input.
  # ====================================================================

  same <- function (o) expect_identical(plain(o), plain(ord))
  args <- list(test_samples = test, distances = TRUE, cpus = 1)

  # Feature names that the tables share: an error, or with the table's name.
  sh <- tabs; colnames(sh$b)[2:3] <- c('a4', 'a9')
  e  <- tryCatch(rpca_joint(sh, cpus = 1), error = identity)
  expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'counts'))
  expect_true(grepl("unique across the tables in `counts`; 'a4', 'a9' are repeated: with `shared_names` \"suffix\"", conditionMessage(e), fixed = TRUE))
  su <- do.call(rpca_joint, c(list(sh, shared_names = 'suffix'), args))
  fn <- rownames(attr(su, 'loadings'))
  expect_identical(fn, c(replace(paste0('a', 1:15), c(4, 9), c('a4:a', 'a9:a')), replace(paste0('b', 1:10), 2:3, c('a4:b', 'a9:b'))))
  expect_identical(plain(su)[, ], plain(ord)[, ])
  same(do.call(rpca_joint, c(list(tabs, shared_names = 'suffix'), args)))
  # Names repeated within a table are not made unique.
  colnames(sh$b)[2:3] <- 'b1'
  expect_error(rpca_joint(sh, shared_names = 'suffix', cpus = 1), "'b1' is repeated.", fixed = TRUE)
  expect_error(rpca_joint(sh, shared_names = 'prefix', cpus = 1), '`shared_names` must be "error" or "suffix"', class = 'mieco_input_error')

  # Rows in another order, transposed tables, sparse tables, proportions.
  t2 <- tabs; t2$b <- t2$b[24:1, ]
  same(do.call(rpca_joint, c(list(t2), args)))
  same(do.call(rpca_joint, c(list(lapply(tabs, t), margin = 2), args)))
  same(do.call(rpca_joint, c(list(list(a = Matrix::Matrix(tabs$a, sparse = TRUE),
                                       b = slam::as.simple_triplet_matrix(tabs$b))), args)))
  same(do.call(rpca_joint, c(list(lapply(tabs, as.data.frame)), args)))
  o2 <- do.call(rpca_joint, c(list(lapply(tabs, function (x) x / rowSums(x))), args))
  expect_equal(plain(o2), plain(ord), tolerance = 1e-10)

  # The test samples as names, a logical vector, or a column of `data`
  # (by row name, or in the first table's order).
  is_test <- rownames(ord) %in% test
  meta    <- data.frame(row.names = paste0('S', 24:1), tt = ifelse(paste0('S', 24:1) %in% test, 'test', 'train'))
  same(rpca_joint(tabs, test_samples = is_test, distances = TRUE, cpus = 1))
  same(rpca_joint(tabs, test_samples = factor(test), distances = TRUE, cpus = 1))
  same(rpca_joint(tabs, test_samples = 'tt', data = meta, distances = TRUE, cpus = 1))
  same(rpca_joint(tabs, test_samples = 'tt', data = data.frame(tt = ifelse(is_test, 'test', 'train')),
                  distances = TRUE, cpus = 1))

  # Pre-transformed tables, NA missing: the same model.
  pre <- rpca_joint(lapply(tabs, rclr_na), norm = 'none', test_samples = test, distances = TRUE, cpus = 1)
  expect_equal(plain(pre), plain(ord), tolerance = 1e-9)

  pre2 <- rpca_joint(lapply(tabs, function (x) t(rclr_na(x))), margin = 2, norm = 'none',
                     test_samples = test, distances = TRUE, cpus = 1)
  expect_identical(plain(pre2), plain(pre))

  # Any names: a column, samples and features with non-syntactic names
  # give the same results under those names.
  odd <- lapply(tabs, function (x) {
    dimnames(x) <- list(sub('S', 'Sample #', rownames(x)), paste0('g__[', colnames(x), '] x:y'))
    x })
  om  <- data.frame(row.names = rownames(odd$a), check.names = FALSE,
                    'Train / Test' = ifelse(rownames(ord) %in% test, 'test', 'train'))
  o0  <- rpca_joint(list('Taxa (16S)' = odd$a, 'b:mtb' = odd$b), test_samples = 'Train / Test', data = om, cpus = 1)
  expect_identical(rownames(o0), rownames(odd$a))
  expect_identical(levels(attr(attr(o0, 'loadings'), 'table')), c('Taxa (16S)', 'b:mtb'))
  expect_identical(rownames(attr(o0, 'loadings'))[1], 'g__[a1] x:y')
  expect_equal(unname(unclass(o0)[, 1:3]), unname(unclass(ord)[, 1:3]), tolerance = 1e-14)

  # Tables without sample names: matched in order.
  un <- lapply(tabs, function (x) `rownames<-`(x, NULL))
  o3 <- rpca_joint(un, test_samples = is_test, cpus = 1)
  expect_identical(rownames(o3), as.character(1:24))
  expect_equal(unname(unclass(o3)[, 1:3]), unname(unclass(ord)[, 1:3]), tolerance = 1e-12)

  # Tables and features without names.
  o4 <- rpca_joint(unname(lapply(tabs, `colnames<-`, NULL)), test_samples = test, cpus = 1)
  expect_identical(rownames(attr(o4, 'loadings'))[c(1, 16)], c('table1:1', 'table2:1'))
  expect_identical(levels(attr(attr(o4, 'loadings'), 'table')), c('table1', 'table2'))



  # ====================================================================
  # Test samples chosen by gemelli's rule: rpca() of the first table, its
  # samples sorted along the first axis, those at round(linspace(0, n - 1, k)).
  # ====================================================================

  for (nt in c(1L, 4L, 5L)) {
    o  <- rpca_joint(tabs, n_test_samples = nt, cpus = 1)
    pc <- rpca(tabs$a, cpus = 1)[, 1]
    at <- if (nt == 1L) 0 else round(seq(0, 23, length.out = nt))
    expect_identical(sort(rownames(o)[attr(o, 'test')]), sort(names(sort(pc))[at + 1]), info = nt)
  }

  # No test samples: no cross-validation error.
  expect_identical(sum(attr(none, 'test')), 0L)
  expect_true(all(is.na(attr(none, 'cv_error')$mean)) && all(is.na(attr(none, 'cv_error')$sd)))



  # ====================================================================
  # Samples not in every table, filters, warnings.
  # ====================================================================

  t3 <- tabs
  t3$b <- t3$b[3:24, ]
  rownames(t3$b)[22] <- 'X1'
  t3$a['S5', ] <- c(9, rep(0, 14))         # a single non-zero feature in a
  w  <- character(0)
  o5 <- withCallingHandlers(
    rpca_joint(t3, test_samples = c(test, 'S1', 'X1'), cpus = 1),
    warning = function (x) { w <<- c(w, conditionMessage(x)); invokeRestart('muffleWarning') })
  expect_identical(length(w), 3L)
  expect_true(any(grepl('5 sample(s) not in every table removed (after filtering): S1, S2, S24, S5, X1', w, fixed = TRUE)))
  expect_true(any(grepl('Table "a": 1 sample(s) with a single non-zero feature removed (their robust clr is 0, which carries no information): S5', w, fixed = TRUE)))
  expect_true(any(grepl('2 of `test_samples` not among the samples used (removed by the filters or not in every table): S1, X1', w, fixed = TRUE)))
  expect_identical(rownames(o5), paste0('S', setdiff(3:23, 5)))

  # Filters, per table: a feature dropped the first time stays dropped.
  o6 <- rpca_joint(tabs, test_samples = test, min_feature_frequency = 50, min_sample_count = 100, cpus = 1)
  keep <- unlist(lapply(tabs, function (x) colnames(x)[colMeans(x > 0) > 0.5]))
  expect_identical(rownames(attr(o6, 'loadings')), unname(keep))

  # Samples in every table after the first filtering that the second, of
  # the tables cut to them, drops: S1 and S2's counts in `a` are below
  # min_feature_count there, though not with the other samples.
  fa <- rbind(S1 = c(1, 100, 0), S2 = c(1, 100, 0), matrix(500, 8, 3, dimnames = list(paste0('A', 1:8))))
  colnames(fa) <- c('f1', 'f2', 'f3')
  fb <- matrix(rpois(30, 50) + 1, 10, 3, dimnames = list(c('S1', 'S2', paste0('B', 1:8)), c('g1', 'g2', 'g3')))
  expect_error(suppressWarnings(rpca_joint(list(a = fa, b = fb), min_feature_count = 300, cpus = 1)),
               'No sample is in every table of `counts` after filtering')

  # n_axes reduced to one less than the training samples or features.
  expect_warning(o7 <- rpca_joint(lapply(tabs, function (x) x[, 1:3] + 1), test_samples = test, cpus = 1),
                 '`n_axes` reduced to 2: .*smallest table \\(3\\)')
  expect_identical(ncol(o7), 2L)
  expect_warning(rpca_joint(lapply(tabs, function (x) x[1:6, ]), n_axes = 10, n_test_samples = 2, cpus = 1),
                 '`n_axes` reduced to 3: .*training samples \\(4\\)')

  # Rounding-error axes are dropped, as by rpca(); none left is an error.
  expect_warning(expect_identical(rpca_keep_axes(c(1, 1e-9), 0), c(TRUE, FALSE)), '`n_axes` reduced from 2 to 1')
  expect_error(rpca_keep_axes(c(0, 0), 0), 'no variation')



  # ====================================================================
  # Pre-transformed tables: missing values.
  # ====================================================================

  pt <- lapply(tabs, rclr_na)
  pt$b[c('S3', 'S8'), ] <- NA            # two test samples with nothing in b
  pt$b[, 'b2'] <- NA                     # a feature observed nowhere
  o9 <- rpca_joint(pt, norm = 'none', test_samples = test, cpus = 1)
  expect_true(all(is.finite(unclass(o9))))
  pt$b[test, ] <- NA                     # no test value in b: no CV error
  o10 <- rpca_joint(pt, norm = 'none', test_samples = test, cpus = 1)
  expect_true(all(is.na(attr(o10, 'cv_error')$mean)))
  expect_true(all(is.finite(unclass(o10))))
  pt$a <- pt$a[, 1, drop = FALSE]          # one feature in the first table
  expect_error(rpca_joint(pt, norm = 'none', cpus = 1), 'too few features to choose test samples')
  zero <- list(a = `colnames<-`(pt$b * 0, paste0('z', 1:10)), b = pt$b * 0)
  expect_error(rpca_joint(zero, norm = 'none', n_test_samples = 2, cpus = 1), 'no variation in the first table')
  expect_error(rpca_joint(zero, norm = 'none', test_samples = test, cpus = 1), 'observed values are all 0')



  # ====================================================================
  # Errors.
  # ====================================================================

  e <- function (..., msg) expect_error(rpca_joint(..., cpus = 1), msg)
  e(tabs$a,                                msg = '`counts` must be a list of count tables')
  e(as.data.frame(tabs$a),                 msg = '`counts` must be a list of count tables')
  e(list(),                                msg = '`counts` must be a list of count tables')
  e(stats::setNames(tabs, c('a', 'a')),    msg = 'Table names must be unique')
  e(stats::setNames(tabs, c('a', NA)),     msg = 'must be named \\(or none\\)')
  e(list(a = tabs$a, b = tabs$b[0, ]),       msg = 'Table "b": `counts` must be a valid numeric matrix')
  e(list(a = tabs$a, b = -tabs$b),         msg = 'Table "b": `counts` must not contain negative')
  e(list(a = tabs$a, b = tabs$b * NA),     msg = 'Table "b": `counts` must not contain NA')
  e(list(a = tabs$a, b = `colnames<-`(tabs$b, colnames(tabs$a)[1:10])), msg = "'a1', 'a2', 'a3', 'a4', 'a5', and 5 more are repeated")
  e(list(a = tabs$a, b = `colnames<-`(tabs$b, c('a1', paste0('b', 2:10)))), msg = "'a1' is repeated")
  e(list(a = tabs$a, b = `rownames<-`(tabs$b, NULL)), msg = "Some tables .* have sample names and some don't")
  e(list(a = un$a, b = un$b[-1, ]),        msg = 'different numbers of samples \\(24, 23\\)')
  e(list(a = tabs$a, b = `rownames<-`(tabs$b, rep('S1', 24))), msg = 'Table "b" has repeated sample names')
  e(list(a = tabs$a, b = `rownames<-`(tabs$b, paste0('X', 1:24))), msg = 'No sample is in every table of `counts` after filtering')
  e(list(a = tabs$a, b = `rownames<-`(tabs$b, paste0('X', 1:24))), norm = 'none', msg = 'No sample is in every table of `counts`\\.')
  e(list(a = tabs$a, b = tabs$b[, 1, drop = FALSE] + 1), msg = 'No sample is in every table of `counts` after filtering')
  e(tabs, n_test_samples = 24,              msg = '`n_test_samples` \\(24\\) must be less than the number of samples used \\(24\\)')
  e(tabs, n_test_samples = 23,              msg = 'at least 2 training samples; 23 of the 24')
  e(tabs, test_samples = rownames(ord)[-1], msg = 'at least 2 training samples; 23 of the 24')
  e(tabs, n_test_samples = -1,              msg = '`n_test_samples` must be a whole number')
  e(tabs, n_test_samples = 1.5,             msg = '`n_test_samples` must be a whole number')
  e(tabs, test_samples = c('S1', 'Q1'),     msg = "names 'Q1', which is not a sample of `counts`\\.")
  e(tabs, test_samples = c('Q2', 'Q1'),     msg = "names 'Q2', 'Q1', which are not samples of `counts`\\.")
  e(tabs, test_samples = 'tt',              msg = "names 'tt', which is not a sample .* \\(or a column of `data`, which is not given\\)")
  e(tabs, test_samples = c('S1', NA),       msg = '`test_samples` must not contain NA')
  e(tabs, test_samples = c(TRUE, FALSE),    msg = 'one value \\(TRUE or FALSE\\) for each of the 24 samples')
  e(tabs, test_samples = list('S1'),        msg = '`test_samples` must be sample names, a logical vector')
  e(tabs, test_samples = 'tt', data = transform(meta, tt = 'x'), msg = 'Column "tt" of `data` must hold "train" or "test".*have other values')
  e(tabs, test_samples = 'tt', data = meta[1:23, , drop = FALSE], msg = 'no row in `data`')
  e(tabs, test_samples = 'tt', data = transform(meta, tt = replace(tt, 1, NA)), msg = "'S24' has another value")
  e(tabs, norm = 'clr',                     msg = '`norm` must be "rclr" or "none"')
  e(tabs, norm = NA,                        msg = '`norm` must be "rclr" or "none"')
  e(list(a = tabs$a, b = tabs$b * Inf), norm = 'none', msg = 'Table "b": `counts` must not contain infinite values')
  e(list(a = tabs$a, b = matrix('x', 2, 2)), norm = 'none', msg = 'Table "b": `counts` must be numeric')
  e(tabs, n_axes = 0,                       msg = '`n_axes` must be a whole number from 1 to 10')
  e(tabs, n_axes = 11,                      msg = '`n_axes` must be a whole number from 1 to 10')
  e(tabs, max_iters = 0,                    msg = '`max_iters` must be a whole number')
  e(tabs, min_sample_count = -1,            msg = '`min_sample_count` must be a number of at least 0')
  e(tabs, min_feature_count = NA,           msg = '`min_feature_count` must be a number of at least 0')
  e(tabs, min_feature_frequency = 101,      msg = '`min_feature_frequency` must be a number from 0 to 100')
  e(tabs, distances = NA,                   msg = '`distances` must be TRUE or FALSE')
  e(tabs, margin = 3,                       msg = '`margin` must be 1 or 2')
  expect_error(rpca_joint(tabs, cpus = 0), '`cpus`')



  # ====================================================================
  # The C function's intermediate results, and divergence.
  # ====================================================================

  tb <- rpca_joint_tables(tabs, 1L, 'rclr', 0, 0, 0, 'error', 1L)
  is_t <- tb$samples %in% test
  res <- .Call(C_rpca_joint, tb$csr, is_t, 3L, 5L, 1e4, FALSE, TRUE, 1L)
  d   <- res$debug
  expect_identical(names(d), c('u0', 'v0', 's0', 'sv0', 'u', 's', 'v', 'gemelli', 'cv_tables'))
  expect_identical(dim(d$u0), c(20L, 3L))
  expect_true(all(diff(d$sv0) >= 0))                     # svds()'s order: smallest first
  expect_equal(colSums(d$u0^2), rep(20, 3), tolerance = 1e-10)
  expect_equal(colSums(d$v0^2), rep(25, 3), tolerance = 1e-10)
  expect_true(all(diff(diag(d$s)) <= 0) && all(d$s[upper.tri(d$s)] == 0))
  expect_equal(colMeans(d$cv_tables), res$cv, tolerance = 1e-14)
  expect_equal(unname(unclass(ord)[, 1:3]), sweep(d$gemelli, 2, res$sv, '*'), tolerance = 1e-14)
  expect_error(.Call(C_rpca_joint, tb$csr, is_t, 3L, 5L, 0.05, FALSE, FALSE, 1L), 'diverged')



  # ====================================================================
  # Threads: the same results for any `cpus`, on tables large enough to
  # split each pass over the observed values among threads.
  # ====================================================================

  big <- joint_tables(150, c(280, 260), depth = 50000, dropout = 0.05)
  b1  <- rpca_joint(big, n_test_samples = 10, distances = TRUE, cpus = 1)
  expect_identical(rpca_joint(big, n_test_samples = 10, distances = TRUE, cpus = 2), b1)

#})
