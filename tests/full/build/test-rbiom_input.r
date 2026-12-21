# (Build tier. The validation tier's tests/full/validation/test-rbiom_input.r has the rest.)

#test_that("rbiom's metadata as `data`; an rbiom object as `counts`", {

  # Twelve samples of eight features, and their metadata: with the samples
  # as row names, and as rbiom keeps it (`biom$metadata`): the samples in a
  # column `.sample`, no row names, here in another order and with two
  # samples more (as after rbiom's subsetting or rarefying of the table).
  set.seed(1)
  cts  <- matrix(
    stats::rpois(12 * 8, 20) * rep(1:8, each = 12), 12, 8,
    dimnames = list(paste0('S', 1:12), paste0('F', 1:8)) )
  meta <- data.frame(
    row.names = rownames(cts),
    site      = rep(c('a', 'b', 'c'), 4),
    ph        = c(5.1, 6.3, 5.8, 7.0, 6.1, 5.5, 6.8, 7.2, 5.3, 6.0, 6.6, 5.9),
    lat       = c(1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4),
    lon       = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 5),
    stringsAsFactors = FALSE )
  o       <- c(12:1)
  rb_meta <- data.frame(
    .sample = c(rownames(meta)[o], 'X1', 'X2'),
    site    = c(meta$site[o], 'a', 'b'),
    ph      = c(meta$ph[o], 9, 9),
    lat     = c(meta$lat[o], 9, 8),
    lon     = c(meta$lon[o], 7, 9),
    stringsAsFactors = FALSE )


  # sample_data(): `.sample` becomes the row names, and leaves the columns.
  sd <- sample_data(rb_meta)
  expect_identical(class(sd), 'data.frame')
  expect_identical(rownames(sd), rb_meta$.sample)
  expect_identical(names(sd), c('site', 'ph', 'lat', 'lon'))
  expect_identical(sample_data(meta), meta)
  expect_null(sample_data(NULL))
  # Not sample names: duplicated, missing, or a data frame with row names.
  dup <- rb_meta
  dup$.sample[[2]] <- dup$.sample[[1]]
  expect_identical(sample_data(dup), dup)
  na <- rb_meta
  na$.sample[[2]] <- NA
  expect_identical(sample_data(na), na)
  named <- meta
  named$.sample <- rev(rownames(meta))
  expect_identical(sample_data(named), named)


  # Matched to the samples by `.sample`, by every function that returns a
  # result (mieco_begin()).
  dm  <- bray(cts)
  a   <- permanova(dm, 'site', meta, permutations = 99, seed = 1)
  b   <- permanova(dm, 'site', rb_meta, permutations = 99, seed = 1)
  expect_equal(b$statistic, a$statistic)
  expect_equal(b$p_value, a$p_value)
  expect_equal(b$n_samples, 12L)
  a   <- mantel(dm, 'ph', meta, permutations = 99, seed = 1)
  b   <- mantel(dm, 'ph', rb_meta, permutations = 99, seed = 1)
  expect_equal(b$statistic, a$statistic)
  a   <- da_wilcoxon(cts, 'site', meta, contrast = c('a', 'b'))
  b   <- da_wilcoxon(cts, 'site', rb_meta, contrast = c('a', 'b'))
  expect_equal(as.data.frame(b), as.data.frame(a))
  sh  <- shannon(cts)
  a   <- alpha_test(sh, 'kruskal', 'site', meta)
  b   <- alpha_test(sh, 'kruskal', 'site', rb_meta)
  expect_equal(b$statistic, a$statistic)
  # A data frame of the metadata without `.sample` or row names is still
  # matched in order.
  plain <- meta
  rownames(plain) <- NULL
  expect_equal(permanova(dm, 'site', plain, permutations = 99, seed = 1)$statistic,
               permanova(dm, 'site', meta, permutations = 99, seed = 1)$statistic)


  # And by the plots: of results (plot_route(), `data` by name or by
  # position) and of count tables.
  grDevices::pdf(NULL)
  ord <- pcoa(dm)
  expect_identical(plot_scatter(ord, groups = 'site', data = rb_meta), ord)
  expect_identical(plot(ord, 'site', rb_meta), ord)
  expect_silent(plot_heatmap(dm, groups = 'site', data = rb_meta))
  tp1 <- plot_ternary(cts, parts = c('F1', 'F2', 'F3'), groups = 'site', data = meta)
  tp2 <- plot_ternary(cts, parts = c('F1', 'F2', 'F3'), groups = 'site', data = rb_meta)
  expect_identical(as.character(tp2$group), meta$site)
  expect_equal(tp2, tp1)
  cb1 <- plot_composition(cts, groups = 'site', data = meta)
  cb2 <- plot_composition(cts, groups = 'site', data = rb_meta)
  expect_equal(cb2, cb1)
  grDevices::dev.off()


  # plot_ternary(): the groups are those of the samples drawn; a factor's
  # levels without samples are not vertices.
  grDevices::pdf(NULL)
  g5  <- factor(meta$site, levels = c('a', 'b', 'c', 'd', 'e'))
  tp  <- plot_ternary(cts, groups = g5)
  expect_identical(names(tp)[1:3], c('a', 'b', 'c'))
  expect_identical(tp, plot_ternary(cts, groups = meta$site))
  m5  <- meta
  m5$site <- factor(m5$site, levels = c('e', 'a', 'd', 'b', 'c'))
  expect_identical(names(plot_ternary(cts, groups = 'site', data = m5))[1:3], c('a', 'b', 'c'))
  expect_error(plot_ternary(cts, groups = factor(rep(c('a', 'b'), 6), levels = c('a', 'b', 'c'))),
               'exactly 3 levels \\(it has 2\\)', class = 'mieco_input_error')
  grDevices::dev.off()


  # moran_i(): `x` with `data` is matched to the samples by name, when its
  # values are named by every sample; else by the rows of `data`.
  x   <- stats::setNames(meta$ph, rownames(meta))
  ref <- moran_i(x, c('lat', 'lon'), meta, permutations = 99, seed = 1)
  shuffled <- x[c(5:12, 1:4)]
  m1  <- moran_i(shuffled, c('lat', 'lon'), meta, permutations = 99, seed = 1)
  expect_equal(m1$statistic, ref$statistic)
  expect_equal(m1$p_value, ref$p_value)
  m2  <- moran_i(shuffled, c('lat', 'lon'), rb_meta[o, ], permutations = 99, seed = 1)
  expect_equal(m2$statistic, ref$statistic)
  m3  <- moran_i(x, c('lat', 'lon'), sample_data(rb_meta)[rownames(meta), ], permutations = 99, seed = 1)
  expect_equal(m3$statistic, ref$statistic)
  # Unnamed: one value per row of `data`, in its order.
  m4  <- moran_i(unname(x)[o], c('lat', 'lon'), meta[o, ], permutations = 99, seed = 1)
  expect_equal(m4$statistic, ref$statistic)
  # With distances between the samples as `space`.
  sp  <- stats::dist(meta[c('lat', 'lon')])
  expect_equal(moran_i(shuffled, sp, meta[o, ], permutations = 99, seed = 1)$statistic,
               moran_i(x, sp, permutations = 99, seed = 1)$statistic)
  # The same rule for a per-sample vector of other functions.
  expect_equal(
    permanova(dm, stats::setNames(meta$site, rownames(meta))[o], meta, permutations = 99, seed = 1)$statistic,
    permanova(dm, 'site', meta, permutations = 99, seed = 1)$statistic )


  # mieco_data() and mieco_check(): rbiom's metadata, without `.sample`.
  md <- mieco_data(cts, rb_meta)
  expect_identical(names(md$columns), c('site', 'ph', 'lat', 'lon'))
  expect_identical(md$n_samples, 12L)
  expect_identical(md$columns$site$n, c(4, 4, 4))


  #----------------------------------------------------------------------------
  # The history of an rbiom object: the `.mieco` record on its count table
  # (`biom$counts`), as mieco::rarefy() leaves it on the table it returns.
  # A stand-in object (validate_counts() reads `$counts` as of rbiom's).
  #----------------------------------------------------------------------------
  m    <- mieco::ex_counts
  rb   <- structure(list(counts = t(m)), class = 'rbiom')
  ref  <- suppressMessages(rarefy(m, seed = 2, depth = 200))
  # The object itself: the rarefied table with the samples in rows.
  rr   <- suppressMessages(rarefy(rb, seed = 2, depth = 200))
  expect_identical(dim(rr), dim(ref))
  expect_equal(unclass(rr), unclass(ref), check.attributes = FALSE)
  # Without a record: a step of its own.
  expect_identical(length(attr(bray(rb), '.mieco')$history), 1L)


  #----------------------------------------------------------------------------
  # `data` from `counts`: an object's metadata, when `data` isn't given and
  # an argument names one of its columns (a stand-in object, as above).
  #----------------------------------------------------------------------------
  rb12 <- structure(list(counts = t(cts), metadata = rb_meta[o, ]), class = 'rbiom')
  # A per-sample argument naming a column; the call records no `data`.
  a <- da_wilcoxon(rb12, 'site', contrast = c('a', 'b'))
  h <- attr(a, '.mieco')$history[[1]]
  expect_identical(h$args$groups, 'site')
  expect_false('data' %in% c(names(h$args), h$omitted))
  # A formula's variables.
  expect_equal(no_mieco(da_lm(rb12, formula = ~ site + ph)), no_mieco(da_lm(cts, formula = ~ site + ph, data = meta)))
  expect_equal(no_mieco(da_lm(rb12, formula = '~ ph')), no_mieco(da_lm(cts, formula = ~ ph, data = meta)))
  # Columns given as names.
  expect_equal(no_mieco(da_lm(rb12, groups = 'site')), no_mieco(da_lm(cts, groups = 'site', data = meta)))
  # Unchanged: vectors are matched as before, a `data` given is used as
  # given, and a name that isn't a column is still an error.
  expect_equal(no_mieco(da_wilcoxon(rb12, stats::setNames(meta$site, rownames(meta)), contrast = c('a', 'b'))),
               no_mieco(da_wilcoxon(cts, 'site', meta, contrast = c('a', 'b'))))
  other <- meta
  other$site <- rev(other$site)
  expect_equal(no_mieco(da_wilcoxon(rb12, 'site', other, contrast = c('a', 'b'))),
               no_mieco(da_wilcoxon(cts, 'site', other, contrast = c('a', 'b'))))
  expect_error(da_wilcoxon(rb12, 'nope'), 'data', class = 'mieco_input_error')
  expect_error(da_wilcoxon(cts, 'site'), 'not given', class = 'mieco_input_error')
  # Not for the functions whose defaults read every column of `data`, nor
  # for arguments whose values are choices.
  f <- function (counts, data = NULL, groups = NULL, norm = NULL, fn = 'da_wilcoxon') {
    took <- data_from_counts(environment(), fn)
    list(took = took, data = data)
  }
  expect_true(f(rb12, groups = 'site')$took)
  expect_identical(rownames(f(rb12, groups = 'site')$data), rb_meta$.sample[o])
  expect_false(f(rb12, groups = 'site', fn = 'envfit')$took)
  expect_false(f(rb12)$took)
  expect_false(f(rb12, groups = c('site', 'nope'))$took)
  expect_false(f(cts, groups = 'site')$took)
  expect_false(f(rb12, data = meta, groups = 'site')$took)
  rbn <- rb12
  rbn$metadata$clr <- 1
  expect_false(f(rbn, norm = 'clr')$took)
  # The plots of the object's table take it too; a result made from the
  # object doesn't carry it: its plot by a column needs `data` (the object).
  grDevices::pdf(NULL)
  expect_equal(plot_composition(rb12, groups = 'site'), plot_composition(cts, groups = 'site', data = meta))
  ord <- pcoa(bray(rb12))
  expect_error(plot_scatter(ord, groups = 'site'), 'not given', class = 'mieco_input_error')
  expect_identical(plot_scatter(ord, groups = 'site', data = rb12), ord)
  grDevices::dev.off()
  # mieco_data() describes the object's metadata, so mieco_check() agrees
  # with the call, which runs.
  md <- mieco_data(rb12)
  expect_identical(names(md$columns), c('site', 'ph', 'lat', 'lon'))
  expect_identical(mieco_check('da_wilcoxon', list(groups = 'site'), md), list(groups = 'site'))
  expect_error(mieco_check('da_wilcoxon', list(groups = 'nope'), md), class = 'mieco_input_error')

#})
