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
  expect_silent(mieco_check('permanova', list(groups = 'site'), rb_meta))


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
  # rbiom's route: its own table, taxa by samples (margin = 2), kept so,
  # sparse in and out, with the record.
  rrb  <- suppressMessages(rarefy(Matrix::Matrix(t(m), sparse = TRUE), seed = 2, depth = 200, margin = 2))
  expect_true(inherits(rrb, 'dgCMatrix'))
  expect_identical(dim(rrb), rev(dim(m)))
  expect_identical(attr(rrb, '.mieco')$history[[1]]$fn, 'rarefy')
  expect_equal(as.matrix(Matrix::t(rrb)), unclass(ref), check.attributes = FALSE)
  rb2  <- structure(list(counts = rrb), class = 'rbiom')
  d1   <- bray(rb2)
  d2   <- bray(ref)
  expect_equal(as.vector(d1), as.vector(d2))
  fns  <- function (x) vapply(attr(x, '.mieco')$history, function (h) h$fn, '')
  expect_identical(fns(d1), c('rarefy', 'bray'))
  # `margin` says how the input is laid out: in the history, not in the
  # methods text, which reads the same for both routes.
  expect_equal(attr(d1, '.mieco')$history[[1]]$args$margin, 2)
  expect_identical(methods_text(d1), methods_text(d2))
  expect_false(any(grepl('margin', methods_text(d1))))
  expect_identical(methods_text(pcoa(d1)), methods_text(pcoa(d2)))
  expect_identical(fns(shannon(rb2)), fns(shannon(ref)))
  # rarefy, normalize, bray: through the object and through the matrix.
  n1 <- normalize(rb2, 'percent')
  n2 <- normalize(ref, 'percent')
  expect_identical(rownames(n1), rownames(m))
  expect_equal(as.matrix(n1), unclass(n2), check.attributes = FALSE)
  b1 <- bray(n1)
  b2 <- bray(n2)
  expect_equal(as.vector(b1), as.vector(b2))
  expect_identical(fns(b1), c('rarefy', 'normalize', 'bray'))
  expect_identical(fns(b1), fns(b2))
  expect_identical(methods_text(b1), methods_text(b2))
  # The record's `norm` follows too: rarefying again, as for the matrix.
  e1 <- suppressMessages(rarefy(rb2, depth = 100))
  e2 <- suppressMessages(rarefy(ref, depth = 100))
  expect_equal(as.matrix(e1), unclass(e2), check.attributes = FALSE)
  expect_identical(attr(e1, '.mieco')$norm, attr(e2, '.mieco')$norm)
  expect_identical(attr(count_rollup(rb2, rep(c('a', 'b'), 3)), '.mieco')$history[[1]]$fn, 'rarefy')
  # Without a record: a step of its own.
  expect_identical(length(attr(bray(rb), '.mieco')$history), 1L)


  #----------------------------------------------------------------------------
  # Every exported function that takes `counts`, from its probe in
  # schema_probes.r: run on the matrix and with the table given as an rbiom
  # stand-in (taxa by samples) and as a moxi object (helper.r; as the matrix
  # is), the same result. A table comes back with the samples in rows, as
  # from the matrix. Then the arguments that take
  # a count table beside another input (assoc_cohesion(x =),
  # assoc_network_robustness(), envfit(), ...).
  #----------------------------------------------------------------------------
  local({
    source('schema_probes.r', local = TRUE)
    fx    <- schema_fixtures()
    ns    <- asNamespace('mieco')
    strip <- function (x) {
      if (is.list(x) && !is.data.frame(x)) {
        a <- attributes(x)
        x <- lapply(x, strip)
        attributes(x) <- a[names(a) != '.mieco']
      }
      attr(x, '.mieco') <- NULL
      x
    }
    kinds <- vapply(ns$FN_RETURNS, function (r) paste(r$kind, collapse = ','), '')
    swept <- character(0)
    fx$moxi_object <- moxi_object
    grDevices::pdf(NULL)
    for (fn in sort(names(SCHEMA_PROBES))) {
      f <- get0(fn, ns, mode = 'function')
      if (is.null(f) || !'counts' %in% names(formals(f))) next
      pr <- SCHEMA_PROBES[[fn]]
      if (identical(pr[[1]], quote(suppressWarnings))) pr <- pr[[2]]
      cl <- match.call(f, pr)
      if (is.null(cl$counts)) next
      m <- eval(cl$counts, fx)
      if (length(dim(m)) != 2L || is.data.frame(m) || inherits(m, 'dist')) next   # a list, or distances
      mg <- if (is.null(cl$margin)) 1L else eval(cl$margin, fx)
      ob <- cl
      ob$margin <- NULL
      r1 <- suppressWarnings(suppressMessages(eval(cl, fx)))
      for (cls in c('rbiom', if (!is.null(rownames(m)) && !is.null(colnames(m))) 'moxi')) {
        ob$counts <- switch(
          cls,
          rbiom = call('structure', call('list', counts = if (identical(as.integer(mg), 2L)) cl$counts else call('t', cl$counts)), class = 'rbiom'),
          moxi  = call('moxi_object', cl$counts, flip = identical(as.integer(mg), 2L)) )
        info <- paste(fn, cls)
        r2 <- tryCatch(suppressWarnings(suppressMessages(eval(ob, fx))), error = function (e) e)
        expect_false(inherits(r2, 'error'), info = paste(info, if (inherits(r2, 'error')) conditionMessage(r2)))
        if (inherits(r2, 'error')) next
        swept <- c(swept, info)
        if (kinds[[fn]] %in% c('table', 'batch')) {
          expect_identical(dimnames(r2), dimnames(r1), info = info)
          expect_equal(unname(as.matrix(strip(r2))), unname(as.matrix(strip(r1))), check.attributes = FALSE, info = info)
        }
        else if (fn == 'ancombc2') {
          # Its sensitivity fits record their calls' arguments, which differ.
          expect_equal(strip(r2)[setdiff(names(r2), 'sensitivity')], strip(r1)[setdiff(names(r1), 'sensitivity')], info = info)
        }
        else expect_equal(strip(r2), strip(r1), info = info)
      }
    }
    expect_true(sum(endsWith(swept, 'rbiom')) > 150L)
    expect_true(sum(endsWith(swept, 'moxi')) > 150L)
    expect_true(all(c('assoc_cohesion', 'normalize', 'rarefy', 'bray', 'shannon', 'ancombc', 'random_forest',
                      'plot_composition', 'sparcc', 'feature_volatility') %in% sub(' .*', '', swept)))

    fx$rbo <- function (m) structure(list(counts = t(m)), class = 'rbiom')
    same <- function (a, b, info) {
      r1 <- suppressWarnings(suppressMessages(eval(a, fx)))
      r2 <- suppressWarnings(suppressMessages(eval(b, fx)))
      expect_equal(strip(r2), strip(r1), info = info)
    }
    same(quote(assoc_cohesion(counts, x = sparcc(counts, n_draws = 5), n_draws = 5, cpus = cpus)),
         quote(assoc_cohesion(rbo(counts), x = sparcc(rbo(counts), n_draws = 5), n_draws = 5, cpus = cpus)), 'assoc_cohesion(x =)')
    same(quote(assoc_network_robustness(net, counts = counts, cpus = cpus)),
         quote(assoc_network_robustness(net, counts = rbo(counts), cpus = cpus)), 'assoc_network_robustness')
    same(quote(assoc_network_compare(net, net2, permutations = 9L, counts = counts[, 1:10], groups = 'grp', data = meta, cpus = cpus)),
         quote(assoc_network_compare(net, net2, permutations = 9L, counts = rbo(counts[, 1:10]), groups = 'grp', data = meta, cpus = cpus)), 'assoc_network_compare')
    same(quote(envfit(ord, meta[, c('x', 'grp')], counts = counts, permutations = 9, cpus = cpus)),
         quote(envfit(ord, meta[, c('x', 'grp')], counts = rbo(counts), permutations = 9, cpus = cpus)), 'envfit(counts =)')
    same(quote(enterotype(counts, n_types = 2:3, cpus = cpus)), quote(enterotype(rbo(counts), n_types = 2:3, cpus = cpus)), 'enterotype')
    same(quote(diablo(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = 2, cpus = cpus)),
         quote(diablo(list(a = rbo(counts), b = rbo(sqrt(counts))), 'grp', meta, n_features = 2, cpus = cpus)), 'diablo blocks')
    grDevices::dev.off()
  })


  #----------------------------------------------------------------------------
  # `data` from `counts`: an object's metadata, when `data` isn't given and
  # an argument names one of its columns (a stand-in object, as above).
  #----------------------------------------------------------------------------
  rb12 <- structure(list(counts = t(cts), metadata = rb_meta[o, ]), class = 'rbiom')
  # A per-sample argument naming a column; the call records no `data`.
  a <- da_wilcoxon(rb12, 'site', contrast = c('a', 'b'))
  expect_equal(no_mieco(a), no_mieco(da_wilcoxon(cts, 'site', meta, contrast = c('a', 'b'))))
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


  #----------------------------------------------------------------------------
  # rbiom itself, when installed: its object as `counts` (the table, tree
  # and taxonomy) and as `data`, and its `$metadata` (a tibble).
  #----------------------------------------------------------------------------
  if (requireNamespace('rbiom', quietly = TRUE)) {

    biom <- do.call(`::`, list('rbiom', 'hmp50'))
    m    <- t(as.matrix(biom$counts))

    # The table, transposed to samples in rows.
    d <- bray(biom)
    expect_equal(as.vector(d), as.vector(bray(m)))
    expect_identical(attr(d, 'Labels'), biom$samples)
    expect_equal(as.vector(shannon(biom)), as.vector(shannon(m)))
    expect_identical(names(shannon(biom)), biom$samples)

    # Its tree, when `tree` isn't given.
    expect_equal(as.vector(unweighted_unifrac(biom)), as.vector(unweighted_unifrac(m, tree = biom$tree)))
    expect_equal(as.vector(faith(biom)), as.vector(faith(m, tree = biom$tree)))
    expect_equal(as.vector(beta_div(biom, 'weighted_unifrac')), as.vector(weighted_unifrac(m, tree = biom$tree)))

    # Its taxonomy: features summed to a rank, named in any case, with the
    # samples in rows (as mieco's functions take a table by default).
    ph <- count_rollup(biom, 'Phylum')
    expect_identical(rownames(ph), biom$samples)
    expect_identical(no_mieco(ph), no_mieco(count_rollup(biom, 'phylum')))
    expect_equal(Matrix::rowSums(ph), Matrix::colSums(biom$counts))
    tx <- biom$taxonomy
    expect_identical(sort(colnames(ph)), sort(unique(as.character(tx$Phylum))))
    # The same as rolling up the matrix, transposed.
    ref <- count_rollup(t(as.matrix(biom$counts)), stats::setNames(as.character(tx$Phylum), tx$.otu))
    expect_equal(no_mieco(as.matrix(ph)), no_mieco(ref)[, colnames(ph)])
    # A rolled-up table goes on with no margin.
    expect_equal(as.vector(bray(ph)), as.vector(bray(as.matrix(ph))))

    # The scripts' route: rarefied by rbiom (its counts carrying mieco's
    # record, as rbiom::rarefy() keeps it: here set by hand), rolled up,
    # then mieco's functions with `data = biom`.
    rb  <- structure(list(counts = suppressMessages(rarefy(biom$counts, depth = 1000, seed = 1, margin = 2)),
                          metadata = biom$metadata, taxonomy = biom$taxonomy), class = 'rbiom')
    gen <- count_rollup(rb, 'Genus')
    expect_identical(vapply(attr(gen, '.mieco')$history, function (h) h$fn, ''), c('rarefy', 'count_rollup'))
    d   <- bray(gen)
    expect_identical(vapply(attr(d, '.mieco')$history, function (h) h$fn, ''), c('rarefy', 'count_rollup', 'bray'))
    mtx <- suppressMessages(rarefy(m, depth = 1000, seed = 1))
    gm  <- count_rollup(mtx, stats::setNames(as.character(tx$Genus), tx$.otu))
    expect_equal(as.vector(bray(gm)), as.vector(d))
    expect_identical(sub('count_rollup\\([^)]*\\)', '', methods_text(d)), sub('count_rollup\\([^)]*\\)', '', methods_text(bray(gm))))
    r1  <- permanova(d, 'Body Site', biom, permutations = 99, seed = 1)
    expect_equal(r1$n_samples, nrow(gen))
    grDevices::pdf(NULL)
    expect_silent(plot_composition(gen, groups = 'Body Site', data = biom))
    # A column named without `data`: the table carries no metadata, and the
    # error says to give it.
    expect_error(plot_composition(gen, groups = 'Body Site'), 'data = biom', class = 'mieco_input_error')
    expect_error(da_wilcoxon(gen, 'Body Site'), 'data = biom', class = 'mieco_input_error')
    grDevices::dev.off()

    # A subset, rarefied by rbiom: its results with the whole object's
    # metadata, with its own, as a tibble or as the object.
    sub <- do.call(`::`, list('rbiom', 'rarefy'))(
      subset(biom, `Body Site` %in% c('Saliva', 'Stool', 'Mid vagina')), depth = 1000 )
    dm  <- bray(sub)
    md  <- as.data.frame(sub$metadata)
    rownames(md) <- md$.sample
    ref <- permanova(dm, 'Body Site', md, permutations = 99, seed = 1)
    for (dat in list(biom$metadata, sub$metadata, biom, sub)) {
      res <- permanova(dm, 'Body Site', dat, permutations = 99, seed = 1)
      expect_equal(res$statistic, ref$statistic)
      expect_equal(res$n_samples, ref$n_samples)
    }
    a1 <- alpha_test(shannon(sub), 'kruskal', 'Body Site', biom$metadata)
    a2 <- alpha_test(shannon(sub), 'kruskal', 'Body Site', md)
    expect_equal(a1$statistic, a2$statistic)
    da1 <- da_wilcoxon(sub, 'Body Site', biom$metadata, contrast = c('Saliva', 'Stool'))
    da2 <- da_wilcoxon(t(as.matrix(sub$counts)), 'Body Site', md, contrast = c('Saliva', 'Stool'))
    expect_equal(as.data.frame(da1), as.data.frame(da2))

    grDevices::pdf(NULL)
    ord <- pcoa(dm)
    expect_identical(plot_scatter(ord, groups = 'Body Site', data = biom$metadata), ord)
    expect_identical(plot(ord, 'Body Site', biom), ord)
    cb  <- plot_composition(sub, groups = 'Body Site', data = biom$metadata, feature_groups = 'Phylum')
    expect_equal(cb, plot_composition(sub, groups = 'Body Site', data = md, feature_groups = 'Phylum'))
    ah  <- plot_abundance(sub, groups = 'Body Site', data = biom$metadata, feature_groups = 'Phylum')
    expect_equal(ah, plot_abundance(sub, groups = 'Body Site', data = md, feature_groups = 'Phylum'))
    # The whole object's factor has 5 levels; 3 among the samples drawn.
    tp  <- plot_ternary(sub, groups = 'Body Site', data = biom$metadata)
    expect_identical(names(tp)[1:3], c('Mid vagina', 'Saliva', 'Stool'))
    grDevices::dev.off()

    # The clades of its taxonomy, with `taxonomy = TRUE`.
    lf1 <- lefse(sub, 'Body Site', biom$metadata, taxonomy = TRUE)
    lf2 <- lefse(t(as.matrix(sub$counts)), 'Body Site', md, taxonomy = as.data.frame(sub$taxonomy))
    expect_equal(as.data.frame(lf1), as.data.frame(lf2))
    expect_true(any(grepl('|', as.data.frame(lf1)$feature, fixed = TRUE)))

    # assoc_cohesion() of a rarefied object, with SparCC's correlations:
    # as of the matrix.
    rr  <- do.call(`::`, list('rbiom', 'rarefy'))(biom, depth = 1000)
    co1 <- suppressMessages(assoc_cohesion(rr, n_draws = 5, x = sparcc(rr)))
    mm  <- t(as.matrix(rr$counts))
    co2 <- suppressMessages(assoc_cohesion(mm, n_draws = 5, x = sparcc(mm)))
    expect_equal(no_mieco(co1), no_mieco(co2))
    expect_identical(methods_text(co1), methods_text(co2))

    # The owner's one-liner: the object's metadata for `y`, and the plot.
    grDevices::pdf(NULL)
    rf <- suppressMessages(random_forest(biom, y = 'Body Site', n_trees = 50))
    expect_identical(plot_heatmap(rf), rf)
    expect_identical(sort(rownames(rf$confusion)), sort(levels(biom$metadata$`Body Site`)))
    expect_false('data' %in% c(names(attr(rf, '.mieco')$history[[1]]$args), attr(rf, '.mieco')$history[[1]]$omitted))
    expect_true(any(grepl("random_forest(y = 'Body Site'", methods_text(rf), fixed = TRUE)))
    grDevices::dev.off()
    # A formula-based function.
    expect_equal(no_mieco(da_lm(sub, formula = ~ `Body Site` + Age)),
                 no_mieco(da_lm(t(as.matrix(sub$counts)), formula = ~ `Body Site` + Age, data = md)))
    expect_identical(names(mieco_check('random_forest', list(y = 'Body Site'), mieco_data(biom))), 'y')

    # mieco_data(): the object's ranks, and its metadata given as `data`.
    md2 <- mieco_data(biom, biom$metadata)
    expect_identical(md2$ranks, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus'))
    expect_identical(md2$n_samples, 50L)
    expect_identical(names(md2$columns), c('Age', 'BMI', 'Body Site', 'Sex'))
    expect_identical(mieco_data(biom, biom), md2)
    # Without `data`: the object's own metadata, as the functions take it.
    expect_identical(mieco_data(biom), md2)
  }

#})
