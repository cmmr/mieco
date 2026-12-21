# (Validation tier. The build tier's tests/full/build/test-mieco.r has the rest.)

#test_that("mieco results", {

  # The core of every result (?mieco, R/mieco.r, R/plot_types.r,
  # R/plot_fns.r): the class `mieco` ahead of the base class, and the
  # `.mieco` list (fn, kind, title, plots, norm, history, and `clust`),
  # which print() never shows; the history of the functions that made a
  # result; plot() and the plot_*() functions; arithmetic, conversions and
  # subsetting.

  cpus <- 1L
  x    <- iris[, 1:4]
  rownames(x) <- paste0('s', 1:150)
  meta <- data.frame(Species = iris$Species, row.names = rownames(x))

  set.seed(1)
  cnt <- matrix(
    rpois(30 * 8, 20), 30, 8,
    dimnames = list(paste0('S', 1:30), paste0('F', 1:8)) )
  cnt[1:15, 1:2] <- cnt[1:15, 1:2] * 4L
  cmeta <- data.frame(
    row.names = rownames(cnt),
    g   = rep(c('a', 'b'), each = 15),
    age = seq(20, 78, by = 2),
    stringsAsFactors = FALSE )
  # Draws without error; gives its argument invisibly.
  invisibly <- function (expr, x) {
    v <- withVisible(expr)
    identical(v$value, x) && !v$visible
  }

  grDevices::pdf(NULL)



  # One result of each base type. ====

  d   <- bray(x, norm = 'percent', cpus = cpus)               # a dist
  o   <- pcoa(d, n_axes = 2, cpus = cpus)                     # a matrix
  dt  <- da_ttest(cnt, 'g', cmeta, pseudocount = 1, cpus = cpus)  # a data frame
  p   <- permanova(d, 'Species', meta, permutations = 9, cpus = cpus)  # a list
  a   <- shannon(cnt, cpus = cpus)                            # a vector


  # History. ====


  # A second mieco input: its history under `inputs`.
  eu <- euclidean(x[, 1:2], cpus = cpus)
  mt <- mantel(d, eu, permutations = 9, cpus = cpus)

  # Small: the history holds no per-sample values, so 200 samples take no
  # more room than 30.
  set.seed(2)


  # plot(). ====

  old <- options(mieco.plot_note = FALSE)
  options(old)

  # Each plot function rejects what it can't draw, clearly.
  routers <- setdiff(PLOT_NAMES, 'tree')
  for (pl in routers) {
    f <- get(paste0('plot_', pl))
    e <- tryCatch(f(list(a = 1)), error = function (e) e)
    expect_inherits(e, 'mieco_input_error', info = pl)
    expect_true(startsWith(conditionMessage(e), paste0('plot_', pl, '() ')), info = pl)
    expect_identical(e$arg, 'x', info = pl)
  }



  # Arithmetic. ====

  # Distances: new values, so no title or metric; still clustered.
  dc <- bray(x, clust = 'average', cpus = cpus)
  for (s in list(sqrt(dc), 1 - dc, dc * 2, -dc, round(dc, 2), dc / dc)) {
    expect_identical(class(s), c('mieco', 'dist'))
    expect_true(is_mieco(s, 'dist'))
    expect_null(attr(s, 'method'))
    expect_null(attr(s, '.mieco')$title)
    expect_identical(attr(s, '.mieco')$clust, 'average')
    expect_identical(attr(s, 'order'), attr(dc, 'order'))
    expect_identical(dist_plot_name(s)$title, 'Distances')
    expect_true(invisibly(plot(s), s))
  }
  expect_null(attr(sqrt(d), '.mieco')$title)



  # Subsetting a data frame result with `[`. ====

  # Rows keep everything: the class and `.mieco` (whose history now
  # describes more rows than there are), and print() and plot() work.
  dr <- dt[dt$p_value < 0.5, ]
  expect_true(invisibly(plot(dr, type = 'volcano'), dr))
  expect_true(invisibly(plot_ma(dr), dr))

  # Columns are a plain data frame (`[.mieco`): no class mieco, `.mieco` or
  # other attribute; print() and plot() are base R's.
  dcol <- dt[, c('feature', 'diff', 'p_value')]
  grDevices::pdf(NULL)
  expect_silent(plot(dcol[, c('diff', 'p_value')]))
  grDevices::dev.off()
  expect_error(plot_volcano(dcol), class = 'mieco_input_error')
  # A column of it, and a vector's or a matrix's subset, are plain.
  expect_identical(dt$diff, unclass(dt)$diff)
  expect_null(oldClass(a[1:3]))
  expect_null(attr(a[1:3], '.mieco'))
  expect_false(is_mieco(o[1:5, ]))
  expect_null(attr(o[1:5, ], '.mieco'))



  # Titles. ====

  # Ordinations: the method's name, then the distances' title.
  expect_identical(attr(pcoa(dc, cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity')
  expect_true(any(capture.output(print(o)) == '# Principal Coordinates Analysis of Bray-Curtis Dissimilarity'))
  expect_null(attr(o, 'dist'))
  expect_null(attr(o, 'ord'))
  for (m in list_dist_ords('id')) {
    args <- list(d, m, cpus = cpus)
    if ('groups' %in% names(formals(get(m)))) args <- c(args, list(groups = 'Species', data = meta))
    if (m == 'isomap') args$n_neighbors <- 50
    r <- do.call(dist_ord, args)
    expect_identical(
      attr(r, '.mieco')$title,
      paste(list_dist_ords()$name[list_dist_ords()$id == m], 'of Bray-Curtis Dissimilarity'), info = m )
    expect_identical(attr(r, '.mieco')$fn, m, info = m)
    expect_true(is_mieco(r, 'ord'), info = m)
  }

  # Without a title to name: plain matrices, stats::dist(), counts.
  expect_identical(attr(pcoa(as.matrix(d), cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis')
  expect_identical(attr(pcoa(stats::dist(x), cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis')
  expect_identical(attr(pca(x, cpus = cpus), '.mieco')$title, 'Principal Component Analysis')
  expect_identical(attr(procrustes(o, pca(x, n_axes = 2, cpus = cpus), cpus = cpus), '.mieco')$title, 'Procrustes Rotation')

  # Tests: the test's name, then the distances' title, also print()'s
  # heading; mantel() names both matrices.
  expect_identical(capture.output(print(p))[[1]], attr(p, '.mieco')$title)
  expect_identical(test_title(p), attr(p, '.mieco')$title)
  for (t in list(
      anosim(d, 'Species', meta, permutations = 9, cpus = cpus),
      mrpp(d, 'Species', meta, permutations = 9, cpus = cpus),
      suppressWarnings(permdisp(d, 'Species', meta, permutations = 9, cpus = cpus)) ))
    expect_true(endsWith(attr(t, '.mieco')$title, ' of Bray-Curtis Dissimilarity'), info = attr(t, '.mieco')$fn)
  expect_identical(attr(mt, '.mieco')$title, 'Mantel test (Pearson) of Bray-Curtis Dissimilarity and Euclidean Distance')
  expect_identical(attr(mantel(d, x[, 1], permutations = 9, cpus = cpus), '.mieco')$title,
    'Mantel test (Pearson) of Bray-Curtis Dissimilarity')
  expect_identical(attr(mantel(as.matrix(d), eu, permutations = 9, cpus = cpus), '.mieco')$title, 'Mantel test (Pearson)')
  expect_identical(attr(permanova(as.matrix(d), 'Species', meta, permutations = 0, cpus = cpus), '.mieco')$title,
    'Permutational multivariate analysis of variance (PERMANOVA)')

  # envfit(): the ordination's title.
  expect_identical(attr(envfit(o, meta, permutations = 9, cpus = cpus), '.mieco')$title,
    'Fitted variables on Principal Coordinates Analysis of Bray-Curtis Dissimilarity')
  expect_identical(attr(envfit(unclass(o)[, 1:2], meta, permutations = 9, cpus = cpus), '.mieco')$title, 'Fitted variables')

  # A title set by the user is used, by plot() and print().
  ot <- o
  attr(ot, '.mieco')$title <- 'Iris flowers'
  expect_identical(plot_title(ot, 'x'), 'Iris flowers')
  expect_true(any(capture.output(print(ot)) == '# Iris flowers'))

#})
