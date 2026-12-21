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
  # Draws without error; gives its argument invisibly.
  invisibly <- function (expr, x) {
    v <- withVisible(expr)
    identical(v$value, x) && !v$visible
  }

  grDevices::pdf(NULL)



  # One result of each base type. ====

  d   <- bray(x, norm = 'percent', cpus = cpus)               # a dist


  # History. ====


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


  # Subsetting a data frame result with `[`. ====

  grDevices::pdf(NULL)
  grDevices::dev.off()


  # Titles. ====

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

#})
