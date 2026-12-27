# (Build tier. The validation tier's tests/full/validation/test-mieco.r has the rest.)
source('../figure_parts.r', local = TRUE)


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

  # The names of a history's steps.
  steps <- function (r) vapply(attr(r, '.mieco')$history, function (s) s$fn, '')
  # The last step of a history.
  last_step <- function (r) {
    h <- attr(r, '.mieco')$history
    h[[length(h)]]
  }
  # The messages that `expr` gives (muffled).
  messages <- function (expr) {
    m <- character(0)
    withCallingHandlers(expr, message = function (cnd) {
      m <<- c(m, conditionMessage(cnd))
      invokeRestart('muffleMessage') })
    m
  }
  # Draws without error; gives its argument invisibly.
  invisibly <- function (expr, x) {
    v <- withVisible(expr)
    identical(v$value, x) && !v$visible
  }

  grDevices::pdf(NULL)



  # The helpers. ====

  y <- set_mieco(structure(1:3, a = 1), title = 'T', clust = 'none')
  expect_identical(names(attributes(y)), c('a', '.mieco'))
  expect_identical(attr(y, '.mieco'), list(title = 'T', clust = 'none'))
  y <- set_mieco(structure(y, b = 2), title = NULL)
  expect_identical(names(attributes(y)), c('a', 'b', '.mieco'))   # kept last
  expect_identical(attr(y, '.mieco'), list(clust = 'none'))
  expect_null(attr(set_mieco(y, clust = NULL), '.mieco'))           # dropped when empty
  expect_identical(get_mieco(y, 'clust'), 'none')
  expect_null(get_mieco(1:3, 'clust'))
  expect_identical(mieco_info(1:3), list())
  expect_identical(mieco_kind(1:3), character(0))
  expect_null(mieco_title(y))
  expect_null(mieco_title(set_mieco(1, title = '')))
  expect_null(mieco_title(set_mieco(1, title = NA_character_)))
  expect_identical(mieco_title(set_mieco(1, title = 'T')), 'T')
  expect_identical(plot_title(1, 'F'), 'F')
  expect_identical(plot_title(set_mieco(1, title = 'T'), 'F'), 'T')
  expect_identical(title_of('PCoA', 'Thing'), 'PCoA of Thing')
  expect_identical(title_of('PCoA', NULL), 'PCoA')
  expect_identical(title_of('PCoA', NA_character_), 'PCoA')

  # new_mieco(): the class by the base, and the `.mieco` list in order.
  m <- new_mieco(matrix(1:4, 2), 'ord', title = 'T', step = list())
  expect_identical(class(m), c('mieco', 'matrix', 'array'))
  expect_identical(attr(m, '.mieco'), list(fn = 'ord', kind = 'ord', title = 'T', plots = plots_of('ord')))
  expect_identical(class(new_mieco(list(a = 1), c('mytest', 'test'), step = list())), 'mieco')
  expect_identical(attr(new_mieco(list(a = 1), c('mytest', 'test'), step = list()), '.mieco')$plots, 'null')
  expect_identical(class(new_mieco(data.frame(a = 1), 'features', step = list())), c('mieco', 'data.frame'))
  expect_identical(class(new_mieco(stats::dist(1:3), 'dist', step = list())), c('mieco', 'dist'))
  expect_identical(class(new_mieco(1:3, 'alpha', step = list())), 'mieco')
  expect_identical(class(new_mieco(1:3, 'alpha', base = 'foo', step = list())), c('mieco', 'foo'))
  # Its own `plots` and `norm`; a title already set is kept; `clust` too.
  m <- new_mieco(set_mieco(1:3, title = 'Kept', clust = 'average'), 'alpha', plots = c('b', 'a'), norm = 'clr', step = list())
  expect_identical(attr(m, '.mieco'), list(fn = 'alpha', kind = 'alpha', title = 'Kept', plots = c('b', 'a'), norm = 'clr', clust = 'average'))
  expect_null(attr(new_mieco(1:3, 'nothing_drawn', step = list()), '.mieco')$plots)
  # mieco_plain(): the object underneath.
  expect_identical(mieco_plain(m), 1:3)
  expect_identical(mieco_plain(new_mieco(matrix(1:4, 2), 'ord', step = list())), matrix(1:4, 2))
  expect_identical(class(mieco_plain(new_mieco(stats::dist(1:3), 'dist', step = list()))), 'dist')
  # mieco_table(): a transformed count table.
  tb <- mieco_table(matrix(1, 2, 2), 'clr', step = list())
  expect_identical(class(tb), c('mieco', 'matrix', 'array'))
  expect_identical(attr(tb, '.mieco'), list(kind = 'table', norm = 'clr'))
  # mieco_method(): the function of the most specific kind that has one.
  expect_identical(mieco_method('print', structure(list(), .mieco = list(kind = c('permanova', 'test')))), print_mieco_test)
  expect_null(mieco_method('print', 1))
  expect_null(mieco_method('nonesuch', structure(list(), .mieco = list(kind = 'test'))))



  # One result of each base type. ====

  d   <- bray(x, norm = 'percent', cpus = cpus)               # a dist
  o   <- pcoa(d, n_axes = 2, cpus = cpus)                     # a matrix
  dt  <- da_ttest(cnt, 'g', cmeta, pseudocount = 1, cpus = cpus)  # a data frame
  p   <- permanova(d, 'Species', meta, permutations = 9, cpus = cpus)  # a list
  a   <- shannon(cnt, cpus = cpus)                            # a vector
  nm  <- normalize(cnt, 'clr', pseudocount = 1, cpus = cpus)  # a transformed table
  each <- list(dist = d, matrix = o, data.frame = dt, list = p, vector = a, table = nm)

  expect_identical(class(d),  c('mieco', 'dist'))
  expect_identical(class(o),  c('mieco', 'matrix', 'array'))
  expect_identical(class(dt), c('mieco', 'data.frame'))
  expect_identical(class(p),  'mieco')
  expect_identical(class(a),  'mieco')
  expect_identical(class(nm), c('mieco', 'matrix', 'array'))
  expect_true(is.list(p) && is.numeric(a) && is.matrix(o) && is.matrix(nm) && is.data.frame(dt))

  # fn, kind, title, plots, norm, history, in that order.
  for (nm_ in names(each)) {
    r    <- each[[nm_]]
    info <- attr(r, '.mieco')
    expect_true(is.list(info) && !is.object(info), info = nm_)
    expect_identical(names(info), intersect(c('fn', 'kind', 'title', 'plots', 'norm', 'history', 'clust', 'auto_title'), names(info)), info = nm_)
    expect_true(is.character(info$fn) && length(info$fn) == 1L, info = nm_)
    expect_true(is.character(info$kind) && length(info$kind) >= 1L, info = nm_)
    expect_identical(steps(r)[[length(steps(r))]], info$fn, info = nm_)
  }
  expect_identical(attr(d, '.mieco')$fn, 'bray')
  expect_identical(attr(d, '.mieco')$kind, 'dist')
  expect_identical(attr(d, '.mieco')$title, 'Bray-Curtis Dissimilarity')
  expect_identical(attr(d, '.mieco')$plots, 'heatmap')
  expect_identical(attr(d, '.mieco')$norm, 'percent')   # bray()'s own `norm`
  expect_identical(attr(o, '.mieco')$fn, 'pcoa')
  expect_identical(attr(o, '.mieco')$kind, 'ord')
  expect_identical(attr(o, '.mieco')$title, 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity')
  expect_identical(attr(o, '.mieco')$plots[[1]], 'scatter')
  expect_identical(attr(dt, '.mieco')$fn, 'da_ttest')
  expect_identical(attr(dt, '.mieco')$kind, c('da_ttest', 'da', 'features'))
  expect_identical(attr(dt, '.mieco')$plots, c('volcano', 'effect', 'ma', 'forest', 'rank'))
  expect_identical(attr(dt, '.mieco')$norm, 'clr')
  expect_identical(attr(p, '.mieco')$fn, 'permanova')
  expect_identical(attr(p, '.mieco')$kind, c('permanova', 'test'))
  expect_identical(attr(p, '.mieco')$title, 'Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity')
  expect_identical(attr(p, '.mieco')$plots, 'null')
  expect_identical(attr(a, '.mieco')$fn, 'shannon')
  expect_identical(attr(a, '.mieco')$kind, 'alpha')
  expect_identical(attr(a, '.mieco')$title, 'Shannon Diversity Index')
  expect_null(attr(a, '.mieco')$plots)
  expect_identical(attr(nm, '.mieco')$fn, 'normalize')
  expect_identical(attr(nm, '.mieco')$kind, 'table')
  expect_identical(attr(nm, '.mieco')$norm, 'clr')

  # `.mieco` is the last attribute.
  expect_identical(names(attributes(d)), c('class', 'Size', 'Diag', 'Upper', 'Labels', 'method', '.mieco'))
  expect_identical(tail(names(attributes(o)), 1), '.mieco')
  expect_identical(tail(names(attributes(p)), 1), '.mieco')
  expect_identical(tail(names(attributes(a)), 1), '.mieco')


  # is_mieco(), with and without a kind.
  for (nm_ in names(each)) expect_true(is_mieco(each[[nm_]]), info = nm_)
  expect_false(is_mieco(iris))
  expect_false(is_mieco(stats::dist(1:3)))
  expect_false(is_mieco(NULL))
  expect_false(is_mieco(iris, 'dist'))
  expect_true(is_mieco(d, 'dist'))
  expect_true(is_mieco(o, 'ord'))
  expect_true(is_mieco(p, 'test') && is_mieco(p, 'permanova'))
  expect_true(is_mieco(dt, 'da') && is_mieco(dt, 'features') && is_mieco(dt, 'da_ttest'))
  expect_true(is_mieco(a, 'alpha'))
  expect_true(is_mieco(nm, 'table'))
  expect_false(is_mieco(d, 'ord'))
  expect_false(is_mieco(p, 'mieco_test'))   # kinds have no prefix
  expect_true(is_mieco(o, c('test', 'ord')))   # any of them
  expect_false(is_mieco(o, character(0)))


  # print() never shows `.mieco`, whatever falls through to a base printer.
  for (nm_ in names(each)) {
    out <- capture.output(v <- withVisible(print(each[[nm_]])))
    expect_true(length(out) > 0, info = nm_)
    expect_false(any(grepl('.mieco', out, fixed = TRUE)), info = nm_)
    expect_false(any(grepl('mieco', out, fixed = TRUE) & grepl('attr', out, fixed = TRUE)), info = nm_)
    expect_identical(v$value, each[[nm_]], info = nm_)
    expect_false(v$visible, info = nm_)
  }
  expect_identical(capture.output(print(a)), capture.output(print(stats::setNames(as.vector(a), names(a)))))
  expect_identical(capture.output(print(nm)), capture.output(print(mieco_plain(nm))))
  expect_false(any(grepl('.mieco', capture.output(str(mieco_plain(o))), fixed = TRUE)))



  # History. ====

  # A chain: rarefy -> bray -> pcoa, in order; the last made it.
  r  <- rarefy(cnt, depth = 100, seed = 3)
  rd <- bray(r, cpus = cpus)
  ro <- pcoa(rd, n_axes = 2, cpus = cpus)
  expect_identical(steps(r), 'rarefy')
  expect_identical(steps(rd), c('rarefy', 'bray'))
  expect_identical(steps(ro), c('rarefy', 'bray', 'pcoa'))
  expect_identical(attr(ro, '.mieco')$history[1:2], attr(rd, '.mieco')$history)
  # The rarefaction is carried as `norm`.
  expect_identical(attr(r, '.mieco')$norm, 'rarefy')
  expect_identical(attr(ro, '.mieco')$norm, 'rarefy')

  # Arguments given a small value other than the default are kept; those
  # left at their default, given their default, or that say how to compute
  # (cpus) are not; the first mieco input isn't an argument but the
  # history before.
  expect_identical(attr(r, '.mieco')$history[[1]]$args, list(depth = 100, seed = 3))
  expect_identical(attr(r, '.mieco')$history[[1]]$omitted, 'counts')
  expect_identical(last_step(rd), list(fn = 'bray'))
  expect_identical(last_step(ro), list(fn = 'pcoa', args = list(n_axes = 2)))
  expect_identical(last_step(pcoa(rd, n_axes = formals(pcoa)$n_axes, cpus = 2L)), list(fn = 'pcoa'))
  expect_identical(last_step(bray(cnt, norm = 'none', margin = 1L, cpus = cpus)), list(fn = 'bray', omitted = 'counts'))
  expect_identical(last_step(bray(cnt, norm = 'percent', cpus = cpus))$args, list(norm = 'percent'))
  expect_identical(last_step(dt)$args, list(groups = 'g', pseudocount = 1))
  expect_identical(last_step(dt)$omitted, c('counts', 'data'))

  # A formula is kept as a string.
  pf <- permanova(d, ~ Species, meta, permutations = 9, cpus = cpus)
  expect_identical(last_step(pf)$args$formula, '~Species')
  expect_identical(steps(pf), c('bray', 'permanova'))

  # Large arguments are listed by name only: tables, metadata, one value per
  # sample, long strings.
  dl <- da_ttest(cnt, cmeta$g, pseudocount = 1, cpus = cpus)
  expect_identical(last_step(dl)$omitted, c('counts', 'groups'))
  expect_null(last_step(dl)$args$groups)
  expect_identical(step_value(1:8), 1:8)
  expect_null(step_value(1:9))
  expect_null(step_value(matrix(1:4, 2)))
  expect_null(step_value(list(1)))
  expect_null(step_value(strrep('x', 201)))
  expect_identical(step_value(factor('a')), 'a')
  expect_identical(step_value(c(a = 1)), c(a = 1))
  expect_identical(step_value(structure(1, foo = 2)), 1)
  expect_identical(step_value(y ~ x + z), 'y ~ x + z')

  # A second mieco input: its history under `inputs`.
  eu <- euclidean(x[, 1:2], cpus = cpus)
  mt <- mantel(d, eu, permutations = 9, cpus = cpus)
  expect_identical(steps(mt), c('bray', 'mantel'))
  expect_identical(last_step(mt)$inputs, list(y = attr(eu, '.mieco')$history))
  expect_identical(last_step(mt)$args, list(permutations = 9))

  # The distance matrix on the left of the formula continues its history,
  # and the formula is kept.
  pm <- permanova(rd ~ g + age, cmeta, permutations = 9, cpus = cpus)
  expect_identical(steps(pm), c('rarefy', 'bray', 'permanova'))
  expect_identical(attr(pm, '.mieco')$norm, 'rarefy')
  expect_identical(last_step(pm)$args$dm, 'rd ~ g + age')
  expect_identical(attr(pm, '.mieco')$title, 'Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity')

  # A result of a plain object starts a history of its own.
  expect_identical(steps(pcoa(as.matrix(rd), cpus = cpus)), 'pcoa')

  # Small: the history holds no per-sample values, so 200 samples take no
  # more room than 30.
  set.seed(2)
  big  <- matrix(rpois(200 * 30, 20), 200, 30, dimnames = list(paste0('S', 1:200), paste0('F', 1:30)))
  bmet <- data.frame(row.names = rownames(big), g = rep(c('a', 'b'), 100), age = 1:200)
  bchain <- list(
    rarefy    = rb <- rarefy(big, depth = 400, seed = 1),
    bray      = bb <- bray(rb, cpus = cpus),
    pcoa      = pcoa(bb, cpus = cpus),
    permanova = permanova(bb ~ g + age, bmet, permutations = 9, cpus = cpus),
    da_ttest  = da_ttest(big, 'g', bmet, pseudocount = 1, cpus = cpus),
    mantel    = mantel(bb, euclidean(big, cpus = cpus), permutations = 9, cpus = cpus) )
  for (nm_ in names(bchain)) {
    sz <- as.numeric(utils::object.size(attr(bchain[[nm_]], '.mieco')))
    expect_true(sz < 6000, info = paste(nm_, sz))
  }
  small <- as.numeric(utils::object.size(attr(pcoa(bray(rarefy(cnt, depth = 100, seed = 1), cpus = cpus), cpus = cpus), '.mieco')))
  expect_true(abs(as.numeric(utils::object.size(attr(bchain$pcoa, '.mieco'))) - small) < 500)



  # plot(). ====

  # The default plot, and a message naming the others.
  expect_identical(
    messages(v <- withVisible(plot(dt))),
    'Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().\n' )
  expect_identical(v$value, dt)
  expect_false(v$visible)
  # It has a class, and an option turns it off.
  expect_message(plot(dt), class = 'mieco_plot_note')
  old <- options(mieco.plot_note = FALSE)
  expect_identical(messages(plot(dt)), character(0))
  options(old)
  expect_identical(length(messages(plot(dt))), 1L)
  # No message when there is only one plot.
  expect_identical(messages(plot(d)), character(0))
  expect_identical(messages(plot(p)), character(0))
  # A plot by name, without a message.
  expect_identical(messages(v <- withVisible(plot(dt, type = 'ma'))), character(0))
  expect_identical(v$value, dt)
  expect_false(v$visible)
  expect_identical(messages(plot(dt, 'rank')), character(0))   # positional
  # The same as the plot's own function.
  expect_true(invisibly(plot_ma(dt), dt))
  expect_true(invisibly(plot_heatmap(d), d))
  expect_true(invisibly(plot_null(p), p))

  # A second argument that is not a plot's name goes to the default plot.
  io <- pcoa(bray(iris[, 1:4], cpus = cpus), cpus = cpus)
  expect_true(invisibly(suppressMessages(plot(io, 'Species', iris)), io))
  expect_true(invisibly(plot_scatter(io, 'Species', iris), io))
  expect_error(suppressMessages(plot(io, 'Nope', iris)), 'not one')   # reached the drawer
  expect_true(invisibly(suppressMessages(plot(d, 'Species', meta)), d))

  # A plot the result doesn't have: a classed input error naming the
  # functions it has.
  e <- tryCatch(plot(dt, type = 'null'), error = function (e) e)
  expect_inherits(e, 'mieco_input_error')
  expect_identical(e$arg, 'type')
  expect_identical(
    conditionMessage(e),
    'plot_null() cannot draw a result of da_ttest(), which has plot_volcano(), plot_effect(), plot_ma(), plot_forest(), plot_rank().' )
  expect_error(plot(p, 'heatmap'), 'plot_heatmap() cannot draw a result of permanova(), which has plot_null().', fixed = TRUE)
  e <- tryCatch(plot_volcano(p), error = function (e) e)
  expect_inherits(e, 'mieco_input_error')
  expect_identical(conditionMessage(e), 'plot_volcano() cannot draw a result of permanova(), which has plot_null().')

  # plot(x, type = "n") on an ordination: plot.default()'s type.
  expect_true(invisibly(suppressMessages(plot(o, type = 'n')), o))
  expect_true(invisibly(plot_scatter(o, type = 'n'), o))

  # A result with no plots, or without its `.mieco` list.
  expect_error(plot(a), 'This result has no plot.', fixed = TRUE, class = 'mieco_input_error')
  expect_error(plot(structure(list(1), class = 'mieco')), 'its `.mieco` attribute is missing', fixed = TRUE)
  expect_error(plot(structure(1:3, class = 'mieco')), class = 'mieco_input_error')
  expect_true(grepl('`x` is not a mieco result', conditionMessage(tryCatch(plot_null(1:3), error = function (e) e)), fixed = TRUE))
  expect_error(plot_scatter(1:3), 'numeric matrix with a row per sample and two or more columns')
  expect_error(plot_scatter(matrix(letters[1:4], 2)), 'numeric matrix')
  expect_error(plot_heatmap(1:3), 'a `dist`, a square symmetric matrix')
  expect_error(plot_volcano(iris), 'columns `feature`, `effect` and `p_value`')
  expect_error(plot_rank(data.frame(a = 1)), 'columns `feature`, `effect` and `p_value`')

  # Plain data of the right shape.
  pm2 <- stats::cmdscale(stats::dist(x[1:30, ]))
  expect_true(invisibly(plot_scatter(pm2), pm2))
  expect_true(invisibly(plot_scatter(as.data.frame(pm2)), as.data.frame(pm2)))
  sd_ <- stats::dist(x[1:10, ])
  expect_true(invisibly(plot_heatmap(sd_), sd_))
  sm <- as.matrix(sd_)
  expect_true(invisibly(plot_heatmap(sm), sm))
  z  <- withVisible(plot_heatmap(cnt))           # a count table: plot_abundance()
  expect_false(z$visible)
  expect_identical(z$value, withVisible(plot_abundance(cnt))$value)
  df <- data.frame(feature = paste0('f', 1:8), effect = seq(-2, 2, length.out = 8), p_value = c(0.001, 0.2, 0.5, 0.01, 0.3, 0.04, 0.9, 0.6))
  expect_true(invisibly(plot_volcano(df), df))
  expect_true(invisibly(plot_rank(df), df))
  expect_true(invisibly(plot_volcano(da_table(dt)), da_table(dt)))
  expect_true(invisibly(plot_rank(da_table(dt)), da_table(dt)))
  # A plain object is never given a plot it can't have.
  expect_error(plot_ma(df), 'not a mieco result')



  # Arithmetic. ====

  # Distances: new values, so no title or metric; still clustered.
  dc <- bray(x, clust = 'average', cpus = cpus)
  expect_identical(attr(dc, '.mieco')$title, 'Bray-Curtis Dissimilarity')
  expect_identical(attr(dc, '.mieco')$clust, 'average')
  expect_identical(names(attributes(dc)), c('class', 'Size', 'Diag', 'Upper', 'Labels', 'method', 'order', '.mieco'))
  expect_equal(as.vector(sqrt(dc)), sqrt(as.vector(dc)))
  expect_null(attr(sqrt(d), '.mieco')$title)
  expect_null(attr(sqrt(d), 'method'))
  # 1 - rho_p() is no longer taken for a similarity.
  rho <- rho_p(mieco::ex_counts + 1, cpus = cpus)
  expect_identical(dist_metric_of(rho), 'rho_p')
  expect_identical(dist_metric_of(1 - rho), '')

  # Alpha values, ordinations and data frame results: plain values.
  for (v in list(a * 2, log(a), a - a, -a, round(a))) {
    expect_null(oldClass(v))
    expect_null(attr(v, '.mieco'))
    expect_null(attr(v, 'method'))
    expect_identical(names(v), names(a))
  }
  expect_equal(a * 2, 2 * mieco_plain(a), check.attributes = FALSE)
  for (v in list(o * 2, -o, sqrt(abs(o)), o + o)) {
    expect_false(is_mieco(v))
    expect_null(attr(v, '.mieco'))
    expect_true(is.matrix(v) && is.numeric(v))
    expect_identical(dimnames(v), dimnames(o))
  }
  for (v in list(dt[2:4] * 2, -dt[c('diff', 't')])) {
    expect_identical(class(v), 'data.frame')
    expect_null(attr(v, '.mieco'))
  }
  expect_identical(class(nm * 2), class(matrix(0)))  # 'matrix' alone before R 4.0
  expect_null(attr(nm * 2, '.mieco'))

  # Comparisons: logicals.
  expect_identical(typeof(d > 0.1), 'logical')
  expect_false(is_mieco(d > 0.1))
  expect_identical(d > 0.1, as.vector(d) > 0.1)
  expect_identical(a > 2, mieco_plain(a) > 2)
  expect_false(is_mieco(o > 0))
  expect_identical(typeof(o > 0), 'logical')
  expect_identical(dim(o > 0), dim(o))



  # Conversions. ====

  # as.data.frame(): one row for a test; a column for values.
  pdf_ <- as.data.frame(p)
  expect_identical(class(pdf_), 'data.frame')
  expect_identical(nrow(pdf_), 1L)
  expect_identical(pdf_$test, 'permanova')
  expect_identical(names(pdf_), c('test', 'stat_name', 'statistic', 'p_value', 'z', 'n_perm', 'n_samples'))
  expect_identical(as.data.frame(dt), {z <- dt; attr(z, '.mieco') <- NULL; class(z) <- 'data.frame'; z})
  expect_identical(class(as.data.frame(a)), 'data.frame')
  expect_identical(nrow(as.data.frame(a)), 30L)
  expect_identical(class(as.data.frame(o)), 'data.frame')
  expect_identical(dim(as.data.frame(o)), dim(o) + 0:1)
  expect_identical(as.data.frame(o)$sample, rownames(o))
  expect_identical(do.call(rbind, lapply(list(p, mt), as.data.frame))$test, c('permanova', 'mantel'))
  # as.matrix(): plain.
  expect_identical(as.matrix(d), as.matrix(mieco_plain(d)))
  expect_false(is_mieco(as.matrix(d)))
  expect_identical(dim(as.matrix(d)), c(150L, 150L))
  expect_false(is_mieco(as.matrix(o)))
  expect_null(attr(as.matrix(o), '.mieco'))
  expect_false(is_mieco(as.matrix(dt)))
  # format(): characters.
  expect_identical(format(a), format(mieco_plain(a)))
  expect_true(is.character(format(o)) && identical(dim(format(o)), dim(o)))
  expect_true(is.character(format(p)))
  # predict(): models only.
  e <- tryCatch(predict(p), error = function (e) e)
  expect_inherits(e, 'mieco_input_error')
  expect_true(grepl('not a model', conditionMessage(e)))
  expect_identical(e$arg, 'object')
  expect_error(predict(dt), 'not a model')
  cl <- coda_lasso(cnt + 1, 'age', cmeta, cpus = cpus)
  expect_true(is.numeric(predict(cl, cnt + 1)) && length(predict(cl, cnt + 1)) == 30L)



  # Subsetting a data frame result with `[`. ====

  # Rows keep everything: the class and `.mieco` (whose history now
  # describes more rows than there are), and print() and plot() work.
  dr <- dt[dt$p_value < 0.5, ]
  expect_identical(class(dr), c('mieco', 'data.frame'))
  expect_identical(attr(dr, '.mieco'), attr(dt, '.mieco'))
  expect_identical(attr(dr, 'method'), attr(dt, 'method'))
  out <- capture.output(print(dr))
  expect_identical(out[[2]], capture.output(print(dt))[[2]])
  expect_false(any(grepl('.mieco', out, fixed = TRUE)))
  expect_true(invisibly(plot(dr, type = 'volcano'), dr))
  expect_true(invisibly(plot_ma(dr), dr))
  expect_identical(dt[seq_len(nrow(dt)), ], dt)

  # Columns are a plain data frame (`[.mieco`): no class mieco, `.mieco` or
  # other attribute; print() and plot() are base R's.
  dcol <- dt[, c('feature', 'diff', 'p_value')]
  expect_identical(class(dcol), 'data.frame')
  expect_null(attr(dcol, '.mieco'))
  expect_null(attr(dcol, 'method'))
  expect_false(is_mieco(dcol))
  expect_false(is_mieco(dcol, 'da'))
  expect_identical(dcol, mieco_plain(dt)[, c('feature', 'diff', 'p_value')])
  expect_identical(dt[1:3, c('feature', 'diff'), drop = FALSE], mieco_plain(dt)[1:3, c('feature', 'diff'), drop = FALSE])
  out <- capture.output(print(dcol))
  expect_identical(out, capture.output(print.data.frame(dcol)))
  expect_false(any(grepl('.mieco', out, fixed = TRUE)))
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

  # Without a title to name: plain matrices, stats::dist(), counts.
  expect_identical(attr(pcoa(as.matrix(d), cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis')
  expect_identical(attr(pcoa(stats::dist(x), cpus = cpus), '.mieco')$title, 'Principal Coordinates Analysis')
  expect_identical(attr(pca(x, cpus = cpus), '.mieco')$title, 'Principal Component Analysis')
  expect_identical(attr(procrustes(o, pca(x, n_axes = 2, cpus = cpus), cpus = cpus), '.mieco')$title, 'Procrustes Rotation')

  # Tests: the test's name, then the distances' title, also print()'s
  # heading; mantel() names both matrices.
  expect_identical(capture.output(print(p))[[1]], attr(p, '.mieco')$title)
  expect_identical(figure_text('title', p, 'null'), attr(p, '.mieco')$title)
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

  # The record's helpers, outside an exported function and at their edges.
  expect_identical(class(new_mieco(matrix(1), 'x', step = list())), c('mieco', 'matrix', 'array'))
  expect_identical(class(new_mieco(list(1), 'x', step = list())), 'mieco')
  expect_null(mieco_step_env())
  expect_false(step_is_default(1, quote(stop('no')), environment()))
  # A table from an object, made with its samples in columns: transposed,
  # its other attributes kept, whatever its class.
  f <- function (x, margin = 2L) { .mieco_step <- list(object = TRUE); object_rows(x) }
  m <- structure(matrix(1:6, 2, dimnames = list(c('a', 'b'), NULL)), extra = 'k')
  expect_identical(f(m), structure(t(matrix(1:6, 2, dimnames = list(c('a', 'b'), NULL))), extra = 'k'))
  expect_identical(f(m, 1L), m)
  expect_identical(oldClass(f(structure(matrix(1:6, 2), class = 'tbl'))), 'tbl')
  if (requireNamespace('slam', quietly = TRUE)) {
    for (dn in list(NULL, list(c('a', 'b'), NULL))) {
      st <- slam::as.simple_triplet_matrix(matrix(1:6, 2, dimnames = dn))
      expect_identical(as.matrix(f(st)), t(as.matrix(st)))
    }
  }
  if (requireNamespace('Matrix', quietly = TRUE)) {
    mm <- Matrix::Matrix(matrix(c(0, 1, 0, 2, 0, 3), 2), sparse = TRUE)
    expect_identical(as.matrix(f(mm)), t(as.matrix(mm)))
  }
  # A record whose argument can't be read is left out of it.
  g <- function (x, y = 1) { mieco_begin('pcoa'); mieco_step() }
  expect_true(is.list(g(1, y = stop('unreadable'))))
  # A result with no print method of its own, nor a data frame.
  expect_identical(capture.output(print(structure(1:3, class = 'mieco', .mieco = list(kind = 'zz')))), capture.output(print(1:3)))

#})
