#test_that("ord_surface", {

  # ord_surface() fits its models with mgcv, which it suggests.
  if (!requireNamespace('mgcv', quietly = TRUE)) exit_file('mgcv is not installed')

  # Inputs and vegan::ordisurf() results, written by
  # data-raw/expected/ord_surface.r.
  ref <- readRDS(file.path('expected', 'ord_surface.rds'))

  # The large case (2500 distinct positions) is rebuilt, not stored.
  big   <- cbind(sin(1:2500 * 0.37), cos(1:2500 * 1.13) + (1:2500) / 5000)
  dimnames(big) <- list(sprintf('b%04d', 1:2500), c('Dim1', 'Dim2'))
  big_y <- round(big[, 1] + big[, 2]^2 + sin(1:2500), 8)
  names(big_y) <- rownames(big)

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) {
      if (is.null(cs$coords)) { cs$coords <- big; cs$y <- big_y }
      return (cs)
    }
    stop('no case ', name)
  }
  fit_case <- function (cs, ...) do.call(ord_surface, c(list(cs$coords, cs$y), cs$args, list(...)))

  # The same calls to mgcv as vegan's: equal to rounding here (bit for bit
  # with the mgcv that made the fixtures); 1e-8 leaves room for other mgcv
  # versions' optimizers.
  tol <- 1e-8



  # Same as vegan::ordisurf(). ====

  for (nm in vapply(ref$cases, `[[`, '', 'name')) {
    cs <- case(nm)
    ex <- cs$expected
    if (nm == 'NA in y') expect_warning(fit_case(cs), class = 'mieco_na_dropped')
    r  <- suppressWarnings(fit_case(cs))
    g  <- attr(r, 'grid')[[1]]
    expect_equal(g$x, ex$grid$x, tolerance = tol, info = nm)
    expect_equal(g$y, ex$grid$y, tolerance = tol, info = nm)
    expect_identical(is.na(g$z), is.na(ex$grid$z), info = nm)
    expect_equal(g$z[!is.na(g$z)], ex$grid$z[!is.na(ex$grid$z)], tolerance = tol, info = nm)
    expect_equal(attr(r, 'fitted')[, 1], ex$fitted, tolerance = tol, info = nm)
    expect_identical(r$n, as.integer(ex$n), info = nm)
    expect_equal(r$adj_r_squared, ex$r_sq, tolerance = tol, info = nm)
    expect_equal(r$dev_explained, ex$dev_expl, tolerance = tol, info = nm)
    expect_equal(r$score, ex$score, tolerance = tol, info = nm)
    expect_equal(r$scale, ex$scale, tolerance = tol, info = nm)
    expect_identical(attr(r, 'formula'), ex$formula, info = nm)
    if (!is.na(ex$stat_name)) {
      expect_equal(r$edf, ex$edf, tolerance = tol, info = nm)
      expect_equal(r$ref_df, ex$ref_df, tolerance = tol, info = nm)
      expect_equal(r$p_value, ex$p_value, tolerance = tol, info = nm)
      if (ex$stat_name == 'F') {
        expect_equal(r$F, ex$stat, tolerance = tol, info = nm)
        expect_true(is.na(r$chisq), info = nm)
      }
      else {
        expect_equal(r$chisq, ex$stat, tolerance = tol, info = nm)
        expect_true(is.na(r$F), info = nm)
      }
    }
  }

  # The NA case: the two samples are left out of the fit, the range of the
  # grid and the hull.
  cs <- case('NA in y')
  w  <- tryCatch(fit_case(cs), mieco_na_dropped = function (w) w)
  expect_identical(w$samples, names(cs$y)[c(3, 17)])
  expect_identical(w$columns, 'y')
  expect_identical(w$n_dropped, 2L)
  r  <- suppressWarnings(fit_case(cs))
  expect_identical(r$n, 22L)
  expect_true(all(is.na(attr(r, 'fitted')[c(3, 17), 1])))



  # Trend surfaces: the row's test of all the coefficients is the overall
  # F test of the regression. ====

  cs  <- case('plane (n_knots = 0)')
  x1  <- cs$coords[, 1]
  x2  <- cs$coords[, 2]
  fs  <- summary(stats::lm(cs$y ~ x1 + x2))
  r0  <- fit_case(cs)
  expect_equal(r0$F, unname(fs$fstatistic[['value']]), tolerance = 1e-10)
  expect_equal(r0$p_value, stats::pf(fs$fstatistic[[1]], 2, fs$fstatistic[[3]], lower.tail = FALSE), tolerance = 1e-10)
  expect_equal(r0$adj_r_squared, fs$adj.r.squared, tolerance = 1e-10)
  expect_identical(c(r0$edf, r0$ref_df), c(2, 2))
  # n_knots = 1 is the same plane.
  r1 <- fit_case(case('plane (n_knots = 1)'))
  expect_equal(r1$F, r0$F, tolerance = 1e-10)
  expect_equal(attr(r1, 'grid')[[1]]$z, attr(r0, 'grid')[[1]]$z, tolerance = 1e-10)
  rq <- fit_case(case('quadratic (n_knots = 2)'))
  fq <- summary(stats::lm(cs$y ~ x1 + x2 + I(x1^2) + I(x2^2) + I(x1 * x2)))
  expect_equal(rq$F, unname(fq$fstatistic[['value']]), tolerance = 1e-10)
  expect_identical(rq$edf, 5)
  # Known scale: a chi-square test.
  rp <- ord_surface(cs$coords, round(cs$y), family = 'poisson', n_knots = 0)
  expect_true(is.na(rp$F) && rp$chisq > 0 && rp$p_value < 1)



  # The ways to give the variables and the ordination. ====

  cs   <- case('default')
  X    <- cs$coords
  y    <- cs$y
  base <- fit_case(cs)
  plain <- function (r) {
    a <- attributes(r)
    a <- a[setdiff(names(a), c('.mieco', 'gam', 'class'))]
    df <- as.data.frame(unclass(r)[names(r)], stringsAsFactors = FALSE)
    list(df = df, a = a)
  }
  meta <- data.frame(bare = y, ph = seq_along(y) %% 7, row.names = names(y))

  # A column of `data`, rows matched by name.
  r <- ord_surface(X, 'bare', meta[nrow(meta):1, ])
  expect_identical(unname(attr(r, 'grid')), unname(attr(base, 'grid')))
  expect_identical(r$edf, base$edf)
  expect_identical(r$variable, 'bare')
  expect_identical(rownames(r), 'bare')
  # Values named in another order; the label is the variable's name.
  bare <- rev(y)
  r <- ord_surface(X, bare)
  expect_identical(unname(attr(r, 'grid')), unname(attr(base, 'grid')))
  expect_identical(r$variable, 'bare')
  expect_identical(ord_surface(X, meta$bare)$variable, 'bare')
  expect_identical(ord_surface(X, meta[['bare']])$variable, 'bare')
  expect_identical(ord_surface(X, unname(y) + 0)$variable, 'y')
  # A data frame of coordinates, and a mieco ordination.
  r <- ord_surface(as.data.frame(X), y)
  expect_identical(attr(r, 'grid'), attr(base, 'grid'))
  pc <- pcoa(euclidean(iris[, 1:4]), n_axes = 3)
  m  <- unclass(pc); attributes(m) <- list(dim = dim(pc), dimnames = dimnames(pc))
  r1 <- ord_surface(pc, 'Petal.Width', iris, axes = c(1, 3))
  r2 <- ord_surface(m, iris$Petal.Width, axes = c('PCoA1', 'PCoA3'))
  expect_identical(attr(r1, 'grid'), attr(r2, 'grid'))
  expect_identical(attr(r1, 'axes'), c('PCoA1', 'PCoA3'))
  expect_identical(colnames(attr(r1, 'coords')), c('PCoA1', 'PCoA3'))
  expect_identical(mieco_title(r1), 'Surface of Petal.Width on Principal Coordinates Analysis of Euclidean Distance')
  expect_identical(mieco_title(r2), 'Surface of Petal.Width')

  # Several variables: one fit each, on the same samples.
  r <- ord_surface(X, c('bare', 'ph'), meta)
  expect_identical(r$variable, c('bare', 'ph'))
  expect_identical(names(attr(r, 'grid')), c('bare', 'ph'))
  expect_identical(colnames(attr(r, 'fitted')), c('bare', 'ph'))
  expect_identical(names(attr(r, 'gam')), c('bare', 'ph'))
  expect_identical(attr(r, 'grid')$ph, attr(ord_surface(X, 'ph', meta), 'grid')$ph)
  expect_identical(mieco_title(r), 'Smooth Surfaces')
  meta2 <- meta
  meta2$ph[5] <- NA
  expect_warning(r <- ord_surface(X, c('bare', 'ph'), meta2), class = 'mieco_na_dropped')
  r <- suppressWarnings(ord_surface(X, c('bare', 'ph'), meta2))
  expect_identical(r$n, c(23L, 23L))
  expect_identical(attr(r, 'grid')$bare, attr(suppressWarnings(ord_surface(X[-5, ], y[-5])), 'grid')[[1]])
  # A logical variable is 0 and 1.
  meta$pres <- y > 10
  r <- ord_surface(X, 'pres', meta, family = 'binomial')
  expect_identical(unname(attr(r, 'grid')), unname(attr(ord_surface(X, as.numeric(y > 10), family = 'binomial'), 'grid')))
  # Family objects and names.
  expect_identical(attr(ord_surface(X, y, family = stats::gaussian()), 'grid'), attr(base, 'grid'))
  expect_identical(attr(ord_surface(X, y, family = stats::gaussian), 'grid'), attr(base, 'grid'))
  expect_identical(attr(ord_surface(X, round(y), family = 'POISSON'), 'family'), 'poisson')
  expect_identical(attr(ord_surface(X, round(y), family = 'nb'), 'family'), 'negative binomial')
  # Methods, by prefix and ignoring case.
  expect_identical(attr(ord_surface(X, y, method = 'gcv'), 'method'), 'GCV.Cp')
  expect_identical(attr(ord_surface(X, y, method = 'reml'), 'method'), 'REML')
  expect_identical(attr(ord_surface(X, y, method = 'ml'), 'method'), 'ML')

  # Weights: a column, values, and a cca()'s own sample weights.
  w  <- case('weights')$args$weights
  rw <- fit_case(case('weights'))
  meta$w <- w
  expect_identical(unname(attr(ord_surface(X, 'bare', meta, weights = 'w'), 'grid')), unname(attr(rw, 'grid')))
  cnt <- round(as.matrix(iris[, 1:4]) * 10)
  cc  <- cca(cnt, n_axes = 2)
  cm  <- unclass(cc); attributes(cm) <- list(dim = dim(cc), dimnames = dimnames(cc))
  r1  <- ord_surface(cc, iris$Petal.Width)
  r2  <- ord_surface(cm, iris$Petal.Width, weights = attr(cc, 'weights'))
  r3  <- ord_surface(cm, iris$Petal.Width)
  expect_identical(attr(r1, 'grid'), attr(r2, 'grid'))
  expect_false(identical(attr(r1, 'grid'), attr(r3, 'grid')))
  expect_identical(attr(ord_surface(cc, iris$Petal.Width, weights = rep(1, 150)), 'grid'), attr(r3, 'grid'))

  # hull = FALSE: the whole grid, the same values inside.
  r <- ord_surface(X, y, hull = FALSE)
  z <- attr(r, 'grid')[[1]]$z
  z0 <- attr(base, 'grid')[[1]]$z
  expect_false(anyNA(z))
  expect_identical(z[!is.na(z0)], z0[!is.na(z0)])
  expect_false(attr(r, 'hull'))

  # keep_gam = FALSE: everything but the gam objects.
  r <- ord_surface(X, y, keep_gam = FALSE)
  expect_null(attr(r, 'gam'))
  expect_identical(plain(r)$df, plain(base)$df)
  # The gam objects predict at the samples, and on the grid.
  m <- attr(base, 'gam')[[1]]
  expect_true(inherits(m, 'gam'))
  expect_equal(as.vector(stats::predict(m, data.frame(x1 = X[, 1], x2 = X[, 2]), type = 'response')),
               unname(attr(base, 'fitted')[, 1]), tolerance = 1e-10)

  # Deterministic.
  expect_identical(plain(fit_case(cs)), plain(base))



  # The result. ====

  expect_true(is_mieco(base, 'ord_surface'))
  expect_identical(class(base), c('mieco', 'data.frame'))
  expect_identical(names(base), c('variable', 'n', 'edf', 'ref_df', 'F', 'chisq', 'p_value',
                                  'adj_r_squared', 'dev_explained', 'score', 'scale'))
  expect_identical(
    setdiff(names(attributes(base)), c('names', 'row.names', 'class', '.mieco')),
    c('grid', 'fitted', 'coords', 'axes', 'gam', 'family', 'method', 'n_knots', 'bs',
      'isotropic', 'select', 'fx', 'formula', 'n_grid', 'hull') )
  expect_identical(dim(attr(base, 'grid')[[1]]$z), c(31L, 31L))
  expect_identical(dim(attr(base, 'fitted')), c(24L, 1L))
  expect_identical(rownames(attr(base, 'fitted')), rownames(X))
  expect_identical(attr(base, '.mieco')$plots, 'contour')
  expect_identical(attr(base, 'formula'), 'y ~ s(x1, x2, k = 10, bs = "tp", fx = FALSE)')
  out <- capture.output(print(base))
  expect_true(any(grepl('Surface of y', out, fixed = TRUE)))
  expect_true(any(grepl('edf', out, fixed = TRUE)))
  expect_identical(as.data.frame(base)$edf, base$edf)
  expect_true(any(grepl('generalized additive models', methods_text(r1))))
  te <- ord_surface(X, y, isotropic = FALSE, n_knots = c(3, 4), fx = c(TRUE, FALSE), select = FALSE)
  expect_identical(attr(te, 'formula'), 'y ~ te(x1, x2, k = c(3, 4), bs = c("tp", "tp"), fx = c(TRUE, FALSE))')
  expect_identical(attr(te, 'n_knots'), c(3L, 4L))
  expect_identical(attr(te, 'fx'), c(TRUE, FALSE))



  # R's random number generator is left as it was, and mgcv's subsample
  # of 2000 positions is the same whatever its state. ====

  cs <- case('2500 positions')
  rb <- fit_case(cs, keep_gam = FALSE)
  for (n in c(100L, 2500L)) {
    xs <- big[seq_len(n), ]
    ys <- big_y[seq_len(n)]
    # A seed set: unchanged.
    set.seed(5); s0 <- get('.Random.seed', globalenv())
    r <- ord_surface(xs, ys, keep_gam = FALSE)
    expect_identical(get('.Random.seed', globalenv()), s0, info = n)
    # No seed: still none (mgcv's subsample makes one).
    rm('.Random.seed', envir = globalenv())
    r2 <- ord_surface(xs, ys, keep_gam = FALSE)
    expect_false(exists('.Random.seed', envir = globalenv(), inherits = FALSE), info = n)
    expect_identical(plain(r2), plain(r), info = n)
    # Other kinds, R's sample.kind before 3.6.0 among them: unchanged, and
    # the same fit.
    suppressWarnings(RNGkind('Wichmann-Hill', 'Box-Muller', 'Rounding'))
    set.seed(9); s0 <- get('.Random.seed', globalenv()); k0 <- RNGkind()
    r3 <- ord_surface(xs, ys, keep_gam = FALSE)
    expect_identical(RNGkind(), k0, info = n)
    expect_identical(get('.Random.seed', globalenv()), s0, info = n)
    expect_identical(plain(r3), plain(r), info = n)
    suppressWarnings(RNGkind('default', 'default', 'default'))
    set.seed(1)
  }
  expect_identical(plain(r)$df[-1], plain(rb)$df[-1])



  # In a new R session that never attaches mgcv. ====

  rscript <- file.path(R.home('bin'), 'Rscript')
  lib     <- dirname(getNamespaceInfo('mieco', 'path'))
  out     <- tempfile(fileext = '.rds')
  src     <- tempfile(fileext = '.R')
  inp     <- tempfile(fileext = '.rds')
  saveRDS(list(X = X, y = y), inp)
  writeLines(c(
    sprintf('.libPaths(c(%s, .libPaths()))', deparse(lib)),
    'suppressPackageStartupMessages(library(mieco))',
    sprintf('d <- readRDS(%s)', deparse(inp)),
    'r <- ord_surface(d$X, d$y, keep_gam = FALSE)',
    'q <- ord_surface(d$X, d$y, n_knots = 2, keep_gam = FALSE)',
    sprintf('saveRDS(list(search = search(), r = r, q = q, seed = exists(".Random.seed", globalenv())), %s)', deparse(out)) ),
    src )
  status <- system2(rscript, c('--vanilla', shQuote(src)), stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  if (identical(status, 0L)) {
    child <- readRDS(out)
    expect_false('package:mgcv' %in% child$search)
    expect_identical(plain(child$r), plain(ord_surface(X, y, keep_gam = FALSE)))
    expect_identical(plain(child$q)$df, plain(ord_surface(X, y, n_knots = 2, keep_gam = FALSE))$df)
    expect_false(child$seed)
  }
  unlink(c(out, src, inp))
  expect_false('package:mgcv' %in% search())



  # Without mgcv: an error of class mieco_dependency_error. ====

  e <- tryCatch(need_package('mieco.no.such.package', 'ord_surface'), error = function (e) e)
  expect_true(inherits(e, 'mieco_dependency_error'))
  expect_true(inherits(e, 'mieco_error'))
  expect_false(inherits(e, 'mieco_input_error'))
  expect_identical(e$package, 'mieco.no.such.package')
  expect_true(grepl("ord_surface() needs the 'mieco.no.such.package' package", conditionMessage(e), fixed = TRUE))
  expect_true(need_package('mgcv', 'ord_surface'))

  # A real run without mgcv: a library first on the path whose 'mgcv'
  # fails to load, as an absent one would.
  fake <- tempfile('fakemgcv')
  flib <- tempfile('fakelib')
  dir.create(file.path(fake, 'R'), recursive = TRUE)
  dir.create(flib)
  writeLines(c('Package: mgcv', 'Version: 0.0.1', 'Title: Unavailable',
               'Description: An mgcv that cannot be loaded.', 'License: MIT',
               'Author: mieco tests', 'Maintainer: mieco tests <tests@example.org>'),
             file.path(fake, 'DESCRIPTION'))
  writeLines('export()', file.path(fake, 'NAMESPACE'))
  writeLines('.onLoad <- function (lib, pkg) stop("unavailable")', file.path(fake, 'R', 'z.R'))
  rcmd   <- file.path(R.home('bin'), 'R')
  status <- system2(rcmd, c('CMD', 'INSTALL', '--no-test-load', paste0('--library=', shQuote(flib)), shQuote(fake)),
                    stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  out <- tempfile(fileext = '.rds')
  src <- tempfile(fileext = '.R')
  writeLines(c(
    sprintf('.libPaths(c(%s, %s, .libPaths()))', deparse(flib), deparse(lib)),
    'suppressPackageStartupMessages(library(mieco))',
    'e <- tryCatch(ord_surface(cbind(1:6, c(2, 1, 4, 3, 6, 5)), 1:6), error = function (e) e)',
    sprintf('saveRDS(list(mgcv = requireNamespace("mgcv", quietly = TRUE), class = class(e), package = e$package, message = conditionMessage(e)), %s)', deparse(out)) ),
    src )
  status <- system2(rscript, c('--vanilla', shQuote(src)), stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  if (identical(status, 0L)) {
    child <- readRDS(out)
    expect_false(child$mgcv)
    expect_identical(child$class, c('mieco_dependency_error', 'mieco_error', 'error', 'condition'))
    expect_identical(child$package, 'mgcv')
    expect_true(grepl("needs the 'mgcv' package", child$message, fixed = TRUE))
  }
  unlink(c(fake, flib, out, src), recursive = TRUE)



  # Errors. ====

  err <- function (expr, arg = NULL) {
    e <- tryCatch(expr, error = function (e) e)
    expect_true(inherits(e, 'mieco_error'), info = deparse(substitute(expr)))
    if (!is.null(arg)) expect_identical(e$arg, arg, info = deparse(substitute(expr)))
  }
  err(ord_surface(X, y, axes = 1), 'axes')
  err(ord_surface(X, y, axes = 1:3), 'axes')
  err(ord_surface(X, y, axes = c(1, 4)), 'axes')
  err(ord_surface(X[, 1, drop = FALSE], y), 'axes')
  err(ord_surface(X), 'y')
  err(ord_surface(X, 'bare'), 'y')
  err(ord_surface(X, c('bare', 'nope'), meta), 'y')
  err(ord_surface(X, c('bare', 'bare'), meta), 'y')
  err(ord_surface(X, letters[1:24]), 'y')
  err(ord_surface(X, rep(1, 24)), 'y')
  err(ord_surface(X, replace(y, 2, Inf)), 'y')
  err(ord_surface(X, y[1:5]), NULL)
  err(ord_surface(X, rep(NA_real_, 24)), 'y')
  err(ord_surface(X[1:2, ], y[1:2]), NULL)
  err(ord_surface(cbind(1, X[, 2]), y), 'axes')
  err(ord_surface(X, y, family = 'nope'), 'family')
  err(ord_surface(X, y, family = 1), 'family')
  err(ord_surface(X, y, method = 'nope'), 'method')
  err(ord_surface(X, y, method = c('REML', 'ML')), 'method')
  err(ord_surface(X, y, fx = TRUE), 'select')
  err(ord_surface(X, y, fx = NA), 'fx')
  err(ord_surface(X, y, fx = c(TRUE, TRUE), select = FALSE), 'fx')
  err(ord_surface(X, y, bs = 'cr'), 'bs')
  err(ord_surface(X, y, bs = 'ad'), 'bs')
  err(ord_surface(X, y, bs = 'xx', isotropic = FALSE), 'bs')
  err(ord_surface(X, y, bs = c('tp', 'tp')), 'bs')
  err(ord_surface(X, y, n_knots = c(5, 5)), 'n_knots')
  err(ord_surface(X, y, n_knots = c(2, 5), isotropic = FALSE), 'n_knots')
  err(ord_surface(X, y, n_knots = -1), 'n_knots')
  err(ord_surface(X, y, n_knots = 2.5), 'n_knots')
  err(ord_surface(X, y, n_grid = 1), 'n_grid')
  err(ord_surface(X, y, n_grid = 10.5), 'n_grid')
  err(ord_surface(X, y, select = NA), 'select')
  err(ord_surface(X, y, hull = 'yes'), 'hull')
  err(ord_surface(X, y, weights = rep(-1, 24)), 'weights')
  err(ord_surface(X, y, weights = rep(0, 24)), 'weights')
  err(ord_surface(X, y, weights = letters[1:24]), 'weights')
  err(ord_surface(X, y, data = list(1)), 'data')
  # mgcv's own error, naming the variable: more coefficients than samples.
  e <- tryCatch(ord_surface(X[1:6, ], y[1:6]), error = function (e) e)
  expect_true(inherits(e, 'mieco_error'))
  expect_true(grepl('could not fit the surface of', conditionMessage(e), fixed = TRUE))
  # Every sample missing: an NA error.
  e <- tryCatch(ord_surface(X, 'ph', transform(meta, ph = NA_real_)), error = function (e) e)
  expect_true(inherits(e, 'mieco_na_error'))



  # Plots. ====

  grDevices::pdf(NULL)
  rr <- ord_surface(pc, c('Petal.Length', 'Petal.Width'), iris)
  expect_identical(plot(rr), rr)
  expect_identical(plot_contour(rr, variable = 'Petal.Width', labels = FALSE, n_levels = 4), rr)
  plot(pc, 'Species', iris)
  expect_identical(plot(rr, add = TRUE, variable = 2, levels = c(0.5, 1, 1.5), lwd = 2, labcex = 0.8), rr)
  expect_identical(plot(rp, main = 'Plane', caption = ''), rp)
  # A flat surface draws no contours.
  flat <- ord_surface(X, y, n_knots = 0)
  attr(flat, 'grid')[[1]]$z[] <- 1
  expect_true(grepl('flat', surface_caption(flat, TRUE)))
  expect_identical(plot(flat), flat)
  expect_true(grepl('tensor product', surface_caption(te)))
  err(plot(rr, variable = 'nope'), 'variable')
  err(plot(rr, variable = 3), 'variable')
  err(plot(rr, add = NA), 'add')
  err(plot(rr, labels = 2), 'labels')
  err(plot(rr, n_levels = 0), 'n_levels')
  err(plot(rr, levels = 'a'), 'levels')
  grDevices::dev.off()

#})
