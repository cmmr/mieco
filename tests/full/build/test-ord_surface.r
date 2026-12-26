# (Build tier. The validation tier's tests/full/validation/test-ord_surface.r has the rest.)

#test_that("ord_surface", {

source('../figure_parts.r', local = TRUE)

  # ord_surface() fits its models with mgcv, which it suggests.
  if (!requireNamespace('mgcv', quietly = TRUE)) exit_file('mgcv is not installed')

  # Inputs and vegan::ordisurf() results, written by
  # data-raw/expected/ord_surface.r.
  ref <- readRDS(file.path('..', 'expected', 'ord_surface.rds'))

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
  # The smooth terms' p-values come from mgcv 1.9's summary.gam(); 1.8
  # (R 3.6 has 1.8-31) computes them otherwise, so they are compared only
  # from 1.9.
  mgcv19 <- utils::packageVersion('mgcv') >= '1.9'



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
      if (mgcv19) expect_equal(r$p_value, ex$p_value, tolerance = tol, info = nm)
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



  # The ways to give the variables and the ordination. ====

  cs   <- case('default')
  X    <- cs$coords
  y    <- cs$y
  base <- fit_case(cs)
  meta <- data.frame(bare = y, ph = seq_along(y) %% 7, row.names = names(y))
  expect_identical(ord_surface(X, meta[['bare']])$variable, 'bare')
  pc <- pcoa(euclidean(iris[, 1:4]), n_axes = 3)
  meta2 <- meta
  meta2$ph[5] <- NA
  expect_warning(r <- ord_surface(X, c('bare', 'ph'), meta2), class = 'mieco_na_dropped')
  # Family objects and names.
  expect_identical(attr(ord_surface(X, y, family = stats::gaussian()), 'grid'), attr(base, 'grid'))
  expect_identical(attr(ord_surface(X, y, family = stats::gaussian), 'grid'), attr(base, 'grid'))
  expect_identical(attr(ord_surface(X, round(y), family = 'nb'), 'family'), 'negative binomial')
  # Methods, by prefix and ignoring case.
  expect_identical(attr(ord_surface(X, y, method = 'gcv'), 'method'), 'GCV.Cp')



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

  # Missing values in the ordination, the weights or every variable.
  Xn <- X; Xn[3, 1] <- NA
  wn <- rep(1, 24); wn[4] <- NA
  expect_warning(r <- ord_surface(Xn, y, weights = wn), class = 'mieco_na_dropped')
  expect_identical(r$n, 22L)
  e <- tryCatch(ord_surface(X, c('bare', 'ph'), transform(meta, bare = NA_real_, ph = NA_real_)), error = function (e) e)
  expect_identical(e$columns, c('bare', 'ph'))
  err(ord_surface(X, y, weights = rep(Inf, 24)), 'weights')
  err(ord_surface(X, y, isotropic = FALSE, n_knots = -1), 'n_knots')



  # Corners. ====

  # A data matrix; a logical variable; an ordination's own sample weights.
  expect_identical(ord_surface(X, 'bare', as.matrix(meta))$edf, base$edf)
  expect_identical(attr(ord_surface(X, y > 10, family = 'binomial'), 'family'), 'binomial')
  Xw <- X; attr(Xw, 'weights') <- rep(2, 24)
  expect_equal(ord_surface(Xw, y)$edf, base$edf, tolerance = 1e-6)
  # The whole grid.
  expect_false(anyNA(attr(ord_surface(X, y, hull = FALSE, n_grid = 5), 'grid')[[1]]$z))
  # A trend surface with a known scale: a chi-square test; its plot and
  # caption say so.
  rp <- ord_surface(X, round(y), family = 'poisson', n_knots = 0)
  expect_true(is.na(rp$F) && rp$chisq > 0)
  expect_true(any(grepl('Surface of', capture.output(print(rp)), fixed = TRUE)))
  expect_true(grepl('linear trend surface', figure_text('caption', rp, 'contour')))
  expect_true(grepl('quadratic trend surface', figure_text('caption', ord_surface(X, y, n_knots = 2), 'contour')))
  te <- ord_surface(X, y, isotropic = FALSE, n_knots = c(3, 4), select = FALSE, hull = FALSE)
  expect_true(grepl('tensor product', figure_text('caption', te, 'contour')))
  # R's random number generator: put back as it was, kinds, seed, or none.
  st <- surface_rng_state()
  suppressWarnings(RNGkind(sample.kind = 'Rounding'))
  expect_identical(ord_surface(X, y)$edf, base$edf)
  expect_identical(RNGkind()[[3]], 'Rounding')
  surface_rng_restore(st)
  expect_identical(RNGkind(), st$kind)
  set.seed(1); st <- surface_rng_state(); stats::runif(1)
  surface_rng_restore(st)
  expect_identical(get('.Random.seed', globalenv()), st$seed)
  rm('.Random.seed', envir = globalenv()); st <- surface_rng_state(); stats::runif(1)
  surface_rng_restore(st)
  expect_false(exists('.Random.seed', envir = globalenv(), inherits = FALSE))
  set.seed(1)




  # Plots. ====

  grDevices::pdf(NULL)
  rr <- ord_surface(pc, c('Petal.Length', 'Petal.Width'), iris)
  expect_identical(plot_contour(rr, variable = 'Petal.Width', labels = FALSE, n_levels = 4), rr)
  expect_identical(plot(rr, add = TRUE, variable = 2, levels = c(0.5, 1, 1.5), lwd = 2, labcex = 0.8), rr)
  err(plot(rr, variable = 'nope'), 'variable')
  err(plot(rr, add = NA), 'add')
  err(plot(rr, labels = 2), 'labels')
  err(plot(rr, n_levels = 0), 'n_levels')
  err(plot(rr, levels = 'a'), 'levels')
  expect_identical(plot(rp), rp)
  grDevices::dev.off()

#})
