# (Build tier. The validation tier's tests/full/validation/test-ord_surface.r has the rest.)

#test_that("ord_surface", {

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
  grDevices::dev.off()

#})
