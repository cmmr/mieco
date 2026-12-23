# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Smooth Surfaces of Variables over an Ordination (ordisurf)
#'
#' Fits each variable as a smooth function of two ordination axes, with a
#' generalized additive model (GAM) from \pkg{mgcv}, and gives the fitted
#' surface on a grid, ready to draw as contours over the ordination:
#' `plot(ord); plot(ord_surface(ord, "ph", meta), add = TRUE)`. It is
#' `vegan::ordisurf()`: the same model, fitted by the same call to
#' `mgcv::gam()`, with the same defaults. Where [envfit()] draws a
#' variable as a straight arrow, the contours show a variable that changes
#' faster in some parts of the ordination than in others, or peaks in the
#' middle.
#'
#' Needs the \pkg{mgcv} package, one of R's recommended packages, which
#' most installations of R include.
#'
#' @param ord  An ordination: a result of any mieco ordination (such as
#'        [pcoa()], [nmds()], [pca()], [rda()] or [dist_ord()]), or a numeric
#'        matrix or data frame of coordinates with one row per sample. An
#'        ordination made with `split` ([mieco_split]) has a surface fitted to
#'        each level: a split result.
#'
#' @param y  The variables to fit: names of numeric (or logical) columns of
#'        `data`, each fitted on its own; or one numeric vector with a value
#'        per sample, matched to the rows of `ord` by name when both are
#'        named, else in the same order.
#'
#' @param data  Sample metadata: a data frame with one row per sample,
#'        matched to the rows of `ord` by row name (rows for other samples
#'        are ignored), or else in the same order. Default: `NULL`.
#'
#' @param axes  The two axes of `ord` to fit the surface over: numbers or
#'        column names. Default: `c(1, 2)`.
#'
#' @param n_knots  The basis dimension of the smooth (mgcv's `k`; vegan's
#'        `knots`): an upper limit on the surface's effective degrees of
#'        freedom, plus one. With `isotropic = FALSE`, one number for both
#'        axes or one for each. `0` or `1` fits a plane (a linear trend
#'        surface) and `2` a quadratic trend surface, as in vegan. Default:
#'        `10`.
#'
#' @param family  The error distribution, as for [stats::glm()]: a name
#'        (`"gaussian"`, `"poisson"`, `"binomial"`, `"quasipoisson"`,
#'        `"quasibinomial"`, `"Gamma"`, `"inverse.gaussian"`, or mgcv's
#'        `"nb"` and `"betar"`), or a family object, such as
#'        `poisson(link = "sqrt")` or `mgcv::nb()`. (mgcv's Tweedie family,
#'        `mgcv::tw()`, works only with mgcv attached, `library(mgcv)`: it
#'        looks up mgcv's functions from the workspace.) Default:
#'        `"gaussian"`.
#'
#' @param method  How the smoothness is chosen, by mgcv's names: `"REML"`
#'        (restricted maximum likelihood, the default, as in vegan),
#'        `"ML"`, `"GCV.Cp"` (generalized cross-validation, or Mallows'
#'        \eqn{C_p} / UBRE for a known scale: vegan's choice before version
#'        2.0-6), `"GACV.Cp"`, `"P-REML"` or `"P-ML"`. Matched ignoring case,
#'        and by unique prefix.
#'
#' @param select  Add mgcv's second penalty, which can shrink the whole
#'        surface to zero degrees of freedom, so that a variable unrelated to
#'        the ordination gets a flat surface (Marra & Wood 2011). Default:
#'        `TRUE`, as in vegan. Not with `fx = TRUE`.
#'
#' @param isotropic  `TRUE` (the default): one smooth of both axes,
#'        `s(x1, x2)`, equally smooth in every direction, so that rotating
#'        the ordination hardly changes it (the thin plate penalty doesn't
#'        depend on the direction; mgcv's reduced basis nearly so). `FALSE`:
#'        a tensor product,
#'        `te(x1, x2)`, which may be smoother along one axis than the other.
#'
#' @param bs  The basis of the smooth, by mgcv's names: `"tp"` (thin plate
#'        regression splines, the default), `"ts"` (the same, with
#'        shrinkage) or `"ds"` (Duchon splines); and with `isotropic =
#'        FALSE` also `"cr"` and `"cs"` (cubic regression splines, without
#'        and with shrinkage) and `"ps"` (P-splines).
#'
#' @param fx  `TRUE` for a regression spline with exactly `n_knots - 1`
#'        degrees of freedom, not penalized; with `isotropic = FALSE`, one
#'        value for both axes or one for each. Needs `select = FALSE`.
#'        Default: `FALSE`.
#'
#' @param weights  Prior weights, one per sample: a column name of `data`,
#'        or values (matched as `y`). Default `NULL`: the ordination's own
#'        sample weights when it has them (those of [cca()], [ca()] and [dca()], its
#'        `weights` attribute, as vegan uses them), and otherwise equal
#'        weights. Give `rep(1, nrow(ord))` for equal weights with a
#'        [cca()].
#'
#' @param n_grid  The number of grid points along each axis at which the
#'        surface is predicted (vegan's `npoints`). Default: `31`.
#'
#' @param hull  `TRUE` (the default, vegan's only behaviour): grid points
#'        outside the samples' convex hull, widened by one grid step, are
#'        `NA`, so that the contours stay where there are data (see
#'        **Method**). `FALSE`: the whole rectangle spanned by the samples,
#'        extrapolated beyond them.
#'
#' @param keep_gam  Keep each fitted `gam` object in the result (attribute
#'        `gam`), to inspect it or predict from it with \pkg{mgcv}. Default:
#'        `TRUE`.
#'
#' @param p_adjust  When `ord` is a split ordination (see [mieco_split]),
#'        which fits the variables within each level: how to adjust each
#'        variable's p-values over the levels, any method of
#'        [stats::p.adjust()] (`'holm'`, the default; `'BH'`; `'none'`; ...).
#'
#' @param split_adjust  When `ord` is a split ordination: `'all'` (the
#'        default) adjusts over the levels, `'level'` leaves each level's
#'        p-values as they are.
#'
#' @return A data frame with one row per variable, and the columns (named
#'   after `mgcv::summary.gam()`'s):
#'
#'   * `variable`: The variable's name.
#'   * `n`: The number of samples fitted.
#'   * `edf`: The surface's effective degrees of freedom.
#'   * `ref_df`: The reference degrees of freedom of its test.
#'   * `F`: The test statistic for a family whose scale is estimated
#'     (Gaussian, the quasi families, Gamma, ...); `NA` for the others.
#'   * `chisq`: The test statistic for a family of known scale (Poisson,
#'     binomial, ...); `NA` for the others.
#'   * `p_value`: The approximate p-value of the surface: whether the
#'     variable changes over the ordination at all (Wood 2013).
#'   * `adj_r_squared`: The adjusted \eqn{R^2}.
#'   * `dev_explained`: The proportion of the null deviance explained.
#'   * `score`: The criterion `method` minimized, at its minimum: the
#'     REML or ML score (the negative log restricted or marginal
#'     likelihood), or the GCV or UBRE score.
#'   * `scale`: The estimated scale parameter (for a Gaussian family, the
#'     residual variance), or the known one.
#'
#'   Row names are the variables. It is a mieco result (see [mieco]) of kind
#'   `ord_surface`, titled for `ord`, which `plot()` draws with
#'   [plot_contour()] (see [ord_surface_plots]).
#'
#'   Attributes:
#'
#'   * `grid`: A list with one element per variable, each a list of `x`
#'     and `y` (the grid's coordinates on the two axes) and `z` (an
#'     `n_grid` by `n_grid` matrix of the fitted surface, on the scale of
#'     the variable, with rows along `x`; `NA` outside the hull), as
#'     `vegan::ordisurf()`'s `grid` and [graphics::contour()] take them.
#'   * `fitted`: A matrix of the fitted values at the samples, one row per
#'     row of `ord` and one column per variable, on the scale of the
#'     variable; `NA` for the samples left out.
#'   * `coords`: The coordinates of the samples fitted on the two axes.
#'   * `axes`: The two axes' names.
#'   * `gam`: With `keep_gam = TRUE`, the fitted `gam` objects, one per
#'     variable. Their model frames call the variable `y` and the axes
#'     `x1` and `x2`, so `predict(attr(fit, "gam")[[1]], newdata =
#'     data.frame(x1 = 0, x2 = 0))` predicts at the origin.
#'   * `family`, `method`, `n_knots`, `bs`, `isotropic`, `select`, `fx`,
#'     `formula` (the model fitted, as text), `n_grid`, `hull`: what was
#'     fitted.
#'
#' @details
#'
#' **Method**
#'
#' For each variable \eqn{y}, with \eqn{x_1, x_2} the samples' coordinates
#' on `axes`, `ord_surface()` calls
#'
#' `mgcv::gam(y ~ s(x1, x2, k = n_knots, bs = bs, fx = fx), family = family, weights = weights, method = method, select = select)`
#'
#' or, with `isotropic = FALSE`, the same with `te(x1, x2, k = c(k1, k2),
#' bs = c(bs, bs), fx = c(fx1, fx2))`. With the default thin plate
#' regression spline (Wood 2003), the surface is a smooth function of both
#' axes, penalized for its curvature, which is the same in every direction;
#' the penalty's weight, and so how wiggly the surface is (its effective
#' degrees of freedom), is chosen by `method` (Wood 2011). `n_knots` only
#' caps it. `n_knots = 0` or `1` fits \eqn{y \sim x_1 + x_2}, a plane
#' (written `y ~ x1 + x2` and `y ~ poly(x1, 1) + poly(x2, 1)`, as in vegan),
#' and `n_knots = 2` a quadratic trend surface, `y ~ poly(x1, 2) + poly(x2,
#' 2) + poly(x1, 1):poly(x2, 1)`.
#'
#' The surface is then predicted, on the scale of the variable (mgcv's
#' `type = "response"`), at an `n_grid` by `n_grid` grid of points evenly
#' spaced from the smallest to the largest coordinate of the samples
#' fitted on each axis. With `hull = TRUE`, the points outside the samples'
#' convex hull are `NA`, as in vegan: precisely, outside the polygon whose
#' corners are the hull's vertices, each moved one grid step outward on
#' each axis (away from the mean of the vertices, on that axis), so that
#' the contours reach the samples on the hull. (This is vegan's region as
#' its outputs show it; its documentation says "the convex hull". A point
#' is inside when a ray from it crosses the polygon's edges an odd number
#' of times.)
#'
#' The test of the smooth is mgcv's (Wood 2013): \eqn{F} when the scale is
#' estimated, \eqn{\chi^2} when it is known, on `ref_df` degrees of
#' freedom, approximate because the smoothness was estimated. For the plane
#' and the quadratic surface, which have no smooth term, the row tests all
#' the surface's coefficients at once, with the covariance matrix of the
#' fit (a Wald test on `edf` = 2 or 5 degrees of freedom, as \eqn{F} with
#' the residual degrees of freedom when the scale is estimated); for a
#' Gaussian plane, that is the overall \eqn{F} test of `summary(lm(y ~ x1 +
#' x2))`.
#'
#' Samples with a missing value (`NA`) in any variable of `y`, in the
#' axes or in `weights` are left out of every fit, with one warning of
#' class `mieco_na_dropped` (see [mieco_missing]): the variables are fitted
#' on the same samples. To fit each variable on all the samples that have
#' it, as `vegan::ordisurf()` does one variable at a time, call
#' `ord_surface()` once per variable.
#'
#' The model assumes, as any regression, that the samples are independent:
#' with repeated samples of the same subjects or sites, don't trust the
#' p-values.
#'
#'
#' **Reproducibility**
#'
#' The fits are deterministic, and R's random number generator is left as
#' it was: `.Random.seed` the same (or still absent, if there was none) and
#' [RNGkind()] the same.
#'
#' The thin plate bases (`bs` `"tp"`, `"ts"` and `"ds"`) are built from at
#' most 2000 distinct sample positions. With more, mgcv builds them from a
#' random subsample of 2000, which it draws with a fixed seed of its own
#' and its own generator, so the results are the same from run to run and
#' whatever seed is set. mgcv puts an existing `.Random.seed` back
#' afterwards, but creates one when there was none, and draws with the
#' current `sample.kind` (R's `"Rejection"` by default; `"Rounding"`,
#' R's before version 3.6.0, gives another subsample). So `ord_surface()`
#' saves the generator's state, sets `sample.kind = "Rejection"` while it
#' fits, and restores the state on exit: results above 2000 positions are
#' the same everywhere, and the generator is untouched.
#'
#'
#' **Matching vegan's ordisurf()**
#'
#' `ord_surface(ord, y)` gives the same surface as `vegan::ordisurf(x, y,
#' plot = FALSE)` when `x` holds the same coordinates (such as
#' `unclass(ord)` of a mieco ordination): the same model, grid (`grid$x`,
#' `grid$y`, `grid$z`, with the same points outside the hull), fitted
#' values, effective degrees of freedom, test, \eqn{R^2}, deviance explained
#' and scale, to rounding, from the same call to mgcv. Differences:
#'
#' * The result is a table with a row per variable, and the grid, fitted
#'   values and `gam` objects are attributes, where vegan returns the `gam`
#'   object itself with a `grid`. Several variables can be fitted at once.
#' * It doesn't draw: `plot()` the result, alone or over `plot(ord)` with
#'   `add = TRUE` (see [ord_surface_plots]).
#' * For the plane and the quadratic surface, the row's test is mieco's
#'   (vegan reports only mgcv's test of each coefficient).
#' * There are no `gamma` (mgcv's inflation of the degrees of freedom in
#'   GCV) or `display` arguments, and `bs = "ad"` (adaptive smooths, two
#'   separate smooths of the axes) is not offered; fit `mgcv::gam()`
#'   directly for them.
#' * `fx = TRUE` with `select = TRUE` is an error. vegan's is an error
#'   whenever `fx` is given with `select = TRUE`, even `fx = FALSE`, and
#'   a warning (and `fx = FALSE`) when `fx` is given without `knots`.
#' * A length-2 `n_knots` with `isotropic = TRUE` is an error, where vegan
#'   uses the first.
#' * `hull = FALSE` keeps the whole grid; vegan has no such option.
#'
#'
#' **Same names in other packages**
#'
#' `vegan::ordisurf()` is the same method under vegan's name; nothing is
#' masked. `mgcv::gam()` fits the models.
#'
#' @references
#' `r mieco_refs('wood2003', 'wood2011', 'wood2013b', 'marra2011', 'wood2017', 'vegan_ordisurf')`
#'
#' @seealso [envfit()], which fits straight arrows; [ord_surface_plots];
#'   [pcoa()], [nmds()]
#'
#' @export
#' @examples
#'     # Petal width over a PCoA of the sepals.
#'     ord <- pcoa(euclidean(iris[, 1:2]), n_axes = 2)
#'
#'     if (requireNamespace('mgcv', quietly = TRUE)) {
#'
#'       fit <- ord_surface(ord, 'Petal.Width', iris)
#'       fit
#'
#'       # Contours over the ordination.
#'       plot(ord, 'Species', iris)
#'       plot(fit, add = TRUE)
#'
#'       # Several variables, and a tensor product smooth.
#'       ord_surface(ord, c('Petal.Length', 'Petal.Width'), iris, isotropic = FALSE)
#'
#'       # A count, with a Poisson model.
#'       ord_surface(ord, round(iris$Petal.Length), family = 'poisson')
#'     }
#'
ord_surface <- function (
    ord, y, data = NULL, axes = c(1, 2), n_knots = 10L, family = 'gaussian',
    method = c('REML', 'ML', 'GCV.Cp', 'GACV.Cp', 'P-REML', 'P-ML'),
    select = TRUE, isotropic = TRUE, bs = 'tp', fx = FALSE, weights = NULL,
    n_grid = 31L, hull = TRUE, keep_gam = TRUE,
    p_adjust = 'holm', split_adjust = c('all', 'level') ) {
  mieco_begin('ord_surface')
  if (split_follows(ord, missing(p_adjust), split_adjust)) return (split_run(environment()))

  need_package('mgcv', 'ord_surface')

  y_label <- surface_label(substitute(y))

  for (nm in c('select', 'isotropic', 'hull', 'keep_gam'))
    if (!isTRUE(get(nm)) && !isFALSE(get(nm)))
      stop_input('`', nm, '` must be TRUE or FALSE.', arg = nm)

  method <- surface_method(method)
  family <- surface_family(family)
  spec   <- surface_spec(n_knots, bs, fx, isotropic, select)

  if (!is.numeric(n_grid) || length(n_grid) != 1 || !is.finite(n_grid) ||
      n_grid %% 1 != 0 || n_grid < 2)
    stop_input('`n_grid` must be a whole number of at least 2.', arg = 'n_grid')
  n_grid <- as.integer(n_grid)

  if (!is.numeric(axes) && !is.character(axes) || length(axes) != 2)
    stop_input('`axes` must be two axes of `ord`, by number or name.', arg = 'axes')


  #--------------------------------------------------------
  # The coordinates, and the variables aligned with them.
  #--------------------------------------------------------
  x    <- envfit_ord(ord, axes)
  n0   <- nrow(x)
  lab0 <- rownames(x)

  env <- surface_data(y, data, weights, ord, x, y_label)
  ys  <- env$y
  w   <- env$weights

  keep <- stats::complete.cases(x) & stats::complete.cases(ys)
  if (!is.null(w)) keep <- keep & !is.na(w)

  if (!all(keep)) {
    na_y   <- names(ys)[vapply(ys, anyNA, logical(1))]
    where  <- paste(c(
      if (length(na_y)) paste0(
        if (env$from_data) '`data` column' else '`y`',
        if (env$from_data && length(na_y) > 1L) 's',
        if (env$from_data) paste0(' ', name_list(na_y))),
      if (!all(stats::complete.cases(x))) '`ord`',
      if (!is.null(w) && anyNA(w)) '`weights`' ), collapse = ' and ')
    cols <- c(if (env$from_data) na_y else if (length(na_y)) 'y',
              if (!all(stats::complete.cases(x))) 'ord',
              if (!is.null(w) && anyNA(w)) 'weights')
    if (!any(keep))
      stop_input(
        'Every sample has a missing value (NA) in ', where, ', so none are left ',
        'to fit.', arg = if (length(na_y)) 'y' else cols[[1]],
        samples = if (is.null(lab0)) seq_len(n0) else lab0,
        columns = cols, class = 'mieco_na_error' )
    na_drop_warning(!keep, lab0, where, cols)
  }

  xk <- x[keep, , drop = FALSE]
  n  <- nrow(xk)
  if (!is.null(w)) {
    w <- as.double(w[keep])
    if (any(w < 0) || !any(w > 0))
      stop_input('`weights` must be at least 0, and not all 0.', arg = 'weights')
  }

  for (v in names(ys)) {
    vals <- ys[[v]][keep]
    if (length(unique(vals)) < 2)
      stop_input(
        'The variable ', name_list(v), ' has the same value in every sample ',
        'fitted: there is no surface to fit.', arg = 'y' )
  }

  if (n < 3)
    stop_input('At least 3 samples are needed to fit a surface; there are ', n, '.')
  if (all(xk[, 1] == xk[1, 1]) || all(xk[, 2] == xk[1, 2]))
    stop_input('The samples have the same coordinate on one of the two axes.', arg = 'axes')


  #--------------------------------------------------------
  # The grid, and which of its points are inside the
  # samples' (widened) convex hull.
  #--------------------------------------------------------
  gx <- seq(min(xk[, 1]), max(xk[, 1]), length.out = n_grid)
  gy <- seq(min(xk[, 2]), max(xk[, 2]), length.out = n_grid)
  pts <- data.frame(
    x1 = rep(gx, times = n_grid),
    x2 = rep(gy, each  = n_grid) )
  step   <- c(diff(range(xk[, 1])), diff(range(xk[, 2]))) / (n_grid - 1L)
  inside <- if (!hull) rep(TRUE, nrow(pts))
            else surface_in_hull(pts$x1, pts$x2, xk[, 1], xk[, 2], step)


  #--------------------------------------------------------
  # One GAM per variable. R's random number generator is
  # left exactly as it was (mgcv's knot subsample creates
  # .Random.seed when there was none).
  #--------------------------------------------------------
  rng <- surface_rng_state()
  on.exit(surface_rng_restore(rng))
  # mgcv seeds its subsample itself, but draws it with the current
  # sample.kind: R's default, 'Rejection', makes it the same everywhere.
  if (!identical(rng$kind[[3]], 'Rejection'))
    suppressWarnings(RNGkind(sample.kind = 'Rejection'))

  formula <- surface_formula(spec)

  rows   <- vector('list', length(ys))
  grids  <- vector('list', length(ys))
  fitted <- matrix(NA_real_, n0, length(ys), dimnames = list(lab0, names(ys)))
  gams   <- if (keep_gam) vector('list', length(ys))

  for (i in seq_along(ys)) {
    v     <- names(ys)[[i]]
    frame <- data.frame(y = as.double(ys[[i]][keep]), x1 = xk[, 1], x2 = xk[, 2])
    if (!is.null(w)) frame$w <- w

    m <- surface_gam(formula, frame, family, w, method, select, v)

    rows[[i]] <- surface_row(m, spec, v)

    z <- rep(NA_real_, nrow(pts))
    if (any(inside))
      z[inside] <- as.vector(mgcv::predict.gam(m, newdata = pts[inside, , drop = FALSE], type = 'response'))
    grids[[i]] <- list(x = gx, y = gy, z = matrix(z, n_grid, n_grid))

    fitted[keep, i] <- as.vector(stats::fitted(m))
    if (keep_gam) gams[[i]] <- m
  }

  out <- do.call(rbind, rows)
  rownames(out) <- names(ys)
  names(grids) <- names(ys)
  if (keep_gam) names(gams) <- names(ys)

  coords <- xk
  attr(out, 'grid')      <- grids
  attr(out, 'fitted')    <- fitted
  attr(out, 'coords')    <- coords
  attr(out, 'axes')      <- colnames(x)
  if (keep_gam) attr(out, 'gam') <- gams
  attr(out, 'family')    <- family$family
  attr(out, 'method')    <- method
  attr(out, 'n_knots')   <- spec$k
  attr(out, 'bs')        <- spec$bs
  attr(out, 'isotropic') <- isotropic
  attr(out, 'select')    <- select
  attr(out, 'fx')        <- spec$fx
  attr(out, 'formula')   <- paste(deparse(formula, width.cutoff = 500L), collapse = ' ')
  attr(out, 'n_grid')    <- n_grid
  attr(out, 'hull')      <- hull

  on_ <- mieco_title(ord)
  what <- if (length(ys) == 1L) paste('Surface of', names(ys)) else 'Smooth Surfaces'
  new_mieco(
    out, 'ord_surface', base = 'data.frame',
    title = if (is.null(on_)) what else paste(what, 'on', on_) )
}



#------------------------------------------------------------------------------
# The name of `y` given as values: the symbol (`salinity`), or the column
# of `meta$salinity` or `meta[['salinity']]`; else "y".
#------------------------------------------------------------------------------
surface_label <- function (expr) {
  if (is.name(expr)) return (as.character(expr))
  if (is.call(expr) && length(expr) == 3L &&
      (identical(expr[[1]], as.name('$')) || identical(expr[[1]], as.name('[['))) &&
      (is.name(expr[[3]]) || (is.character(expr[[3]]) && length(expr[[3]]) == 1L)))
    return (as.character(expr[[3]]))
  'y'
}



#------------------------------------------------------------------------------
# `method`: one of mgcv's, matched ignoring case, then by unique prefix.
#------------------------------------------------------------------------------
SURFACE_METHODS <- c('REML', 'ML', 'GCV.Cp', 'GACV.Cp', 'P-REML', 'P-ML')

surface_method <- function (method) {
  if (identical(method, SURFACE_METHODS)) return ('REML')
  if (!is.character(method) || length(method) != 1 || is.na(method))
    stop_input('`method` must be one of ', name_list(SURFACE_METHODS), '.', arg = 'method')
  i <- match(tolower(method), tolower(SURFACE_METHODS))
  if (is.na(i)) i <- pmatch(tolower(method), tolower(SURFACE_METHODS))
  if (is.na(i))
    stop_input('`method` must be one of ', name_list(SURFACE_METHODS), ', not ',
               name_list(method), '.', arg = 'method')
  SURFACE_METHODS[[i]]
}



#------------------------------------------------------------------------------
# `family`: a family object, or a family's name (stats' families, and
# mgcv's nb, tw and betar), as a family object.
#------------------------------------------------------------------------------
SURFACE_FAMILIES <- c(
  'gaussian', 'binomial', 'poisson', 'Gamma', 'inverse.gaussian',
  'quasibinomial', 'quasipoisson', 'nb', 'betar' )

surface_family <- function (family) {
  if (inherits(family, 'family')) return (family)
  if (is.function(family)) {
    fam <- tryCatch(family(), error = function (e) NULL)
    if (inherits(fam, 'family')) return (fam)
  }
  if (is.character(family) && length(family) == 1 && !is.na(family)) {
    i <- match(tolower(family), tolower(SURFACE_FAMILIES))
    if (!is.na(i)) {
      nm <- SURFACE_FAMILIES[[i]]
      fn <- if (nm %in% c('nb', 'betar')) getExportedValue('mgcv', nm)
            else get(nm, envir = asNamespace('stats'), mode = 'function')
      return (fn())
    }
  }
  stop_input(
    '`family` must be a family object, such as poisson(), or one of ',
    name_list(SURFACE_FAMILIES, max = 10), '.', arg = 'family' )
}



#------------------------------------------------------------------------------
# The smooth's settings, checked: list(trend, k, bs, fx, isotropic), with
# `trend` 1 (a plane) or 2 (a quadratic surface) for n_knots of 0 to 2,
# else 0.
#------------------------------------------------------------------------------
SURFACE_BASES_ISO <- c('tp', 'ts', 'ds')
SURFACE_BASES_TE  <- c('tp', 'ts', 'ds', 'cr', 'cs', 'ps')

surface_spec <- function (n_knots, bs, fx, isotropic, select) {

  n_axes_k <- if (isotropic) 1L else 2L
  if (!is.numeric(n_knots) || !length(n_knots) %in% seq_len(n_axes_k) ||
      anyNA(n_knots) || any(!is.finite(n_knots)) || any(n_knots %% 1 != 0) || any(n_knots < 0))
    stop_input(
      '`n_knots` must be a whole number of at least 0',
      if (!isotropic) ', or one for each axis' else
        if (length(n_knots) == 2L) ' (one for each axis needs `isotropic = FALSE`)',
      '.', arg = 'n_knots' )
  k <- as.integer(n_knots)

  trend <- 0L
  if (length(k) == 1L && k <= 2L) trend <- if (k <= 1L) 1L else 2L
  else if (any(k <= 2L))
    stop_input('`n_knots` below 3 fits a trend surface, and takes one value.', arg = 'n_knots')

  if (!is.character(bs) || length(bs) != 1 || is.na(bs))
    stop_input('`bs` must be one basis name, such as "tp".', arg = 'bs')
  if (identical(bs, 'ad'))
    stop_input(
      '`bs = "ad"` (adaptive smooths) is not offered: fit mgcv::gam() directly ',
      'for it.', arg = 'bs' )
  ok <- if (isotropic) SURFACE_BASES_ISO else SURFACE_BASES_TE
  if (!bs %in% ok)
    stop_input(
      '`bs` must be one of ', name_list(ok),
      if (isotropic && bs %in% SURFACE_BASES_TE) ' with `isotropic = TRUE` (use isotropic = FALSE for it)',
      '.', arg = 'bs' )

  if (!is.logical(fx) || !length(fx) %in% seq_len(n_axes_k) || anyNA(fx))
    stop_input(
      '`fx` must be TRUE or FALSE', if (!isotropic) ', or one for each axis', '.', arg = 'fx' )
  if (any(fx) && select)
    stop_input(
      '`fx = TRUE` (fixed degrees of freedom) needs `select = FALSE`: there is ',
      'no penalty for `select` to add to.', arg = 'select' )

  if (!isotropic) {
    k  <- rep_len(k, 2L)
    fx <- rep_len(fx, 2L)
  }

  list(trend = trend, k = k, bs = bs, fx = fx, isotropic = isotropic)
}



#------------------------------------------------------------------------------
# The model formula, as vegan's ordisurf() writes it. Its environment holds
# mgcv's s() and te() (and stats' poly()), with mgcv's namespace above, so
# that mgcv's formula parser finds them, and anything else of mgcv's, whether
# or not mgcv is attached, and nothing of the caller's workspace.
#------------------------------------------------------------------------------
surface_formula <- function (spec) {

  # trend: 0 a smooth, 1 a plane, 2 a quadratic surface; vegan writes
  # n_knots = 1 with poly(), the same plane as n_knots = 0.
  rhs <- switch(
    if (spec$trend == 2L) 4L else if (spec$trend == 1L && spec$k == 1L) 3L else spec$trend + 1L,
    if (spec$isotropic)
      bquote(s(x1, x2, k = .(as.double(spec$k)), bs = .(spec$bs), fx = .(spec$fx)))
    else
      bquote(te(x1, x2, k = .(as.double(spec$k)), bs = .(c(spec$bs, spec$bs)), fx = .(spec$fx))),
    quote(x1 + x2),
    quote(poly(x1, 1) + poly(x2, 1)),
    quote(poly(x1, 2) + poly(x2, 2) + poly(x1, 1):poly(x2, 1)) )

  f <- eval(bquote(y ~ .(rhs)))
  environment(f) <- list2env(
    list(s = mgcv::s, te = mgcv::te, poly = stats::poly),
    parent = asNamespace('mgcv') )
  f
}



#------------------------------------------------------------------------------
# Fits one variable with mgcv::gam(). The frame holds y, x1, x2 and, with
# weights, w. An error from mgcv names the variable.
#------------------------------------------------------------------------------
surface_gam <- function (formula, frame, family, w, method, select, variable) {
  tryCatch(
    if (is.null(w))
      mgcv::gam(formula, family = family, data = frame, method = method, select = select)
    else
      mgcv::gam(formula, family = family, data = frame, weights = w, method = method, select = select),
    error = function (e)
      stop_mieco(
        'mgcv::gam() could not fit the surface of ', name_list(variable), ': ',
        conditionMessage(e) ))
}



#------------------------------------------------------------------------------
# A fit's row of the result. A smooth: mgcv's test of it. A trend surface:
# the Wald test of all its coefficients but the intercept.
#------------------------------------------------------------------------------
surface_row <- function (m, spec, variable) {

  sm <- mgcv::summary.gam(m)
  stat_F <- NA_real_
  stat_c <- NA_real_

  if (spec$trend == 0L) {
    st     <- sm$s.table
    edf    <- st[1, 'edf']
    ref_df <- st[1, 'Ref.df']
    p      <- st[1, 'p-value']
    if ('F' %in% colnames(st)) stat_F <- st[1, 'F'] else stat_c <- st[1, 'Chi.sq']
  }
  else {
    b  <- stats::coef(m)[-1L]
    V  <- m$Vp[-1L, -1L, drop = FALSE]
    df <- length(b)
    ch <- as.double(crossprod(b, solve(V, b)))
    edf <- ref_df <- df
    if (isTRUE(m$scale.estimated)) {
      stat_F <- ch / df
      p <- stats::pf(stat_F, df, m$df.residual, lower.tail = FALSE)
    }
    else {
      stat_c <- ch
      p <- stats::pchisq(ch, df, lower.tail = FALSE)
    }
  }

  data.frame(
    variable      = variable,
    n             = as.integer(sm$n),
    edf           = as.double(edf),
    ref_df        = as.double(ref_df),
    F             = as.double(stat_F),
    chisq         = as.double(stat_c),
    p_value       = as.double(p),
    adj_r_squared = as.double(sm$r.sq),
    dev_explained = as.double(sm$dev.expl),
    score         = as.double(m$gcv.ubre),
    scale         = as.double(sm$scale),
    stringsAsFactors = FALSE, check.names = FALSE )
}



#------------------------------------------------------------------------------
# The variables of `y` (a named list of per-sample vectors, in ord's row
# order), the per-sample weights (or NULL), and whether `y` named columns
# of `data`.
#------------------------------------------------------------------------------
surface_data <- function (y, data, weights, ord, x, y_label) {

  n    <- nrow(x)
  labs <- rownames(x)

  idx <- NULL
  if (!is.null(data)) {
    if (is.matrix(data)) data <- as.data.frame(data, stringsAsFactors = FALSE)
    if (!is.data.frame(data))
      stop_input('`data` must be a data frame with one row per sample.', arg = 'data')
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(labs, n, dn, nrow(data), ref = '`ord`')
  }

  if (missing(y) || is.null(y))
    stop_input('Give `y`, the variables to fit.', arg = 'y')

  from_data <- !is.null(data) && is.character(y) && length(y) >= 1L && !anyNA(y) &&
    all(y %in% names(data))
  if (from_data) {
    if (anyDuplicated(y))
      stop_input('`y` names a column more than once: ', name_list(y[duplicated(y)]), '.', arg = 'y')
    ys <- lapply(y, function (v) data[[v]][idx])
    names(ys) <- y
  }
  else {
    if (is.character(y) && length(y) > 1L && !is.null(data))
      stop_input(
        '`y` must name columns of `data`; not columns: ',
        name_list(setdiff(y, names(data))), '.', arg = 'y' )
    ys <- list(per_sample(y, 'y', data, idx, labs, n, ref = '`ord`'))
    names(ys) <- y_label
  }

  for (v in names(ys)) {
    val <- ys[[v]]
    if (is.logical(val)) val <- as.double(val)
    if (!is.numeric(val) || !is.null(dim(val)))
      stop_input(
        'The variable ', name_list(v), ' must be numeric (or logical).', arg = 'y',
        columns = if (from_data) v )
    if (any(is.infinite(val)))
      stop_input('The variable ', name_list(v), ' has infinite values.', arg = 'y',
                 columns = if (from_data) v )
    ys[[v]] <- as.double(val)
  }

  # Prior weights: given, or the ordination's own (cca(), ca(), dca()).
  w <- NULL
  if (!is.null(weights)) {
    w <- per_sample(weights, 'weights', data, idx, labs, n, ref = '`ord`')
    if (!is.numeric(w) || any(is.infinite(w)))
      stop_input('`weights` must be finite numbers, one per sample.', arg = 'weights')
    w <- as.double(w)
  }
  else {
    ow <- attr(ord, 'weights', exact = TRUE)
    if (is.numeric(ow) && length(ow) == n && all(is.finite(ow)) && all(ow > 0))
      w <- as.double(ow)
  }

  list(y = ys, weights = w, from_data = from_data)
}



#------------------------------------------------------------------------------
# Which of the points (px, py) are inside vegan's hull of the samples
# (x1, x2): their convex hull, with each vertex moved one grid step (`step`,
# one per axis) outward along each axis, away from the vertices' mean, so
# that the contours reach the samples on the hull. The widened polygon need
# not be convex: a point is inside when a ray from it crosses its edges an
# odd number of times (the crossing-number test).
#------------------------------------------------------------------------------
surface_in_hull <- function (px, py, x1, x2, step) {

  h  <- grDevices::chull(x1, x2)
  hx <- x1[h]
  hy <- x2[h]
  hx <- hx + sign(hx - mean(hx)) * step[[1]]
  hy <- hy + sign(hy - mean(hy)) * step[[2]]

  inside <- logical(length(px))
  j <- length(hx)
  for (i in seq_along(hx)) {
    cross <- ((hy[[i]] > py) != (hy[[j]] > py)) &
      (px < (hx[[j]] - hx[[i]]) * (py - hy[[i]]) / (hy[[j]] - hy[[i]]) + hx[[i]])
    cross[is.na(cross)] <- FALSE
    inside <- xor(inside, cross)
    j <- i
  }
  inside
}



# The state of R's random number generator: `.Random.seed` (NULL when
# there is none) and RNGkind().
surface_rng_state <- function () {
  env <- globalenv()
  list(
    seed = if (exists('.Random.seed', envir = env, inherits = FALSE))
      get('.Random.seed', envir = env, inherits = FALSE),
    kind = RNGkind() )
}


# Puts back the state that surface_rng_state() saved, where it changed: the
# kinds, then the seed itself, or no seed at all.
surface_rng_restore <- function (state) {
  env <- globalenv()
  if (!identical(RNGkind(), state$kind))
    suppressWarnings(RNGkind(state$kind[[1]], state$kind[[2]], state$kind[[3]]))
  has <- exists('.Random.seed', envir = env, inherits = FALSE)
  if (is.null(state$seed)) {
    if (has) rm('.Random.seed', envir = env)
  }
  else if (!has || !identical(get('.Random.seed', envir = env, inherits = FALSE), state$seed)) {
    assign('.Random.seed', state$seed, envir = env)
  }
  invisible(NULL)
}



print_mieco_ord_surface <- function (x, ...) print_table_result(x, ...)



#' Plots of Smooth Surfaces
#'
#' `plot()` of an [ord_surface()] result draws [plot_contour()]: the
#' contours of a variable's fitted surface over the ordination's two axes,
#' labelled with their values. With `add = TRUE`, they go on top of an
#' ordination plot, such as `plot(ord)` (drawn on the same `axes`); with
#' `add = FALSE`, over the samples that were fitted.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_contour()], after `x`:
#'
#' * `variable`: Which variable's surface to draw: its name, or its row
#'   number. Default `1`.
#' * `add`: Whether to add the contours to the current plot (`TRUE`), such
#'   as `plot(ord)` of the ordination that `x` was fitted to, or start a
#'   new one (`FALSE`, the default).
#' * `levels`: The values at which to draw contours. Default `NULL`:
#'   about `n_levels` round values over the surface's range, as
#'   [graphics::contour()] chooses them.
#' * `n_levels`: The number of contours to aim for when `levels` is not
#'   given (vegan's `nlevels`). Default `10`.
#' * `labels`: Whether to label the contours with their values. Default
#'   `TRUE`.
#' * `col`: The contours' colour. Default `"#D55E00"` (vermilion).
#' * `...`: The contours' `lwd`, `lty`, `labcex` (the labels' size,
#'   default 0.6) and `method` (where labels go), as for
#'   [graphics::contour()]. With `add = FALSE`, the others go to
#'   [graphics::plot.default()], such as `main`, `xlab`, `xlim`, `asp`
#'   or `cex`, and `sub` and `caption` replace the subtitle (the test of
#'   the surface) and the caption (the model).
#'
#' @details
#' The surface is drawn where [ord_surface()] predicted it: inside the
#' samples' convex hull, unless it was fitted with `hull = FALSE`. A
#' surface that is flat (all its values equal, as when `select = TRUE`
#' shrinks a variable unrelated to the ordination to nothing) has no
#' contours, and the caption says so.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()], [envfit_plots]
#'
#' @name ord_surface_plots
#' @examples
#'     ord <- pcoa(euclidean(iris[, 1:2]), n_axes = 2)
#'
#'     if (requireNamespace('mgcv', quietly = TRUE)) {
#'       fit <- ord_surface(ord, c('Petal.Length', 'Petal.Width'), iris)
#'
#'       plot(ord, 'Species', iris)
#'       plot(fit, add = TRUE, variable = 'Petal.Width')
#'
#'       # On their own, over the samples.
#'       plot_contour(fit, variable = 2, n_levels = 5)
#'     }
NULL



# The plot of ord_surface() results (?ord_surface_plots).
plot_mieco_ord_surface <- function (
    x, variable = 1, add = FALSE, levels = NULL, n_levels = 10,
    labels = TRUE, col = '#D55E00', ... ) {

  if (!isTRUE(add) && !isFALSE(add))
    stop_input('`add` must be TRUE or FALSE.', arg = 'add')
  if (!isTRUE(labels) && !isFALSE(labels))
    stop_input('`labels` must be TRUE or FALSE.', arg = 'labels')
  if (!is.numeric(n_levels) || length(n_levels) != 1 || !is.finite(n_levels) || n_levels < 1)
    stop_input('`n_levels` must be a number of at least 1.', arg = 'n_levels')
  if (!is.null(levels) && (!is.numeric(levels) || !length(levels) || anyNA(levels)))
    stop_input('`levels` must be numbers, or NULL.', arg = 'levels')

  vars <- as.character(x$variable)
  i <- if (is.character(variable) && length(variable) == 1 && !is.na(variable)) match(variable, vars)
       else if (is.numeric(variable) && length(variable) == 1 && is.finite(variable) &&
                variable %% 1 == 0 && variable >= 1 && variable <= length(vars)) as.integer(variable)
       else NA_integer_
  if (is.na(i))
    stop_input('`variable` must be one of ', name_list(vars), ', or a number from 1 to ',
               length(vars), '.', arg = 'variable')

  g    <- attr(x, 'grid', exact = TRUE)[[i]]
  row  <- x[i, , drop = FALSE]
  zr   <- suppressWarnings(range(g$z, na.rm = TRUE))
  flat <- !all(is.finite(zr)) || diff(zr) <= 1e-12 * max(1, abs(zr))

  args  <- list(...)
  c_nms <- c('lwd', 'lty', 'labcex', 'method', 'vfont')
  cargs <- args[intersect(names(args), c_nms)]
  pargs <- args[setdiff(names(args), c_nms)]

  if (!add) {
    co  <- attr(x, 'coords', exact = TRUE)
    ax  <- attr(x, 'axes', exact = TRUE)
    stat <- if (!is.na(row$F)) paste0('F = ', plot_num(row$F)) else paste0('chi-square = ', plot_num(row$chisq))
    # (A level of a split result has p-values adjusted over the levels.)
    p   <- plot_p(row$p_adjusted %||% row$p_value)
    panel_shows_p()
    sub <- sprintf(
      'edf %s, %s, p %s, deviance explained %s%%',
      plot_num(row$edf), stat, if (startsWith(p, '<')) p else paste('=', p),
      plot_num(100 * row$dev_explained) )
    plot_do(
      graphics::plot.default, c(list(co[, 1], co[, 2]), pargs),
      list(
        asp = 1, xlab = ax[[1]], ylab = ax[[2]], col = 'grey55',
        main = if (nrow(x) == 1L) plot_title(x, paste('Surface of', vars[[i]]))
               else paste('Surface of', vars[[i]]),
        sub = sub,
        caption = surface_caption(x, flat) ))
  }

  if (!flat) {
    cl <- list(x = g$x, y = g$y, z = g$z, add = TRUE, col = col, drawlabels = labels)
    if (is.null(levels)) cl$nlevels <- n_levels else cl$levels <- levels
    do.call(graphics::contour, c(cl, cargs))
  }

  invisible(x)
}



# The caption of a surface's plot: the model, and the grid.
surface_caption <- function (x, flat = FALSE) {
  bs <- attr(x, 'bs', exact = TRUE)
  k  <- attr(x, 'n_knots', exact = TRUE)
  basis <- c(
    tp = 'thin plate regression spline', ts = 'thin plate spline with shrinkage',
    ds = 'Duchon spline', cr = 'cubic regression spline',
    cs = 'cubic regression spline with shrinkage', ps = 'P-spline' )[[bs]]
  model <- if (length(k) == 1L && k <= 1L) 'linear trend surface'
           else if (length(k) == 1L && k == 2L) 'quadratic trend surface'
           else paste0(
             if (isTRUE(attr(x, 'isotropic', exact = TRUE))) '' else 'tensor product ',
             basis, ', k = ', paste(k, collapse = ' x '))
  n_grid <- attr(x, 'n_grid', exact = TRUE)
  plot_join_notes(c(
    sprintf('GAM (%s, %s): %s', attr(x, 'family', exact = TRUE), attr(x, 'method', exact = TRUE), model),
    sprintf('%d x %d grid%s', n_grid, n_grid,
            if (isTRUE(attr(x, 'hull', exact = TRUE))) ' within the samples\' convex hull' else ''),
    if (flat) 'the surface is flat: no contours' ))
}
