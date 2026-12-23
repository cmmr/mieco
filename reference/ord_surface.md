# Smooth Surfaces of Variables over an Ordination (ordisurf)

Fits each variable as a smooth function of two ordination axes, with a
generalized additive model (GAM) from mgcv, and gives the fitted surface
on a grid, ready to draw as contours over the ordination:
`plot(ord); plot(ord_surface(ord, "ph", meta), add = TRUE)`. It is
`vegan::ordisurf()`: the same model, fitted by the same call to
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), with the same
defaults. Where
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) draws a
variable as a straight arrow, the contours show a variable that changes
faster in some parts of the ordination than in others, or peaks in the
middle.

## Usage

``` r
ord_surface(
  ord,
  y,
  data = NULL,
  axes = c(1, 2),
  n_knots = 10L,
  family = "gaussian",
  method = c("REML", "ML", "GCV.Cp", "GACV.Cp", "P-REML", "P-ML"),
  select = TRUE,
  isotropic = TRUE,
  bs = "tp",
  fx = FALSE,
  weights = NULL,
  n_grid = 31L,
  hull = TRUE,
  keep_gam = TRUE,
  p_adjust = "holm",
  split_adjust = c("all", "level")
)
```

## Arguments

- ord:

  An ordination: a result of any mieco ordination (such as
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) or
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)),
  or a numeric matrix or data frame of coordinates with one row per
  sample. An ordination made with `split`
  ([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md))
  has a surface fitted to each level: a split result.

- y:

  The variables to fit: names of numeric (or logical) columns of `data`,
  each fitted on its own; or one numeric vector with a value per sample,
  matched to the rows of `ord` by name when both are named, else in the
  same order.

- data:

  Sample metadata: a data frame with one row per sample, matched to the
  rows of `ord` by row name (rows for other samples are ignored), or
  else in the same order. Default: `NULL`.

- axes:

  The two axes of `ord` to fit the surface over: numbers or column
  names. Default: `c(1, 2)`.

- n_knots:

  The basis dimension of the smooth (mgcv's `k`; vegan's `knots`): an
  upper limit on the surface's effective degrees of freedom, plus one.
  With `isotropic = FALSE`, one number for both axes or one for each.
  `0` or `1` fits a plane (a linear trend surface) and `2` a quadratic
  trend surface, as in vegan. Default: `10`.

- family:

  The error distribution, as for
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html): a name
  (`"gaussian"`, `"poisson"`, `"binomial"`, `"quasipoisson"`,
  `"quasibinomial"`, `"Gamma"`, `"inverse.gaussian"`, or mgcv's `"nb"`
  and `"betar"`), or a family object, such as `poisson(link = "sqrt")`
  or [`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html). (mgcv's
  Tweedie family,
  [`mgcv::tw()`](https://rdrr.io/pkg/mgcv/man/Tweedie.html), works only
  with mgcv attached,
  [`library(mgcv)`](https://rdrr.io/r/base/library.html): it looks up
  mgcv's functions from the workspace.) Default: `"gaussian"`.

- method:

  How the smoothness is chosen, by mgcv's names: `"REML"` (restricted
  maximum likelihood, the default, as in vegan), `"ML"`, `"GCV.Cp"`
  (generalized cross-validation, or Mallows' \\C_p\\ / UBRE for a known
  scale: vegan's choice before version 2.0-6), `"GACV.Cp"`, `"P-REML"`
  or `"P-ML"`. Matched ignoring case, and by unique prefix.

- select:

  Add mgcv's second penalty, which can shrink the whole surface to zero
  degrees of freedom, so that a variable unrelated to the ordination
  gets a flat surface (Marra & Wood 2011). Default: `TRUE`, as in vegan.
  Not with `fx = TRUE`.

- isotropic:

  `TRUE` (the default): one smooth of both axes, `s(x1, x2)`, equally
  smooth in every direction, so that rotating the ordination hardly
  changes it (the thin plate penalty doesn't depend on the direction;
  mgcv's reduced basis nearly so). `FALSE`: a tensor product,
  `te(x1, x2)`, which may be smoother along one axis than the other.

- bs:

  The basis of the smooth, by mgcv's names: `"tp"` (thin plate
  regression splines, the default), `"ts"` (the same, with shrinkage) or
  `"ds"` (Duchon splines); and with `isotropic = FALSE` also `"cr"` and
  `"cs"` (cubic regression splines, without and with shrinkage) and
  `"ps"` (P-splines).

- fx:

  `TRUE` for a regression spline with exactly `n_knots - 1` degrees of
  freedom, not penalized; with `isotropic = FALSE`, one value for both
  axes or one for each. Needs `select = FALSE`. Default: `FALSE`.

- weights:

  Prior weights, one per sample: a column name of `data`, or values
  (matched as `y`). Default `NULL`: the ordination's own sample weights
  when it has them (those of
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) and
  [`dca()`](https://cmmr.github.io/mieco/reference/dca.md), its
  `weights` attribute, as vegan uses them), and otherwise equal weights.
  Give `rep(1, nrow(ord))` for equal weights with a
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md).

- n_grid:

  The number of grid points along each axis at which the surface is
  predicted (vegan's `npoints`). Default: `31`.

- hull:

  `TRUE` (the default, vegan's only behaviour): grid points outside the
  samples' convex hull, widened by one grid step, are `NA`, so that the
  contours stay where there are data (see **Method**). `FALSE`: the
  whole rectangle spanned by the samples, extrapolated beyond them.

- keep_gam:

  Keep each fitted `gam` object in the result (attribute `gam`), to
  inspect it or predict from it with mgcv. Default: `TRUE`.

- p_adjust:

  When `ord` is a split ordination (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)),
  which fits the variables within each level: how to adjust each
  variable's p-values over the levels, any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'none'`; ...).

- split_adjust:

  When `ord` is a split ordination: `'all'` (the default) adjusts over
  the levels, `'level'` leaves each level's p-values as they are.

## Value

A data frame with one row per variable, and the columns (named after
[`mgcv::summary.gam()`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)'s):

- `variable`: The variable's name.

- `n`: The number of samples fitted.

- `edf`: The surface's effective degrees of freedom.

- `ref_df`: The reference degrees of freedom of its test.

- `F`: The test statistic for a family whose scale is estimated
  (Gaussian, the quasi families, Gamma, ...); `NA` for the others.

- `chisq`: The test statistic for a family of known scale (Poisson,
  binomial, ...); `NA` for the others.

- `p_value`: The approximate p-value of the surface: whether the
  variable changes over the ordination at all (Wood 2013).

- `adj_r_squared`: The adjusted \\R^2\\.

- `dev_explained`: The proportion of the null deviance explained.

- `score`: The criterion `method` minimized, at its minimum: the REML or
  ML score (the negative log restricted or marginal likelihood), or the
  GCV or UBRE score.

- `scale`: The estimated scale parameter (for a Gaussian family, the
  residual variance), or the known one.

Row names are the variables. It is a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`ord_surface`, titled for `ord`, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws with
[`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[ord_surface_plots](https://cmmr.github.io/mieco/reference/ord_surface_plots.md)).

Attributes:

- `grid`: A list with one element per variable, each a list of `x` and
  `y` (the grid's coordinates on the two axes) and `z` (an `n_grid` by
  `n_grid` matrix of the fitted surface, on the scale of the variable,
  with rows along `x`; `NA` outside the hull), as `vegan::ordisurf()`'s
  `grid` and
  [`graphics::contour()`](https://rdrr.io/r/graphics/contour.html) take
  them.

- `fitted`: A matrix of the fitted values at the samples, one row per
  row of `ord` and one column per variable, on the scale of the
  variable; `NA` for the samples left out.

- `coords`: The coordinates of the samples fitted on the two axes.

- `axes`: The two axes' names.

- `gam`: With `keep_gam = TRUE`, the fitted `gam` objects, one per
  variable. Their model frames call the variable `y` and the axes `x1`
  and `x2`, so
  `predict(attr(fit, "gam")[[1]], newdata = data.frame(x1 = 0, x2 = 0))`
  predicts at the origin.

- `family`, `method`, `n_knots`, `bs`, `isotropic`, `select`, `fx`,
  `formula` (the model fitted, as text), `n_grid`, `hull`: what was
  fitted.

## Details

Needs the mgcv package, one of R's recommended packages, which most
installations of R include.

**Method**

For each variable \\y\\, with \\x_1, x_2\\ the samples' coordinates on
`axes`, `ord_surface()` calls

`mgcv::gam(y ~ s(x1, x2, k = n_knots, bs = bs, fx = fx), family = family, weights = weights, method = method, select = select)`

or, with `isotropic = FALSE`, the same with
`te(x1, x2, k = c(k1, k2), bs = c(bs, bs), fx = c(fx1, fx2))`. With the
default thin plate regression spline (Wood 2003), the surface is a
smooth function of both axes, penalized for its curvature, which is the
same in every direction; the penalty's weight, and so how wiggly the
surface is (its effective degrees of freedom), is chosen by `method`
(Wood 2011). `n_knots` only caps it. `n_knots = 0` or `1` fits \\y \sim
x_1 + x_2\\, a plane (written `y ~ x1 + x2` and
`y ~ poly(x1, 1) + poly(x2, 1)`, as in vegan), and `n_knots = 2` a
quadratic trend surface,
`y ~ poly(x1, 2) + poly(x2, 2) + poly(x1, 1):poly(x2, 1)`.

The surface is then predicted, on the scale of the variable (mgcv's
`type = "response"`), at an `n_grid` by `n_grid` grid of points evenly
spaced from the smallest to the largest coordinate of the samples fitted
on each axis. With `hull = TRUE`, the points outside the samples' convex
hull are `NA`, as in vegan: precisely, outside the polygon whose corners
are the hull's vertices, each moved one grid step outward on each axis
(away from the mean of the vertices, on that axis), so that the contours
reach the samples on the hull. (This is vegan's region as its outputs
show it; its documentation says "the convex hull". A point is inside
when a ray from it crosses the polygon's edges an odd number of times.)

The test of the smooth is mgcv's (Wood 2013): \\F\\ when the scale is
estimated, \\\chi^2\\ when it is known, on `ref_df` degrees of freedom,
approximate because the smoothness was estimated. For the plane and the
quadratic surface, which have no smooth term, the row tests all the
surface's coefficients at once, with the covariance matrix of the fit (a
Wald test on `edf` = 2 or 5 degrees of freedom, as \\F\\ with the
residual degrees of freedom when the scale is estimated); for a Gaussian
plane, that is the overall \\F\\ test of `summary(lm(y ~ x1 + x2))`.

Samples with a missing value (`NA`) in any variable of `y`, in the axes
or in `weights` are left out of every fit, with one warning of class
`mieco_na_dropped` (see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)):
the variables are fitted on the same samples. To fit each variable on
all the samples that have it, as `vegan::ordisurf()` does one variable
at a time, call `ord_surface()` once per variable.

The model assumes, as any regression, that the samples are independent:
with repeated samples of the same subjects or sites, don't trust the
p-values.

**Reproducibility**

The fits are deterministic, and R's random number generator is left as
it was: `.Random.seed` the same (or still absent, if there was none) and
[`RNGkind()`](https://rdrr.io/r/base/Random.html) the same.

The thin plate bases (`bs` `"tp"`, `"ts"` and `"ds"`) are built from at
most 2000 distinct sample positions. With more, mgcv builds them from a
random subsample of 2000, which it draws with a fixed seed of its own
and its own generator, so the results are the same from run to run and
whatever seed is set. mgcv puts an existing `.Random.seed` back
afterwards, but creates one when there was none, and draws with the
current `sample.kind` (R's `"Rejection"` by default; `"Rounding"`, R's
before version 3.6.0, gives another subsample). So `ord_surface()` saves
the generator's state, sets `sample.kind = "Rejection"` while it fits,
and restores the state on exit: results above 2000 positions are the
same everywhere, and the generator is untouched.

**Matching vegan's ordisurf()**

`ord_surface(ord, y)` gives the same surface as
`vegan::ordisurf(x, y, plot = FALSE)` when `x` holds the same
coordinates (such as `unclass(ord)` of a mieco ordination): the same
model, grid (`grid$x`, `grid$y`, `grid$z`, with the same points outside
the hull), fitted values, effective degrees of freedom, test, \\R^2\\,
deviance explained and scale, to rounding, from the same call to mgcv.
Differences:

- The result is a table with a row per variable, and the grid, fitted
  values and `gam` objects are attributes, where vegan returns the `gam`
  object itself with a `grid`. Several variables can be fitted at once.

- It doesn't draw:
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) the result,
  alone or over `plot(ord)` with `add = TRUE` (see
  [ord_surface_plots](https://cmmr.github.io/mieco/reference/ord_surface_plots.md)).

- For the plane and the quadratic surface, the row's test is mieco's
  (vegan reports only mgcv's test of each coefficient).

- There are no `gamma` (mgcv's inflation of the degrees of freedom in
  GCV) or `display` arguments, and `bs = "ad"` (adaptive smooths, two
  separate smooths of the axes) is not offered; fit
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) directly for
  them.

- `fx = TRUE` with `select = TRUE` is an error. vegan's is an error
  whenever `fx` is given with `select = TRUE`, even `fx = FALSE`, and a
  warning (and `fx = FALSE`) when `fx` is given without `knots`.

- A length-2 `n_knots` with `isotropic = TRUE` is an error, where vegan
  uses the first.

- `hull = FALSE` keeps the whole grid; vegan has no such option.

**Same names in other packages**

`vegan::ordisurf()` is the same method under vegan's name; nothing is
masked. [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) fits the
models.

## References

Wood, S. N. (2003). Thin plate regression splines. *Journal of the Royal
Statistical Society: Series B*, 65(1), 95-114.
[doi:10.1111/1467-9868.00374](https://doi.org/10.1111/1467-9868.00374)

Wood, S. N. (2011). Fast stable restricted maximum likelihood and
marginal likelihood estimation of semiparametric generalized linear
models. *Journal of the Royal Statistical Society: Series B*, 73(1),
3-36.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)

Wood, S. N. (2013). On p-values for smooth components of an extended
generalized additive model. *Biometrika*, 100, 221-228.
[doi:10.1093/biomet/ass048](https://doi.org/10.1093/biomet/ass048)

Marra, G., & Wood, S. N. (2011). Practical variable selection for
generalized additive models. *Computational Statistics & Data Analysis*,
55(7), 2372-2387.
[doi:10.1016/j.csda.2011.02.004](https://doi.org/10.1016/j.csda.2011.02.004)

Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
R* (2nd ed.). Chapman and Hall/CRC.
[doi:10.1201/9781315370279](https://doi.org/10.1201/9781315370279)

Oksanen, J., et al. vegan: Community Ecology Package. `ordisurf()`.
<https://CRAN.R-project.org/package=vegan>

## See also

[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md), which
fits straight arrows;
[ord_surface_plots](https://cmmr.github.io/mieco/reference/ord_surface_plots.md);
[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
[`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md)

## Examples

``` r
    # Petal width over a PCoA of the sepals.
    ord <- pcoa(euclidean(iris[, 1:2]), n_axes = 2)

    if (requireNamespace('mgcv', quietly = TRUE)) {

      fit <- ord_surface(ord, 'Petal.Width', iris)
      fit

      # Contours over the ordination.
      plot(ord, 'Species', iris)
      plot(fit, add = TRUE)

      # Several variables, and a tensor product smooth.
      ord_surface(ord, c('Petal.Length', 'Petal.Width'), iris, isotropic = FALSE)

      # A count, with a Poisson model.
      ord_surface(ord, round(iris$Petal.Length), family = 'poisson')
    }

#> # A data.frame: 1 × 11
#> # Surface of y on Principal Coordinates Analysis of Euclidean Distance
#>   variable     n   edf ref_df     F chisq p_value adj_r_squared dev_explained
#>   <chr>    <int> <dbl>  <dbl> <dbl> <dbl>   <dbl>         <dbl>         <dbl>
#> y y          150  5.05      9    NA   101       0         0.867         0.857
#> # … 2 more columns: score <dbl>, scale <dbl>
#> # Attributes: grid, fitted, coords, axes, gam, family, method, n_knots, bs,
#> #   isotropic, select, fx, formula, n_grid, hull
```
