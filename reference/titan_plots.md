# Plots of TITAN Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`titan()`](https://cmmr.github.io/mieco/reference/titan.md) result
draws
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available.

## Value

`x`, invisibly.

## Details

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each feature's change point (a point), with the 5% to 95% quantiles of
  its bootstrap change points (a line), decreasers (z-) and increasers
  (z+) in two colours, each sorted by change point (TITAN2's
  `plot_taxa()`). The features drawn are the pure and reliable
  indicators when there are bootstrap resamples, else those with
  `p_value` at most `alpha`.

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  sum(z-) and sum(z+) along the gradient (TITAN2's `plot_sumz()`), with
  the community change points as dashed lines and, with bootstrap
  resamples, their 5% to 95% quantiles as bars at the top.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `filter`: For
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  draw the sums of the indicator features only (the filtered sums).
  Default: `FALSE`.

- `n_features`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many features to show at most, those with the largest z. Default:
  `60`.

- `col`: The colours of z- and z+. Default: blue and vermilion.

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab` or `sub`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    set.seed(1)
    env <- sort(runif(40, 0, 100))
    x <- cbind(
      a = rpois(40, ifelse(env < 40, 8, 1)),
      b = rpois(40, ifelse(env < 60, 5, 0)),
      c = rpois(40, ifelse(env > 50, 6, 0)),
      d = rpois(40, env / 10) )
    res <- titan(x, env, n_bootstraps = 50, cpus = 1)
    plot(res)
#> Plotting with plot_forest(). Also available for this object: plot_curve().

    plot_curve(res, xlab = 'Gradient')
```
