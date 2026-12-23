# Plots of a Neutral Community Model Fit

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
result draws
[`plot_neutral()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default: the occurrence frequency of each feature against its mean
relative abundance (log scale), with the neutral model's fitted curve
and its Wilson band, as Burns et al. (2016) and neufit draw it. Points
are coloured by partition: above the band, within it, or below it.
[`plot_binomial()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws the same with the binomial (random sampling) model's curve too,
\\1 - (1 - p)^N\\, dashed.

## Value

`x`, invisibly.

## Details

The curve and the band are drawn from the result's attributes
(`n_individuals`, `m`, `n_samples` and `conf_level`) over a grid of
abundances from a tenth of the smallest to 1, as neufit does.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `group`: with `groups`, which groups to draw (names or positions), one
  panel each. Default: `NULL`, all of them. With `split`, one group,
  which each level's panel shows.

- `legend`: where the legend goes, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `pch`, `cex` or `xlim`.

## See also

[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    p <- rgamma(60, 0.3); p <- p / sum(p)
    counts <- t(replicate(30, {
      x <- rgamma(60, 1000 * 0.05 * p)
      as.vector(rmultinom(1, 1000, x / sum(x)))
    }))

    res <- neutral_model(counts)
    plot(res)
#> Plotting with plot_neutral(). Also available for this object: plot_binomial().

    plot(res, type = 'binomial', legend = 'right')

    plot_binomial(res)
```
