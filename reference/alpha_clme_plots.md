# Plots of Order-Restricted Trend Tests (CLME)

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
result draws one metric with
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the values of each level of the ordered term as a box, as for the other
tests of alpha diversity
([alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md)),
with the constrained means drawn over the boxes as points joined by a
line (with covariates, at the covariates' averages over the samples; the
result's `means` are at covariates of zero, as CLME's). A stretch of the
line between neighbouring levels is solid where the tested pattern's
constraint between them has an (adjusted) p-value of 0.05 or less, and
dashed otherwise (and where no constraint joins them, as between a
tree's branches). Nothing is refitted.

## Value

`x`, invisibly.

## Details

The subtitle gives the tested pattern, its global statistic and p-value;
the caption says what the line shows.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `metric`: which metric to plot, for a result of several: a column name
  of the tested `x`, or its number. Default: the first.

- `...`: passed on to
  [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html), such
  as `main`, `sub`, `xlab`, `ylab` or `ylim`; they replace the defaults
  made from `x`. `caption` replaces the note under the plot.

## See also

[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    dose <- factor(rep(c('none', 'low', 'mid', 'high'), each = 10),
                   levels = c('none', 'low', 'mid', 'high'))
    shannon <- 2 + c(0, 0.1, 0.4, 0.5)[dose] + rnorm(40, 0, 0.3)
    res <- alpha_clme(shannon, groups = dose, patterns = 'increasing', n_bootstraps = 200)
    plot(res)

```
