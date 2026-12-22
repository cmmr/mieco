# Plots of Source Contributions

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
or [`feast()`](https://cmmr.github.io/mieco/reference/feast.md) result
draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
its only plot: the usual stacked bar chart of a source-tracking result,
one bar per sink, divided into its estimated proportions from each
source, with the unknown source last, in grey.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `horiz`: Draw the bars horizontally. Default: `FALSE`.

- `legend`: Where to put the legend of sources, outside the plot:
  `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for
  none.

- `...`: Passed on to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html), such
  as `main`, `col`, `names.arg`, `las` or `border`.

## See also

[`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md),
[`feast()`](https://cmmr.github.io/mieco/reference/feast.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    counts <- rbind(
      a1 = c(90, 10, 0, 0), a2 = c(80, 20, 0, 0),
      b1 = c(0, 0, 70, 30), b2 = c(0, 5, 60, 35),
      s1 = c(45, 10, 30, 15), s2 = c(80, 15, 5, 0) )
    st <- sourcetracker(
      counts, c('a', 'a', 'b', 'b', NA, NA), depth = NULL, n_burnin = 10 )
    plot(st)

    plot_bar(st, horiz = TRUE)
```
