# Plot a mieco Result

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a mieco
result with one of mieco's `plot_*()` functions: the one that `type`
names, or else the result's default. The plots that can draw a result
are listed in its `.mieco` attribute (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), as the
functions' suffixes, the default first: for
`c("volcano", "ma", "rank")`, `plot(x)` calls
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
and `plot(x, type = "ma")` calls
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
When there are others, a message names the one used and the rest: a
condition of class `mieco_plot_note`, which
`options(mieco.plot_note = FALSE)` turns off (for a server that draws
many figures, say), as does
[`suppressMessages()`](https://rdrr.io/r/base/message.html).

## Usage

``` r
# S3 method for class 'mieco'
plot(x, type = NULL, ...)
```

## Arguments

- x:

  A mieco result.

- type:

  The plot: one of `attr(x, ".mieco")$plots`. `NULL`, the default, draws
  the first. A value that isn't one of the result's plots, given without
  its name (`plot(ord, "Species", iris)`), is passed on to the default
  plot as its first argument.

- ...:

  Arguments for the `plot_*()` function.

## Value

What the `plot_*()` function returns, invisibly.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md) for
the `plot_*()` functions.

## Examples

``` r
    d <- bray(iris[, 1:4])
    attr(d, '.mieco')$plots
#> [1] "heatmap"
    plot(d)


    ord <- pcoa(d)
    attr(ord, '.mieco')$plots
#> [1] "scatter"
    plot(ord, 'Species', iris)

    plot(ord, type = 'scatter', groups = 'Species', data = iris)
```
