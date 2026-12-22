# Plot of HAllA Blocks (the Hallagram)

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`halla()`](https://cmmr.github.io/mieco/reference/halla.md) result
draws
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
HAllA's hallagram. The rows are the features of `x` in the top blocks
and the columns those of `y`, each in the order of their tree; the cells
are coloured by the correlation, the significant pairs dotted, and each
block outlined and numbered by its rank.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `n_blocks`: how many of the top blocks to show (outlined in black and
  numbered). Blocks ranked lower whose features are all shown are
  outlined in grey (dotted when only some of their features are shown).
  Default: `50`, as HAllA's `block_num`.

- `mask`: `TRUE` leaves the cells outside the shown blocks blank.
  Default: `FALSE`.

- `dots`: whether to mark the significant pairs (adjusted p-value at
  most `alpha`) with a white dot. Default: `TRUE`.

- `col`: the scale from -1 to 1: a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours. Default: the
  diverging `"bluered"`, `hcl.colors(65, "Blue-Red 3")`, as HAllA's
  `RdBu_r`.

- `key`: whether to draw the colour key. Default: `TRUE`.

- `...`: passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html), such as
  `main`, `xlab` and `ylab`.

A result without blocks draws an empty frame that says so.

## See also

[`halla()`](https://cmmr.github.io/mieco/reference/halla.md),
[cross_assoc_plots](https://cmmr.github.io/mieco/reference/cross_assoc_plots.md)
for the heatmap of every pair (`plot(attr(res, 'associations'))`),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    n  <- 40
    f  <- rnorm(n)
    taxa <- cbind(sapply(1:4, function (i) rpois(n, exp(2 + f))),
                  sapply(1:4, function (i) rpois(n, 7)))
    colnames(taxa) <- paste0('Taxon', 1:8)
    mets <- cbind(sapply(1:3, function (i) f + rnorm(n, sd = 0.5)),
                  sapply(1:2, function (i) rnorm(n)))
    colnames(mets) <- paste0('Metabolite', 1:5)
    plot(halla(taxa, mets))

```
