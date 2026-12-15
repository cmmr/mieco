# Colour Gradients for Continuous Scales

The named colour gradients that the plots' continuous scales take as
`col`: heat maps
([`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)),
numeric values on a tree
([`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md))
and a numeric gradient of points
([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).
Give a name, such as `col = "roma"`, or the name with a `"-"` before it
to reverse it (`"-roma"`); a vector of colours is still taken as a ramp.

## Usage

``` r
list_gradients(kind = NULL)
```

## Arguments

- kind:

  `"sequential"`, `"diverging"`, both (the default, `NULL`).

## Value

A data frame with a row per gradient: `id` (its name, as `col` takes
it), `name`, `kind` (`"sequential"` or `"diverging"`) and `colors`, its
ramp of hex colours, from the smallest value to the largest, separated
by commas. The defaults come first in each kind.

## Details

The sequential and diverging palettes are those of rbiom and of atima
v2, with the same names and colours: Crameri's scientific colour maps
(Crameri, Shephard & Heron 2020, Nature Communications 11:5444, through
the khroma package) and ColorBrewer's single hues. mieco's defaults are
`"bluered"` (diverging, for values around a centre such as correlations,
log fold changes and CLR values) and `"ylorrd"` (sequential, for the
others), from
[`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
"Blue-Red 3" and "YlOrRd".

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    g <- list_gradients('diverging')
    g$id
#>  [1] "bluered" "bam"     "berlin"  "broc"    "cork"    "lisbon"  "roma"   
#>  [8] "tofino"  "vanimo"  "vik"    

    # A preview of each.
    op <- par(mar = c(0.5, 5, 0.5, 0.5))
    image(t(seq_len(9)), col = strsplit(g$colors[[1]], ',')[[1]], axes = FALSE)

    par(op)

    plot_heatmap(bray(ex_counts), col = 'davos')

```
