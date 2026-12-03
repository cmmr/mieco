# Plots of LEfSe Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result
calls
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) by
default; a result run with `taxonomy` also has
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md),
LEfSe's cladogram.

## Value

`x`, invisibly; for
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md),
the layout data frame that
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)
returns, invisibly.

## Details

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  LEfSe's bar chart of LDA scores, one horizontal bar per reported
  feature (`reject`), its length the feature's LDA score, coloured by
  the class it is enriched in.

- [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md):
  the clade tree with LEfSe's overlays (see **LEfSe overlays** in
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md));
  the default `"circular"` layout is LEfSe's cladogram.
  `plot(x, type = "tree")` and `plot_tree(x)` draw the same.

To draw a result on a phylogenetic tree of its features, use
`plot_tree(tree, values = x)`.

As LEfSe draws it: with two classes, the first class's bars point left
(negative) and the second's right, each sorted by score; with more, the
bars are grouped by class, in the classes' order, and sorted by score
within each. The dashed lines are at `lda_threshold`. The features that
passed both tests but scored at or below the threshold are not shown.

With `taxonomy`, the bars are labelled with the clades' own names (with
their full labels if two shown share a name).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `layout`: For
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md):
  the layout of the tree, `"circular"` (the default, LEfSe's cladogram),
  `"phylogram"`, `"cladogram"`, `"slanted"`, `"dendrogram"`, `"radial"`
  or `"unrooted"` (see
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)).
  For a lefse() result the layout is `layout`, not `type`:
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)'s `type`
  names the plot (`"bar"` or `"tree"`), and
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)'s
  own `type`, the layout of a plain tree, is an error with a lefse()
  result.

- `n_features`: For
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many reported features to show, those with the largest scores.
  Default `Inf`: all of them.

- `...`: For
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `sub` or `xlim`; for
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md),
  its arguments `labels`, `node_labels`, `clade_labels`, `legend` and
  `col`, and graphical parameters such as `main` or `sub`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md),
[`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(40 * 12, 50), 40, 12, dimnames = list(NULL, paste0('F', 1:12)))
    x[21:40, 1:4] <- x[21:40, 1:4] * 4
    x[1:20, 5:6]  <- x[1:20, 5:6] * 3
    grp <- rep(c('a', 'b'), each = 20)
    plot(lefse(x, grp, cpus = 1))


    tax <- data.frame(
      Phylum = rep(c('Firmicutes', 'Bacteroidetes'), each = 6),
      Genus  = paste0('G', 1:12) )
    res <- lefse(x, grp, taxonomy = tax, cpus = 1)
    plot_tree(res)

    plot(res, type = 'tree', layout = 'phylogram')
```
