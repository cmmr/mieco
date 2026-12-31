# Linkage Clustering, and Clusters That Are Equally Far Apart

mieco clusters samples and features hierarchically by the linkage
methods of [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)
(`"average"`, `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`,
`"mcquitty"`, `"median"` and `"centroid"`): for `clust` of
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) and
of every metric, in heatmaps and bar charts, and for the trees of
[`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
and [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md). The
tree is [`hclust()`](https://rdrr.io/r/stats/hclust.html)'s, to the last
bit, **unless two merges tie**.

## Details

Merges tie when the distances between their clusters are the same, as
they are for samples that share nothing, repeated samples, or data of
few different values. Computed distances that ought to be equal then
differ in their last digit or not, as rounding has it.
[`hclust()`](https://rdrr.io/r/stats/hclust.html) merges the pair whose
number happens to be the smallest, so that its tree of such data can be
another on another computer, or for another order of the same sums.
mieco has a rule:

- Merges are tied when their distances differ by at most \\10^{-12}\\ of
  the largest distance (for `"ward.D2"`, of the squares).

- Each cluster has the place of its first sample, in the order of the
  input. Of tied merges, the one with the earliest first cluster goes
  first; of those, the one whose second cluster is the earliest.

- Merges that follow one another and tie with the first of them get its
  height, so that a cut of the tree at a height keeps all of them or
  none.

So with ties the order of the leaves, and for `"average"` and the
methods that average distances the later heights too, can differ from
[`hclust()`](https://rdrr.io/r/stats/hclust.html)'s. Both are trees of
the data by the same method.
[`halla()`](https://cmmr.github.io/mieco/reference/halla.md) keeps
SciPy's rule for its trees.

## See also

[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    # Three samples that share nothing: all as far from each other.
    x <- diag(3)
    rownames(x) <- c('a', 'b', 'c')
    attr(bray(x, clust = 'average'), 'order')
#> [1] 3 1 2
```
