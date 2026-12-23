# Draw a Phylogenetic or Taxonomic Tree with Values on Its Nodes

Draws a rooted tree, as a phylogram, cladogram, slanted tree,
dendrogram, circular or radial tree, or unrooted, and puts values on its
tips and internal nodes as coloured points: the clade loadings of
[`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
the balances of
[`philr()`](https://cmmr.github.io/mieco/reference/philr.md), any values
you give, or what
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) reports,
with LEfSe's overlays (its cladogram, in any layout).

## Usage

``` r
plot_tree(
  tree,
  values = NULL,
  type = c("circular", "phylogram", "cladogram", "slanted", "dendrogram", "radial",
    "unrooted"),
  groups = NULL,
  data = NULL,
  axes = 1L,
  labels = NULL,
  node_labels = 5L,
  clade_labels = NULL,
  legend = TRUE,
  col = NULL,
  ...
)
```

## Arguments

- tree:

  What to draw: a tree, or a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result.
  One of:

  - a `phylo` tree
    ([`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
    ape, or the `tree` attribute of a result), or a moxi object
    ([`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)),
    for the tree of its features;

  - an
    [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
    ordination: its tree, with the loadings on axis `axes` as values;

  - a [`philr()`](https://cmmr.github.io/mieco/reference/philr.md)
    result: its tree, with the mean of each balance as values, or, with
    `groups`, the difference between two groups' means;

  - a [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md)
    result run with `taxonomy`: its clade tree, with LEfSe's overlays
    (see **LEfSe overlays**), drawn as `plot(x, type = "tree")` draws
    it, with the layout given as `layout` (default `"circular"`, LEfSe's
    cladogram) and the other arguments below except `values`, `type`,
    `groups`, `data` and `axes`;

  - a taxonomy table, one row per feature and one column per rank
    (highest first), or a character vector of `";"`-separated lineages:
    the tree of its clades (see **Taxonomy tables**).

- values:

  Values to show on the nodes: numeric (a diverging colour scale,
  symmetric about 0, and points sized by the absolute value), or
  categorical (a factor or character vector: one colour per level; or
  logical: `TRUE` highlighted). Named by tip labels and/or internal node
  labels (`tree$node.label`), or unnamed with one value per node in
  node-number order (tips `1:Ntip`, then internal nodes). `NA` shows
  nothing. Or a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result,
  whose features are matched to the tip and node labels, to draw LEfSe's
  overlays on any tree (see **LEfSe overlays**). Default `NULL`: the
  values of `tree`'s result, or none.

- type:

  The layout (for a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result
  given as `tree`, give it as `layout` instead; `type` is then an
  error):

  - `'phylogram'`: rectangular, root at the left, each node at its
    distance from the root (summed branch lengths);

  - `'cladogram'`: rectangular, branch lengths ignored, all tips aligned
    at the right and each internal node placed by its height (the most
    edges from it down to a tip);

  - `'slanted'`: a phylogram with each branch a straight line from
    parent to child;

  - `'dendrogram'`: a phylogram turned so that the root is at the top
    and the tips at the bottom, as
    [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) trees are
    drawn;

  - `'circular'` (the default): the phylogram wrapped around a circle,
    root at the centre, the first tip at 12 o'clock and the others
    clockwise (a fan; for a
    [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result,
    LEfSe's cladogram);

  - `'radial'`: the cladogram wrapped around a circle, all tips on the
    outer ring;

  - `'unrooted'`: each clade spread over a share of the full circle in
    proportion to its tips, branches drawn to scale from the root at the
    centre (the equal-angle layout).

  A tree without branch lengths is drawn with aligned tips
  (`'cladogram'` for the rectangular types, `'radial'` for
  `'circular'`), and with branches of length 1 for `'unrooted'`.

- groups, data:

  For a [`philr()`](https://cmmr.github.io/mieco/reference/philr.md)
  result only: two groups of samples, as the name of a column of `data`
  or one value per sample. The values are then the second group's mean
  balance minus the first's (the first in factor-level, else sorted,
  order).

- axes:

  For an
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
  result: which axis's loadings to show. A single number. Default `1`.

- labels:

  How many tip labels to write: `NULL` (the default) writes all of them
  when there are at most 60 tips and none above (none for a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result's
  clade tree); a number writes that many, those with the largest
  absolute values (highlighted ones first for categorical values; the
  first tips without values); `TRUE` all; `FALSE` none.

- node_labels:

  With numeric values: how many internal nodes to name (their
  `node.label`), those with the largest absolute values. Default `5`.

- clade_labels:

  With categorical values: the depths (edges from the root; for a
  taxonomy tree, the ranks) whose highlighted clades are shaded and
  named. Default: for a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result's
  clade tree, `2:5` (phylum to family when the first rank is the
  kingdom, as LEfSe), or `2:4` or `2:3` when the codes of that many
  clades would not fit in the key at the device's size; else none.

- legend:

  Whether to draw the colour key or legends. Default `TRUE`.

- col:

  Colours: for numeric values, a gradient's name
  ([`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md),
  such as `"roma"`; `"-roma"` reverses it) or colours (a ramp of two or
  more; default the diverging `"bluered"`,
  `hcl.colors(65, 'Blue-Red 3')`); for categorical values, one colour
  per level, named by level or in level order (default the Okabe-Ito
  palette, as mieco's other plots).

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main` or `sub`; for a
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result
  given as `tree`, also its `layout`.

## Value

Invisibly, a data frame with one row per node in node-number order (tips
`1:Ntip`, then internal nodes), so that you can add to the plot: `node`,
`label` (the tip or node label), `parent` (`NA` at the root), `is_tip`,
`x` and `y` (where the node is drawn, in the plot's coordinates),
`value` (the value shown), `shaded` (whether its clade is shaded), and,
for the `'circular'`, `'radial'` and `'unrooted'` types, `theta` (the
angle, in radians clockwise from 12 o'clock: of the node, or of the
direction of its branch for `'unrooted'`) and `r` (the distance from the
root, 1 at the farthest node).

## Details

`plot_tree()` is also the tree plot of a
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result run
with `taxonomy`: `plot_tree(res)` and `plot(res, type = "tree")` draw
the same (see
[lefse_plots](https://cmmr.github.io/mieco/reference/lefse_plots.md)).
Given a lefse() result, it takes the layout as `layout`, as
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) does, not as
`type`; for every other tree the layout is `type`. Other mieco results
that have no tree plot (see
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md))
are an error, except those listed under `tree`.

**The layouts.** Tips are spaced evenly in the order a depth-first walk
from the root meets them, taking each node's children in the order of
the rows of `tree$edge` (ape's "cladewise" order, as
[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md)
writes it): the first tip at the top (`'phylogram'`, `'cladogram'`,
`'slanted'`), at the left (`'dendrogram'`), or at 12 o'clock (the
others, clockwise). Each internal node sits midway between its first and
last child. Along the other axis a node sits at its distance from the
root (the sum of the branch lengths, plus `tree$root.edge`), or, for
`'cladogram'` and `'radial'`, at the root's height minus its own. The
circular types divide that distance by the largest, and map the tips'
order onto the circle, so an internal node is again midway between its
first and last child; their branches are radial segments joined by arcs.
In the `'unrooted'` layout each clade owns the share of the circle that
its tips would have on a circular tree, and its branch points to the
middle of that share. The phylogram and cladogram are the same as ape's
`plot.phylo()` draws (with `use.edge.length = FALSE, node.depth = 2` for
the cladogram), though this is not ape's code.

**Values.** Numeric values are drawn as points filled on a diverging
scale symmetric about 0, sized by the square root of their absolute
value, with a colour key. Categorical values are drawn as points in one
colour per level, with a legend; an edge whose two ends share a level is
drawn again in its colour.

**PhILR balances.** Each internal node of a
[`philr()`](https://cmmr.github.io/mieco/reference/philr.md) tree is one
balance: the log-ratio of the parts in its first child clade to those in
its second. With two `groups`, a positive value means that the first
child clade is relatively more abundant, against the second, in the
second group than in the first.

**Taxonomy tables.** mieco doesn't parse taxonomy: give the table you
have (phyloseq's `tax_table()`, rbiom's taxonomy, or any matrix or data
frame with one column per rank), or lineage strings, which are split on
`";"` (each name trimmed of spaces, prefixes such as `"g__"` kept). A
clade is a lineage prefix, the names from the first rank to one rank, so
the same name under two parents is two clades; a lineage stops at its
first missing name (`NA` or `""`). Clades are labelled with their names
joined by `"|"` (`"Bacteria|Firmicutes|Clostridia"`), their children
sorted by name, every branch of length 1, so each rank is one ring of a
circular tree.

**LEfSe overlays.** A
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result, as
`tree` (run with `taxonomy`: its clade tree) or as `values` (on any tree
whose tip or node labels are its features, such as the phylogenetic tree
of its OTUs), is drawn as LEfSe's `lefse_plot_cladogram.py` draws it
(Segata et al. 2011): each of its features a point sized by its largest
class mean (`log_max_mean`, linearly, as LEfSe), filled with the colour
of the class it is enriched in when it is reported (`reject`) and white
otherwise; an edge whose ends are reported for the same class drawn in
its colour; reported clades at the depths in `clade_labels` shaded past
the tree, the shallower ones farther, each labelled in its own band: the
shallowest labelled depth with its name (or a code, when the name is
longer than its band), the deeper ones with a code (`a` to `z`, then
`a0` to `z9`, then `0`, `1`, ...) listed in the key on the right; and a
legend of the classes. The shading is a wedge in the circular types, a
band across the rectangular ones (below a dendrogram), and, unrooted, a
wedge from the clade's parent over the clade's share of the circle.
LEfSe's own figure is `type = 'circular'` on a clade tree (each rank one
ring, as all branches have length 1). Differences from LEfSe's script:
branches are radial segments and arcs at every rank (LEfSe joins the
outermost ranks by straight lines), tips are spaced evenly with no extra
gaps between clades (LEfSe's `clade_sep`), clades not reported are white
rather than yellow, a clade whose lineage stops early ends there (LEfSe
extends it to the outer ring; `type = 'radial'` aligns its tip with the
others), and the colours are mieco's palette, the same as
[`plot()`](https://rdrr.io/r/graphics/plot.default.html)'s bar chart.

**The key.** The legend and the key of codes are in the right margin,
outside the plot region; the tree has the plot region's full height
(and, for the rectangular layouts, at least 60% of the figure's width).
The key holds as many rows as the plot region's height holds under the
legend, in as many columns, each as wide as its widest entry, as the
figure's width spares beside the tree. When the coded clades don't all
fit, the key holds those with the largest LDA scores (with other values,
the first in the tree's order), its last row says how many more there
are, and the others are shaded with no code: all are in the
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result. A
larger device holds more.

## References

Segata, N., Izard, J., Waldron, L., Gevers, D., Miropolsky, L., Garrett,
W. S., & Huttenhower, C. (2011). Metagenomic biomarker discovery and
explanation. *Genome Biology*, 12, R60.
[doi:10.1186/gb-2011-12-6-r60](https://doi.org/10.1186/gb-2011-12-6-r60)

Silverman, J. D., Washburne, A. D., Mukherjee, S., & David, L. A.
(2017). A phylogenetic transform enhances analysis of compositional
microbiota data. *eLife*, 6, e21887.
[doi:10.7554/eLife.21887](https://doi.org/10.7554/eLife.21887)

Martino, C., McDonald, D., Cantrell, K., Dilmore, A. H., Vázquez-Baeza,
Y., Shenhav, L., Shaffer, J. P., Rahman, G., Armstrong, G., Allaband,
C., Song, S. J., & Knight, R. (2022). Compositionally aware phylogenetic
beta-diversity measures better resolve microbiomes associated with
phenotype. *mSystems*, 7(3), e00050-22.
[doi:10.1128/msystems.00050-22](https://doi.org/10.1128/msystems.00050-22)

Felsenstein, J. (2004). *Inferring Phylogenies*. Sinauer.

## See also

[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
[`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
[`philr()`](https://cmmr.github.io/mieco/reference/philr.md),
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md),
[lefse_plots](https://cmmr.github.io/mieco/reference/lefse_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md).

## Examples

``` r
    # A tree in each layout: circular by default.
    plot_tree(ex_tree)

    plot_tree(ex_tree, type = 'phylogram')

    plot_tree(ex_tree, type = 'cladogram')

    plot_tree(ex_tree, type = 'unrooted')


    # Clade loadings of phylogenetic robust Aitchison PCA.
    ord <- rpca_phylo(ex_counts, ex_tree, cpus = 1)
    plot_tree(ord)


    # Values of your own, by tip label; the layout is returned.
    lay <- plot_tree(ex_tree, values = c(Bacteroides = 2, Haemophilus = -1))

    lay
#>    node             label parent is_tip             x             y value
#> 1     1       Haemophilus      8   TRUE  0.000000e+00  6.571429e-01    -1
#> 2     2       Bacteroides      8   TRUE  8.660254e-01  5.000000e-01     2
#> 3     3     Streptococcus     10   TRUE  5.072435e-01 -2.928571e-01    NA
#> 4     4    Staphylococcus     10   TRUE  5.948284e-17 -4.857143e-01    NA
#> 5     5   Corynebacterium     11   TRUE -5.814742e-01 -3.357143e-01    NA
#> 6     6 Propionibacterium     11   TRUE -4.453845e-01  2.571429e-01    NA
#> 7     7                       NA  FALSE  0.000000e+00  0.000000e+00    NA
#> 8     8                        7  FALSE  1.428571e-02  2.474358e-02    NA
#> 9     9                        7  FALSE -7.857143e-02 -1.360897e-01    NA
#> 10   10                        9  FALSE  1.642857e-01 -2.845512e-01    NA
#> 11   11                        9  FALSE -3.285714e-01 -6.035759e-17    NA
#>    shaded     theta          r
#> 1   FALSE 0.0000000 0.65714286
#> 2   FALSE 1.0471976 1.00000000
#> 3   FALSE 2.0943951 0.58571429
#> 4   FALSE 3.1415927 0.48571429
#> 5   FALSE 4.1887902 0.67142857
#> 6   FALSE 5.2359878 0.51428571
#> 7   FALSE 2.0943951 0.00000000
#> 8   FALSE 0.5235988 0.02857143
#> 9   FALSE 3.6651914 0.15714286
#> 10  FALSE 2.6179939 0.32857143
#> 11  FALSE 4.7123890 0.32857143

    # A taxonomy table.
    tax <- data.frame(
      Phylum = c('Firmicutes', 'Firmicutes', 'Firmicutes', 'Bacteroidetes'),
      Class  = c('Clostridia', 'Clostridia', 'Bacilli', 'Bacteroidia'),
      Genus  = c('Blautia', 'Roseburia', 'Lactobacillus', 'Bacteroides') )
    plot_tree(tax, type = 'radial')


    # LEfSe's overlays on a phylogenetic tree of the features.
    set.seed(1)
    x <- matrix(rpois(30 * 6, 50), 30, 6, dimnames = list(NULL, ex_tree$tip.label))
    x[16:30, 1:2] <- x[16:30, 1:2] * 4
    res <- lefse(x, rep(c('a', 'b'), each = 15), n_bootstraps = 5, cpus = 1)
    plot_tree(ex_tree, values = res, type = 'slanted')


    # A lefse() result run with a taxonomy: LEfSe's cladogram, and the
    # same clade tree as a phylogram (`layout`, not `type`).
    tax <- data.frame(
      Phylum = rep(c('Firmicutes', 'Bacteroidetes'), each = 3),
      Genus  = ex_tree$tip.label )
    res <- lefse(x, rep(c('a', 'b'), each = 15), taxonomy = tax, n_bootstraps = 5, cpus = 1)
    plot_tree(res)

    plot_tree(res, layout = 'phylogram')

```
