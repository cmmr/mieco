# Phylogenetic Entropy

Allen et al.'s (2009) phylogenetic generalisation of Shannon's entropy:
each branch of the tree contributes its length times the Shannon term of
the proportion of the sample's abundance below it.

## Usage

``` r
shannon_phylo(counts, tree = NULL, margin = 1L, cpus = n_cpus())
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), though
  proportions are also accepted.

- tree:

  A `phylo`-class object representing the phylogenetic tree for the OTUs
  in `counts`. The OTU identifiers given by `colnames(counts)` must be
  present in `tree`. A moxi object
  ([`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md))
  stands for the tree of its features. Can be omitted if a tree is
  embedded with the `counts` object or as `attr(counts, 'tree')`. For
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
  [`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
  `shannon_phylo()` and the UniFrac variants other than
  [`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md),
  the result depends on where the tree is rooted; an unrooted tree (for
  example from FastTree) should be rooted first, e.g. with
  [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md),
  and gets a warning when its root isn't at the midpoint. Tips that
  aren't features of `counts` count as absent and don't move the root.
  phyloseq prunes the tree to the features (as picante's users do with
  `prune.sample()`), which moves the root to their most recent common
  ancestor: for its results, prune the tree first with
  [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Details

With \\L_b\\ the length of branch \\b\\ and \\a_b\\ the proportion of
the sample's abundance in the tips below it, \$\$H_p = -\sum\_{b} L_b \\
a_b \ln a_b\$\$ (natural logarithms), over the branches with \\a_b \>
0\\. Branches between the sample's features and the root (\\a_b = 1\\)
contribute 0.

- One feature: 0.

- A star tree whose branches all have length \\L\\: \\L\\ times
  [`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md).

- It gives the phylogenetic Hill number of order 1: \\{}^1PD = \bar{T}
  \exp(H_p / \bar{T})\\, with \\\bar{T}\\ the abundance-weighted mean
  distance from the features to the root (see
  [`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md)).

\\a_b\\ is measured from the root, so the values depend on where the
tree is rooted (as for
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md)); root an
unrooted tree first, e.g. with
[`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md).

entropart's `AllenH(Ps, q = 1, PhyloTree, Normalize = FALSE)` gives the
same values (its default, `Normalize = TRUE`, divides by \\\bar{T}\\ on
an ultrametric tree). No other package's function has this name.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Allen, B., Kon, M., & Bar-Yam, Y. (2009). A new phylogenetic diversity
measure generalizing the Shannon index and its application to
phyllostomid bats. *American Naturalist*, 174(2), 236-243.
[doi:10.1086/600101](https://doi.org/10.1086/600101)

## See also

[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
[`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md),
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md),
[`vignette('adiv')`](https://cmmr.github.io/mieco/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md),
[`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
[`generalized_unifrac()`](https://cmmr.github.io/mieco/reference/generalized_unifrac.md),
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md),
[`normalized_unifrac()`](https://cmmr.github.io/mieco/reference/normalized_unifrac.md),
[`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md),
[`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md),
[`variance_adjusted_unifrac()`](https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.md),
[`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md)

## Examples

``` r
    shannon_phylo(ex_counts, tree = ex_tree)
#>    Saliva      Gums      Nose     Stool 
#> 32.609497 16.463569 26.418296  2.097884 
```
