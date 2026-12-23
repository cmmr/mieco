# Balance-Weighted Phylogenetic Diversity (BWPD)

McCoy & Matsen's (2013) abundance-weighted, unrooted phylogenetic
diversity: each branch counts by how evenly the sample's abundance is
split across it. It doesn't depend on where (or whether) the tree is
rooted, and depends less on sequencing depth than Faith's PD, because
rare features add little.

## Usage

``` r
bwpd(counts, tree = NULL, theta = 0.5, margin = 1L, cpus = n_cpus())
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
  [`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md)
  and the UniFrac variants other than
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

- theta:

  How strongly the balance weights count: a single number between 0
  and 1. `0` ignores abundances (the unrooted PD), `1` weights each
  branch by its full balance. Default: `0.5`, among the values McCoy &
  Matsen (2013) found to separate community states best.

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

With \\L_b\\ the length of branch \\b\\, and \\a_b\\ the proportion of
the sample's abundance on one side of it, \$\$\text{BWPD}\_\theta =
\sum\_{b : 0 \< a_b \< 1} L_b \big(2 \min(a_b, 1 -
a_b)\big)^{\theta}.\$\$ A branch with the whole sample on one side
(between the sample's features and the root, or leading only to absent
features) contributes nothing, so the root never matters, and a branch
that splits the sample in half counts fully.

- \\\theta = 0\\: the **unrooted PD** (Pardi & Goldman 2007), the total
  length of the smallest subtree that connects the sample's features,
  ignoring abundances.

- \\\theta = 1\\: the fully balance-weighted PD (guppy `fpd`'s `bwpd`
  column).

- One feature: 0.

scikit-bio's
`phydiv(counts, taxa, tree, rooted = False, weight = theta)` computes
the same; it names the variants \\\text{uPD}\\ (\\\theta = 0\\),
\\\text{uPD}\_w\\ (\\\theta = 1\\) and \\\text{uPD}\_{w\theta}\\.

**Differences from scikit-bio**

- `theta` is scikit-bio's `weight`.

- Always unrooted. scikit-bio's `phydiv()` computes the rooted variant
  when the tree's root has two children and `rooted` is not given.

- A sample with no observations is `NA` (scikit-bio gives 0).

No other package's function has this name.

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

McCoy, C. O., & Matsen, F. A. (2013). Abundance-weighted phylogenetic
diversity measures distinguish microbial community states and are robust
to sampling depth. *PeerJ*, 1, e157.
[doi:10.7717/peerj.157](https://doi.org/10.7717/peerj.157)

Pardi, F., & Goldman, N. (2007). Resource-aware taxon selection for
maximizing phylogenetic diversity. *Systematic Biology*, 56(3), 431-444.
[doi:10.1080/10635150701411279](https://doi.org/10.1080/10635150701411279)

## See also

[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`vignette('adiv')`](https://cmmr.github.io/mieco/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
[`generalized_unifrac()`](https://cmmr.github.io/mieco/reference/generalized_unifrac.md),
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md),
[`normalized_unifrac()`](https://cmmr.github.io/mieco/reference/normalized_unifrac.md),
[`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md),
[`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md),
[`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md),
[`variance_adjusted_unifrac()`](https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.md),
[`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md)

## Examples

``` r
    bwpd(ex_counts, tree = ex_tree)
#>   Saliva     Gums     Nose    Stool 
#> 93.96789 47.27874 69.66633 16.22334 
    
    # The unrooted PD, and fully weighted
    bwpd(ex_counts, tree = ex_tree, theta = 0)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
    bwpd(ex_counts, tree = ex_tree, theta = 1)
#>    Saliva      Gums      Nose     Stool 
#> 83.478261 18.277652 48.908012  1.443902 
```
