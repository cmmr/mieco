# Beta Mean Pairwise and Mean Nearest Taxon Distance

Phylogenetic dissimilarity between samples: how far apart, along a
phylogeny (or any dissimilarity among the taxa), the taxa of one sample
are from those of the other. **Beta MPD** (\\\beta\\MPD) is the mean
distance between a taxon of one sample and a taxon of the other; **beta
MNTD** (\\\beta\\MNTD) the mean distance from each taxon to its nearest
relative in the other sample (Webb et al. 2008; Fine & Kembel 2011;
Stegen et al. 2012). These are the between-sample forms of
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md) and
[`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md), picante's
`comdist()` and `comdistnt()`; the weighted forms weight each taxon by
its relative abundance. Beta MNTD is the statistic behind
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md).

## Usage

``` r
beta_mpd(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  margin = 1L,
  pairs = NULL,
  clust = NULL,
  cpus = n_cpus()
)

weighted_beta_mpd(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  margin = 1L,
  pairs = NULL,
  clust = NULL,
  cpus = n_cpus()
)

beta_mntd(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  margin = 1L,
  pairs = NULL,
  clust = NULL,
  cpus = n_cpus()
)

weighted_beta_mntd(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  margin = 1L,
  pairs = NULL,
  clust = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\ taxa,
  see `margin`), or any of the other objects listed in "Input Types".
  Values need not be integers: the unweighted forms use only presence,
  and the weighted forms only relative abundances. The taxa must have
  names, to match them to the tips of `tree` or the labels of `taxa_dm`.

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

- taxa_dm:

  Instead of `tree`: the dissimilarities among the taxa, as a `dist`
  object or symmetric matrix (picante's `dis`, which may be
  functional-trait distances, for instance). Labels are matched to the
  taxa of `counts`; without labels, rows are taken in the order of
  `counts`' taxa. An embedded tree is ignored when `taxa_dm` is given.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pairs:

  Which combinations of samples should distances be calculated for? The
  default value (`NULL`) calculates all-vs-all. Provide a numeric or
  logical vector specifying positions in the distance matrix to
  calculate. See examples.

- clust:

  Whether and how to cluster the samples (rows and columns) before
  returning the distance matrix: `NULL` (the default) or `FALSE` to keep
  them in their input order, or one of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)'s linkage
  methods, `"average"` (UPGMA), `"complete"`, `"single"`, `"ward.D"`,
  `"ward.D2"`, `"mcquitty"` (WPGMA), `"median"` or `"centroid"`, or
  `"pcoa"` to order them along the first axis of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) (those at
  one place on it, and all of them when every distance is the same, stay
  in their input order). Samples or clusters that are equally far apart
  are merged in the input's order (see
  [mieco_clustering](https://cmmr.github.io/mieco/reference/mieco_clustering.md)).
  Clustering **reorders the samples** of the result, with their labels
  (samples without names are labelled with their positions in the
  input): its `order` attribute gives each one's position in the input,
  so that `meta[attr(d, "order"), ]` lines metadata up with them.
  mieco's ordinations and tests put the samples back in their input
  order before analysing them, so give them metadata in its usual order.
  Other packages see the reordered matrix: give them metadata reordered
  by `order`, or matched by name. The matrix's `.mieco` list keeps
  `clust` (`FALSE` as `"none"`; see
  [mieco](https://cmmr.github.io/mieco/reference/mieco.md)), which
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  follows: with `NULL` it clusters the samples for the heatmap
  (`"average"`), and with `"none"` it keeps their order. `clust` needs
  every distance, so it cannot be used with `pairs`.
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md)'s
  similarities are clustered as \\1 - \rho_p\\.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A distance matrix: a `dist` object of class `c("mieco", "dist")` (a
mieco result of kind `dist`), as
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
returns. A pair with an empty sample is `NA`.

## Details

For samples \\k\\ and \\l\\ with \\S_k\\ and \\S_l\\ taxa, relative
abundances \\p\_{ik}\\ (each sample's abundances divided by its total),
and distances \\d\_{ij}\\:

- **Beta MPD:** \\\sum\_{i \in k} \sum\_{j \in l} d\_{ij} / (S_k S_l)\\,
  the mean over every pair of a taxon of \\k\\ and one of \\l\\.

- **Weighted beta MPD:** \\\sum\_{i \in k} \sum\_{j \in l} p\_{ik}
  p\_{jl} d\_{ij}\\: the mean distance between an individual drawn from
  each sample.

- **Beta MNTD:** \\\left\[\sum\_{i \in k} \min\_{j \in l} d\_{ij} +
  \sum\_{j \in l} \min\_{i \in k} d\_{ij}\right\] / (S_k + S_l)\\: the
  mean, over the taxa of both samples, of the distance to the nearest
  taxon of the other sample.

- **Weighted beta MNTD:** \\\frac{1}{2}\left\[\sum\_{i \in k} p\_{ik}
  \min\_{j \in l} d\_{ij} + \sum\_{j \in l} p\_{jl} \min\_{i \in k}
  d\_{ij}\right\]\\ (Stegen et al. 2012, eq. 1).

A taxon found in both samples is its own nearest relative, at distance 0
(picante's `exclude.conspecifics = FALSE`). Note the different averages:
the unweighted beta MNTD averages over all \\S_k + S_l\\ taxa (as
picante and phylocom do), the weighted one averages the two samples'
means.

The four are also beta diversity metrics:
`beta_div(counts, 'beta_mntd', tree = tree)`, and likewise
`'weighted_beta_mntd'`, `'beta_mpd'` and `'weighted_beta_mpd'`. They are
not true metrics: a sample's distance to itself is 0 for beta MNTD, but
beta MPD gives a sample with itself its own
[`weighted_mpd()`](https://cmmr.github.io/mieco/reference/mpd.md)-like
mean distance, which is not 0.

**Speed and memory**

With a tree, no taxa \\\times\\ taxa matrix is formed. For beta MNTD,
the distance from every tip to the nearest taxon of a sample takes two
passes over the tree; then each pair needs one lookup per taxon. For
beta MPD, each pair's taxa are sorted into the tree's preorder and the
part of the tree that spans them (at most \\2(S_k + S_l) - 1\\ nodes)
gives the sum over all pairs of taxa in one pass. With `taxa_dm`, each
pair reads its \\S_k S_l\\ distances. Results are identical for any
number of `cpus`.

**Differences from picante**

Values agree with picante 1.8.4's `comdist()` and `comdistnt()` (with
`dis = cophenetic(tree)` and `abundance.weighted` set to match) to about
\\10^{-12}\\, and with iCAMP's `bmpd()` and `bmntd()`. picante's default
is unweighted; Stegen et al. use the weighted beta MNTD. picante sets
the diagonal of its result to 0; a `dist` has no diagonal.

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

Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software
for the analysis of phylogenetic community structure and trait
evolution. *Bioinformatics*, 24(18), 2098-2100.
[doi:10.1093/bioinformatics/btn358](https://doi.org/10.1093/bioinformatics/btn358)

Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure
and phylogenetic turnover across space and edaphic gradients in western
Amazonian tree communities. *Ecography*, 34(4), 552-565.
[doi:10.1111/j.1600-0587.2010.06548.x](https://doi.org/10.1111/j.1600-0587.2010.06548.x)

Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
Stochastic and deterministic assembly processes in subsurface microbial
communities. *ISME Journal*, 6(9), 1653-1664.
[doi:10.1038/ismej.2012.22](https://doi.org/10.1038/ismej.2012.22)

## See also

[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md);
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md);
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md).

Other Phylogenetic metrics:
[`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md),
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
    weighted_beta_mntd(ex_counts, ex_tree)
#> # A dist: 4 samples (lower triangle)
#> # Abundance-Weighted Beta Mean Nearest Taxon Distance
#>        Saliva  Gums Nose
#> Gums   0.0164
#> Nose  12.5    9.11
#> Stool  0.107  0.051 4.59
#> # Attributes: method
    beta_mntd(ex_counts, ex_tree)
#> # A dist: 4 samples (lower triangle)
#> # Beta Mean Nearest Taxon Distance (betaMNTD)
#>       Saliva Gums Nose
#> Gums    3.22
#> Nose    6.6  3.36
#> Stool  11.4  7.4  3.36
#> # Attributes: method
    weighted_beta_mpd(ex_counts, ex_tree)
#> # A dist: 4 samples (lower triangle)
#> # Abundance-Weighted Beta Mean Pairwise Distance
#>       Saliva  Gums Nose
#> Gums    46.1
#> Nose    71.1  56.9
#> Stool  111   110    110
#> # Attributes: method

    # The same through beta_div().
    beta_div(ex_counts, 'beta_mpd', tree = ex_tree)
#> # A dist: 4 samples (lower triangle)
#> # Beta Mean Pairwise Distance (betaMPD)
#>       Saliva Gums Nose
#> Gums    68.4
#> Nose    70   66.7
#> Stool   71.8 68.4 68.1
#> # Attributes: method
```
