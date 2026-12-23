# Hierarchical All-against-All Association Testing (HAllA)

Finds **blocks of associated features** between two tables measured on
the same samples (taxa and metabolites, taxa and host genes, taxa and
clinical variables): groups of correlated features of one table that are
associated, as a group, with a group of correlated features of the
other. HAllA (Ghazi et al. 2022) tests every pair, as
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
does, then reports blocks instead of a long list of redundant pairs.

## Usage

``` r
halla(
  x,
  y,
  data = NULL,
  method = "spearman",
  margin = 1L,
  norm = "percent",
  y_norm = "none",
  pseudocount = "auto",
  alpha = 0.05,
  p_adjust = "BH",
  fnr = 0.2,
  rank_by = "best",
  gini_tolerance = 0.02,
  linkage = "average",
  max_freq = 1,
  cpus = n_cpus()
)
```

## Arguments

- x:

  A count table (samples \\\times\\ features), or any of the objects
  listed under **Input Types**, or any numeric table (metabolites, host
  gene expression) with `norm = 'none'`.

- y:

  The second table, with **samples in rows**: a numeric matrix, a data
  frame of numeric or logical columns, a numeric vector (one variable),
  or a count table of any type listed under **Input Types**, such as
  another rbiom or phyloseq object of the same samples. Or, with `data`,
  the names of columns of `data`. Logical columns become 0/1; factor and
  character columns are an error. May contain `NA`s (see **Missing
  values**). Samples are matched to `x`'s by name when both have names,
  otherwise taken in the same order.

- data:

  A data frame of sample metadata, with one row per sample, for `y`
  given as the names of its columns. Rows are matched to `x`'s samples
  by name when it has row names, otherwise taken in the same order.
  Default: `NULL`.

- method:

  The correlation: `'spearman'` (the default, as HAllA's) or
  `'pearson'`. HAllA's `pdist_metric`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How `x` is transformed first: any of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)'s
  norms (`'percent'`, `'clr'`, `'log'`, `'rclr'`, `'hellinger'`,
  `'tmm'`, ..., `'none'`). Default: `'percent'` (relative abundances).

- y_norm:

  How `y` is transformed first, as `norm`. Default: `'none'`. Any other
  choice needs `y` to be a table of non-negative values without `NA`s,
  such as a second count table.

- pseudocount:

  For `norm` or `y_norm` `'clr'` or `'log'`: the value added to every
  count first. `"auto"` (the default) adds nothing when `counts` has no
  zeros, else half the smallest value above zero, to two significant
  digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount**.

- alpha:

  The false discovery rate of a significant pair: a pair is significant
  when its adjusted p-value is at most `alpha`. Default: `0.05`. HAllA's
  `fdr_alpha`.

- p_adjust:

  How the p-values of all the pairs are adjusted: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default:
  `'BH'`, as HAllA's `fdr_method = 'fdr_bh'`.

- fnr:

  The share of a block's pairs that may be non-significant: a block is
  reported when at least \\1 - \\ `fnr` of its pairs are significant.
  From 0 (every pair) to below 1. Default: `0.2`. HAllA's `fnr_thresh`.

- rank_by:

  How the blocks are ranked: by the smallest adjusted p-value of their
  pairs (`'best'`, the default) or by the mean (`'average'`). HAllA's
  `rank_cluster`.

- gini_tolerance:

  When the Gini impurities of splitting either table's cluster differ by
  less than this, and the block has more than 25 pairs, the cluster with
  more features is split. `0` always splits the purer way. Default:
  `0.02`. HAllA's `gini_uncertainty_level`.

- linkage:

  How the features of each table are clustered: `'average'` (the
  default), `'complete'`, `'single'` or `'weighted'` (McQuitty's WPGMA),
  as `scipy.cluster.hierarchy.linkage()` does them. HAllA's
  `linkage_method`.

- max_freq:

  Features whose most frequent value is in at least this share of the
  samples are left out, from either table (a missing value counts as a
  value). The default, `1`, leaves out only constant features; `0.9`
  also those that are 90% zeros. HAllA's `max_freq_thresh`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame, a mieco result of kind `halla` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)), with one row
per block, best first:

- `block`: its rank, 1, 2, ...

- `x_features`, `y_features`: the features of `x` and of `y` in the
  block (list columns of names, in the order of their trees);

- `n_x`, `n_y`: how many;

- `best_q` (or `mean_q`, with `rank_by = 'average'`): the smallest (or
  mean) adjusted p-value of its pairs, by which the blocks are ranked;

- `fraction_significant`: the share of its pairs that are significant;

- `mean_association`: the mean correlation of its pairs (its sign says
  whether the block is a positive or a negative association).

Attributes:

- `associations`: every pair, a
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  result (`x`, `y`, `association`, `statistic`, `p_value`, `p_adjusted`,
  `reject`, and `n` with `NA`s in `y`), so that
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) work on it as
  on
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)'s;

- `x_tree`, `y_tree`: the clustering of each table's features, as
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) objects
  (`plot(attr(res, 'x_tree'))` draws it); `NULL` for a table of one
  feature;

- `method`, `alpha`, `p_adjust`, `fnr`, `rank_by`, `linkage`,
  `n_samples`; `x_features`, `y_features` (the features used) and
  `x_dropped`, `y_dropped` (those `max_freq` left out).

`as.data.frame(res)` gives the blocks with the features as text
(separated by `"; "`), `as.data.frame(res, part = 'members')` one row
per feature of each block (`block`, `table`, `feature`), and
`as.data.frame(res, part = 'associations')` every pair. `plot(res)`
draws the hallagram
([`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)):
see
[halla_plots](https://cmmr.github.io/mieco/reference/halla_plots.md).

## Details

**The steps** (HAllA 0.8.40's, `HAllA.run()`):

1.  Features with a value in at least `max_freq` of the samples are left
    out of each table.

2.  Every feature of `x` is correlated with every feature of `y`, as by
    [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
    (on the samples where `y`'s feature is present), and the p-values of
    all the pairs are adjusted together (`p_adjust`). HAllA calls this
    AllA (all-against-all).

3.  Each table's features are clustered hierarchically (`linkage`), on
    \\1 - \|r\|\\, their correlations with each other (the same
    `method`).

4.  The two trees are descended together from their roots. A block, the
    features under a node of the `x` tree against those under a node of
    the `y` tree, is reported when at least \\1 - \\ `fnr` of its pairs
    are significant. Otherwise one of the two nodes is split, the one
    whose split gives purer halves (the smaller weighted Gini impurity
    of the significant and non-significant pairs, Breiman et al. 1984;
    see `gini_tolerance` for near ties), and each half is checked in
    turn, until a block is reported or both nodes are single features.

5.  The blocks are ranked by the smallest (`rank_by = 'best'`) or mean
    adjusted p-value of their pairs; ties keep the order in which they
    were found.

**What is controlled.** `alpha` is the false discovery rate of the pairs
(AllA). A block may contain up to a share `fnr` of non-significant
pairs, which is how HAllA finds blocks that pair-by-pair testing misses
(its false negatives); the error rate of the blocks themselves is not
formally controlled: Ghazi et al. (2022) measure it by simulation, where
it stays near `alpha`.

**Taxa with many zeros.** Spearman correlations on taxa that are mostly
zeros are dominated by presence and absence (the zeros share one rank),
and give many tied distances in the trees. `max_freq` (such as `0.9`)
leaves such taxa out; so does
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
beforehand.

**Speed.** The correlations are
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)'s,
in C and in parallel over the features of `x`; those within each table
likewise (in parallel over pairs of features when the table has `NA`s);
the two clusterings run in parallel; and the block search counts the
significant pairs of any block in constant time, from cumulative sums of
the significant pairs in the trees' order. The results are the same for
any `cpus`.

## Missing values

`x` can't contain `NA`s; `y` can. Each pair uses the samples where both
of its features are present, in the correlations between the tables and
within `y` alike (HAllA's `remove_missing_values()`). A pair whose
feature is constant over its samples, or with fewer than 3 samples, gets
the correlation 0 and the p-value 1, as in HAllA (where
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
gives `NA`), and counts in the adjustment.

## Differences from HAllA

- Only Spearman and Pearson correlations. HAllA's other metrics (mutual
  information with discretisation, which it switches to when a table has
  categorical features; distance correlation with permutations; XICOR)
  are not ported.

- The tables are matched by sample name (as
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  does), and `x` is transformed first (`norm`, by default relative
  abundances): HAllA correlates the tables as given. With
  `norm = 'none'` and `y_norm = 'none'` the values correlated are those
  given.

- The adjusted p-values are R's
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html);
  statsmodels' `multipletests()` gives the same values (within rounding,
  about \\10^{-16}\\).

- The blocks' mean adjusted p-values (`rank_by = 'average'`) are R's
  [`mean()`](https://rdrr.io/r/base/mean.html); NumPy sums them in
  another order, so a tie between two blocks' means that only rounding
  breaks may be broken the other way.

- No output files, diagnostic plots or `trim_block()`; the hallagram is
  drawn in base graphics
  ([halla_plots](https://cmmr.github.io/mieco/reference/halla_plots.md)).

- A table of one feature is allowed (HAllA's clustering stops on it):
  its tree is that feature alone.

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `"auto"` (the default), and zeros are detected, the
function uses half the smallest value above zero, to two significant
digits (`signif(min(x[x > 0]) / 2, 2)`, 0.5 for counts), and says so in
one line, a message of class `mieco_auto` (see
[`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
Without zeros nothing is added, and nothing is said.

To choose it yourself, give a value (e.g., `1`), or replace the zeros
first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/mieco/reference/aitchison.md)
for references.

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

Ghazi, A. R., Sucipto, K., Rahnavard, A., Franzosa, E. A., McIver, L.
J., Lloyd-Price, J., Schwager, E., Weingart, G., Moon, Y. S., Morgan, X.
C., Waldron, L., & Huttenhower, C. (2022). High-sensitivity pattern
discovery in large, paired multiomic datasets. *Bioinformatics*,
38(Suppl. 1), i378–i385.
[doi:10.1093/bioinformatics/btac232](https://doi.org/10.1093/bioinformatics/btac232)

Müllner, D. (2011). Modern hierarchical, agglomerative clustering
algorithms. *arXiv*, 1109.2378.
[doi:10.48550/arXiv.1109.2378](https://doi.org/10.48550/arXiv.1109.2378)

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate: a practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society B*, 57, 289–300.
[doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

Breiman, L., Friedman, J. H., Olshen, R. A., & Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth.

## See also

[halla_plots](https://cmmr.github.io/mieco/reference/halla_plots.md);
[`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
for every pair alone (AllA);
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
to leave out rare taxa first.

## Examples

``` r
    # Two tables with two blocks of associated features
    set.seed(1)
    n  <- 40
    f1 <- rnorm(n); f2 <- rnorm(n)
    taxa <- cbind(
      sapply(1:4, function (i) rpois(n, exp(2 + f1))),
      sapply(1:4, function (i) rpois(n, exp(2 + f2))),
      sapply(1:4, function (i) rpois(n, 7)) )
    colnames(taxa) <- paste0('Taxon', 1:12)
    mets <- cbind(
      sapply(1:3, function (i) f1 + rnorm(n, sd = 0.5)),
      sapply(1:3, function (i) -f2 + rnorm(n, sd = 0.5)),
      sapply(1:2, function (i) rnorm(n)) )
    colnames(mets) <- paste0('Metabolite', 1:8)

    res <- halla(taxa, mets)
    res
#> # A data.frame: 5 × 8
#> # HAllA (Spearman Correlation): 5 blocks of 12 x 8 features, 40 samples
#> # 53 of 96 pairs with BH-adjusted p <= 0.05; blocks with at least 80% of their pairs significant (fnr 0.2), average linkage
#>   block x_features
#>   <int> <chr>
#> 1     1 Taxon5, Taxon8, Taxon6, + 1 more
#> 2     2 Taxon2, Taxon4, Taxon1, + 1 more
#> 3     3 Taxon9, Taxon10, Taxon11, + 1 more
#> 4     4 Taxon9, Taxon10, Taxon11, + 1 more
#> 5     5 Taxon4, Taxon1, Taxon3
#> # … 6 more columns: y_features <chr>, n_x <int>, n_y <int>, best_q <dbl>,
#> #   fraction_significant <dbl>, mean_association <dbl>

    # The features of each block, one per row
    head(as.data.frame(res, part = 'members'))
#>   block table     feature
#> 1     1     x      Taxon5
#> 2     1     x      Taxon8
#> 3     1     x      Taxon6
#> 4     1     x      Taxon7
#> 5     1     y Metabolite4
#> 6     1     y Metabolite5

    plot(res)

```
