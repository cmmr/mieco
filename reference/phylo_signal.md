# Phylogenetic Signal in Niche Preferences

Do closely related taxa prefer similar environments? The check behind
\\\beta\\NTI
([`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md))
and iCAMP: a Mantel correlogram of the differences between taxa's
environmental optima against their phylogenetic distances (Stegen et al.
2012, 2013; Dini-Andreote et al. 2015). Significant positive
correlations in the first classes, at short phylogenetic distances, are
the "phylogenetic signal across short phylogenetic distances" that
justifies reading phylogenetic turnover (\\\beta\\NTI) as niche
turnover.

## Usage

``` r
phylo_signal(
  counts,
  data = NULL,
  formula = NULL,
  tree = NULL,
  taxa_dm = NULL,
  scale = TRUE,
  margin = 1L,
  breaks = NULL,
  n_classes = 50L,
  method = "pearson",
  permutations = 999L,
  p_adjust = "holm",
  progressive = TRUE,
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\ taxa,
  see `margin`), or any of the other objects listed in "Input Types".
  Each sample's values are made relative (divided by its total) to
  weight the means, so counts and proportions give the same optima. The
  taxa must have names, to match them to the tips of `tree` or the
  labels of `taxa_dm`. Use the same table as for
  [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md);
  papers often keep only the taxa found in enough samples (see "Speed
  and memory").

- data:

  The environmental variables: a data frame (or numeric matrix) with one
  row per sample, matched to the samples of `counts` by row name, or
  else in the same order. Rows for other samples are ignored. Without
  `formula`, every numeric column that varies among the samples is used.
  Can be omitted when `counts` is an object (phyloseq, rbiom, ...) whose
  sample metadata holds them. Samples with a missing value (`NA`) in a
  variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- formula:

  Which variables of `data` to use: a one-sided formula
  (`~ pH + temperature`), its text, or column names
  (`c('pH', 'temperature')`). Every term must be numeric;
  transformations (`~ log(depth)`) are allowed. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. Default: `NULL`, every numeric column of
  `data` that varies among the samples.

- tree:

  A `phylo` object with branch lengths (none negative or missing), whose
  tips include every taxon of `counts` (see
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md)).
  Tips that aren't taxa of `counts` are ignored. Can be omitted if a
  tree is embedded with the `counts` object or as
  `attr(counts, 'tree')`. Distances are path lengths along the tree
  (patristic distances), as from `ape::cophenetic.phylo()`. The tree may
  be unrooted, or have polytomies or nodes with one child: none of these
  change path lengths.

- taxa_dm:

  Instead of `tree`: the dissimilarities among the taxa, as a `dist`
  object or symmetric matrix (picante's `dis`, which may be
  functional-trait distances, for instance). Labels are matched to the
  taxa of `counts`; without labels, rows are taken in the order of
  `counts`' taxa. An embedded tree is ignored when `taxa_dm` is given.

- scale:

  Standardize each variable over the samples (divide it by its standard
  deviation) before the niche differences are taken, so that variables
  in different units weigh alike, as Stegen et al. and iCAMP do. With
  one variable, this changes the niche differences only by a constant
  factor, which no correlation sees. Default: `TRUE`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- breaks:

  The boundaries of the classes of phylogenetic distance: an increasing
  numeric vector, `n_classes + 1` values from the start of the first
  class to the end of the last. Pairs of taxa outside them are in no
  class. Default: `NULL`, for `n_classes` classes.

- n_classes:

  The number of classes of equal width, from the smallest phylogenetic
  distance between two taxa to the largest, when `breaks` isn't given.
  `"auto"` (or `NULL`) uses Sturges' rule, as
  [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md).
  Default: `50`, as papers since Stegen et al. (2013) use (classes 2% of
  the range wide), for resolution at short distances.

- method:

  The correlation of the Mantel statistics: `'pearson'`, `'spearman'` or
  `'kendall'`. Default: `'pearson'`.

- permutations:

  The number of permutations of the taxa. Default: `999`. Alternatively,
  a matrix with one permutation of `1:p` per row, for the \\p\\ taxa
  used (those present in some sample), in the order of `counts`' taxa.
  Each permutation shuffles the taxa of the phylogenetic distances, with
  the niche differences held fixed.

- p_adjust:

  How to adjust the classes' p-values for multiple testing: any method
  of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'none'` for no adjustment), or `'sidak'`. Default: `'holm'`.

- progressive:

  `TRUE` for a progressive adjustment, as `vegan::mantel.correlog()`
  does by default (Legendre & Legendre 2012): the first tested class's
  p-value is not adjusted, and the k-th's is adjusted together with
  those of the k - 1 tested classes before it, at shorter distances.
  `FALSE` adjusts all the tested classes' p-values together. Default:
  `TRUE`.

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- split:

  To test the signal separately within each level of a column of `data`
  (each body site, say), on that level's samples alone: its name, or one
  value per sample. The niche optima are those of the level's samples.
  With `progressive = TRUE`, the p-values of each level are adjusted
  alone. The plot has a panel per level. See "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`, and `progressive = FALSE`: `'all'` (the default) adjusts
  the p-values by `p_adjust` over the classes of all the levels
  together, `'level'` within each level. With `progressive = TRUE`, it
  can only be `'level'`, which is then the default.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`phylo_signal` (then `mantel_correlogram`): a data frame with one row
per class of phylogenetic distance, in order of distance, with the
columns of
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)'s
result:

- `class_from`, `class_to`, `class_mid`: The class's boundaries and
  midpoint, in the units of the tree's branch lengths (or `taxa_dm`).

- `n_pairs`: The number of pairs of taxa in the class.

- `r`: The Mantel statistic: positive when taxa this far apart in the
  tree have more similar optima than other pairs (phylogenetic signal),
  negative when they have less similar ones. `NA` for a class that isn't
  tested.

- `p_value`, `p_adjusted`: Its permutation p-value, in the direction of
  its sign, and that p-value adjusted for multiple testing (`p_adjust`,
  `progressive`).

As in `vegan::mantel.correlog()` (`cutoff = TRUE`), a class after the
first half is tested only when its pairs include every taxon.

Attributes: those of
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)'s
result (`breaks`, `method`, `alternative`, `p_adjust`, `progressive`,
`n_perm`, `permutation`, `r_perm`), and:

- `optima`: A matrix of the taxa's optima, taxa \\\times\\ variables, in
  the variables' own units (not standardized), for the taxa used.

- `variables`: The variables' names.

- `scale`: As given.

- `dropped`: The taxa left out because they are absent from every
  sample.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
correlogram with
[`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[phylo_signal_plots](https://cmmr.github.io/mieco/reference/phylo_signal_plots.md));
`as.data.frame(x, part = 'optima')` gives the optima as a data frame
with a column `feature`.

## Details

**Method**

1.  Each taxon's **optimum** for each variable is the mean of the
    variable over the samples, weighted by the taxon's relative
    abundance in each: \\o\_{tk} = \sum_i a\_{it} v\_{ik} / \sum_i
    a\_{it}\\, with \\a\_{it} = x\_{it} / \sum_u x\_{iu}\\ (Stegen et
    al. 2012's "abundance-weighted mean"). Taxa absent from every sample
    have no optimum and are left out, with a message.

2.  The **niche difference** between two taxa is the Euclidean distance
    between their optima, after each variable is divided by its standard
    deviation over the samples (`scale = TRUE`). With one variable, it
    is the absolute difference of the optima.

3.  The **phylogenetic distance** is the patristic distance (the sum of
    the branch lengths on the path between two tips, as
    `ape::cophenetic.phylo()`), on the tree pruned to the taxa used, or
    read from `taxa_dm`.

4.  A **Mantel correlogram**
    ([`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md))
    of the niche differences against classes of phylogenetic distance:
    each class's statistic is the correlation of the niche differences
    with a matrix that is 0 for the pairs of taxa in the class and 1 for
    the others, so it is positive when close relatives in that class
    have similar optima. The taxa are permuted, all classes sharing the
    permutations, and the p-values adjusted progressively, with Holm's
    method by default, as `vegan::mantel.correlog()` does (the
    "progressive Bonferroni correction" of the papers).

**Reading it.** Signal over short distances only (positive \\r\\ in the
first classes, none or negative beyond) is the usual microbial result,
and the condition Stegen et al. (2013) set for \\\beta\\NTI, which
measures turnover between close relatives. Signal that persists to deep
classes also supports \\\beta\\NRI. Without any, phylogenetic turnover
says little about selection.

**Other measures of phylogenetic signal.** Blomberg's K and Pagel's
\\\lambda\\, which test one trait at a time against a model of evolution
on the tree, are not offered: they need the tree's dense covariance
matrix (\\O(p^3)\\ in the number of taxa) and are rare in microbiome
studies. `phytools::phylosig()` and `picante::phylosignal()` compute
them, for instance on the `optima` attribute.

**Speed and memory**

The optima take one pass over the table, kept sparse. Both distance
matrices are \\p(p-1)/2\\ numbers for \\p\\ taxa (the patristic ones
from the tree in constant time per pair, in parallel, with no \\p \times
p\\ matrix), and each permutation is one pass over them, in parallel: 50
million pairs, 400 MB per matrix, for 10,000 taxa. So papers keep the
taxa found in, say, at least 10% of the samples (with
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)),
or the most abundant (Stegen et al. 2012 kept 1,000). Results are
identical for any number of `cpus`.

**Differences from Stegen et al.'s workflow and iCAMP**

- Stegen et al. and later papers run `vegan::mantel.correlog()` on
  [`cophenetic()`](https://rdrr.io/r/stats/cophenetic.html) of the tree
  and the optima's distances. Given the same permutations, the classes,
  statistics and p-values are the same (see
  [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)
  for its few differences from vegan).

- iCAMP's `dniche(method = 'niche.value')` weights each sample by the
  taxon's count, not its relative abundance: the same on a rarefied
  table, as Stegen et al. and iCAMP's workflow use. Its overall niche
  difference (`overalldist = TRUE`) is the same Euclidean distance on
  standardized variables. Its `ps.bin()` runs one Mantel test per
  phylogenetic bin and variable, not a correlogram.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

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

Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
Stochastic and deterministic assembly processes in subsurface microbial
communities. *ISME Journal*, 6(9), 1653-1664.
[doi:10.1038/ismej.2012.22](https://doi.org/10.1038/ismej.2012.22)

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Dini-Andreote, F., Stegen, J. C., van Elsas, J. D., & Salles, J. F.
(2015). Disentangling mechanisms that mediate the balance between
stochastic and deterministic processes in microbial succession. *PNAS*,
112(11), E1326-E1332.
[doi:10.1073/pnas.1414261112](https://doi.org/10.1073/pnas.1414261112)

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

Borcard, D., & Legendre, P. (2012). Is the Mantel correlogram powerful
enough to be useful in ecological analysis? A simulation study.
*Ecology*, 93(6), 1473-1481.
[doi:10.1890/11-1737.1](https://doi.org/10.1890/11-1737.1)

Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.),
section 13.1. Elsevier.

## See also

[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
[phylo_signal_plots](https://cmmr.github.io/mieco/reference/phylo_signal_plots.md)

## Examples

``` r
    # 32 taxa on a random tree, whose optima along a pH gradient follow
    # the tree (closely related taxa prefer similar pH), and 40 samples.
    set.seed(1)
    newick <- function (tips) {
      if (length(tips) == 1) return (tips)
      h <- length(tips) %/% 2
      sprintf('(%s:%.2f,%s:%.2f)', newick(tips[1:h]), runif(1),
              newick(tips[-(1:h)]), runif(1))
    }
    tree <- read_tree(paste0(newick(paste0('T', 1:32)), ';'))

    meta <- data.frame(
      row.names = paste0('S', 1:40),
      pH   = runif(40, 4, 8),
      temp = runif(40, 10, 30) )
    opt <- seq(4, 8, length.out = 32) + rnorm(32, sd = 0.3)
    counts <- sapply(opt, function (o) rpois(40, 50 * exp(-(meta$pH - o)^2)))
    dimnames(counts) <- list(rownames(meta), paste0('T', 1:32))

    # Signal in the pH optima, at short phylogenetic distances.
    res <- phylo_signal(counts, meta, ~ pH, tree, n_classes = 10)
    res
#> # A data.frame: 10 × 7
#> # Phylogenetic signal (Mantel correlogram)
#>    class_from class_to class_mid n_pairs       r p_value p_adjusted
#>         <dbl>    <dbl>     <dbl>   <int>   <dbl>   <dbl>      <dbl>
#>  1      0.31     0.998     0.654       8  0.141    0.001      0.001
#>  2      0.998    1.69      1.34       19  0.234    0.001      0.002
#>  3      1.69     2.37      2.03       12  0.187    0.001      0.003
#>  4      2.37     3.06      2.72       36  0.235    0.001      0.004
#>  5      3.06     3.75      3.41       47  0.211    0.001      0.005
#>  6      3.75     4.44      4.09       84 NA       NA         NA
#>  7      4.44     5.13      4.78      108 -0.0171   0.351      0.351
#>  8      5.13     5.81      5.47      134 -0.289    0.001      0.007
#>  9      5.81     6.5       6.16       37 NA       NA         NA
#> 10      6.5      7.19      6.85       11 NA       NA         NA
#> # Attributes: breaks, method, alternative, p_adjust, progressive, n_perm,
#> #   permutation, r_perm, optima, variables, scale, dropped
    plot(res)


    # Both variables, standardized; the optima themselves.
    res2 <- phylo_signal(counts, meta, tree = tree, n_classes = 10, permutations = 199)
    head(as.data.frame(res2, part = 'optima'))
#>   feature       pH     temp
#> 1      T1 4.646772 19.07685
#> 2      T2 4.843998 19.08982
#> 3      T3 4.722881 19.09307
#> 4      T4 4.759431 18.78732
#> 5      T5 4.993554 18.39985
#> 6      T6 4.923446 19.08366

    # The body sites of ex_counts, with a made-up variable.
    site <- data.frame(row.names = rownames(ex_counts), oxygen = c(5, 6, 8, 1))
    phylo_signal(ex_counts, site, tree = ex_tree, n_classes = 3)
#> # A data.frame: 3 × 7
#> # Phylogenetic signal (Mantel correlogram)
#>   class_from class_to class_mid n_pairs      r p_value p_adjusted
#>        <dbl>    <dbl>     <dbl>   <int>  <dbl>   <dbl>      <dbl>
#> 1       29       58.3      43.7       4  0.479   0.047      0.047
#> 2       58.3     87.7      73         5 NA      NA         NA
#> 3       87.7    117       102         6 -0.814   0.016      0.032
#> # Attributes: breaks, method, alternative, p_adjust, progressive, n_perm,
#> #   permutation, r_perm, optima, variables, scale, dropped
```
