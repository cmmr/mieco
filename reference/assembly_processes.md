# Community Assembly Processes (QPEN)

Estimates which ecological process most shaped the difference between
each pair of samples, by Stegen et al.'s (2013, 2015) framework (iCAMP's
"quantitative process estimation", QPEN): **selection** where the
phylogenetic turnover differs from chance
([`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md)),
otherwise **dispersal** where the turnover of individuals does
([`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)),
and otherwise **drift** ("undominated"). The proportions of pairs in
each class summarize a study, or each group.

## Usage

``` r
assembly_processes(
  counts = NULL,
  tree = NULL,
  taxa_dm = NULL,
  groups = NULL,
  data = NULL,
  n_draws = 999L,
  nti_threshold = 2,
  rc_threshold = 0.95,
  beta_nti = NULL,
  rc_bray = NULL,
  margin = 1L,
  seed = 0L,
  split = NULL,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ taxa), or any of the
  other objects listed in "Input Types"; whole numbers, for
  [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
  (rarefy first). Can be `NULL` when `beta_nti` and `rc_bray` are both
  given.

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

- groups:

  Optional: the samples' groups (one value per sample, or the name of a
  column of `data`). Then only the pairs of samples in the same group
  are computed and classified, and proportions are given for each group.
  Default: `NULL` (all pairs, one group).

- data:

  A data frame with one row per sample, holding `groups`. Matched to the
  samples by row names when it has them. Default: `NULL` Samples with a
  missing value (`NA`) in a variable the call uses are left out, with a
  warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- n_draws:

  The number of null draws for
  [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md) and
  [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md).
  Default: `999`

- nti_threshold:

  \\\|\beta\textrm{NTI}\|\\ above this is selection. Default: `2`
  (Stegen et al.; iCAMP's default is 1.96).

- rc_threshold:

  \\\|\textrm{RC}\_{\textrm{bray}}\|\\ above this is dispersal. Default:
  `0.95`

- beta_nti, rc_bray:

  Optional: results of
  [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md) and
  [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
  (or any `dist` or square matrix of the values) to classify, instead of
  computing them. Compute them once to try other thresholds.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the shuffles. The same `seed` gives identical
  results, for any number of `cpus` and whichever `pairs` are computed.
  Default: `0`

- split:

  To find the processes separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. The null models draw from the level's own
  samples: its features are the regional pool. (Given `beta_nti` and
  `rc_bray` are divided as they are.) The plot has a panel per level,
  or, without `groups`, a bar for each. See "Splitting other analyses"
  below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame with one row per classified pair, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`assembly` (see "Plots" below), with columns:

- `sample_1`, `sample_2`: The pair's samples.

- `group`: Their group (with `groups` only).

- `beta_nti`, `rc_bray`: The pair's \\\beta\\NTI and
  RC\\\_{\textrm{bray}}\\.

- `process`: A factor with levels `"homogeneous selection"`,
  `"heterogeneous selection"`, `"homogenizing dispersal"`,
  `"dispersal limitation"` and `"undominated"`.

Attributes: `proportions`, a data frame with one row for all the pairs
(`group` `"all"`) and one per group, giving `n_pairs` and the proportion
of pairs in each of the five classes; `nti_threshold`, `rc_threshold`
and `n_draws` (`NA` when both were given).

## Details

Each pair of samples is put in the first class that applies:

|                         |                                            |
|-------------------------|--------------------------------------------|
| Class                   | When                                       |
| heterogeneous selection | \\\beta\\NTI \> `nti_threshold`            |
| homogeneous selection   | \\\beta\\NTI \< -`nti_threshold`           |
| dispersal limitation    | RC\\\_{\textrm{bray}}\\ \> `rc_threshold`  |
| homogenizing dispersal  | RC\\\_{\textrm{bray}}\\ \< -`rc_threshold` |
| undominated             | otherwise                                  |

Inequalities are strict, as in the papers and iCAMP's `qpen()`. Pairs
whose \\\beta\\NTI is `NA` (an empty sample) are left out; a pair that
needs RC\\\_{\textrm{bray}}\\ when it is `NA` gets an `NA` process.

The framework assumes phylogenetic signal in the taxa's niches (see
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md));
Stegen et al. (2015) and Zhou & Ning (2017) discuss its assumptions and
limits, and iCAMP (Ning et al. 2020) refines it by applying it within
phylogenetic bins. With many samples, `groups` (or fewer draws, for
exploration) saves time: every pair needs `n_draws` null values of both
statistics.

**Differences from iCAMP.** `qpen()`'s default `sig.bNTI` is 1.96; set
`nti_threshold = 1.96` to match. Its result has one row per pair with
both observed dissimilarities; mieco's
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md) and
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
results hold them as attributes.

**Random draws.** The two null models draw apart from each other:
\\\beta\\NTI's from `seed`, as `beta_nti(seed = seed)` does, and
RC\\\_{\textrm{bray}}\\'s from a second seed made from it, so its values
are not those of `raup_crick_bray(seed = seed)` (within the error of
`n_draws` draws, they are the same).

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a result
draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) by
default: a stacked bar of the five proportions for each group (or all
pairs).
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available: \\\beta\\NTI against RC\\\_{\textrm{bray}}\\ for
every pair, coloured by process, with the thresholds. Arguments given to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to the
`plot_*()` function, after `x`, are graphical parameters, such as
`main`. The title is the result's (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)).

## Splitting other analyses

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns.

- **The result** is a table of every level's rows, with the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
  its other tables in the same way
  ([`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  lists them), and `part = "levels"` the levels with their numbers of
  samples. A result that is a list or a matrix without `split` is a
  table with it.

- **[`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)**
  gives one level's ordinary result: exactly that of the same call on
  its samples. What the function chooses from the data (`"auto"`, the
  depths of a curve, the detection limits) or draws from it (a null
  model's pool) is each level's own.

- **A level that can't be analysed** (too few samples, one group) is a
  row of `NA`s, with the `reason`.

- **Samples with a missing value** in the split column are left out,
  with a warning.

- **Plots** draw a panel per level, on shared axes, or one figure with
  the levels inside it. A plot that can do neither is an error that
  names those that can (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)).

`split` or `groups`? `groups` are compared within one analysis and one
plot (a curve for each); `split` makes an analysis, and a panel, for
each level. Both can be given, for different columns.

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

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015).
Estimating and mapping ecological processes influencing microbial
community assembly. *Frontiers in Microbiology*, 6, 370.
[doi:10.3389/fmicb.2015.00370](https://doi.org/10.3389/fmicb.2015.00370)

Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it
matter in microbial ecology? *Microbiology and Molecular Biology
Reviews*, 81(4), e00002-17.
[doi:10.1128/MMBR.00002-17](https://doi.org/10.1128/MMBR.00002-17)

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

## See also

[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md),
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md);
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md).

Other Community assembly:
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md),
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md),
[`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)

## Examples

``` r
    res <- assembly_processes(ex_counts, ex_tree, n_draws = 99)
    res
#> # A data.frame: 6 × 5
#> # Community Assembly Processes
#>   sample_1 sample_2 beta_nti rc_bray process
#>   <chr>    <chr>       <dbl>   <dbl> <fct>
#> 1 Saliva   Gums       -0.96    0.616 undominated
#> 2 Saliva   Nose       -1.12    1     dispersal limitation
#> 3 Saliva   Stool      -1.47    1     dispersal limitation
#> 4 Gums     Nose       -0.55    1     dispersal limitation
#> 5 Gums     Stool      -0.902   1     dispersal limitation
#> 6 Nose     Stool      -0.57    1     dispersal limitation
#> # Attributes: proportions, nti_threshold, rc_threshold, n_draws
    attr(res, 'proportions')
#>   group n_pairs homogeneous_selection heterogeneous_selection
#> 1   all       6                     0                       0
#>   homogenizing_dispersal dispersal_limitation undominated
#> 1                      0            0.8333333   0.1666667
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_scatter().

    plot_scatter(res)


    # Classify again with other thresholds, without new draws.
    bnti <- beta_nti(ex_counts, ex_tree, n_draws = 99)
    rc   <- raup_crick_bray(ex_counts, n_draws = 99)
    assembly_processes(beta_nti = bnti, rc_bray = rc, nti_threshold = 1.96)
#> # A data.frame: 6 × 5
#> # Community Assembly Processes
#>   sample_1 sample_2 beta_nti rc_bray process
#>   <chr>    <chr>       <dbl>   <dbl> <fct>
#> 1 Saliva   Gums       -0.96    0.616 undominated
#> 2 Saliva   Nose       -1.12    1     dispersal limitation
#> 3 Saliva   Stool      -1.47    1     dispersal limitation
#> 4 Gums     Nose       -0.55    1     dispersal limitation
#> 5 Gums     Stool      -0.902   1     dispersal limitation
#> 6 Nose     Stool      -0.57    1     dispersal limitation
#> # Attributes: proportions, nti_threshold, rc_threshold, n_draws
```
