# Stochasticity Ratios (NST, MST)

How stochastic was the assembly of a group of communities? Compares the
observed similarities between the group's samples with those of null
communities that keep chosen properties of the table, and gives one
number per group: the normalized stochasticity ratio (**NST**; Ning et
al. 2019), the modified stochasticity ratio (**MST**; Liang et al. 2020)
and the stochasticity ratio (**ST**; Zhou et al. 2014), as the NST
package's `tNST()` does. Values above 0.5 (50%) are read as more
stochastic assembly, below as more deterministic. With `compare = TRUE`,
the groups are bootstrapped and every pair of groups compared, as NST's
`nst.boot()` does.

## Usage

``` r
stochasticity_ratio(
  counts,
  groups = NULL,
  data = NULL,
  metric = "jaccard",
  null_model = "pf",
  abundance_weighted = TRUE,
  n_draws = 1000L,
  compare = TRUE,
  n_bootstraps = 999L,
  p_adjust = "holm",
  margin = 1L,
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features, see
  `margin`), or any of the other objects listed in "Input Types". With
  `abundance_weighted = TRUE`, whole numbers (individuals are drawn into
  the null communities): rarefy first (see
  [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)) when
  the samples' depths differ, as abundance-based similarities depend on
  them. Every sample needs a count above 0.

- groups:

  The samples' groups (treatments, sites, times), whose ratios are
  computed apart from the pairs of samples within each: one value per
  sample, or the name of a column of `data`. The null communities are
  drawn from the whole table. Default: `NULL` (one group of all the
  samples).

- data:

  A data frame with one row per sample, holding `groups`. Matched to the
  samples by row names when it has them. Default: `NULL`. Samples with a
  missing value (`NA`) in a variable the call uses are left out, with a
  warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- metric:

  The similarity of two samples: `'jaccard'` (Jaccard, or with
  abundances Ruzicka, \\\sum \min / \sum \max\\; NST's default) or
  `'bray'` (Sørensen, or with abundances 1 - Bray-Curtis). Default:
  `'jaccard'`.

- null_model:

  How the null tables are made, by NST's codes (Gotelli 2000), the first
  letter for the features' occurrences, the second for the samples'
  richness:

  - `'pf'`: each sample keeps its richness, and its features are drawn
    with probabilities proportional to their occurrences (the number of
    samples they are in). NST's default.

  - `'pe'`: the table keeps its number of presences, which go to cells
    with probabilities proportional to their feature's occurrences; the
    samples' richness varies.

  - `'ff'`: both the features' occurrences and the samples' richness are
    kept.

  Default: `'pf'`.

- abundance_weighted:

  `TRUE` to use abundances: the similarity is abundance-based, and each
  null community gets one individual of each of its features and the
  rest of the sample's individuals at random, in proportion to the
  features' total counts over the table. `FALSE` for presence and
  absence. Default: `TRUE`.

- n_draws:

  The number of null tables. Default: `1000` (NST's `rand`).

- compare:

  `TRUE` to bootstrap each group's samples, giving the variation of its
  ratios, and to compare every pair of groups. Default: `TRUE`.

- n_bootstraps:

  The number of bootstrap resamples of each group. Default: `999` (NST's
  `nst.boot()`).

- p_adjust:

  How the comparisons' p-values are adjusted, over the pairs of groups,
  for each ratio: one of
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html).
  Default: `'holm'`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the null tables and the bootstrap. The same seed
  gives the same results. Default: `0`.

- split:

  To estimate the ratios separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. The null communities are drawn from the
  level's own samples. The comparisons' p-values are adjusted by
  `p_adjust` over the levels, for each ratio. The plots have a panel per
  level; without `groups`, one figure with a bar (or box) for each. See
  "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`stochasticity_ratio`: a data frame with one row per group:

- `group`: The group (`NA` without `groups`).

- `n_samples`, `n_pairs`: Its samples, and the pairs of them.

- `st`: The stochasticity ratio, ST.

- `nst`: The normalized stochasticity ratio, NST.

- `mst`: The modified stochasticity ratio, MST.

A group of one sample has no pairs, and `NA` ratios.

Attributes: `metric` (`'jaccard'`, `'ruzicka'`, `'sorensen'` or
`'bray'`: the similarity used), `null_model`, `abundance_weighted`,
`n_draws`, `n_bootstraps` and `p_adjust` (with `compare`); `pairs`, a
data frame of the pairs of samples within groups (`item1`, `item2`,
`group`, `similarity` (\\C\\), `null_similarity` (\\\bar E\\), and their
`st` and `mst`); with `compare`, `bootstrap`, a summary of each group's
bootstrap values of each ratio (`group`, `index`, `observed`, `mean`,
`sd`, `min`, `q25`, `median`, `q75`, `max`), `comparisons`, a row per
pair of groups and ratio (`index`, `group1`, `group2`, `difference`,
`p_value`, `p_adjusted`), and `bootstrap_values`, a list of three
matrices (`st`, `nst`, `mst`) with a column per group and a row per
bootstrap value, the observed value first.

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
groups, and with `part = "pairs"`, `"bootstrap"` or `"comparisons"` the
other tables.

## Details

**Ratios.** For a pair of samples \\i, j\\, \\C\_{ij}\\ is their
similarity and \\\bar E\_{ij}\\ the mean of their null similarities
\\E\_{ij}^{(k)}\\ over the `n_draws` null tables. Deterministic
processes can make communities more similar than the null expectation,
or less; Ning et al.'s (2019) selection strength measures either
departure on its own side, \$\$\xi(x, y) = \frac{x - y}{x} \\ (x \> y),
\quad \frac{y - x}{1 - x} \\ (x \< y), \quad 0 \\ (x = y),\$\$ and for a
group of pairs:

- \\ST\\ is the mean over the pairs of \\1 - \xi(C\_{ij}, \bar
  E\_{ij})\\ (Ning et al.'s Eqs. 1-10).

- \\NST = 1 - \frac{\sum \xi(C\_{ij}, \bar E\_{ij}) - m} {\sum
  \xi(C^D\_{ij}, \bar E\_{ij}) - m}\\, where \\C^D\_{ij}\\ is 1 when
  \\C\_{ij} \ge \bar E\_{ij}\\ and 0 otherwise (complete determinism),
  and \\m = \min_k \sum \xi(E\_{ij}^{(k)}, \bar E\_{ij})\\, the
  selection strength of the null table that departs least (complete
  stochasticity; Eqs. 11-15). NST is 0 for completely deterministic
  assembly and 1 for completely stochastic; it can fall slightly outside
  0 .. 1.

- \\MST\\ is the mean over the pairs of \\1 - \xi(C\_{ij}, \bar E\_{ij})
  / \xi(C^D\_{ij}, \bar E\_{ij})\\: NST with \\m = 0\\, taking the
  observed similarity to equal its null mean under completely stochastic
  assembly (Liang et al. 2020). A pair with \\C\_{ij} = \bar E\_{ij}\\
  has ST and MST 1.

NST depends on the groups (Ning et al. 2019): a group's \\m\\ comes from
its own pairs, and assembly looks more stochastic over larger spatial
scales. Compare groups of similar size and extent.

**Null tables.** The null communities of all the samples are drawn
together, from the whole table (NST's default `meta.group = NULL`), one
table per draw, and each sample's null community serves all its pairs.
The presences come from `null_model`; `'ff'` tables are drawn by
quasiswaps (Miklós & Podani 2004; as
[`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)'s
`null_model = 'quasiswap'`), each independently from the observed table.
With `abundance_weighted = TRUE`, each null community has the sample's
number of individuals: one of each of its features, and the rest drawn
at random among them in proportion to the features' totals over the
table (Stegen et al. 2013; NST's `"region"` abundances). A `'pe'`
community with more features than the sample has individuals keeps one
of each; two empty `'pe'` communities count as identical.

**Bootstrap** (`compare = TRUE`; NST's `nst.boot()`). A group's \\q\\
samples are drawn with replacement (again, until at least two differ),
and every pair of drawn positions that hold two different samples counts
once: a pair of samples drawn \\a\\ and \\b\\ times weighs \\ab\\. The
ratios are recomputed from those pairs' \\C\\ and \\\bar E\\, and \\m\\
from the same null tables. As in NST, the observed value counts as one
of the \\n\_{\textrm{bootstraps}} + 1\\ values that the summaries and
comparisons use. Two groups are compared by all the pairs of their
values: with the observed difference \\d\\, the p-value is twice the
share of pairs whose difference is 0 or of the other sign (at most 1; 1
when \\d = 0\\). NST's `p.count` is this share (one-tailed; twice it
with `two.tail = TRUE`). p-values are adjusted with `p_adjust` over the
pairs of groups, for each ratio.

**Speed.** A draw costs one null table and one pass over the pairs
within groups; draws run in parallel, each table from its own
random-number stream, and are made twice (once for \\\bar E\\, once for
\\m\\) when they don't fit in memory together. The bootstrap costs, for
each draw, a sum over the pairs of each resample. Results are identical
for any number of `cpus`, and
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect.

**Differences from NST.** mieco draws with its own random numbers, so
values differ from `tNST()`'s by Monte Carlo error; given the same null
tables they agree exactly (with `cNST()`), and the bootstrap follows
`nst.boot()`'s resampling. Other differences:

- NST's `"FF"` tables come from one chain of swaps, the \\k\\-th table
  after \\k\\ rounds of swapping from the observed table, so that the
  first tables are close to it; mieco's are independent.

- NST offers more similarity metrics, null models, metacommunity
  settings, phylogenetic NST (`pNST()`), between-group ratios, and
  permutational ANOVA of the ratios (`nst.panova()`).

- `nst.boot()`'s Wilcoxon tests are left out: NST's documentation
  recommends `p.count`, the comparison above.

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a result
draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) by
default: each group's NST (or `index = 'mst'` or `'st'`), with a dashed
line at 0.5; and with `compare = TRUE`,
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each group's bootstrap values, with the comparisons' adjusted p-values
as brackets. See
[stochasticity_ratio_plots](https://cmmr.github.io/mieco/reference/stochasticity_ratio_plots.md).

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

Ning, D., Deng, Y., Tiedje, J. M., & Zhou, J. (2019). A general
framework for quantitatively assessing ecological stochasticity. *PNAS*,
116(34), 16892-16898.
[doi:10.1073/pnas.1904623116](https://doi.org/10.1073/pnas.1904623116)

Zhou, J., Deng, Y., Zhang, P., Xue, K., Liang, Y., Van Nostrand, J. D.,
Yang, Y., He, Z., Wu, L., Stahl, D. A., Hazen, T. C., Tiedje, J. M., &
Arkin, A. P. (2014). Stochasticity, succession, and environmental
perturbations in a fluidic ecosystem. *PNAS*, 111(9), E836-E845.
[doi:10.1073/pnas.1324044111](https://doi.org/10.1073/pnas.1324044111)

Liang, Y., Ning, D., Lu, Z., Zhang, N., Hale, L., Wu, L., Clark, I. M.,
McGrath, S. P., Storkey, J., Hirsch, P. R., Sun, B., & Zhou, J. (2020).
Century long fertilization reduces stochasticity controlling grassland
microbial community succession. *Soil Biology and Biochemistry*, 151,
108023.
[doi:10.1016/j.soilbio.2020.108023](https://doi.org/10.1016/j.soilbio.2020.108023)

Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it
matter in microbial ecology? *Microbiology and Molecular Biology
Reviews*, 81(4), e00002-17.
[doi:10.1128/MMBR.00002-17](https://doi.org/10.1128/MMBR.00002-17)

Gotelli, N. J. (2000). Null model analysis of species co-occurrence
patterns. *Ecology*, 81(9), 2606-2621.
[doi:10.1890/0012-9658(2000)081\[2606:NMAOSC\]2.0.CO;2](https://doi.org/10.1890/0012-9658%282000%29081%5B2606%3ANMAOSC%5D2.0.CO%3B2)

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

## See also

[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
[`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md),
[stochasticity_ratio_plots](https://cmmr.github.io/mieco/reference/stochasticity_ratio_plots.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

Other Community assembly:
[`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
[`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md),
[`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md),
[`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)

## Examples

``` r
    # Two groups of soils: one where a few features dominate every
    # sample (selection), one drawn at random from the pool.
    set.seed(1)
    pool  <- rexp(40)
    det   <- t(rmultinom(8, 300, pool * rep(c(20, 1), c(8, 32))))
    sto   <- t(rmultinom(8, 300, pool))
    soils <- rbind(det, sto)
    rownames(soils) <- paste0('S', 1:16)
    colnames(soils) <- paste0('F', 1:40)
    treatment <- rep(c('selected', 'random'), each = 8)

    res <- stochasticity_ratio(soils, treatment, n_draws = 200, n_bootstraps = 199)
    res
#> # A data.frame: 2 × 6
#> # Similarity: Ruzicka; null model PF; 200 null tables
#>   group    n_samples n_pairs    st   nst   mst
#>   <chr>        <int>   <int> <dbl> <dbl> <dbl>
#> 1 random           8      28 0.947 0.957 0.856
#> 2 selected         8      28 0.598 0.278 0.236
#> # Attributes: metric, null_model, abundance_weighted, n_draws, n_bootstraps,
#> #   p_adjust
#> 
#> # Comparisons (199 bootstrap resamples, p-values adjusted by holm)
#>   index group1 group2   difference p_value p_adjusted
#>   <chr> <chr>  <chr>         <dbl>   <dbl>      <dbl>
#> 1 st    random selected      0.349       0          0
#> 2 nst   random selected      0.679       0          0
#> 3 mst   random selected      0.62        0          0
    attr(res, 'comparisons')
#>   index group1   group2 difference p_value p_adjusted
#> 1    st random selected  0.3492896       0          0
#> 2   nst random selected  0.6792330       0          0
#> 3   mst random selected  0.6200059       0          0
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_box().

    plot_box(res)


    # Presence and absence, Sorensen similarity, fixed margins.
    stochasticity_ratio(
      soils, treatment, metric = 'bray', null_model = 'ff',
      abundance_weighted = FALSE, n_draws = 200, compare = FALSE )
#> # A data.frame: 2 × 6
#> # Similarity: Sorensen; null model FF; 200 null tables
#>   group    n_samples n_pairs    st   nst   mst
#>   <chr>        <int>   <int> <dbl> <dbl> <dbl>
#> 1 random           8      28 0.946 0.939 0.649
#> 2 selected         8      28 0.929 0.951 0.808
#> # Attributes: metric, null_model, abundance_weighted, n_draws
```
