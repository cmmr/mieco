# Shared Features of Groups (Venn and UpSet)

Which features (taxa, ASVs, genes) each group of samples has, and how
many are shared by each combination of groups: the counts that a Venn
diagram or an UpSet plot of shared features shows. A feature is **in** a
group when it reaches `detection` in at least `prevalence` of the
group's samples: by default, when it is non-zero in any of them.
`detection` and `prevalence` mean what they mean in
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
and
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
fractions or counts. The result has one row for each combination of
groups that some features are in exactly, which its
[plot()](https://cmmr.github.io/mieco/reference/shared_features_plots.md)
draws.

## Usage

``` r
shared_features(
  counts,
  groups,
  data = NULL,
  detection = 0,
  prevalence = 1,
  margin = 1L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or of relative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**, with
  values of at least 0. Samples whose values are all 0 are left out,
  with a warning.

- groups:

  The group of each sample (a body site, a treatment, a host, ...): one
  value per sample, matched to the samples by name when both are named,
  else in the samples' order; or, with `data`, the name of one of its
  columns. At least 2 groups are needed. Groups are in the order of a
  factor's levels, else sorted. Samples whose group is `NA` are left
  out.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- detection:

  How abundant a feature must be in a sample for the sample to have it,
  **at least** (`>=`): a fraction (above 0 and below 1) is a share of
  the sample's total (`0.001` is 0.1%); 1 or more is in the table's own
  units, such as reads (exactly `1` is one read); `0` is any non-zero
  value (`> 0`). Default: `0`.

- prevalence:

  In how many of a group's samples a feature must be for it to be in the
  group, **at least** (`>=`): a fraction (above 0 and below 1) is a
  share of the group's samples; a whole number of 1 or more is a number
  of samples (exactly `1` is one sample); `Inf` is every sample of each
  group; `0` puts every feature in every group. Default: `1`, any one of
  the group's samples (see **Details**).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame, a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`shared_features` (its plots:
[shared_features_plots](https://cmmr.github.io/mieco/reference/shared_features_plots.md)),
with one row for each **exclusive** intersection that is not empty: each
combination of groups that some features are in, and in no other group.
These are the regions of a Venn diagram and the bars of an UpSet plot.
Rows are ordered by `n_features` (descending), then by `degree`, then by
the groups' order (combinations with earlier groups first). Columns:

- `groups`:

  The groups of the intersection, joined by `" & "`.

- `degree`:

  Their number.

- `n_features`:

  The number of features in exactly these groups.

- `share_features`:

  `n_features` over the number of features in any group.

- `n_inclusive`:

  The number of features in all of these groups, whether or not they are
  also in others (ComplexUpset's "inclusive intersection",
  ComplexHeatmap's `mode = "intersect"`).

- `mean_abundance`:

  The sum, over the intersection's features, of each feature's
  abundance: its mean relative abundance (each sample divided by its
  total) in the samples of each group it is in, summed over those groups
  and divided by the number of groups, so that each group counts equally
  whatever its number of samples, and a feature's values in groups it is
  not in don't count. This is the value of MicEco's
  `ps_venn(weight = TRUE)` (see **Details**).

- `share_abundance`:

  `mean_abundance` over its sum over all the rows.

Attributes:

- `method`:

  `"shared_features"`.

- `detection`, `prevalence`:

  As used.

- `n_samples`:

  The samples in each group (a named integer).

- `set_sizes`:

  The number of features in each group (a named integer).

- `patterns`:

  A logical matrix, one row per row of the result and one column per
  group: the groups of each intersection.

- `members`:

  A list with the names of the features of each row (their indices if
  they have none), named by `groups`.

- `presence`:

  A logical matrix of every feature (rows, named) \\\times\\ group:
  whether the feature is in the group.

- `n_absent`:

  The number of features in no group, which no row counts.

- `n_left_out`:

  The samples left out: those whose group is `NA`, and those whose
  values are all 0.

When no feature is in any group, a table with no rows, with a warning.

## Details

**What "in a group" means.** Most papers, and MicEco's `ps_venn()` by
default, count a feature as in a group when it has any reads in any of
the group's samples: here `detection = 0` and `prevalence = 1`, the
defaults. A group's set then grows with its number of samples and their
depth, so groups of unequal size or depth give misleading diagrams
(Shade & Handelsman 2012): a larger group "has" more features just by
being sampled more. Compare groups with equal numbers of samples,
rarefied to the same depth
([`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)), or ask
for a feature in a share of the group's samples: `prevalence = 0.5`
makes each group's set its core, as
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
with `groups` finds it. A `detection` above 0 (a share such as `0.001`,
0.1%, or a number of reads) ignores features too rare to be detected in
every sample.

**The rule** is
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)'
and
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)':
both thresholds are inclusive, each a fraction when it is above 0 and
below 1 and a count when it is 1 or more. A feature is in a group of
\\n\\ samples when it is at least `detection` (non-zero, for `0`) in at
least \\\lceil p \\ n \rceil\\ of them for a fraction \\p\\ (at least 1,
with \\p \\ n\\ rounded to remove floating-point error), or in at least
`prevalence` of them for a number. Exactly `1` is one sample: every
sample of each group, whatever the groups' sizes, is `prevalence = Inf`.
Samples whose values are all 0 are left out, so \\n\\ counts only the
others (as in
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md);
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
keeps every sample).

**Features present in at least one group.** The rows of `presence` with
any `TRUE` are the features that pass the rule in some group:
`counts[, rowSums(attr(x, "presence")) > 0]` filters a table so
("present in at least 20% of the samples of at least one group"), which
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
whose rule takes no groups, doesn't.

**Exclusive intersections.** Each row counts the features in exactly its
groups: a feature in groups A, B and C is counted in the row `A & B & C`
only, not in `A & B`. These are the numbers in a Venn diagram's regions
and on the bars of UpSetR's, ComplexUpset's (`mode = "distinct"`) and
UpSetPlot's plots. A group's set size is the sum of the `n_features` of
the rows that include it; `n_inclusive` gives the features shared by the
groups of a row whatever else they are in.

**MicEco.** `prevalence` is MicEco's `fraction` (both inclusive; MicEco
has no detection limit, so keep `detection = 0`): the regions of
`ps_venn(ps, group, fraction = p, plot = FALSE)` are the `members` of
`shared_features(counts, group, prevalence = p)` for `p` above 0 and
below 1; its `fraction = 0` is `prevalence = 1` (one sample), and its
`fraction = 1` (every sample) a fraction just below 1. The values of its
`weight = TRUE` diagram (with `relative = TRUE`, its default) are
`mean_abundance`.

**ampvis2.** `amp_venn(data, group_by, cut_a, cut_f)` (at most 3 groups)
puts an OTU in a group when its abundance is strictly above `cut_a`% in
at least `cut_f`% of the group's samples: `detection = cut_a / 100` (the
same but for a share exactly at `cut_a`%) and
`prevalence = cut_f / 100`, with `prevalence = 0` for `cut_f = 0` (every
OTU in every group, as ampvis2 does) and a fraction just below 1 for
`cut_f = 100`. Its percentages differ from `share_abundance`: they are
each region's share of the features' abundances averaged over all the
groups (not only those a feature is in), with the features in no group
("Non-core") in the total.

**Feature lists.** `attr(x, "members")` lists the features of each row,
as MicEco's `ps_venn(plot = FALSE)` does, and `attr(x, "presence")` says
which groups each feature is in.

The one pass over the table is threaded over features and keeps sparse
tables sparse; the result is the same for any `cpus`.

## Same names in other packages

MicEco has `ps_venn()`, ampvis2 `amp_venn()`, UpSetR and ComplexUpset
`upset()`, and gplots `venn()`. None is masked.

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

Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
(2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
Visualization and Computer Graphics*, 20, 1983–1992.
[doi:10.1109/TVCG.2014.2346248](https://doi.org/10.1109/TVCG.2014.2346248)

Conway, J. R., Lex, A., & Gehlenborg, N. (2017). UpSetR: an R package
for the visualization of intersecting sets and their properties.
*Bioinformatics*, 33, 2938–2940.
[doi:10.1093/bioinformatics/btx364](https://doi.org/10.1093/bioinformatics/btx364)

Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
for a core microbiome. *Environmental Microbiology*, 14, 4–12.
[doi:10.1111/j.1462-2920.2011.02585.x](https://doi.org/10.1111/j.1462-2920.2011.02585.x)

## See also

[shared_features_plots](https://cmmr.github.io/mieco/reference/shared_features_plots.md);
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
for the features most samples share;
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
for features associated with a group;
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) for
differences in abundance.

## Examples

``` r
    # ex_counts has 4 samples: Saliva, Gums, Nose and Stool.
    res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'))
    res
#> # A data.frame: 3 × 7
#> # Shared features of 3 groups: 6 features in any group, 4 in all
#> # Present in a group: > 0 in >= 1 sample
#>   groups            degree n_features share_features n_inclusive mean_abundance
#>   <chr>              <int>      <int>          <dbl>       <int>          <dbl>
#> 1 gut & oral & skin      3          4          0.667           4         0.752
#> 2 gut & skin             2          1          0.167           5         0.165
#> 3 oral & skin            2          1          0.167           5         0.0834
#> # … 1 more column: share_abundance <dbl>
#> # Attributes: method, detection, prevalence, n_samples, set_sizes, patterns,
#> #   members, presence, n_absent, n_left_out
    attr(res, 'members')
#> $`gut & oral & skin`
#> [1] "Streptococcus"  "Bacteroides"    "Haemophilus"    "Staphylococcus"
#> 
#> $`gut & skin`
#> [1] "Corynebacterium"
#> 
#> $`oral & skin`
#> [1] "Propionibacterium"
#> 
    plot(res)
#> Plotting with plot_venn(). Also available for this object: plot_upset().


    # At least 1% relative abundance.
    res <- shared_features(ex_counts, 1:4, detection = 0.01)
    res
#> # A data.frame: 4 × 7
#> # Shared features of 4 groups: 6 features in any group, 0 in all
#> # Present in a group: >= 1% of the sample in >= 1 sample
#>   groups    degree n_features share_features n_inclusive mean_abundance
#>   <chr>      <int>      <int>          <dbl>       <int>          <dbl>
#> 1 3              1          3          0.5             4          0.244
#> 2 4              1          1          0.167           1          0.248
#> 3 1 & 2          2          1          0.167           2          0.155
#> 4 1 & 2 & 3      3          1          0.167           1          0.347
#> # … 1 more column: share_abundance <dbl>
#> # Attributes: method, detection, prevalence, n_samples, set_sizes, patterns,
#> #   members, presence, n_absent, n_left_out
    plot(res)
#> Plotting with plot_upset(). Also available for this object: plot_venn().

    plot(res, 'venn')


    # At least 100 reads in each sample of the group (groups of 2, 1, 1).
    shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'),
                    detection = 100, prevalence = Inf)
#> # A data.frame: 3 × 7
#> # Shared features of 3 groups: 5 features in any group, 0 in all
#> # Present in a group: >= 100 in every sample
#>   groups degree n_features share_features n_inclusive mean_abundance
#>   <chr>   <int>      <int>          <dbl>       <int>          <dbl>
#> 1 skin        1          3            0.6           3          0.325
#> 2 gut         1          1            0.2           1          0.331
#> 3 oral        1          1            0.2           1          0.227
#> # … 1 more column: share_abundance <dbl>
#> # Attributes: method, detection, prevalence, n_samples, set_sizes, patterns,
#> #   members, presence, n_absent, n_left_out

    # The features in at least one group: a filter within groups.
    res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'), prevalence = 0.5)
    ex_counts[, rowSums(attr(res, 'presence')) > 0]
#>        Streptococcus Bacteroides Corynebacterium Haemophilus Propionibacterium
#> Saliva           162           2               0         180                 1
#> Gums             793           4               0          87                 1
#> Nose              22           2             498           2               251
#> Stool              1         611               1           1                 0
#>        Staphylococcus
#> Saliva              0
#> Gums                1
#> Nose              236
#> Stool               1
```
