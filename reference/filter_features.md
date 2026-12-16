# Filter Features by Abundance and Prevalence

Keeps the features (taxa, OTUs, ASVs, genes) of a table that are
abundant enough in enough samples, as papers describe their filters:
"OTUs with more than 25 reads in at least one sample and present in at
least three samples" is
`filter_features(counts, peak = 25, min_samples = 3)`. The conditions
are all applied (AND); thresholds are counts or, with
`norm = "percent"`, relative abundances.

## Usage

``` r
filter_features(
  counts,
  detection = 0,
  min_samples = 1L,
  prevalence = 0,
  peak = NULL,
  total = NULL,
  norm = "none",
  groups = NULL,
  data = NULL,
  other = FALSE,
  value = "table",
  margin = 1L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or other non-negative values (samples \\\times\\
  features by default; see `margin`): a numeric matrix, a data frame of
  numbers, or any of the objects listed under **Input Types**.

- detection:

  A sample has a feature when the feature's value is **above**
  `detection` (strictly), in the units of `norm`. Default: `0`, any
  non-zero value.

- min_samples:

  Keep features **above** `detection` in **at least** this many samples:
  a whole number, 0 or more. Default: `1`, so that features absent from
  every sample are dropped.

- prevalence:

  Keep features above `detection` in **at least** this fraction of the
  samples: a number from 0 to 1. Applied together with `min_samples`, so
  `prevalence = 0.1, min_samples = 3` needs both. Default: `0`.

- peak:

  Keep features whose largest value is **above** `peak` (strictly), in
  the units of `norm`: "more than 25 reads in at least one sample" is
  `peak = 25`. Default: `NULL`, no condition.

- total:

  Keep features whose sum over the samples is **above** `total`
  (strictly), in the units of `norm`: with relative abundances, the sum
  of a feature's proportions. Default: `NULL`, no condition.

- norm:

  The units of `detection`, `peak` and `total`: `"none"` (the default)
  compares the table's own values, such as counts; `"percent"` compares
  each sample's relative abundances (its values divided by its total
  over every feature, from 0 to 1, so `0.01` is 1%). Either way, the
  table returned holds the values of `counts`.

- groups:

  Optional: apply the prevalence condition (`detection`, `min_samples`
  and `prevalence`) within each group of samples, and keep the features
  that meet it in **at least one** group; `peak` and `total` still apply
  over every sample. One value per sample, matched to the samples by
  name when both are named, else in the samples' order; or, with `data`,
  the name of one of its columns. A missing group (`NA`) is an error:
  see **Missing values**. Default: `NULL`, every sample together.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`.

- other:

  `TRUE` to add a feature named `"Other"`, last, holding each sample's
  sum of the features dropped, so that every sample keeps its total.
  Added only when a feature is dropped; an error if a kept feature is
  already named `"Other"`. Default: `FALSE`.

- value:

  What to return: `"table"` (the default), the filtered table;
  `"logical"`, one `TRUE` or `FALSE` per feature (`TRUE` for those
  kept), named by feature; `"names"`, the names of the features kept.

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

With `value = "table"`, the table with the features kept, in their
order, and every sample:

- the same class as `counts` (`matrix`, `dgCMatrix`, `dgTMatrix`,
  `dgeMatrix`, `simple_triplet_matrix` or `data.frame`), in the same
  orientation, sparse tables built from their stored values and kept
  sparse, with the names of `counts`. An object (`rbiom`, `phyloseq`,
  `SummarizedExperiment`) gives its filtered count table with the
  samples in rows, as every mieco function takes a table by default; to
  filter the object itself, give the names (`value = "names"`) to its
  own function, such as phyloseq's `prune_taxa()`.

- the values of `counts`, unchanged (also with `norm = "percent"`), and
  with `other = TRUE` the feature `"Other"`.

- attributes `n_kept` and `n_dropped`, the numbers of features kept and
  dropped, and `rule`, the conditions in one line;
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) leave them out.

- the `tree` attribute of `counts` (`attr(counts, "tree")`), when it has
  one, unchanged: tips that are not features count as absent and don't
  move the root (see `tree` in
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md)), so
  phylogenetic metrics of the result use the whole tree; prune it with
  [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md)
  for phyloseq's values. With `other = TRUE` (`"Other"` is not a tip),
  no tree.

- the `.mieco` record of `counts` (see
  [mieco_norm](https://cmmr.github.io/mieco/reference/mieco_norm.md)):
  filtering changes no value, so it records no transformation. A base
  `matrix` has the class `c("mieco", "matrix", "array")` and prints as a
  plain matrix.

When no feature passes, a table with no features (or only `"Other"`),
with a warning.

With `value = "logical"`, a logical vector with one value per feature,
named by feature when they have names; with `value = "names"`, a
character vector.

## Thresholds

**Abundances are strict, samples are inclusive.** A feature is kept when
it is **above** `detection` in **at least** `min_samples` samples and in
**at least** a fraction `prevalence` of them, its largest value is
**above** `peak`, and its total is **above** `total`. That is how papers
word them: "more than 25 reads in at least one sample and present in at
least three samples" is `peak = 25, min_samples = 3` (with the default
`detection = 0`, "present" is "above 0"). With every sample rarefied to
2,500 reads, "more than 1% in at least one sample" is
`peak = 0.01, norm = "percent"`, and keeps the same features: 25 of
2,500 reads is exactly 0.01, which neither rule keeps.

The number of samples a fraction asks for is \\\lceil p \\ n \rceil\\,
with \\p \\ n\\ rounded to remove floating-point error, as
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
counts it: `prevalence = 0.1` of 30 samples asks for 3, and of 31 for 4.

Filters worded the other way translate in one step. For counts, which
are whole numbers:

|  |  |
|----|----|
| The filter | Here |
| at least 10 reads in total ("fewer than 10 reads" removed) | `total = 9` |
| singletons removed | `total = 1` |
| at least `m` reads in at least one sample | `peak = m - 1` |
| at least `d` reads makes a sample have the feature | `detection = d - 1` |
| present in more than `n` samples | `min_samples = n + 1` |
| in more than a fraction `p` of `n` samples | `min_samples = floor(p * n) + 1` |
| a mean relative abundance above `m` | `total = m * n, norm = "percent"` |

`min_samples` and `prevalence` are separate arguments, a number of
samples and a fraction of them, so neither depends on whether a value is
below 1.

## Missing values

A value `NA` in `counts` counts as absent, and adds nothing to a peak or
total (as genefilter's `na.rm = TRUE`); with `norm = "percent"`, a
sample's total is that of its other values. The returned table keeps it,
and `"Other"` is `NA` in a sample where a dropped feature is `NA`. Every
sample counts in the fraction `prevalence`, whatever its values: a
sample whose values are all 0 (or `NA`) has no feature, also with
`norm = "percent"`. Infinite values are an error.

A sample whose group is `NA` is an error (class `mieco_na_error`): an
exception to
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md),
since the result keeps every sample.

## Compared with other packages

- phyloseq's `filter_taxa()` with genefilter's `kOverA(k, A)` is
  `detection = A, min_samples = k`, and `pOverA(p, A)` is
  `detection = A, prevalence = p` (pOverA leaves `NA`s out of the
  fraction's denominator; here every sample counts). Several together,
  as `filterfun(kOverA(1, 25), kOverA(3, 0))`, are one call:
  `peak = 25, min_samples = 3`. `filter_taxa(prune = FALSE)` is
  `value = "logical"`.

- microbiome's `core()` and `core_members()` keep features **more**
  prevalent than `prevalence`: `min_samples = floor(p * n) + 1`.

- microViz's `tax_filter()` is inclusive throughout, and reads a value
  below 1 as a fraction: its `min_prevalence = k` (k at least 1) is
  `min_samples = k`, below 1 `prevalence`;
  `prev_detection_threshold = d` is `detection = d - 1`,
  `min_sample_abundance = m` is `peak = m - 1` and
  `min_total_abundance = t` is `total = t - 1` (for counts).
  `names_only = TRUE` is `value = "names"`.

- QIIME 2's
  `feature-table filter-features --p-min-samples n --p-min-frequency f`
  is `min_samples = n, total = f - 1`.

- ANCOM-BC's `prv_cut = p` is `prevalence = p`; its `lib_cut`, which
  drops samples, is `x[rowSums(x) >= lib_cut, ]` after the filter.

- Filtering samples by depth is left to base R, or
  [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md).

## Same names in other packages

QIIME 2 has `qiime feature-table filter-features`; phyloseq has
`filter_taxa()`, microViz `tax_filter()`, mia `subsetByPrevalent()`:
none is masked.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` says), its tree where a function takes `tree` and it is
not given, and its taxonomy where a function reads one (`feature_groups`
naming a rank, such as `"Phylum"`; `taxonomy = TRUE`). Its sample
metadata is `data` when `data` is not given and another argument names a
column of it, such as `random_forest(biom, y = "Body Site")` or a
formula's variables; the call records no `data`, since the object
carries it. Not for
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

McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for
reproducible interactive analysis and graphics of microbiome census
data. *PLoS ONE*, 8(4), e61217.
[doi:10.1371/journal.pone.0061217](https://doi.org/10.1371/journal.pone.0061217)

Lahti, L., & Shetty, S. (2017–). *microbiome R package*.
<https://github.com/microbiome/microbiome>

Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
interactive, scalable and extensible microbiome data science using QIIME
2. *Nature Biotechnology*, 37, 852–857.
[doi:10.1038/s41587-019-0209-9](https://doi.org/10.1038/s41587-019-0209-9)

## See also

[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
for the prevalence and abundance of every feature;
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
[`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md).

## Examples

``` r
    # Four body sites (rows) and six genera (columns).
    ex_counts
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

    # Features with more than 200 reads in at least one sample, and
    # present in at least three samples.
    filter_features(ex_counts, peak = 200, min_samples = 3)
#>        Streptococcus Bacteroides Propionibacterium Staphylococcus
#> Saliva           162           2                 1              0
#> Gums             793           4                 1              1
#> Nose              22           2               251            236
#> Stool              1         611                 0              1

    # Above 1% relative abundance in at least half of the samples.
    x <- filter_features(ex_counts, detection = 0.01, prevalence = 0.5,
                         norm = 'percent')
    attr(x, 'rule')
#> [1] "> 0.01 in >= 1 sample and >= 50% of samples (relative abundances)"

    # The same features, with the rest pooled: totals are kept.
    x <- filter_features(ex_counts, detection = 0.01, prevalence = 0.5,
                         norm = 'percent', other = TRUE)
    all.equal(rowSums(x), rowSums(ex_counts))
#> [1] TRUE

    # Which features have more than 500 reads in total.
    filter_features(ex_counts, total = 500, value = 'logical')
#>     Streptococcus       Bacteroides   Corynebacterium       Haemophilus 
#>              TRUE              TRUE             FALSE             FALSE 
#> Propionibacterium    Staphylococcus 
#>             FALSE             FALSE 

    # Above 1% in every sample of at least one group.
    filter_features(ex_counts, detection = 0.01, prevalence = 1, norm = 'percent',
                    groups = c('mouth', 'mouth', 'other', 'other'), value = 'names')
#> [1] "Streptococcus" "Haemophilus"  

    # Samples as columns.
    filter_features(t(ex_counts), peak = 200, margin = 2)
#>                   Saliva Gums Nose Stool
#> Streptococcus        162  793   22     1
#> Bacteroides            2    4    2   611
#> Corynebacterium        0    0  498     1
#> Propionibacterium      1    1  251     0
#> Staphylococcus         0    1  236     1
```
