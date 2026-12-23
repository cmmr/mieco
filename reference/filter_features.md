# Filter Features by Abundance and Prevalence

Keeps the features (taxa, OTUs, ASVs, genes) of a table that reach an
abundance, `detection`, in enough samples, `prevalence`, and optionally
a `total` over all the samples. Each is a fraction when it is above 0
and below 1, and a count when it is 1 or more: `detection = 0.1` keeps
the features that are at least 10% of the community in some sample,
`prevalence = 0.1` those that are non-zero in at least 10% of the
samples, `detection = 0.1, prevalence = 4` those that are at least 10%
of the community in at least 4 samples, and `total = 10` those with at
least 10 reads in all.

## Usage

``` r
filter_features(
  counts,
  detection = 0,
  prevalence = 1,
  total = 0,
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

  How abundant a feature must be in a sample to be detected there, **at
  least** (`>=`): \* a fraction, above 0 and below 1: a share of the
  sample's total over every feature of `counts` (its relative
  abundance), so `0.001` is at least 0.1%; \* 1 or more: in the table's
  own units, such as reads, so `5` is at least 5 reads (need not be a
  whole number). Exactly `1` is one read, never 100%; \* `0`: any
  non-zero value (`> 0`, the one strict threshold). For counts, the same
  as `1`.

         Default: `0`.

- prevalence:

  In how many samples a feature must be detected, **at least** (`>=`):
  \* a fraction, above 0 and below 1: a share of the samples, at least
  `prevalence * n` of the `n` samples; \* a whole number, 1 or more: a
  number of samples. Exactly `1` is one sample, never 100%; \* `Inf`:
  every sample; \* `0`: no condition, so every feature is kept.

         Default: `1`, at least one sample ([core_features()]' is `0.5`).

- total:

  How abundant a feature must be over all the samples together, **at
  least** (`>=`): \* a fraction, above 0 and below 1: a share of the
  table's total, the feature's sum over the sum of every value of
  `counts` (of all the reads), so `0.00005` is at least 0.005% of the
  reads; \* 1 or more: the feature's sum over the samples, in the
  table's own units, so `2` drops the singletons (need not be a whole
  number). Exactly `1` is one read; \* `0`: no condition.

         A feature is kept when it meets `detection` and `prevalence`
         **and** `total`. Default: `0`.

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
  `SummarizedExperiment`, `moxi`) gives its filtered count table with
  the samples in rows, as every mieco function takes a table by default;
  to filter the object itself, give the names (`value = "names"`) to its
  own function, such as phyloseq's `prune_taxa()`.

- the values of `counts`, unchanged (also with a fractional
  `detection`), and with `other = TRUE` the feature `"Other"`.

- attributes `n_kept` and `n_dropped`, the numbers of features kept and
  dropped, and `rule`, the filter in words, such as
  `">= 10% of the sample in >= 4 samples"` or
  `"> 0 in >= 3 samples, total >= 0.005% of the table"`;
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

**All three thresholds are inclusive**: a feature exactly at one is
kept. The one exception is `detection = 0`, which means non-zero, so
that "present" needs no threshold. A feature is kept when it meets all
three.

|  |  |
|----|----|
| The filter | Here |
| at least 10% of the community in some sample | `detection = 0.1` |
| non-zero in at least 10% of the samples | `prevalence = 0.1` |
| at least 10% of the community in at least 4 samples | `detection = 0.1, prevalence = 4` |
| at least 5 reads in at least 3 samples | `detection = 5, prevalence = 3` |
| at least 0.1% in at least 5% of the samples | `detection = 0.001, prevalence = 0.05` |
| present in at least one sample (the features that are 0 everywhere dropped) | `filter_features(counts)` |
| singletons removed (a single read in the whole table) | `total = 2` |
| at least 10 reads in total and in at least 3 samples | `total = 10, prevalence = 3` |
| at least 0.005% of all the reads (Bokulich et al. 2013) | `total = 0.00005` |

For counts, which are whole numbers, "more than `x` reads" is
`detection = x + 1` (or `total = x + 1`), and "in more than `k` samples"
is `prevalence = k + 1`. For fractions, "more than" and "at least"
differ only for a value exactly at the threshold.

**Fractions of the table.** A fractional `total` is a share of the sum
of every value of `counts` (every feature, before any is dropped; `NA`
adds nothing): of all the reads, for counts. For a table of relative
abundances, whose total is the number of samples \\n\\, it is the
feature's mean relative abundance, so "proportions summing to more than
0.05 over the samples" is `total = 0.05 / n` there. For counts of
unequal depths, deep samples weigh more than they would in a mean of
shares, as in microViz and QIIME. For whole counts, a feature exactly at
a share (75 of 75,000 reads, at `total = 0.001`) is kept.

**Fractions of the samples.** `prevalence = p` asks for at least \\p \\
n\\ of the \\n\\ samples, that is \\\lceil p \\ n \rceil\\, with \\p \\
n\\ rounded to remove floating-point error, as
[`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
counts it: `prevalence = 0.1` of 30 samples asks for 3 (in floating
point, `0.1 * 30` is a little more than 3), and of 31 samples for 4.
Every sample counts in \\n\\, whatever its values. 100% of the samples
can't be given as a fraction (`1` is one sample): give the number of
samples.

**Fractions of the community.** A fractional `detection` is a share of
each sample's total over every feature of `counts`, before any is
dropped; a sample whose values are all 0 has no feature. A table of
relative abundances (each sample summing to 1) gives the same shares, so
a fraction works on it unchanged; a count (1 or more) can't be applied
to it.

**Two abundance thresholds.** One call has one `detection`. A filter
with two, as "more than 25 reads in at least one sample and present in
at least three samples", is two calls, each keeping the features that
meet its condition:
`filter_features(filter_features(counts, detection = 26), prevalence = 3)`.
A fractional `detection` or `total` depends on the features in the
table, so the call with one goes first.

**Within groups.** The filter treats the samples as one set. edgeR's
`filterByExpr(group = )` and DESeq2's vignette ask for as many samples
as the smallest group has: `prevalence = min(table(groups))`, a count.
"Present in at least 20% of the samples of at least one group" is
[`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)'
presence, which reads `detection` and `prevalence` by the same rule,
within each group:
`present <- attr(shared_features(counts, groups, prevalence = 0.2), "presence")`,
then `counts[, rowSums(present) > 0]` (samples in rows).

## Missing values

A value `NA` in `counts` counts as not detected, and adds nothing to its
sample's total. The returned table keeps it, and `"Other"` is `NA` in a
sample where a dropped feature is `NA`. Every sample counts in the
fraction `prevalence`, whatever its values. Infinite values are an
error.

## Compared with other packages

- microViz's `tax_filter()` reads its thresholds as here (a value below
  1 a fraction, inclusive):
  `min_prevalence = p, prev_detection_threshold = d, min_total_abundance = t`
  is `prevalence = p, detection = d, total = t`, on counts and (but
  `total`) with `use_counts = FALSE` on relative abundances;
  `min_sample_abundance = m` alone is `detection = m`. Its default,
  `prev_detection_threshold = 1` on counts, is the default here.
  `names_only = TRUE` is `value = "names"`.

- phyloseq's `filter_taxa()` with genefilter's `kOverA(k, A)` and
  `pOverA(p, A)` counts the values **above** `A`: for counts, they are
  `detection = A + 1` with `prevalence = k` or `p` (`pOverA()` leaves
  `NA`s out of the fraction's denominator; here every sample counts).
  `filter_taxa(prune = FALSE)` is `value = "logical"`.

- microbiome's `core_members(x, detection = d, prevalence = p)` is
  strict in both: for counts,
  `detection = d + 1, prevalence = floor(p * n) + 1` (samples). With
  `include.lowest = TRUE`, both are inclusive:
  `detection = d, prevalence = p` (for `d` above 0).

- QIIME 2's
  `feature-table filter-features --p-min-samples k --p-min-frequency f`
  is `prevalence = k, total = f`, and
  `filter-features-conditionally --p-abundance a --p-prevalence p` is
  `detection = a, prevalence = p` (for `p` below 1). QIIME 1's
  `filter_otus_from_otu_table.py --min_count_fraction f` (Bokulich et
  al.'s 0.00005) is `total = f`.

- edgeR's `filterByExpr(min.count, min.total.count = t)` asks for a
  total count of `t` (`total = t`) beside a CPM in the smallest group's
  number of samples (see `edger(filter = TRUE)`).

- phyloseq's `filter_taxa(x, function (x) sum(x) > t)` is
  `total = t + 1` on counts; its tutorial's
  `filter_taxa(x, function (x) mean(x) > 1e-5)` on relative abundances
  is `total = 1e-5` on them.

- ANCOM-BC's `prv_cut = p` is `prevalence = p`; its `lib_cut`, which
  drops samples, is `x[rowSums(x) >= lib_cut, ]` after the filter.

- [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  and
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
  read `detection` and `prevalence` by the same rule; only
  `prevalence`'s default differs (`0.5` there, at least half of the
  samples: a core needs a majority, where a filter keeps anything
  observed). The features `filter_features()` keeps are those
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  calls core with the same arguments, unless a sample's values are all 0
  ([`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  leaves such samples out of the count).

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

Bokulich, N. A., Subramanian, S., Faith, J. J., Gevers, D., Gordon, J.
I., Knight, R., Mills, D. A., & Caporaso, J. G. (2013).
Quality-filtering vastly improves diversity estimates from Illumina
amplicon sequencing. *Nature Methods*, 10(1), 57–59.
[doi:10.1038/nmeth.2276](https://doi.org/10.1038/nmeth.2276)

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

    # At least 30% of the community in some sample.
    filter_features(ex_counts, detection = 0.3)
#>        Streptococcus Bacteroides Corynebacterium Haemophilus
#> Saliva           162           2               0         180
#> Gums             793           4               0          87
#> Nose              22           2             498           2
#> Stool              1         611               1           1

    # Non-zero in at least 75% of the samples.
    filter_features(ex_counts, prevalence = 0.75)
#>        Streptococcus Bacteroides Haemophilus Propionibacterium Staphylococcus
#> Saliva           162           2         180                 1              0
#> Gums             793           4          87                 1              1
#> Nose              22           2           2               251            236
#> Stool              1         611           1                 0              1

    # At least 5% of the community in at least 2 samples.
    x <- filter_features(ex_counts, detection = 0.05, prevalence = 2)
    attr(x, 'rule')
#> [1] ">= 5% of the sample in >= 2 samples"

    # The same features, with the rest pooled: totals are kept.
    x <- filter_features(ex_counts, detection = 0.05, prevalence = 2, other = TRUE)
    all.equal(rowSums(x), rowSums(ex_counts))
#> [1] TRUE

    # Which features have at least 50 reads in at least 2 samples.
    filter_features(ex_counts, detection = 50, prevalence = 2, value = 'logical')
#>     Streptococcus       Bacteroides   Corynebacterium       Haemophilus 
#>              TRUE             FALSE             FALSE              TRUE 
#> Propionibacterium    Staphylococcus 
#>             FALSE             FALSE 

    # More than 200 reads in some sample, and present in all four:
    # two abundance thresholds, two calls.
    filter_features(filter_features(ex_counts, detection = 201), prevalence = 4)
#>        Streptococcus Bacteroides
#> Saliva           162           2
#> Gums             793           4
#> Nose              22           2
#> Stool              1         611

    # At least 250 reads in all (QIIME 2's --p-min-frequency 250).
    # total = 2 drops the singletons.
    filter_features(ex_counts, total = 250)
#>        Streptococcus Bacteroides Corynebacterium Haemophilus Propionibacterium
#> Saliva           162           2               0         180                 1
#> Gums             793           4               0          87                 1
#> Nose              22           2             498           2               251
#> Stool              1         611               1           1                 0

    # At least 10% of all the reads, and present in at least 3 samples
    # (Bokulich et al. 2013 used total = 0.00005, 0.005%).
    filter_features(ex_counts, total = 0.1, prevalence = 3)
#>        Streptococcus Bacteroides
#> Saliva           162           2
#> Gums             793           4
#> Nose              22           2
#> Stool              1         611

    # Proportions summing to more than 0.3 over the samples, in at least
    # 2 samples: on relative abundances, a share of the n samples' total.
    p <- ex_counts / rowSums(ex_counts)
    filter_features(p, total = 0.3 / nrow(p), prevalence = 2)
#>        Streptococcus Bacteroides Corynebacterium Haemophilus
#> Saliva   0.469565217 0.005797101     0.000000000 0.521739130
#> Gums     0.895033860 0.004514673     0.000000000 0.098194131
#> Nose     0.021760633 0.001978239     0.492581602 0.001978239
#> Stool    0.001626016 0.993495935     0.001626016 0.001626016

    # At least 30% of the community in at least half of the samples of
    # at least one group.
    groups  <- c('oral', 'oral', 'skin', 'gut')
    res     <- shared_features(ex_counts, groups, detection = 0.3, prevalence = 0.5)
    ex_counts[, rowSums(attr(res, 'presence')) > 0]
#>        Streptococcus Bacteroides Corynebacterium Haemophilus
#> Saliva           162           2               0         180
#> Gums             793           4               0          87
#> Nose              22           2             498           2
#> Stool              1         611               1           1

    # Samples as columns.
    filter_features(t(ex_counts), detection = 0.3, margin = 2)
#>                 Saliva Gums Nose Stool
#> Streptococcus      162  793   22     1
#> Bacteroides          2    4    2   611
#> Corynebacterium      0    0  498     1
#> Haemophilus        180   87    2     1
```
