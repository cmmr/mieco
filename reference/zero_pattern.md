# Zero Patterns

Which combinations of zero features occur among the samples, how often
each occurs, and how often each feature is zero: a look at the zeros
before choosing a pseudocount or a
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
method.

## Usage

``` r
zero_pattern(counts, margin = 1L)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

## Value

An integer vector with one value per sample, its pattern's id, named by
the samples, a mieco result of kind `zero_pattern` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)). Pattern 1 is
the most frequent; patterns as frequent as each other are numbered by
their first sample. Attributes:

- `patterns`: a logical matrix, patterns \\\times\\ features, `TRUE`
  where the feature is zero, with the ids as row names;

- `n_samples`: the number of samples with each pattern;

- `zeros`: each feature's proportion of samples where it is zero, named;

- `n`, `D`: the numbers of samples and features.

[`print()`](https://rdrr.io/r/base/print.html) summarizes it, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
patterns with
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[zero_pattern_plots](https://cmmr.github.io/mieco/reference/zero_pattern_plots.md)).

## Details

A sample's **pattern** is the set of features that are zero in it. Two
samples share a pattern only when exactly the same features are zero in
both. Sparse tables are read without being made dense.

**Reading it.** Zeros come from two sources:

- **Count zeros**, features present but not sampled at the depth
  sequenced, are scattered: many patterns, each in few samples, with the
  rarest features zero most often. These are what
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  and pseudocounts are for.

- **Structural zeros**, features truly absent from some samples, come in
  blocks: a few frequent patterns where whole groups of features are
  zero together, often in the samples of one group. Replacing them
  invents abundances; test them as absent with
  [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)
  instead, or analyse the groups separately.

Microbiome tables are sparse enough that nearly every sample has a
pattern of its own. The patterns are then little use, but the features'
proportions of zeros (the top bars of the plot) still show which
features are rare, and filtering those out first leaves fewer zeros to
replace.

The `patterns` matrix has one row per pattern, so when every sample has
its own it is as large as the table, as a dense logical matrix.

zCompositions' `zPatterns()` (Palarea-Albaladejo & Martín-Fernández
2015) finds the same patterns and counts; its numbering of them isn't
documented, and may differ.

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

Palarea-Albaladejo, J., & Martín-Fernández, J. A. (2015). zCompositions
— R package for multivariate imputation of left-censored data under a
compositional approach. *Chemometrics and Intelligent Laboratory
Systems*, 143, 85–96.
[doi:10.1016/j.chemolab.2015.02.019](https://doi.org/10.1016/j.chemolab.2015.02.019)

## See also

[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
[`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md),
[`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md).

## Examples

``` r
    zp <- zero_pattern(ex_counts)
    zp
#> # 4 zero patterns among 4 samples and 6 features
#> # 3 features never zero, 0 always zero
#> # most frequent pattern (1): 1 sample, zeros in 'Corynebacterium', 'Staphylococcus'

    # The patterns, TRUE where a feature is zero
    attr(zp, 'patterns')[1:3, 1:5]
#>   Streptococcus Bacteroides Corynebacterium Haemophilus Propionibacterium
#> 1         FALSE       FALSE            TRUE       FALSE             FALSE
#> 2         FALSE       FALSE            TRUE       FALSE             FALSE
#> 3         FALSE       FALSE           FALSE       FALSE             FALSE

    plot(zp)

```
