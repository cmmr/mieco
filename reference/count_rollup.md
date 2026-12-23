# Sum Features into Groups

Rolls a count table up to a higher level, such as from genera to phyla:
each group's count in a sample is the sum of the counts of its features
there. The groups become the features of the result, named after them.

## Usage

``` r
count_rollup(counts, feature_groups, margin = 1L, cpus = n_cpus())
```

## Arguments

- counts:

  A count table: a numeric matrix, a sparse matrix (`dgCMatrix`,
  `dgTMatrix`, `dgeMatrix` or slam's `simple_triplet_matrix`), or an
  object holding one (`phyloseq`, `rbiom`, `SummarizedExperiment`,
  `moxi`). Proportions and other values that only rescale each sample
  (see
  [mieco_norm](https://cmmr.github.io/mieco/reference/mieco_norm.md))
  can be summed as well as counts.

- feature_groups:

  Each feature's group, such as its phylum: a character, numeric, factor
  or logical vector with one value per feature, matched to the features
  by name when its values are named by every feature of `counts`, else
  by position. `NA` is the group `"Unassigned"`. Or, when `counts` is a
  phyloseq, rbiom, (Tree)SummarizedExperiment or moxi object with a
  taxonomy, the name of one of its ranks, such as `"Phylum"` (ignoring
  case). Required.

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

The summed table, with a feature for each group: the same class
(`matrix`, `dgCMatrix`, ...) as `counts`, with the same samples. A table
keeps its orientation (`margin`). An object (`rbiom`, `phyloseq`,
`SummarizedExperiment`, `moxi`) gives its summed count table with the
samples in rows, as every mieco function takes a table by default,
whichever way the object stores it: `bray(count_rollup(biom, "Genus"))`
needs no `margin`. The table doesn't carry the object's sample metadata:
give `data = biom` to the functions that read it. A base `matrix` has
the class `c("mieco", "matrix", "array")` and prints as a plain matrix;
every result carries the `.mieco` record of the table it was made from
(see
[mieco_norm](https://cmmr.github.io/mieco/reference/mieco_norm.md)), and
no tree.

## The groups

The groups are named by `feature_groups`' values and come in this order:

- a factor: its levels, all of them, so a level without features is a
  feature of zeros (use
  [`droplevels()`](https://rdrr.io/r/base/droplevels.html) to leave it
  out). For the order in which the groups first appear, give
  `factor(x, levels = unique(x))`;

- numbers: increasing, so `2` comes before `10`;

- anything else: alphabetical, ignoring case (as rbiom's `taxa_matrix()`
  orders its taxa; upper case first between two names that differ only
  in case), by the characters' codes, so the order is the same in every
  locale.

Features whose group is `NA` are summed into `"Unassigned"`: last, or in
its place if a value is `"Unassigned"` already. No counts are dropped,
so each sample keeps its total.

Each sum adds its features' values in the order of `counts`, so the
results are the same for any `cpus`. Missing values (`NA`) in `counts`
make their group's sum `NA` in that sample.

## Compared with other packages

This is the summing step of rbiom's `taxa_matrix()` (`taxa_rollup()` in
earlier rbiom), phyloseq's `tax_glom()`, mia's `agglomerateByRank()` and
microbiome's `aggregate_taxa()`, which read the groups from a taxonomy
table instead: give a column of that table as `feature_groups`. Some of
them also rename or drop unclassified taxa (rbiom's `unc`, phyloseq's
`NArm`). Here the names are used as given, and every feature is kept:
clean the names first if "uncultured" and the like should be pooled, or
set them to `NA`.

## See also

[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
which colours features by their `feature_groups` without summing them.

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

    phylum <- c(
      Haemophilus       = 'Proteobacteria',
      Bacteroides       = 'Bacteroidota',
      Streptococcus     = 'Firmicutes',
      Staphylococcus    = 'Firmicutes',
      Corynebacterium   = 'Actinobacteriota',
      Propionibacterium = 'Actinobacteriota' )

    # Matched to the genera by name.
    count_rollup(ex_counts, phylum)
#>        Actinobacteriota Bacteroidota Firmicutes Proteobacteria
#> Saliva                1            2        162            180
#> Gums                  1            4        794             87
#> Nose                749            2        258              2
#> Stool                 1          611          2              1

    # By position, with numbers as the groups.
    count_rollup(ex_counts, c(1, 2, 1, 2, 10, 10))
#>          1   2  10
#> Saliva 162 182   1
#> Gums   793  91   2
#> Nose   520   4 487
#> Stool    2 612   1

    # A factor sets the order, and NA is "Unassigned".
    fg <- factor(c('b', NA, 'a', 'b', 'a', 'c'), levels = c('c', 'b', 'a'))
    count_rollup(ex_counts, fg)
#>          c   b   a Unassigned
#> Saliva   0 342   1          2
#> Gums     1 880   1          4
#> Nose   236  24 749          2
#> Stool    1   2   1        611

    # Samples as columns.
    count_rollup(t(ex_counts), phylum, margin = 2)
#>                  Saliva Gums Nose Stool
#> Actinobacteriota      1    1  749     1
#> Bacteroidota          2    4    2   611
#> Firmicutes          162  794  258     2
#> Proteobacteria      180   87    2     1
```
