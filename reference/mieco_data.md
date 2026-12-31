# Summarize Data for mieco_check() and mieco_resolve()

Makes, from the data themselves, the summary of the data that
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
and
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
take as `data`: what a program that keeps its data elsewhere would send
as JSON.

## Usage

``` r
mieco_data(counts = NULL, data = NULL, tree = NULL)
```

## Arguments

- counts:

  A count table (samples in rows; or a phyloseq, rbiom,
  SummarizedExperiment or moxi object), or `NULL`.

- data:

  A data frame of sample metadata, or `NULL`. When its row names are the
  samples of `counts`, only those rows are described. rbiom's metadata
  (`biom$metadata`), whose samples are a column `.sample`, or an rbiom,
  phyloseq, SummarizedExperiment or moxi object, whose metadata it is,
  serve too, as for every function's `data`. Without `data`, such an
  object as `counts` gives its own metadata, as the functions take it
  when an argument names one of its columns.

- tree:

  A `phylo` tree of the features, or `NULL`: then the tree `counts`
  carries, if any.

## Value

A list with `columns` (named by column, each `class`, `"numeric"` or
`"categorical"`, and `n_missing`, the samples without a value; for a
categorical column, its `levels`, `n`, the samples of each, and
`factor`, whether it is a factor, whose levels have an order; for a
numeric one, `n_distinct`, its number of distinct values; and for a
column of categories or whole numbers that repeat, `constant`, the other
columns that are the same in all the samples of each of its values, such
as the treatment for a `subject` column: found in a time that grows with
the size of `data`, not with every pair of its columns), `n_samples`,
`features`, `n_features`, `tips` and `tree` (whether there is a tree),
`ranks` (the ranks of the taxonomy that a phyloseq, rbiom,
SummarizedExperiment or moxi `counts` holds, which `feature_groups` can
name), and `values`: what the table holds, `"counts"` (whole numbers),
`"proportions"` (each sample's values add up to 1) or `"abundances"`
(any other non-negative values); and, of a moxi object, `keys`: the
columns that hold the `subject`, the `time` and the `batch` of each
sample and the negative `controls`, as far as it says (see
[mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)).
Fields that can't be known from what is given are left out.

## See also

[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)

## Examples

``` r
    meta <- data.frame(
      row.names = rownames(ex_counts),
      site      = c('gut', 'gut', 'skin', NA) )
    str(mieco_data(ex_counts, meta, ex_tree))
#> List of 7
#>  $ columns   :List of 1
#>   ..$ site:List of 6
#>   .. ..$ class    : chr "categorical"
#>   .. ..$ levels   : chr [1:2] "gut" "skin"
#>   .. ..$ n        : num [1:2] 2 1
#>   .. ..$ n_missing: int 1
#>   .. ..$ factor   : logi FALSE
#>   .. ..$ constant : chr(0) 
#>  $ features  : chr [1:6] "Streptococcus" "Bacteroides" "Corynebacterium" "Haemophilus" ...
#>  $ tips      : chr [1:6] "Haemophilus" "Bacteroides" "Streptococcus" "Staphylococcus" ...
#>  $ n_samples : int 4
#>  $ n_features: int 6
#>  $ tree      : logi TRUE
#>  $ values    : chr "counts"
```
