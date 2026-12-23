# Find and Browse the Wrappers and Their Methods

Programmatic access to mieco's wrapper functions, each of which runs any
of a family of methods by name, and to the methods of each. A package
that builds on mieco can ask the installed version what it offers rather
than keep its own list, so that a method added to mieco is available to
it without a change to its code.

## Usage

``` r
list_wrappers()

list_methods(wrapper)
```

## Arguments

- wrapper:

  The name of a wrapper function, such as `"dist_ord"`: one of
  `list_wrappers()$wrapper`.

## Value

**`list_wrappers()`**

A data.frame with a row per wrapper.

- `wrapper` : The wrapper function's name, e.g. `"da_test"`

- `input` : Its first argument: `"counts"` (a count table), `"dm"`
  (distances), or `"x"` (alpha diversity values)

- `selector` : The argument that names the method: `"method"`, `"test"`,
  `"metric"`, or `"norm"`

- `design` : Whether it takes `groups`, `data` and `given`, as described
  below

- `result` : The kind every method's result has (see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md))

- `lister`, `matcher` : The functions that list its methods and find one
  by name

**`list_methods()`**

A data.frame with a row per method of `wrapper`: what its `lister`
returns (with the columns below added, for `alpha_div`, `beta_div` and
`normalize`). For every wrapper it has these columns, with the wrapper's
own columns between `design` and `seed`.

- `id` : The value to give the wrapper, e.g. `"pcoa"`

- `name` : The method's name, for display

- `design` : What the method needs to know about the samples (below)

- `seed` : Whether its result depends on `seed`

- `tree` : Whether it takes a phylogenetic `tree`

- `added` : The version of mieco that added it

Before `seed`, every lister (and
[`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)
and [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md))
also has these columns, for a program that offers the methods:

- `input` : What values the method takes: `"counts"` (whole-number
  counts only), `"abundances"` (any non-negative values, read as they
  are), `"proportions"` (any non-negative values, of which only each
  sample's relative abundances matter), `"absolute"` (absolute
  abundances, whose totals matter), `"distances"` or `"values"` (alpha
  diversity values). It generalises
  [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)'s
  `int_only` and
  [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)'s
  `zero_free_ok`.

- `continuous` : Whether it takes a numeric variable to test or
  constrain by, as well as groups

- `covariates` : Whether it adjusts for covariates (`given`)

- `blocked` : Whether it takes blocks of samples (`strata`, or
  `subjects`)

- `random` : The random effects its `formula` may have: `"none"`,
  `"intercept"` or `"slopes"`

- `cost` : How its run time grows with the samples (n) and the features
  (p), such as `"n^2 p"`, measured at sizes up to a few thousand

- `draws` : Whether its run time also grows with permutations, draws or
  bootstraps

- `cpus` : Whether it takes `cpus`

- `citation` : Keys of its references in
  [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md),
  space separated (empty for textbook statistics)

- `tier` : Where to start, for a newcomer: `"recommended"` (a good first
  choice, widely used and well understood), `"standard"` (established,
  for when its particular property is wanted) or `"specialist"` (for a
  particular question, or for comparison with other software and older
  studies)

- `use_when` : One plain sentence on what the method is for

## Details

**The design: `groups`, `data` and `given`**

[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
and [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
share one way to describe the samples, with column names of `data` and
no formula:

`wrapper(input, method, groups = NULL, data = NULL, given = NULL, ..., formula = NULL)`

A method's `design` says which of them it takes.

- `"none"` : Neither `groups` nor `given`; e.g. `pcoa`.

- `"groups"` : One variable, as `groups`: the name of a column of
  `data`, or a vector with one value per sample. No `given`; e.g.
  `plsda`, `anosim`, `da_wilcoxon`.

- `"model"` : One or more columns as `groups`, and columns to adjust for
  as `given`; e.g. `dbrda`, `permanova`, `linda`.
  `groups = c('ph', 'site'), given = 'batch'` is the formula
  `~ ph + site + Condition(batch)` for an ordination or
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  and `~ ph + site + batch` with `term = 'ph'` for a model of
  differential abundance or alpha diversity. For
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
  `given` are its covariates, and for
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)
  the distances (or the column) to control for, which it requires.
  Interactions and transformations need a formula, which the wrappers
  take by name, as `formula = ~ ph * site`, instead of `given`.

- `"batch"` :
  [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)'s
  methods: `batch`, and a `formula` of the covariates to keep.

**What stays the same between versions**

A method's `id` is not renamed or removed without a deprecation cycle,
and neither are the columns above or the wrappers' arguments. Methods
and columns may be added, and `name` may change: use `id` in code and
`name` for display. Every result of a wrapper is of the kind in
`list_wrappers()$result`: `is_mieco(x, "test")`.

## See also

[`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md),
[`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md),
[`list_dist_tests()`](https://cmmr.github.io/mieco/reference/dist_tests.md),
[`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md),
[`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md),
[`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md),
[`list_zero_replacements()`](https://cmmr.github.io/mieco/reference/zero_replacements.md),
[`list_batch_corrections()`](https://cmmr.github.io/mieco/reference/batch_corrections.md),
[`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md),
[`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)

## Examples

``` r

    list_wrappers()
#>          wrapper  input selector design     result                 lister
#> 1      alpha_div counts   metric  FALSE      alpha           list_metrics
#> 2       beta_div counts   metric  FALSE       dist           list_metrics
#> 3      normalize counts     norm  FALSE      table             list_norms
#> 4  replace_zeros counts   method  FALSE      table list_zero_replacements
#> 5  batch_correct counts   method  FALSE      batch list_batch_corrections
#> 6  feature_assoc counts   method  FALSE       dist    list_feature_assocs
#> 7       dist_ord     dm   method   TRUE        ord         list_dist_ords
#> 8      count_ord counts   method   TRUE        ord        list_count_ords
#> 9      dist_test     dm     test   TRUE       test        list_dist_tests
#> 10    alpha_test      x     test   TRUE alpha_test       list_alpha_tests
#> 11       da_test counts     test   TRUE         da          list_da_tests
#>                   matcher
#> 1            match_metric
#> 2            match_metric
#> 3              match_norm
#> 4  match_zero_replacement
#> 5  match_batch_correction
#> 6     match_feature_assoc
#> 7          match_dist_ord
#> 8         match_count_ord
#> 9         match_dist_test
#> 10       match_alpha_test
#> 11          match_da_test

    # The ordinations of a count table, and what each needs.
    list_methods('count_ord')[, c('id', 'design', 'tree')]
#>            id design  tree
#> 1          ca   none FALSE
#> 2         cca  model FALSE
#> 3         dca   none FALSE
#> 4       dpcoa   none  TRUE
#> 5         lda groups FALSE
#> 6      oplsda groups FALSE
#> 7         pca   none FALSE
#> 8       plsda groups FALSE
#> 9         rda  model FALSE
#> 10       rpca   none FALSE
#> 11 rpca_phylo   none  TRUE
#> 12     splsda groups FALSE

    # Run every distance test that takes a model, the same way.
    dm   <- bray(ex_counts)
    meta <- data.frame(
      row.names = rownames(ex_counts),
      depth     = rowSums(ex_counts),
      evenness  = simpson(ex_counts) )
    tests <- list_methods('dist_test')
    ids   <- setdiff(tests$id[tests$design == 'model'], 'mantel_partial')
    lapply(ids, function (id) {
      dist_test(dm, id, 'depth', meta, given = 'evenness', seed = 1)$p_value })
#> [[1]]
#> [1] 0.7511478
#> 
#> [[2]]
#> [1] 0.757
#> 
```
