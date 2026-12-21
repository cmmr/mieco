# Find and Browse Batch Correction Methods

Programmatic access to the list of batch correction methods that
[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
runs, and their associated functions.

## Usage

``` r
list_batch_corrections(
  val = c("data.frame", "list", "func", "id", "name"),
  nm = c(NA, "id", "name")
)

match_batch_correction(method)
```

## Arguments

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- method:

  The name of a batch correction method to search for. Supports partial
  matching. All non-alpha characters are ignored.

## Value

**`match_batch_correction()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"ComBat-seq"`

- `id` : Method ID, e.g. `"combat_seq"`

- `means` : What
  [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  shows (see
  [batch_plots](https://cmmr.github.io/mieco/reference/batch_plots.md)).

- `func` : The function for this method, e.g.
  [`mieco::combat_seq`](https://cmmr.github.io/mieco/reference/combat_seq.md)

- `params` : Formal args for `func`.

- `design`, `seed`, `tree`, `added` : As in
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)

**`list_batch_corrections()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by
  `match_batch_correction()` (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of method IDs.

- `val = "name"` : A character vector of method names.

If `nm` is set, then the names of the vector or list will be the method
ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r
    # A data.frame of all available methods.
    list_batch_corrections()
#>                id                     name design              means
#> 1         mmuphin MMUPHin Batch Correction  batch relative abundance
#> 2          combat                   ComBat  batch              value
#> 3      combat_seq               ComBat-seq  batch              count
#> 4          conqur                   ConQuR  batch              count
#> 5 percentile_norm Percentile Normalization  batch         percentile
#>         input continuous covariates blocked random cost draws cpus    citation
#> 1  abundances      FALSE      FALSE   FALSE   none  n p FALSE TRUE      ma2022
#> 2  abundances      FALSE      FALSE   FALSE   none  n p FALSE TRUE johnson2007
#> 3      counts      FALSE      FALSE   FALSE   none  n p FALSE TRUE   zhang2020
#> 4      counts      FALSE      FALSE   FALSE   none  n p FALSE TRUE    ling2022
#> 5 proportions      FALSE      FALSE   FALSE   none  n p FALSE TRUE gibbons2018
#>          tier
#> 1 recommended
#> 2    standard
#> 3    standard
#> 4 recommended
#> 5  specialist
#>                                                                                                                             use_when
#> 1                                          Remove study or batch effects from microbiome tables before pooling them (meta-analysis).
#> 2                                                   Remove batch effects from continuous values, such as log-transformed abundances.
#> 3                                                                   Remove batch effects from counts with a negative binomial model.
#> 4                                Remove batch effects from counts while keeping their zeros and distributions (quantile regression).
#> 5 Pool case-control studies without a model, as percentiles of each study's own controls, for a rank test of cases against controls.
#>    seed  tree added
#> 1 FALSE FALSE 0.1.0
#> 2 FALSE FALSE 0.1.0
#> 3  TRUE FALSE 0.1.0
#> 4  TRUE FALSE 0.1.0
#> 5  TRUE FALSE 0.1.0

    # Find the method for MMUPHin's adjust_batch().
    match_batch_correction('adjust_batch')$id
#> [1] "mmuphin"
```
