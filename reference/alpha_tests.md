# Find and Browse Alpha Diversity Tests

Programmatic access to the list of tests of alpha diversity values that
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
runs, and their associated functions.

## Usage

``` r
list_alpha_tests(
  val = c("data.frame", "list", "func", "id", "name", "design", "groups"),
  nm = c(NA, "id", "name"),
  groups = NULL
)

match_alpha_test(test)
```

## Arguments

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- groups:

  Filter by the kind of variable the test takes: `"categorical"` or
  `"numeric"`. Default: `NULL` (no filtering).

- test:

  The name of a test to search for. Supports partial matching. All
  non-alpha characters are ignored.

## Value

**`match_alpha_test()`**

A `list` with the following elements.

- `name` : Test name, e.g. `"Kruskal-Wallis Test"`

- `id` : Test ID - also the name of the function, e.g. `"alpha_kruskal"`

- `design` : `"groups"` (one variable, given as `groups`) or `"model"`
  (a model: `groups` and `given`, or `formula`)

- `groups` : The kinds of variable the test takes, e.g. `"categorical"`,
  or `"categorical numeric"`.

- `func` : The function for this test, e.g.
  [`mieco::alpha_kruskal`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)

- `params` : Formal args for `func`, e.g.
  `c("x", "groups", "data", ...)`

- `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`

- `added` : The version of mieco that added it

**`list_alpha_tests()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_alpha_test()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of test IDs.

- `val = "name"` : A character vector of test names.

- `val = "design"` : A character vector of each test's design.

- `val = "groups"` : A character vector of the kinds of variable each
  test takes.

If `nm` is set, then the names of the vector or list will be the test ID
(`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r

    # A data.frame of all available tests.
    list_alpha_tests()
#>               id                               name design              groups
#> 1 alpha_wilcoxon             Wilcoxon Rank-Sum Test groups         categorical
#> 2  alpha_kruskal                Kruskal-Wallis Test groups         categorical
#> 3    alpha_ttest                       Welch t-test groups         categorical
#> 4       alpha_lm                       Linear Model  model categorical numeric
#> 5      alpha_cor                   Correlation Test groups             numeric
#> 6      alpha_gam         Generalized Additive Model  model categorical numeric
#> 7     alpha_clme Order-Restricted Trend Test (CLME)  model categorical numeric
#>    input continuous covariates blocked    random cost draws cpus
#> 1 values      FALSE      FALSE    TRUE      none    n FALSE TRUE
#> 2 values      FALSE      FALSE   FALSE      none    n FALSE TRUE
#> 3 values      FALSE      FALSE    TRUE      none    n FALSE TRUE
#> 4 values       TRUE       TRUE   FALSE    slopes    n FALSE TRUE
#> 5 values       TRUE      FALSE   FALSE      none    n FALSE TRUE
#> 6 values       TRUE       TRUE   FALSE intercept    n FALSE TRUE
#> 7 values       TRUE       TRUE   FALSE intercept    n  TRUE TRUE
#>                 citation        tier
#> 1          hollander2014 recommended
#> 2   kruskal1952 dunn1964 recommended
#> 3                           standard
#> 4         kuznetsova2017 recommended
#> 5                           standard
#> 6      wood2011 wood2017    standard
#> 7 jelsema2016 farnan2014  specialist
#>                                                                                                               use_when
#> 1                                               Compare alpha diversity between two groups without assuming normality.
#> 2                                       Compare alpha diversity among three or more groups without assuming normality.
#> 3                                                                     Compare mean alpha diversity between two groups.
#> 4                                      Model alpha diversity with several variables, covariates, or repeated measures.
#> 5                                                 Test whether alpha diversity rises or falls with a numeric variable.
#> 6          Fit smooth curves of alpha diversity over time or a gradient, their smoothness chosen from the data (mgcv).
#> 7 Test whether alpha diversity rises, falls or peaks across ordered groups, such as doses or stages (one-sided, CLME).
#>    seed  tree added
#> 1 FALSE FALSE 0.1.0
#> 2 FALSE FALSE 0.1.0
#> 3 FALSE FALSE 0.1.0
#> 4 FALSE FALSE 0.1.0
#> 5 FALSE FALSE 0.1.0
#> 6 FALSE FALSE 0.1.0
#> 7  TRUE FALSE 0.1.0

    # The tests of a numeric variable.
    list_alpha_tests(val = 'id', groups = 'numeric')
#> [1] "alpha_lm"   "alpha_cor"  "alpha_gam"  "alpha_clme"

    # Find the test for 'Mann-Whitney'.
    m <- match_alpha_test('Mann-Whitney')
    m$id
#> [1] "alpha_wilcoxon"
```
