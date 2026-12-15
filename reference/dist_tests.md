# Find and Browse Distance Tests

Programmatic access to the list of available statistical tests of a
distance matrix, and their associated functions.

## Usage

``` r
list_dist_tests(
  val = c("data.frame", "list", "func", "id", "name", "design", "groups"),
  nm = c(NA, "id", "name"),
  groups = NULL
)

match_dist_test(test, groups = NULL)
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

**`match_dist_test()`**

A `list` with the following elements.

- `name` : Test name, e.g. `"Multi-Response Permutation Procedure"`

- `id` : Test ID - also the name of the function, e.g. `"mrpp"`

- `design` : `"groups"` (one variable, as `groups`) or `"model"` (also
  takes `given`); see
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)

- `groups` : The kinds of variable the test takes, e.g. `"categorical"`,
  or `"categorical numeric"`.

- `func` : The function for this test, e.g.
  [`mieco::mrpp`](https://cmmr.github.io/mieco/reference/mrpp.md)

- `params` : Formal args for `func`, e.g.
  `c("dm", "groups", "data", ...)`

- `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`

- `added` : The version of mieco that added it

**`list_dist_tests()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_dist_test()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of test IDs.

- `val = "name"` : A character vector of test names.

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
    list_dist_tests()
#>               id                                                name design
#> 1         anosim                            Analysis of Similarities groups
#> 2         mantel                                         Mantel Test groups
#> 3 mantel_partial                                 Partial Mantel Test  model
#> 4         mirkat Microbiome Regression-based Kernel Association Test  model
#> 5           mrpp                Multi-Response Permutation Procedure groups
#> 6      permanova     Permutational Multivariate Analysis of Variance  model
#> 7       permdisp             Homogeneity of Multivariate Dispersions groups
#>                groups     input continuous covariates blocked random cost draws
#> 1         categorical distances      FALSE      FALSE    TRUE   none  n^2  TRUE
#> 2             numeric distances       TRUE      FALSE    TRUE   none  n^2  TRUE
#> 3             numeric distances       TRUE       TRUE    TRUE   none  n^2  TRUE
#> 4 categorical numeric distances       TRUE       TRUE    TRUE   none  n^3  TRUE
#> 5         categorical distances      FALSE      FALSE    TRUE   none  n^2  TRUE
#> 6 categorical numeric distances       TRUE       TRUE    TRUE   none  n^2  TRUE
#> 7         categorical distances      FALSE      FALSE    TRUE   none  n^2  TRUE
#>   cpus                 citation        tier
#> 1 TRUE              clarke1993a    standard
#> 2 TRUE               mantel1967    standard
#> 3 TRUE               smouse1986    standard
#> 4 TRUE                 zhao2015  specialist
#> 5 TRUE               mielke1976    standard
#> 6 TRUE anderson2001 mcardle2001 recommended
#> 7 TRUE            anderson2006a recommended
#>                                                                                                use_when
#> 1                         Test whether distances within groups are smaller than between them, by ranks.
#> 2        Test whether two distance matrices are correlated, such as community and geographic distances.
#> 3                   Test a correlation between distances while controlling for a third distance matrix.
#> 4 Test an outcome against several distance matrices at once, with covariates (kernel association test).
#> 5                 Test whether groups are more homogeneous than random, by mean within-group distances.
#> 6                               Test whether groups or variables explain differences in beta diversity.
#> 7          Test whether groups differ in how spread out their samples are, to read PERMANOVA correctly.
#>   seed  tree added
#> 1 TRUE FALSE 0.1.0
#> 2 TRUE FALSE 0.1.0
#> 3 TRUE FALSE 0.1.0
#> 4 TRUE FALSE 0.1.0
#> 5 TRUE FALSE 0.1.0
#> 6 TRUE FALSE 0.1.0
#> 7 TRUE FALSE 0.1.0

    # The tests of a numeric variable.
    list_dist_tests(val = 'id', groups = 'numeric')
#> [1] "mantel"         "mantel_partial" "mirkat"         "permanova"     

    # Find the test for 'adonis2'.
    m <- match_dist_test('adonis2')
    m$id
#> [1] "permanova"
```
