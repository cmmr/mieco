# Find and Browse Count Table Ordination Methods

Programmatic access to the list of ordination methods that
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
runs, and their associated functions.

## Usage

``` r
list_count_ords(
  val = c("data.frame", "list", "func", "id", "name", "design"),
  nm = c(NA, "id", "name")
)

match_count_ord(method)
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

  The name of an ordination method to search for. Supports partial
  matching. All non-alpha characters are ignored.

## Value

**`match_count_ord()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"Principal Component Analysis"`

- `id` : Method ID - also the name of the function, e.g. `"pca"`

- `design` : What it takes of `groups` and `given`: `"none"`, `"groups"`
  or `"model"`; see
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)

- `func` : The function for this method, e.g.
  [`mieco::pca`](https://cmmr.github.io/mieco/reference/pca.md)

- `params` : Formal args for `func`, e.g. `c("counts", "margin", ...)`

- `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`

- `added` : The version of mieco that added it

**`list_count_ords()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_count_ord()`
  (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of method IDs.

- `val = "name"` : A character vector of method names.

- `val = "design"` : A character vector of each method's design.

If `nm` is set, then the names of the vector or list will be the method
ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r

    # A data.frame of all available methods.
    list_count_ords()
#>            id                                                   name design
#> 1          ca                                Correspondence Analysis   none
#> 2         cca                      Canonical Correspondence Analysis  model
#> 3       dpcoa                   Double Principal Coordinate Analysis   none
#> 4         lda                           Linear Discriminant Analysis groups
#> 5      oplsda Orthogonal Partial Least Squares Discriminant Analysis groups
#> 6         pca                           Principal Component Analysis   none
#> 7       plsda            Partial Least Squares Discriminant Analysis groups
#> 8         rda                                    Redundancy Analysis  model
#> 9        rpca                                   Robust Aitchison PCA   none
#> 10 rpca_phylo                      Phylogenetic Robust Aitchison PCA   none
#> 11     splsda     Sparse Partial Least Squares Discriminant Analysis groups
#>          input continuous covariates blocked random  cost draws cpus
#> 1   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 2   abundances       TRUE       TRUE   FALSE   none   n p  TRUE TRUE
#> 3   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 4   abundances      FALSE      FALSE   FALSE   none n p^2 FALSE TRUE
#> 5   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 6   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 7   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 8   abundances       TRUE       TRUE   FALSE   none   n p FALSE TRUE
#> 9  proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 10 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 11  abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#>         citation  seed  tree added
#> 1  greenacre2007 FALSE FALSE 0.1.0
#> 2      braak1986  TRUE FALSE 0.1.0
#> 3    pavoine2004 FALSE  TRUE 0.1.0
#> 4     fisher1936 FALSE FALSE 0.1.0
#> 5      trygg2002 FALSE FALSE 0.1.0
#> 6    pearson1901 FALSE FALSE 0.1.0
#> 7     barker2003 FALSE FALSE 0.1.0
#> 8        rao1964 FALSE FALSE 0.1.0
#> 9   martino2019a FALSE FALSE 0.1.0
#> 10   martino2022 FALSE  TRUE 0.1.0
#> 11       cao2011 FALSE FALSE 0.1.0

    # Find the method for 'prcomp'.
    m <- match_count_ord('prcomp')
    m$id
#> [1] "pca"
```
