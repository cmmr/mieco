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
#> 3         dca                      Detrended Correspondence Analysis   none
#> 4       dpcoa                   Double Principal Coordinate Analysis   none
#> 5         lda                           Linear Discriminant Analysis groups
#> 6      oplsda Orthogonal Partial Least Squares Discriminant Analysis groups
#> 7         pca                           Principal Component Analysis   none
#> 8       plsda            Partial Least Squares Discriminant Analysis groups
#> 9         rda                                    Redundancy Analysis  model
#> 10       rpca                                   Robust Aitchison PCA   none
#> 11 rpca_phylo                      Phylogenetic Robust Aitchison PCA   none
#> 12     splsda     Sparse Partial Least Squares Discriminant Analysis groups
#>          input continuous covariates blocked random  cost draws cpus
#> 1   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 2   abundances       TRUE       TRUE   FALSE   none   n p  TRUE TRUE
#> 3   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 4   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 5   abundances      FALSE      FALSE   FALSE   none n p^2 FALSE TRUE
#> 6   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 7   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 8   abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 9   abundances       TRUE       TRUE   FALSE   none   n p FALSE TRUE
#> 10 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 11 proportions      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#> 12  abundances      FALSE      FALSE   FALSE   none   n p FALSE TRUE
#>         citation        tier
#> 1  greenacre2007    standard
#> 2      braak1986    standard
#> 3       hill1980  specialist
#> 4    pavoine2004  specialist
#> 5     fisher1936    standard
#> 6      trygg2002  specialist
#> 7    pearson1901 recommended
#> 8     barker2003    standard
#> 9        rao1964 recommended
#> 10  martino2019a recommended
#> 11   martino2022  specialist
#> 12       cao2011    standard
#>                                                                                                use_when
#> 1                                          Show samples and features together along unimodal gradients.
#> 2                             Relate a count table to environmental variables along unimodal gradients.
#> 3                 Measure how long the main gradient is, to choose between linear and unimodal methods.
#> 4                       Show samples and phylogenetic lineages together (double principal coordinates).
#> 5  Find the linear combinations of features that best separate groups, with more samples than features.
#> 6                  Separate two groups with one predictive axis and remove variation unrelated to them.
#> 7    Show the main axes of variation in a transformed table, such as clr (Aitchison PCA), with biplots.
#> 8                             Find axes of the features that separate known groups, for classification.
#> 9                             Show how much of the table metadata explain, on axes constrained by them.
#> 10         Show compositional variation in sparse tables, with feature loadings (robust Aitchison PCA).
#> 11                                          Run robust Aitchison PCA on phylogenetically summed counts.
#> 12                                                Find a few features whose axes separate known groups.
#>     seed  tree added
#> 1  FALSE FALSE 0.1.0
#> 2   TRUE FALSE 0.1.0
#> 3  FALSE FALSE 0.1.0
#> 4  FALSE  TRUE 0.1.0
#> 5  FALSE FALSE 0.1.0
#> 6  FALSE FALSE 0.1.0
#> 7  FALSE FALSE 0.1.0
#> 8  FALSE FALSE 0.1.0
#> 9  FALSE FALSE 0.1.0
#> 10 FALSE FALSE 0.1.0
#> 11 FALSE  TRUE 0.1.0
#> 12 FALSE FALSE 0.1.0

    # Find the method for 'prcomp'.
    m <- match_count_ord('prcomp')
    m$id
#> [1] "pca"
```
