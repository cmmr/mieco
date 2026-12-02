# Find and Browse Distance-based Ordination Methods

Programmatic access to the list of ordination methods that
[`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) runs,
and their associated functions.

## Usage

``` r
list_dist_ords(
  val = c("data.frame", "list", "func", "id", "name", "design"),
  nm = c(NA, "id", "name")
)

match_dist_ord(method)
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

**`match_dist_ord()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"Principal Coordinates Analysis"`

- `id` : Method ID - also the name of the function, e.g. `"pcoa"`

- `design` : What it takes of `groups` and `given`: `"none"`, `"groups"`
  or `"model"`; see
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)

- `func` : The function for this method, e.g.
  [`mieco::pcoa`](https://cmmr.github.io/mieco/reference/pcoa.md)

- `params` : Formal args for `func`, e.g. `c("dm", "n_axes", "cpus")`

- `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`

- `added` : The version of mieco that added it

**`list_dist_ords()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_dist_ord()`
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
    list_dist_ords()
#>               id                                                     name
#> 1          capda Discriminant Canonical Analysis of Principal Coordinates
#> 2       capscale            Constrained Analysis of Principal Coordinates
#> 3          dbrda                       Distance-based Redundancy Analysis
#> 4  diffusion_map                                            Diffusion Map
#> 5         isomap                                Isometric Feature Mapping
#> 6            mds                          Metric Multidimensional Scaling
#> 7           nmds                      Non-metric Multidimensional Scaling
#> 8         pacmap               Pairwise Controlled Manifold Approximation
#> 9           pcoa                           Principal Coordinates Analysis
#> 10          tsne              t-distributed Stochastic Neighbor Embedding
#> 11          umap            Uniform Manifold Approximation and Projection
#>    design  seed  tree added
#> 1  groups  TRUE FALSE 0.1.0
#> 2   model FALSE FALSE 0.1.0
#> 3   model FALSE FALSE 0.1.0
#> 4    none FALSE FALSE 0.1.0
#> 5    none FALSE FALSE 0.1.0
#> 6    none  TRUE FALSE 0.1.0
#> 7    none  TRUE FALSE 0.1.0
#> 8    none  TRUE FALSE 0.1.0
#> 9    none FALSE FALSE 0.1.0
#> 10   none  TRUE FALSE 0.1.0
#> 11   none  TRUE FALSE 0.1.0

    # Find the method for 'MDS'.
    m <- match_dist_ord('MDS')
    m$id
#> [1] "mds"
```
