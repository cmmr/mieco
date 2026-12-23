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
#>               id
#> 1          capda
#> 2       capscale
#> 3          dbrda
#> 4  diffusion_map
#> 5         isomap
#> 6       largevis
#> 7            mds
#> 8           nmds
#> 9         pacmap
#> 10          pcoa
#> 11         phate
#> 12          tsne
#> 13          umap
#>                                                                   name design
#> 1             Discriminant Canonical Analysis of Principal Coordinates groups
#> 2                        Constrained Analysis of Principal Coordinates  model
#> 3                                   Distance-based Redundancy Analysis  model
#> 4                                                        Diffusion Map   none
#> 5                                            Isometric Feature Mapping   none
#> 6                                                             LargeVis   none
#> 7                                      Metric Multidimensional Scaling   none
#> 8                                  Non-metric Multidimensional Scaling   none
#> 9                           Pairwise Controlled Manifold Approximation   none
#> 10                                      Principal Coordinates Analysis   none
#> 11 Potential of Heat-diffusion for Affinity-based Trajectory Embedding   none
#> 12                         t-distributed Stochastic Neighbor Embedding   none
#> 13                       Uniform Manifold Approximation and Projection   none
#>        input continuous covariates blocked random cost draws cpus
#> 1  distances      FALSE      FALSE    TRUE   none  n^2  TRUE TRUE
#> 2  distances       TRUE       TRUE   FALSE   none  n^3 FALSE TRUE
#> 3  distances       TRUE       TRUE   FALSE   none  n^2 FALSE TRUE
#> 4  distances      FALSE      FALSE   FALSE   none    n FALSE TRUE
#> 5  distances      FALSE      FALSE   FALSE   none  n^2 FALSE TRUE
#> 6  distances      FALSE      FALSE   FALSE   none    n FALSE TRUE
#> 7  distances      FALSE      FALSE   FALSE   none  n^2  TRUE TRUE
#> 8  distances      FALSE      FALSE   FALSE   none  n^2  TRUE TRUE
#> 9  distances      FALSE      FALSE   FALSE   none    n FALSE TRUE
#> 10 distances      FALSE      FALSE   FALSE   none  n^2 FALSE TRUE
#> 11 distances      FALSE      FALSE   FALSE   none  n^3 FALSE TRUE
#> 12 distances      FALSE      FALSE   FALSE   none  n^2 FALSE TRUE
#> 13 distances      FALSE      FALSE   FALSE   none    n FALSE TRUE
#>                    citation        tier
#> 1              anderson2003    standard
#> 2              legendre1999    standard
#> 3  mcardle2001 legendre1999 recommended
#> 4               coifman2006  specialist
#> 5             tenenbaum2000  specialist
#> 6                  tang2016  specialist
#> 7                 leeuw1977    standard
#> 8               kruskal1964 recommended
#> 9                  wang2021  specialist
#> 10                gower1966 recommended
#> 11                 moon2019  specialist
#> 12               maaten2008    standard
#> 13              mcinnes2018    standard
#>                                                                                    use_when
#> 1          Find axes of distances that best separate known groups, and test the separation.
#> 2                         Run a constrained ordination of distances, as vegan's capscale().
#> 3             Show how much of the distances metadata explain, on axes constrained by them.
#> 4                Show samples along continuous trajectories, such as development over time.
#> 5           Show samples along a curved gradient, by distances along their neighbour graph.
#> 6  Show clusters in two dimensions as earlier work with LargeVis did; UMAP has replaced it.
#> 7                  Show samples with metric MDS (SMACOF), keeping the distances themselves.
#> 8        Show samples so that their rank order of distances is preserved, for any distance.
#> 9                  Show both local and global structure in two dimensions, for exploration.
#> 10                 Show samples in a few axes that preserve their beta diversity distances.
#> 11   Show branching trajectories and gradients in two dimensions, with noise smoothed away.
#> 12                  Show local clusters of samples in two dimensions, for exploration only.
#> 13              Show clusters and some global structure in two dimensions, for exploration.
#>     seed  tree added
#> 1   TRUE FALSE 0.1.0
#> 2  FALSE FALSE 0.1.0
#> 3  FALSE FALSE 0.1.0
#> 4  FALSE FALSE 0.1.0
#> 5  FALSE FALSE 0.1.0
#> 6   TRUE FALSE 0.1.0
#> 7   TRUE FALSE 0.1.0
#> 8   TRUE FALSE 0.1.0
#> 9   TRUE FALSE 0.1.0
#> 10 FALSE FALSE 0.1.0
#> 11 FALSE FALSE 0.1.0
#> 12  TRUE FALSE 0.1.0
#> 13  TRUE FALSE 0.1.0

    # Find the method for 'MDS'.
    m <- match_dist_ord('MDS')
    m$id
#> [1] "mds"
```
