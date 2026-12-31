# mieco Results

Every result that mieco returns has the class `mieco`, in front of the
class of what it is (a `matrix`, a `dist`, a `data.frame`, or none for a
list or a vector), and one attribute for mieco's own use, `.mieco`.
Everything else about a result is ordinary R: its values, its dimnames,
and the attributes that hold its other results (such as an ordination's
`eig`).

## Usage

``` r
is_mieco(x, kind = NULL)
```

## Arguments

- x:

  Any object.

- kind:

  `NULL`, or a kind (see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)):
  then `is_mieco()` also requires `x` to be of that kind.

## Value

`is_mieco()`: `TRUE` or `FALSE`.

## Details

`.mieco` is a plain named list.
[`print()`](https://rdrr.io/r/base/print.html) never shows it.

- `fn`: the name of the mieco function that made the result.

- `kind`: what the result is, most specific first, such as
  `c("permanova", "test")` or `c("deseq2", "da", "features")`; see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md).
  `is_mieco(x, "test")` tests for one.

- `title`: the title that
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html) give the result, unless
  `main` is given. It is the method's name, then " of " and the title of
  the result it was computed from, when that has one, such as
  `"Principal Coordinates Analysis of Bray-Curtis Dissimilarity"`. Every
  result has a title. Where the function gives none of its own, the
  title is the method's name (such as `"SIMPER"` or
  `"Rarefied Counts"`), and `auto_title` holds the same string:
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html) then give each plot or
  table a more specific title of their own (`"Volcano plot of DESeq2"`),
  and the results made from it don't take it into theirs. A title set by
  hand is always used.

- `auto_title`: the default title, as above, when `title` is one.

- `plots`: the plots that can draw the result, as the suffixes of
  mieco's `plot_*()` functions, the default first:
  `c("volcano", "ma", "rank")` means
  [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  See
  [`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md).

- `norm`: the normalizations and transformations that mieco applied to
  the counts behind the result, in order, such as `c("rarefy", "clr")`.
  mieco reads it to refuse a second transformation that would distort
  the data (see
  [mieco_norm](https://cmmr.github.io/mieco/reference/mieco_norm.md)).

- `history`: the mieco functions that built the result, in order, each
  with the arguments that were given a value other than the default.
  Tables, trees, metadata and other large objects are not kept, only
  their argument names (see **History** below).
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  writes a methods paragraph from it.

- Other values that only
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) reads, such
  as `clust` on a distance matrix made with `clust`.

## History

Each step of `history` is a list:

- `fn`: the function's name.

- `args`: the arguments given a value other than the default, when the
  value is small: `NULL`, a formula (kept as a string), or a vector of
  up to eight values.

- `omitted`: the names of the other arguments that were given (count
  tables, metadata, trees, one value per sample).

- `inputs`: for each further argument that was itself a mieco result
  (the second matrix of
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md), the
  ordination of
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)), that
  result's history. For a function that takes several tables as a list
  ([`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md),
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)), named
  by table: each table's history, when it has one.

- `tables`: for such a function, the tables' names.

- `levels`: for
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
  the levels of the ordered variable in the order tested: a list of one
  character vector, named by the variable.

- `split`: for a function run with `split` (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)),
  the column (`by`), the number of levels and of those tested
  (`n_levels`, `n_tested`), what the p-values were adjusted over
  (`adjust`) and how (`p_adjust`); for the result of one level, `by` and
  its `level`.

- `keys`: of the arguments that were taken from what a moxi file says of
  its samples, the keys that they came from, named by argument:
  `c(subjects = "subject_key")`. The columns are in `args`; and
  `key_defaults`, `TRUE`, says that this was turned on (see
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)).

The steps of the first argument that is a mieco result come first, so a
PCoA of Bray-Curtis distances of rarefied counts has three steps:
`rarefy`, `bray`, `pcoa`. The record follows a result only while mieco
makes it: passing it through another package usually gives a plain
object, and what is made from that starts a new history. An rbiom object
given as `counts` carries the record of its count table: the `.mieco`
attribute of `biom$counts`, which `rbiom::rarefy()` keeps from
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md), so a
result made from it continues that history. So does a moxi object
([`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md))
in which a matrix's `values` were replaced with a mieco result.

## Arithmetic and subsetting

Arithmetic on a distance matrix, such as `sqrt(d)` or `1 - d`, gives new
values, so the result loses its title and its `method` attribute (the
metric's ID), and plots as "Distances"; it keeps `clust` and `order`.
Arithmetic on other results gives plain values.

Rows of a data frame result taken with `[` are still the result, with
its `.mieco`. Anything else taken with `[` (columns of a data frame,
part of a matrix, a distance matrix or a vector) is a plain object,
without the class or the attribute. To title a result yourself, set
`attr(x, ".mieco")$title`, or give
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) a `main`.

## Examples

``` r
    d   <- bray(iris[, 1:4])
    ord <- pcoa(d)
    ord
#> # A matrix: 150 samples × 3 axes
#> # Principal Coordinates Analysis of Bray-Curtis Dissimilarity
#> # % of variance: 89.0, 9.3, 2.9
#>    PCoA1   PCoA2    PCoA3
#>  1 0.169 -0.0259 -0.00505
#>  2 0.171  0.0235  0.0308
#>  3 0.187 -0.0032  0.0322
#>  4 0.18   0.0113  0.0372
#>  5 0.176 -0.03   -0.00613
#>  6 0.136 -0.0398 -0.0431
#>  7 0.186 -0.0182  0.0156
#>  8 0.167 -0.0165  0.00287
#>  9 0.194  0.0406  0.0413
#> 10 0.171  0.011   0.0286
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, correction, constant
    class(ord)
#> [1] "mieco"  "matrix" "array" 
    str(attr(ord, '.mieco'))
#> List of 5
#>  $ fn     : chr "pcoa"
#>  $ kind   : chr "ord"
#>  $ title  : chr "Principal Coordinates Analysis of Bray-Curtis Dissimilarity"
#>  $ plots  : chr "scatter"
#>  $ history:List of 2
#>   ..$ :List of 2
#>   .. ..$ fn     : chr "bray"
#>   .. ..$ omitted: chr "counts"
#>   ..$ :List of 1
#>   .. ..$ fn: chr "pcoa"

    is_mieco(ord)
#> [1] TRUE
    is_mieco(ord, 'ord')
#> [1] TRUE

    # Arithmetic drops the title.
    attr(sqrt(d), '.mieco')$title
#> NULL

    # Your own title.
    attr(ord, '.mieco')$title <- 'Iris flowers'
    plot(ord, 'Species', iris)
```
