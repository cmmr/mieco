# Find and Browse the Normalizations

Programmatic access to the transformations that `norm` names, in
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md) and
in every function with a `norm` argument.

## Usage

``` r
list_norms(
  val = c("data.frame", "list", "id", "name"),
  nm = c(NA, "id", "name"),
  kind = NULL
)

match_norm(norm)
```

## Arguments

- val:

  Sets the return value for `list_norms()`. One of `"data.frame"` (the
  default), `"list"`, `"id"`, or `"name"`.

- nm:

  What value to use for the names of the returned object: `NA` (no
  names), `"id"`, or `"name"`. Default: `"id"` when `val = "list"`,
  otherwise `NA`.

- kind:

  Limit `list_norms()` to one kind of normalization: `"scaling"`,
  `"presence"`, `"log_ratio"`, `"size_factor"`, or `"none"`. Default:
  `NULL` (all).

- norm:

  The name of a normalization to search for. Supports partial matching
  and is not case sensitive.

## Value

**`match_norm()`**

A `list` with the following elements.

- `id` : Its ID, the value `norm` takes, e.g. `"clr"`

- `name` : The normalization's name, e.g. `"Centered Log Ratio"`

- `kind` : `"scaling"` (each sample's values divided by one number),
  `"presence"`, `"log_ratio"`, `"size_factor"` (each sample's counts
  divided by a library-size factor; see
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)),
  or `"none"`

- `pseudocount` : Whether it uses `pseudocount`

- `dense` : Whether zeros get a value, so that a sparse table becomes
  dense

**`list_norms()`**

- `val = "data.frame"` : A data.frame with the columns above.

- `val = "list"` : A list of objects as returned by `match_norm()`.

- `val = "id"` : A character vector of IDs.

- `val = "name"` : A character vector of names.

Not every function takes every normalization: each function's `norm`
argument says which it accepts, and
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
takes all but `"none"`.

## See also

[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)

## Examples

``` r

    # A data.frame of all the normalizations.
    list_norms()
#>               id                                name        kind pseudocount
#> 1           none                                None        none       FALSE
#> 2        percent                  Relative Abundance     scaling       FALSE
#> 3          chord                               Chord     scaling       FALSE
#> 4      hellinger                           Hellinger     scaling       FALSE
#> 5         binary                    Presence/Absence    presence       FALSE
#> 6            clr                  Centered Log Ratio   log_ratio        TRUE
#> 7           rclr           Robust Centered Log Ratio   log_ratio       FALSE
#> 8            log              Log Relative Abundance   log_ratio        TRUE
#> 9          chisq                          Chi-Square     scaling       FALSE
#> 10           css              Cumulative Sum Scaling size_factor       FALSE
#> 11           tmm            Trimmed Mean of M-values size_factor       FALSE
#> 12           rle             Relative Log Expression size_factor       FALSE
#> 13 rle_poscounts Relative Log Expression (poscounts) size_factor       FALSE
#> 14          gmpr   Geometric Mean of Pairwise Ratios size_factor       FALSE
#>    dense       input continuous covariates blocked random  cost draws  cpus
#> 1  FALSE        <NA>      FALSE      FALSE   FALSE   none  <NA> FALSE FALSE
#> 2  FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 3  FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 4  FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 5  FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 6   TRUE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 7  FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 8   TRUE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 9  FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 10 FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 11 FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 12 FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 13 FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE FALSE
#> 14 FALSE  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE FALSE
#>         citation
#> 1               
#> 2               
#> 3     orloci1967
#> 4        rao1995
#> 5               
#> 6  aitchison1986
#> 7   martino2019a
#> 8               
#> 9   legendre2001
#> 10   paulson2013
#> 11 robinson2010b
#> 12    anders2010
#> 13      love2014
#> 14      chen2018

    # The log-ratio ones.
    list_norms('id', kind = 'log_ratio')
#> [1] "clr"  "rclr" "log" 

    # Find one by another name.
    match_norm('TSS')$id
#> [1] "percent"
```
