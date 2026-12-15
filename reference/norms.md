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

- `negative` : Whether it can give negative values (`'clr'`, `'rclr'`
  and `'log'`), which the metrics for abundances (see
  [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)'s
  `values`) can't take

**`list_norms()`**

- `val = "data.frame"` : A data.frame with the columns above.

- `val = "list"` : A list of objects as returned by `match_norm()`.

- `val = "id"` : A character vector of IDs.

- `val = "name"` : A character vector of names.

Not every function takes every normalization: each function's `norm`
argument says which it accepts, as do its choices in
[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md).
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
takes them all.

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
#>    dense negative       input continuous covariates blocked random  cost draws
#> 1  FALSE    FALSE        <NA>      FALSE      FALSE   FALSE   none  <NA> FALSE
#> 2  FALSE    FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 3  FALSE    FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 4  FALSE    FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 5  FALSE    FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 6   TRUE     TRUE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 7  FALSE     TRUE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 8   TRUE     TRUE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 9  FALSE    FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE
#> 10 FALSE    FALSE proportions      FALSE      FALSE   FALSE   none   n p FALSE
#> 11 FALSE    FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE
#> 12 FALSE    FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE
#> 13 FALSE    FALSE  abundances      FALSE      FALSE   FALSE   none   n p FALSE
#> 14 FALSE    FALSE  abundances      FALSE      FALSE   FALSE   none n^2 p FALSE
#>     cpus      citation        tier
#> 1  FALSE                      <NA>
#> 2  FALSE               recommended
#> 3  FALSE    orloci1967    standard
#> 4  FALSE       rao1995    standard
#> 5  FALSE                  standard
#> 6  FALSE aitchison1986 recommended
#> 7  FALSE  martino2019a    standard
#> 8  FALSE                  standard
#> 9  FALSE  legendre2001  specialist
#> 10 FALSE   paulson2013    standard
#> 11 FALSE robinson2010b    standard
#> 12 FALSE    anders2010    standard
#> 13 FALSE      love2014    standard
#> 14 FALSE      chen2018  specialist
#>                                                                                                  use_when
#> 1                                                                                                    <NA>
#> 2                   Turn counts into relative abundances, so samples of different depths can be compared.
#> 3                                                 Scale each sample to unit length before linear methods.
#> 4                      Take square roots of relative abundances before linear methods such as PCA or RDA.
#> 5                                                                  Reduce counts to presence and absence.
#> 6                             Take centred log ratios, the standard transform for compositional analyses.
#> 7  Take centred log ratios of the non-zero values only, for sparse tables (as robust Aitchison PCA does).
#> 8                                         Take logs of relative abundances, with a pseudocount for zeros.
#> 9                 Apply the chi-square transform, so Euclidean methods reproduce correspondence analysis.
#> 10            Scale samples by cumulative-sum scaling (metagenomeSeq), robust to a few dominant features.
#> 11                                            Scale samples by trimmed means of log ratios (edgeR's TMM).
#> 12                 Scale samples by DESeq2's median of ratios, when no feature has zeros in every sample.
#> 13                Scale samples by DESeq2's median of ratios over positive counts, which tolerates zeros.
#> 14        Scale samples by geometric means of pairwise ratios, designed for zero-heavy microbiome tables.

    # The log-ratio ones.
    list_norms('id', kind = 'log_ratio')
#> [1] "clr"  "rclr" "log" 

    # Find one by another name.
    match_norm('TSS')$id
#> [1] "percent"
```
