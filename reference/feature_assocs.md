# Find and Browse Association Measures

Programmatic access to the list of association measures that
[`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
runs, and their associated functions.

## Usage

``` r
list_feature_assocs(
  val = c("data.frame", "list", "func", "id", "name"),
  nm = c(NA, "id", "name")
)

match_feature_assoc(method)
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

  The name of an association measure to search for. Supports partial
  matching. All non-alpha characters are ignored.

## Value

**`match_feature_assoc()`**

A `list` with the following elements.

- `name` : Measure name, e.g. `"SparCC Correlation"`

- `id` : Measure ID - also the name of the function, e.g. `"sparcc"`

- `kind` : `"similarity"` (larger means more associated) or
  `"dissimilarity"`.

- `lower`, `upper` : The range of its values.

- `fisher_z` : Whether its values are Pearson-type correlations, which
  [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  can compare with Fisher's \\z\\.

- `sparse` : Whether its zeros mean "no edge" (a selected graph).

- `strict` : Whether its own cutoff keeps \\\|r\| \>\\ the cutoff,
  rather than \\\ge\\.

- `func` : The function for this measure, e.g.
  [`mieco::sparcc`](https://cmmr.github.io/mieco/reference/sparcc.md)

- `params` : Formal args for `func`, e.g. `c("counts", "margin", ...)`

- `design`, `seed`, `tree`, `added` : As in
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)

**`list_feature_assocs()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by
  `match_feature_assoc()` (above).

- `val = "func"` : A list of functions.

- `val = "id"` : A character vector of measure IDs.

- `val = "name"` : A character vector of measure names.

If `nm` is set, then the names of the vector or list will be the measure
ID (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names
will be applied to the
[`rownames()`](https://rdrr.io/r/base/colnames.html) property of the
`data.frame`.

## Examples

``` r

    # A data.frame of all available measures.
    list_feature_assocs()
#>                   id                                 name design          kind
#> 1                vlr               Variance of Log Ratios   none dissimilarity
#> 2              rho_p              Proportionality (rho_p)   none    similarity
#> 3              phi_s              Proportionality (phi_s)   none dissimilarity
#> 4             sparcc                   SparCC Correlation   none    similarity
#> 5      spiec_easi_mb SPIEC-EASI (neighbourhood selection)   none    similarity
#> 6  spiec_easi_glasso         SPIEC-EASI (graphical lasso)   none    similarity
#> 7      secom_pearson                      SECOM (Pearson)   none    similarity
#> 8     secom_spearman                     SECOM (Spearman)   none    similarity
#> 9         secom_dcor         SECOM (distance correlation)   none    similarity
#> 10    assoc_spearman                 Spearman Correlation   none    similarity
#> 11     assoc_pearson                  Pearson Correlation   none    similarity
#>    lower upper fisher_z sparse strict       input continuous covariates blocked
#> 1      0   Inf    FALSE  FALSE  FALSE proportions      FALSE      FALSE   FALSE
#> 2     -1     1    FALSE  FALSE  FALSE proportions      FALSE      FALSE   FALSE
#> 3      0   Inf    FALSE  FALSE  FALSE proportions      FALSE      FALSE   FALSE
#> 4     -1     1     TRUE  FALSE  FALSE  abundances      FALSE      FALSE   FALSE
#> 5     -1     1    FALSE   TRUE  FALSE proportions      FALSE      FALSE   FALSE
#> 6     -1     1    FALSE   TRUE  FALSE proportions      FALSE      FALSE   FALSE
#> 7     -1     1     TRUE  FALSE   TRUE  abundances      FALSE      FALSE   FALSE
#> 8     -1     1    FALSE  FALSE   TRUE  abundances      FALSE      FALSE   FALSE
#> 9      0     1    FALSE  FALSE  FALSE  abundances      FALSE      FALSE   FALSE
#> 10    -1     1     TRUE  FALSE  FALSE proportions      FALSE      FALSE    TRUE
#> 11    -1     1     TRUE  FALSE  FALSE proportions      FALSE      FALSE    TRUE
#>    random  cost draws cpus                 citation        tier
#> 1    none n p^2 FALSE TRUE aitchison1986 lovell2015  specialist
#> 2    none n p^2 FALSE TRUE       erb2016 lovell2015    standard
#> 3    none n p^2 FALSE TRUE               lovell2015  specialist
#> 4    none n p^2  TRUE TRUE             friedman2012 recommended
#> 5    none n p^2 FALSE TRUE                kurtz2015 recommended
#> 6    none n p^3 FALSE TRUE                kurtz2015    standard
#> 7    none n p^2 FALSE TRUE                  lin2022    standard
#> 8    none n p^2 FALSE TRUE                  lin2022  specialist
#> 9    none n p^2  TRUE TRUE      lin2022 szekely2007  specialist
#> 10   none n p^2  TRUE TRUE             spearman1904    standard
#> 11   none n p^2  TRUE TRUE              pearson1896  specialist
#>                                                                                                    use_when
#> 1                                                 Measure how much each pair of features' log ratio varies.
#> 2                                Find features whose ratio stays constant across samples (proportionality).
#> 3                                                 Measure proportionality with the symmetric phi statistic.
#> 4                         Estimate correlations between features' underlying abundances from relative data.
#> 5                 Build a sparse network of direct associations between features (neighbourhood selection).
#> 6                                   Build a sparse network of direct associations with the graphical lasso.
#> 7                               Estimate correlations after removing each sample's sequencing bias (SECOM).
#> 8                                      Estimate rank correlations after removing sequencing biases (SECOM).
#> 9                    Detect nonlinear dependence between features after removing sequencing biases (SECOM).
#> 10 Build the common Spearman co-occurrence network, with a p-value for every pair (Hmisc's rcorr() recipe).
#> 11                Correlate features' clr-transformed values with Pearson's r and a p-value for every pair.
#>     seed  tree added
#> 1  FALSE FALSE 0.1.0
#> 2  FALSE FALSE 0.1.0
#> 3  FALSE FALSE 0.1.0
#> 4   TRUE FALSE 0.1.0
#> 5   TRUE FALSE 0.1.0
#> 6   TRUE FALSE 0.1.0
#> 7   TRUE FALSE 0.1.0
#> 8   TRUE FALSE 0.1.0
#> 9   TRUE FALSE 0.1.0
#> 10  TRUE FALSE 0.1.0
#> 11  TRUE FALSE 0.1.0

    # Find the measure for 'propr'.
    m <- match_feature_assoc('propr')
    m$id
#> [1] "rho_p"
```
