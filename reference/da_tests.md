# Find and Browse Differential Abundance Methods

Programmatic access to the list of differential-abundance methods that
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) runs,
and their associated functions.

## Usage

``` r
list_da_tests(
  val = c("data.frame", "list", "func", "id", "name", "design"),
  nm = c(NA, "id", "name")
)

match_da_test(test)
```

## Arguments

- val:

  Sets the return value for this function call. See "Value" section
  below. Default: `"data.frame"`

- nm:

  What value to use for the names of the returned object. Default is
  `"id"` when `val` is `"list"` or `"func"`, otherwise the default is
  `NA` (no name).

- test:

  The name of a DA method to search for. Supports partial matching. All
  non-alpha characters are ignored.

## Value

**`match_da_test()`**

A `list` with the following elements.

- `name` : Method name, e.g. `"Welch t-test"`

- `id` : Method ID - also the name of the function, e.g. `"da_ttest"`

- `design` : `"groups"` (one grouping, given as `groups`) or `"model"`
  (a model: `groups` and `given`, or `formula`)

- `effect` : The result's column of effect sizes, e.g. `"log2_fc"`, or
  `NA` (ANCOM gives none)

- `base` : The base of the effect sizes' logs: `"e"`, `"2"`, or `"norm"`
  (natural logs for a log-ratio `norm`, no logs otherwise); `NA` without
  effect sizes

- `zero_free_ok` : Whether the method may be given a table with its
  zeros replaced
  ([`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)):
  `FALSE` for the methods that model counts

- `signed` : Whether the effect sizes have a direction, so that they
  rank the features for
  [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)
  and rank plots: `FALSE` for LEfSe's LDA scores (a magnitude, with the
  class in `enriched`) and for ANCOM

- `func` : The function for this method, e.g.
  [`mieco::da_ttest`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)

- `params` : Formal args for `func`, e.g. `c("counts", "groups", ...)`

- `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`

- `added` : The version of mieco that added it

**`list_da_tests()`**

The returned object's type and values are controlled with the `val` and
`nm` arguments.

- `val = "data.frame"` : The data.frame from which the below options are
  sourced.

- `val = "list"` : A list of objects as returned by `match_da_test()`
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
    list_da_tests()
#>                   id                                     name design
#> 1              ancom   Analysis of Composition of Microbiomes groups
#> 2            ancombc                                 ANCOM-BC  model
#> 3           ancombc2                                ANCOM-BC2  model
#> 4      dirmult_ttest             Dirichlet-Multinomial t-test groups
#> 5         dirmult_lm       Dirichlet-Multinomial Linear Model  model
#> 6        da_wilcoxon                   Wilcoxon Rank-Sum Test groups
#> 7           da_ttest                             Welch t-test groups
#> 8              da_lm                             Linear Model  model
#> 9          fastancom                                fastANCOM  model
#> 10             linda                                    LinDA  model
#> 11          maaslin2                                MaAsLin 2  model
#> 12          maaslin3                                MaAsLin 3  model
#> 13            deseq2                                   DESeq2  model
#> 14        deseq2_lrt             DESeq2 likelihood-ratio test  model
#> 15        limma_voom                               limma-voom  model
#> 16             limma                                    limma  model
#> 17             edger                                    edgeR  model
#> 18         edger_lrt              edgeR likelihood-ratio test  model
#> 19       edger_exact                         edgeR exact test groups
#> 20             lefse                                    LEfSe groups
#> 21 indicator_species               Indicator Species Analysis groups
#> 22     metagenomeseq metagenomeSeq (zero-inflated log-normal) groups
#> 23 metagenomeseq_zig   metagenomeSeq (zero-inflated Gaussian)  model
#>            effect base zero_free_ok signed       input continuous covariates
#> 1            <NA> <NA>         TRUE  FALSE proportions      FALSE      FALSE
#> 2          log_fc    e         TRUE   TRUE  abundances       TRUE       TRUE
#> 3          log_fc    e         TRUE   TRUE  abundances       TRUE       TRUE
#> 4         log2_fc    2        FALSE   TRUE      counts      FALSE      FALSE
#> 5        estimate    2        FALSE   TRUE      counts       TRUE       TRUE
#> 6     median_diff norm         TRUE   TRUE proportions      FALSE      FALSE
#> 7            diff norm         TRUE   TRUE proportions      FALSE      FALSE
#> 8        estimate norm         TRUE   TRUE proportions       TRUE       TRUE
#> 9         log2_fc    2         TRUE   TRUE proportions       TRUE       TRUE
#> 10        log2_fc    2         TRUE   TRUE  abundances       TRUE       TRUE
#> 11           coef    2         TRUE   TRUE proportions       TRUE       TRUE
#> 12 coef_abundance    2        FALSE   TRUE      counts       TRUE       TRUE
#> 13        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#> 14        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#> 15        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#> 16       estimate norm         TRUE   TRUE proportions       TRUE       TRUE
#> 17        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#> 18        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#> 19        log2_fc    2        FALSE   TRUE      counts      FALSE      FALSE
#> 20      lda_score <NA>         TRUE  FALSE  abundances      FALSE      FALSE
#> 21           stat <NA>        FALSE  FALSE      counts      FALSE      FALSE
#> 22         log_fc    e        FALSE   TRUE      counts      FALSE      FALSE
#> 23        log2_fc    2        FALSE   TRUE      counts       TRUE       TRUE
#>    blocked    random  cost draws cpus                    citation  seed  tree
#> 1    FALSE      none n p^2 FALSE TRUE                  mandal2015 FALSE FALSE
#> 2    FALSE      none   n p FALSE TRUE                     lin2020 FALSE FALSE
#> 3    FALSE      none   n p FALSE TRUE                     lin2024 FALSE FALSE
#> 4    FALSE      none   n p  TRUE TRUE fernandes2013 fernandes2014  TRUE FALSE
#> 5    FALSE intercept   n p  TRUE TRUE                mcgovern2026  TRUE FALSE
#> 6    FALSE      none   n p FALSE TRUE                             FALSE FALSE
#> 7    FALSE      none   n p FALSE TRUE                             FALSE FALSE
#> 8    FALSE    slopes   n p FALSE TRUE                             FALSE FALSE
#> 9    FALSE      none n p^2 FALSE TRUE                   zhou2022a FALSE FALSE
#> 10   FALSE intercept   n p FALSE TRUE                   zhou2022b FALSE FALSE
#> 11   FALSE intercept   n p FALSE TRUE                 mallick2021 FALSE FALSE
#> 12   FALSE intercept   n p  TRUE TRUE                 nickols2026  TRUE FALSE
#> 13   FALSE      none   n p FALSE TRUE                    love2014 FALSE FALSE
#> 14   FALSE      none   n p FALSE TRUE                    love2014 FALSE FALSE
#> 15   FALSE      none   n p FALSE TRUE                     law2014 FALSE FALSE
#> 16   FALSE      none   n p FALSE TRUE                   smyth2004 FALSE FALSE
#> 17   FALSE      none   n p FALSE TRUE                    chen2025 FALSE FALSE
#> 18   FALSE      none   n p FALSE TRUE                mccarthy2012 FALSE FALSE
#> 19   FALSE      none   n p FALSE TRUE                robinson2008 FALSE FALSE
#> 20   FALSE      none   n p  TRUE TRUE                  segata2011  TRUE FALSE
#> 21    TRUE      none   n p  TRUE TRUE   dufrene1997 decaceres2010  TRUE FALSE
#> 22   FALSE      none   n p FALSE TRUE                 paulson2013 FALSE FALSE
#> 23   FALSE      none   n p FALSE TRUE                 paulson2013 FALSE FALSE
#>    added
#> 1  0.1.0
#> 2  0.1.0
#> 3  0.1.0
#> 4  0.1.0
#> 5  0.1.0
#> 6  0.1.0
#> 7  0.1.0
#> 8  0.1.0
#> 9  0.1.0
#> 10 0.1.0
#> 11 0.1.0
#> 12 0.1.0
#> 13 0.1.0
#> 14 0.1.0
#> 15 0.1.0
#> 16 0.1.0
#> 17 0.1.0
#> 18 0.1.0
#> 19 0.1.0
#> 20 0.1.0
#> 21 0.1.0
#> 22 0.1.0
#> 23 0.1.0

    # Find the method for 'Mann-Whitney'.
    m <- match_da_test('Mann-Whitney')
    m$id
#> [1] "da_wilcoxon"
```
