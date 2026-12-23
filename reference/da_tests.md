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
  (natural logs for a log-ratio `norm`, no logs otherwise); `"logit"`
  for log odds ratios
  ([`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md));
  `NA` without effect sizes

- `zero_free_ok` : Whether the method may be given a table with its
  zeros replaced
  ([`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)):
  `FALSE` for the methods that model counts

- `signed` : Whether the effect sizes have a direction, so that they
  rank the features for
  [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)
  and rank plots: `FALSE` for LEfSe's LDA scores (a magnitude, with the
  class in `enriched`) and for ANCOM

- `settings` : The method's settings that
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  can vary, e.g. `"pseudocount, zeros, norm"`, or `NA` for none

- `default_settings` : Those it varies when the call varies none, e.g.
  `"pseudocount, zeros"`

- `setting_values` : The values each setting is varied over, when the
  call varies none or gives the setting `TRUE`, e.g.
  `"pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl"`, or `NA`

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
#> 24           corncob                                  corncob  model
#> 25            rademu                                   radEmu  model
#>            effect  base zero_free_ok signed                           settings
#> 1            <NA>  <NA>         TRUE  FALSE                 pseudocount, zeros
#> 2          log_fc     e         TRUE   TRUE                 pseudocount, zeros
#> 3          log_fc     e         TRUE   TRUE                 pseudocount, zeros
#> 4         log2_fc     2        FALSE   TRUE              scale_sd, pseudocount
#> 5        estimate     2        FALSE   TRUE scale_sd, pseudocount, scale_model
#> 6     median_diff  norm         TRUE   TRUE           pseudocount, zeros, norm
#> 7            diff  norm         TRUE   TRUE           pseudocount, zeros, norm
#> 8        estimate  norm         TRUE   TRUE           pseudocount, zeros, norm
#> 9         log2_fc     2         TRUE   TRUE                 pseudocount, zeros
#> 10        log2_fc     2         TRUE   TRUE  zero_handling, zeros, pseudocount
#> 11           coef     2         TRUE   TRUE             norm, zeros, transform
#> 12 coef_abundance     2        FALSE   TRUE                               norm
#> 13        log2_fc     2        FALSE   TRUE                     norm, fit_type
#> 14        log2_fc     2        FALSE   TRUE                     norm, fit_type
#> 15        log2_fc     2        FALSE   TRUE                               norm
#> 16       estimate  norm         TRUE   TRUE           pseudocount, zeros, norm
#> 17        log2_fc     2        FALSE   TRUE                               norm
#> 18        log2_fc     2        FALSE   TRUE                               norm
#> 19        log2_fc     2        FALSE   TRUE                               norm
#> 20      lda_score  <NA>         TRUE  FALSE                              zeros
#> 21           stat  <NA>        FALSE  FALSE                               <NA>
#> 22         log_fc     e        FALSE   TRUE                               norm
#> 23        log2_fc     2        FALSE   TRUE                               <NA>
#> 24       estimate logit        FALSE   TRUE                        phi_formula
#> 25       estimate     e        FALSE   TRUE                   constraint_param
#>        default_settings
#> 1    pseudocount, zeros
#> 2           pseudocount
#> 3           pseudocount
#> 4              scale_sd
#> 5              scale_sd
#> 6    pseudocount, zeros
#> 7    pseudocount, zeros
#> 8    pseudocount, zeros
#> 9    pseudocount, zeros
#> 10 zero_handling, zeros
#> 11          norm, zeros
#> 12                 norm
#> 13                 norm
#> 14                 norm
#> 15                 norm
#> 16   pseudocount, zeros
#> 17                 norm
#> 18                 norm
#> 19                 norm
#> 20                zeros
#> 21                 <NA>
#> 22                 norm
#> 23                 <NA>
#> 24          phi_formula
#> 25     constraint_param
#>                                                                                     setting_values
#> 1                                          pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl
#> 2                                          pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl
#> 3                                          pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl
#> 4                                              scale_sd: 0, 0.25, 0.5, 1; pseudocount: 0.1, 0.5, 1
#> 5                       scale_sd: 0, 0.25, 0.5, 1; pseudocount: 0.1, 0.5, 1; scale_model: clr, tss
#> 6                    pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl; norm: clr, rclr, log
#> 7                    pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl; norm: clr, rclr, log
#> 8                    pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl; norm: clr, rclr, log
#> 9                                          pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl
#> 10 zero_handling: pseudocount, imputation; zeros: mult, czm, gbm, sq, bl; pseudocount: 0.1, 0.5, 1
#> 11              norm: percent, css, tmm; zeros: mult, czm, gbm, sq, bl; transform: log, logit, ast
#> 12                                                                             norm: percent, none
#> 13                          norm: rle_poscounts, tmm, css, gmpr; fit_type: parametric, local, mean
#> 14                          norm: rle_poscounts, tmm, css, gmpr; fit_type: parametric, local, mean
#> 15                                                       norm: tmm, rle_poscounts, css, gmpr, none
#> 16                   pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl; norm: log, clr, rclr
#> 17                                                       norm: tmm, rle_poscounts, css, gmpr, none
#> 18                                                       norm: tmm, rle_poscounts, css, gmpr, none
#> 19                                                       norm: tmm, rle_poscounts, css, gmpr, none
#> 20                                                                   zeros: mult, czm, gbm, sq, bl
#> 21                                                                                            <NA>
#> 22                                                    norm: css, tmm, rle_poscounts, gmpr, percent
#> 23                                                                                            <NA>
#> 24                                                                                 phi_formula: ~1
#> 25                                                                  constraint_param: 0.01, 0.1, 1
#>          input continuous covariates blocked    random  cost draws cpus
#> 1  proportions      FALSE      FALSE   FALSE      none n p^2 FALSE TRUE
#> 2   abundances       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 3   abundances       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 4       counts      FALSE      FALSE   FALSE      none   n p  TRUE TRUE
#> 5       counts       TRUE       TRUE   FALSE intercept   n p  TRUE TRUE
#> 6  proportions      FALSE      FALSE    TRUE      none   n p FALSE TRUE
#> 7  proportions      FALSE      FALSE    TRUE      none   n p FALSE TRUE
#> 8  proportions       TRUE       TRUE   FALSE    slopes   n p FALSE TRUE
#> 9  proportions       TRUE       TRUE   FALSE      none n p^2 FALSE TRUE
#> 10  abundances       TRUE       TRUE   FALSE intercept   n p FALSE TRUE
#> 11 proportions       TRUE       TRUE   FALSE intercept   n p FALSE TRUE
#> 12      counts       TRUE       TRUE   FALSE intercept   n p  TRUE TRUE
#> 13      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 14      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 15      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 16 proportions       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 17      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 18      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 19      counts      FALSE      FALSE   FALSE      none   n p FALSE TRUE
#> 20  abundances      FALSE      FALSE   FALSE      none   n p  TRUE TRUE
#> 21      counts      FALSE      FALSE    TRUE      none   n p  TRUE TRUE
#> 22      counts      FALSE      FALSE   FALSE      none   n p FALSE TRUE
#> 23      counts       TRUE       TRUE   FALSE      none   n p FALSE TRUE
#> 24      counts       TRUE       TRUE   FALSE      none   n p  TRUE TRUE
#> 25      counts       TRUE       TRUE    TRUE      none n p^3 FALSE TRUE
#>                       citation        tier
#> 1                   mandal2015    standard
#> 2                      lin2020    standard
#> 3                      lin2024 recommended
#> 4  fernandes2013 fernandes2014    standard
#> 5                 mcgovern2026    standard
#> 6                              recommended
#> 7                                 standard
#> 8                              recommended
#> 9                    zhou2022a    standard
#> 10                   zhou2022b recommended
#> 11                 mallick2021 recommended
#> 12                 nickols2026    standard
#> 13                    love2014    standard
#> 14                    love2014  specialist
#> 15                     law2014    standard
#> 16                   smyth2004    standard
#> 17                    chen2025    standard
#> 18                mccarthy2012  specialist
#> 19                robinson2008  specialist
#> 20                  segata2011    standard
#> 21   dufrene1997 decaceres2010    standard
#> 22                 paulson2013  specialist
#> 23                 paulson2013  specialist
#> 24                  martin2020    standard
#> 25                 clausen2026  specialist
#>                                                                                                                    use_when
#> 1                                Find features whose log ratios to most others differ between groups, without effect sizes.
#> 2                                       Find differentially abundant features with bias correction (the original ANCOM-BC).
#> 3                             Find differentially abundant features with bias correction, covariates and repeated measures.
#> 4                                              Compare two groups while accounting for sampling uncertainty (ALDEx2-style).
#> 5                                         Model features with Dirichlet-multinomial uncertainty and a scale model (ALDEx3).
#> 6                                    Compare each feature between two groups with a simple rank test of transformed values.
#> 7                                                         Compare each feature's mean transformed value between two groups.
#> 8                               Fit a linear model to each feature's transformed values, with covariates or random effects.
#> 9                                                                 Run ANCOM quickly on large tables, with log fold changes.
#> 10                        Find differentially abundant features fast with linear models of log ratios, with random effects.
#> 11                                                        Find features associated with several metadata variables at once.
#> 12                                                    Find associations with both abundance and prevalence of each feature.
#> 13                                                            Test raw counts with negative binomial models, as in RNA-seq.
#> 14                                  Test whether a whole term of a negative binomial model matters, with likelihood ratios.
#> 15                                                    Test counts with linear models weighted by their mean-variance trend.
#> 16                                                 Test transformed values with moderated t-tests, stable with few samples.
#> 17                                                          Test raw counts with negative binomial quasi-likelihood models.
#> 18                                                               Test negative binomial models with likelihood ratio tests.
#> 19                                                                    Compare two groups of counts with edgeR's exact test.
#> 20                                       Find biomarkers that distinguish classes and rank them by effect size (LDA score).
#> 21                                                        Find features characteristic of a group or combination of groups.
#> 22                                                                     Test features with a zero-inflated log-normal model.
#> 23                                                               Test features with a zero-inflated Gaussian mixture model.
#> 24                   Test each feature's counts for differences in abundance and in variability, with beta-binomial models.
#> 25 Estimate fold differences relative to the typical feature, without pseudocounts, with robust score tests (radEmu; slow).
#>     seed  tree added
#> 1  FALSE FALSE 0.1.0
#> 2  FALSE FALSE 0.1.0
#> 3  FALSE FALSE 0.1.0
#> 4   TRUE FALSE 0.1.0
#> 5   TRUE FALSE 0.1.0
#> 6  FALSE FALSE 0.1.0
#> 7  FALSE FALSE 0.1.0
#> 8  FALSE FALSE 0.1.0
#> 9  FALSE FALSE 0.1.0
#> 10 FALSE FALSE 0.1.0
#> 11 FALSE FALSE 0.1.0
#> 12  TRUE FALSE 0.1.0
#> 13 FALSE FALSE 0.1.0
#> 14 FALSE FALSE 0.1.0
#> 15 FALSE FALSE 0.1.0
#> 16 FALSE FALSE 0.1.0
#> 17 FALSE FALSE 0.1.0
#> 18 FALSE FALSE 0.1.0
#> 19 FALSE FALSE 0.1.0
#> 20  TRUE FALSE 0.1.0
#> 21  TRUE FALSE 0.1.0
#> 22 FALSE FALSE 0.1.0
#> 23 FALSE FALSE 0.1.0
#> 24  TRUE FALSE 0.1.0
#> 25 FALSE FALSE 0.1.0

    # Find the method for 'Mann-Whitney'.
    m <- match_da_test('Mann-Whitney')
    m$id
#> [1] "da_wilcoxon"
```
