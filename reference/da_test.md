# Differential Abundance Testing

Runs any of mieco's differential-abundance (DA) methods by name, as
[`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
does for ordinations, with one convention for the groups or model to
compare.

## Usage

``` r
da_test(
  counts,
  test,
  groups = NULL,
  data = NULL,
  given = NULL,
  ...,
  formula = NULL,
  split = NULL
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**.

- test:

  The name of a DA method: `"ancom"`, `"ancombc"`, `"ancombc2"`,
  `"corncob"`, `"da_lm"`, `"da_ttest"`, `"da_wilcoxon"`, `"deseq2"`,
  `"deseq2_lrt"`, `"dirmult_lm"`, `"dirmult_ttest"`, `"edger"`,
  `"edger_exact"`, `"edger_lrt"`, `"fastancom"`, `"indicator_species"`,
  `"lefse"`, `"limma"`, `"limma_voom"`, `"linda"`, `"maaslin2"`,
  `"maaslin3"`, `"metagenomeseq"`, `"metagenomeseq_zig"`, or `"rademu"`.
  Flexible matching is supported (see below). Programmatic access via
  [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md).

- groups:

  The grouping to compare: the name of a column of `data`, or a vector
  with one value per sample. For a model method, alone it is the whole
  model (`~ groups`); with `given`, the model is `groups` and `given`
  together, and `groups` may name several columns, the first of them the
  term of interest; with `formula`, it names the term of interest (the
  method's `term`; see below).

- data:

  A data frame of sample metadata, with a row per sample, matched to the
  samples of `counts` by name when both have names, else by position.
  Samples with a missing value (`NA`) in a variable the call uses are
  left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- given:

  For a model method (`design = "model"` in
  [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)),
  the covariates to adjust for: column names of `data`.
  `da_test(counts, 'linda', 'status', meta, given = c('age', 'sex'))` is
  the model `~ status + age + sex`, with `status` the term of interest.
  Default: `NULL`.

- ...:

  Further arguments for the method's function, such as `margin`,
  `alpha`, `p_adjust`, `cpus`, `contrast`
  ([`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)),
  `subjects`
  ([`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)),
  `strata`
  ([`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)),
  `norm`, `pseudocount` and `zeros` (the methods that take a table
  without zeros). Each method keeps its own defaults; see
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md),
  [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
  and [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md).
  `seed` is ignored by the methods that have no random parts (all but
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) and
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md);
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)'s
  only with `n_draws`).

- formula:

  Instead of `given`, for a model with interactions, transformed
  variables or random effects: a one-sided formula over the columns of
  `data`, such as `~ status * age`. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. Give it by name. A group method takes a
  formula of one variable, `~ status`, as `groups = "status"`. Default:
  `NULL`.

- split:

  To run the method separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample, as `groups`;
  `split_adjust`, in `...`, says how the p-values are adjusted. See
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  Give it by name. `NULL` (the default) for one analysis of all the
  samples.

## Value

The method's result, unchanged: `da_test(counts, 'ancombc2', ...)` is
identical to `ancombc2(counts, ...)`, attributes included. Every result
is a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
with a row per feature (and covariate, for the model methods), of kind
`da` after its own kind (such as `c("ancombc", "da", "features")`; see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
with a `method` attribute, the method's id. Its history
(`attr(x, ".mieco")$history`) records the method's call, not
`da_test()`'s. The plots of each method's results are described on its
page, such as
[da_ttest_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md).
The columns `feature` and `reject` are always there, and `p_value` and
`p_adjusted` for every method but
[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md);
[`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) gives
the same columns for all.

## Details

**List of DA Methods**

|  |  |  |
|----|----|----|
| Option / Function Name | Method Name | Design |
| `ancom` | Analysis of Composition of Microbiomes (ANCOM) | groups |
| `ancombc` | ANCOM with bias correction (ANCOM-BC) | model |
| `ancombc2` | ANCOM-BC2 | model |
| `corncob` | Beta-binomial regression of abundance and variability (corncob) | model |
| `da_lm` | Linear model per feature | model |
| `da_ttest` | Welch t-test per feature | groups |
| `da_wilcoxon` | Wilcoxon rank-sum test per feature | groups |
| `deseq2` | Negative binomial GLMs with shrunk dispersions (DESeq2) | model |
| `deseq2_lrt` | The same, with a likelihood ratio test against a reduced model | model |
| `dirmult_lm` | Dirichlet-multinomial linear model with a scale model (ALDEx3) | model |
| `dirmult_ttest` | Dirichlet-multinomial t-test (ALDEx2-style) | groups |
| `edger` | Negative binomial GLMs with quasi-likelihood F-tests (edgeR) | model |
| `edger_exact` | Exact test of two groups with per-feature dispersions (edgeR's `exactTest()`) | groups |
| `edger_lrt` | Negative binomial GLMs with likelihood-ratio tests (edgeR's `glmLRT()`) | model |
| `fastancom` | ANCOM from marginal models, with log fold changes (fastANCOM) | model |
| `indicator_species` | Indicator species analysis (IndVal, multilevel pattern analysis) | groups |
| `lefse` | LDA effect size (LEfSe) | groups |
| `limma` | Linear models with moderated t-tests (limma) | model |
| `limma_voom` | limma with voom's precision weights (limma-voom) | model |
| `linda` | Linear models for differential abundance (LinDA) | model |
| `maaslin2` | Linear models of log relative abundance (MaAsLin 2) | model |
| `maaslin3` | Abundance and prevalence models with a median comparison (MaAsLin 3) | model |
| `metagenomeseq` | Zero-inflated log-normal model (metagenomeSeq's `fitFeatureModel()`) | groups |
| `metagenomeseq_zig` | Zero-inflated Gaussian mixture model (metagenomeSeq's `fitZig()`) | model |
| `rademu` | Fold differences relative to the typical feature, with robust score tests (radEmu) | model |

**Groups and models.** *Group methods* (`design = "groups"` in
[`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md))
compare the samples of one categorical variable: `groups`, a column name
of `data` or one value per sample. *Model methods* (`"model"`) fit a
linear model of any number of variables. Here `groups` is always the
variable to compare: alone it is the model `~ groups`, and the
covariates to adjust for are named in `given`. So
`da_test(counts, m, 'status', meta)` compares the samples by `status`
for every method `m`, and
`da_test(counts, m, 'status', meta, given = 'age')` does so adjusted for
age for every model method, with no formula to build. For interactions
and random effects, give the model as `formula`; `groups` is then passed
on as the method's `term`, its term of interest (the one plots and
post-hoc tests use by default):
`da_test(counts, 'da_lm', 'status', meta, formula = ~ status * age)`. A
one-variable `formula` works for the group methods too; more than one
variable, or `given`, is an error for them.

The methods' assumptions differ, and so do their results: see each
method's page. In benchmarks on real data (Nearing et al. 2022; Wirbel
et al. 2024; Pelto et al. 2025), the plain per-feature tests
([`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md))
controlled false discoveries well, and the methods often disagree: a
feature found by several methods is a firmer finding than one found by
one.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters
(digits count only to tell `'ANCOM-BC2'` from `'ANCOM-BC'`). E.g.
`method = 'Wilcoxon'`, `'Mann-Whitney'` or `'rank sum'` selects
`da_wilcoxon`; `'t-test'` or `'Welch'` selects `da_ttest`; `'lm'` or
`'linear model'` selects `da_lm`; and `'ALDEx2'` selects
`dirmult_ttest`, an ALDEx2-style method (not ALDEx2 itself, whose
results agree with it in direction and rough size only); `'ALDEx3'`
selects `dirmult_lm`, a port of ALDEx3's linear models; `'IndVal'` or
`'multipatt'` selects `indicator_species`; `'MaAsLin 2'` selects
`maaslin2` and `'MaAsLin 3'` selects `maaslin3` (`'MaAsLin'` alone is
ambiguous, an error); `'voom'` or `'limma-voom'` selects `limma_voom`,
`'limma-trend'` or `'moderated t-test'` selects `limma`, and `'edgeR'`
or `'edgeR-QL'` selects `edger` (`'glmLRT'` selects `edger_lrt` and
`'exactTest'` `edger_exact`); `'metagenomeSeq'` or `'fitFeatureModel'`
selects `metagenomeseq`, and `'fitZIG'` or `'ZIG'` selects
`metagenomeseq_zig`; `'bbdml'` or `'beta-binomial'` selects `corncob`;
`'emuFit'` selects `rademu`.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of methods.

**Same names in other packages**

None known.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
benchmark for differential abundance testing and confounder adjustment
in human microbiome studies. *Genome Biology*, 25, 247.
[doi:10.1186/s13059-024-03390-9](https://doi.org/10.1186/s13059-024-03390-9)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
[`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
[`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
[`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md),
[`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
[`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
[`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
[`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
[`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
[`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md),
[`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
[`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
[`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
[`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
[`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md),
[`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
[`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
[`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md),
[`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md);
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
for the zeros;
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
to rerun a method over pseudocounts, zero replacements, normalizations
and scale uncertainties.

## Examples

``` r
    grp <- c('oral', 'oral', 'other', 'other')
    da_test(ex_counts, 'da_wilcoxon', grp, pseudocount = 1)
#> # A data.frame: 6 × 9
#> # Wilcoxon Rank-Sum Test
#>   feature               w   auc median_diff   gfc   mean p_value p_adjusted
#>   <chr>             <dbl> <dbl>       <dbl> <dbl>  <dbl>   <dbl>      <dbl>
#> 1 Streptococcus         4  1           4.43  4.43  1.48    0.333        0.5
#> 2 Bacteroides           2  0.5        -1.95 -1.95  0.141   1            1
#> 3 Corynebacterium       0  0          -2.99 -2.99 -0.689   0.333        0.5
#> 4 Haemophilus           4  1           4.4   4.4   0.452   0.333        0.5
#> 5 Propionibacterium     1  0.25       -1.61 -1.61 -0.686   0.667        0.8
#> 6 Staphylococcus        0  0          -2.28 -2.28 -0.702   0.333        0.5
#> # … 1 more column: reject <lgl>
#> # Attributes: method, contrast, n, norm, pseudocount, gfc_probs, alpha,
#> #   p_adjust, log_base, n_samples

    # The same comparison by every method, with a model method's covariate.
    meta <- data.frame(site = grp, depth = rowSums(ex_counts))
    da_test(ex_counts + 1, 'da_lm', 'site', meta, given = 'depth')
#> # A data.frame: 18 × 10
#> # Linear Model
#>    feature           covariate   estimate       se       t  ci_lower ci_upper
#>    <chr>             <chr>          <dbl>    <dbl>   <dbl>     <dbl>    <dbl>
#>  1 Streptococcus     (Intercept)  2.66    0.582      4.58   -4.73     10.1
#>  2 Streptococcus     siteother   -4.76    0.427    -11.2   -10.2       0.659
#>  3 Streptococcus     depth        0.00168 0.000831   2.03   -0.00887   0.0122
#>  4 Bacteroides       (Intercept)  3.14    6.47       0.485 -79        85.3
#>  5 Bacteroides       siteother    3.22    4.74       0.679 -57        63.4
#>  6 Bacteroides       depth       -0.00645 0.00923   -0.699  -0.124     0.111
#>  7 Corynebacterium   (Intercept) -3.72    2.99      -1.24  -41.7      34.3
#>  8 Corynebacterium   siteother    2.5     2.19       1.14  -25.3      30.4
#>  9 Corynebacterium   depth        0.00249 0.00427    0.583  -0.0517    0.0567
#> 10 Haemophilus       (Intercept)  4.43    0.877      5.05   -6.72     15.6
#> 11 Haemophilus       siteother   -3.83    0.643     -5.96  -12         4.34
#> 12 Haemophilus       depth       -0.00289 0.00125   -2.31   -0.0188    0.013
#> 13 Propionibacterium (Intercept) -3.03    3         -1.01  -41.1      35.1
#> 14 Propionibacterium siteother    1.12    2.2        0.51  -26.8      29
#> 15 Propionibacterium depth        0.0025  0.00428    0.583  -0.0519    0.0569
#> 16 Staphylococcus    (Intercept) -3.48    1.94      -1.8   -28.1      21.1
#> 17 Staphylococcus    siteother    1.75    1.42       1.23  -16.3      19.8
#> 18 Staphylococcus    depth        0.00267 0.00276    0.965  -0.0324    0.0377
#> # … 3 more columns: p_value <dbl>, p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, formula, term, by, norm, pseudocount, conf_level, alpha,
#> #   p_adjust, log_base, design, dof, mean, resid_sd, log_lik, n_params, aic,
#> #   bic, n_samples

    # Which features each method finds.
    x <- rbind(
      c(12, 11, 10, 10, 10, 10, 10), c( 9, 11, 12, 10, 10, 10, 10),
      c( 1, 11, 10, 11, 10,  5,  9), c(22, 21,  9, 10, 10, 10, 10),
      c(20, 22, 10, 10, 13, 10, 10), c(23, 21, 14, 10, 10, 10, 10) )
    colnames(x) <- paste0('b', 1:7)
    meta <- data.frame(trt = rep(c('treatment', 'placebo'), each = 3))
    ids  <- c('ancom', 'da_ttest', 'da_wilcoxon', 'da_lm')
    sapply(ids, function (m) {
      res <- da_test(x, m, 'trt', meta)
      if ('covariate' %in% names(res)) res <- res[res$covariate != '(Intercept)', ]
      res$reject })
#>      ancom da_ttest da_wilcoxon da_lm
#> [1,] FALSE    FALSE       FALSE FALSE
#> [2,]  TRUE    FALSE       FALSE FALSE
#> [3,] FALSE    FALSE       FALSE FALSE
#> [4,] FALSE    FALSE       FALSE FALSE
#> [5,] FALSE    FALSE       FALSE FALSE
#> [6,] FALSE    FALSE       FALSE FALSE
#> [7,] FALSE    FALSE       FALSE FALSE
```
