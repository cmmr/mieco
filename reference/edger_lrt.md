# edgeR: Likelihood-Ratio and Exact Tests per Feature

edgeR's classic tests with per-feature negative binomial dispersions,
estimated by weighted likelihood empirical Bayes (`estimateDisp()`;
McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()` runs `glmFit()`
and `glmLRT()` (likelihood-ratio tests of negative binomial GLMs, any
design); `edger_exact()` runs the classic `exactTest()` of two groups
(Robinson & Smyth 2008), the test of most microbiome benchmarks. edgeR
recommends its quasi-likelihood tests,
[`edger()`](https://cmmr.github.io/mieco/reference/edger.md), over both.

## Usage

``` r
edger_lrt(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

edger_exact(
  counts,
  groups,
  data = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative counts (samples \\\times\\ features),
  or any of the objects listed under **Input Types**. Whole numbers are
  not required (edgeR's continuous generalization of the negative
  binomial), but the column totals must be library sizes: not
  proportions, CPM or rarefied values.

- formula:

  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md):
  the model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. It may hold interactions
  and functions, such as `log(age)`: see
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md).
  Every factor (and character or logical column) is coded with treatment
  contrasts, its first level (in sorted order, or a factor's own order)
  the reference. `NULL` (the default) is `~ groups`.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  For `edger_lrt()`: as
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md). For
  `edger_exact()`: the grouping to compare, the name of a column of
  `data` or one value per sample; two groups, or pick two with
  `contrast`.

- term:

  For `edger_lrt()`, with `formula`: the name of its term of interest,
  as [`edger()`](https://cmmr.github.io/mieco/reference/edger.md).

- contrast:

  For `edger_lrt()`: as
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md). For
  `edger_exact()`: `NULL` (the default) when `groups` has exactly two
  groups (the first, sorted or the first factor level, is the
  reference), or two groups `c(treatment, reference)`. Every group's
  samples enter the dispersions, as edgeR's `exactTest(pair = )`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  The library-size normalization, by name: `'tmm'` (the default: edgeR's
  TMM factors, Robinson & Oshlack 2010, as `normLibSizes()`), `'none'`
  (the column totals), or another size-factor norm of
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  (`'rle'`, `'rle_poscounts'`, `'css'`, `'gmpr'`), whose factors \\s_i\\
  become edgeR-style normalization factors \\s_i / N_i\\, scaled to a
  geometric mean of 1. The effective library sizes \\L_i\\ enter the
  models as offsets \\\log L_i\\.

- filter:

  `TRUE` (the default) to keep only the features with enough counts
  first, as edgeR's `filterByExpr()` with its defaults (see
  **Filtering**); filtered features are reported with `NaN` statistics,
  never rejected, and flagged in the `filtered` attribute. `FALSE` keeps
  every feature.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for testing many features, within each
  covariate: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `'BH'`, as edgeR's `topTags()` (mieco's other DA methods default to
  `'holm'`).

- split:

  To run the method separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample, as `groups`.
  The result then has the rows of every level, with p-values adjusted
  over all of them, and volcano and MA plots with a panel per level: see
  "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md),
  also for what it takes to run and for the features that a level lacks.
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over the features of all the levels together, `'level'` within each
  level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
of kind `c("edger_lrt", "da", "features")` or
`c("edger_exact", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[edger_lrt_plots](https://cmmr.github.io/mieco/reference/edger_lrt_plots.md))
with a row per feature and tested covariate (`edger_lrt()`: each design
column but the intercept, or the contrast; `edger_exact()`: the two
groups):

- `feature`, `covariate`: as
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md); for
  `edger_exact()`, such as `"group: case vs control"`.

- `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).

- `log_cpm`: the feature's average log2 counts per million, edgeR's
  `logCPM`.

- `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1 degree
  of freedom.

- `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

Attributes: `method`, `formula`, `term` (the term of interest, or
`NULL`) and `design` (`edger_lrt()`), `groups` (`edger_exact()`: each
sample's group), `contrast`, `norm`, `filtered` (per feature),
`lib_size` (the effective library sizes), `norm_factors`; the
dispersions: `dispersion` (the common dispersion), and per feature
`trended`, `tagwise` (the dispersions used in the tests) and `mean` (the
average log2 CPM, at the common dispersion); `prior_df` and `prior_n`
(the empirical Bayes weight: `prior_df` over the residual degrees of
freedom), `span` (the trend's); for `edger_lrt()`, `lr_test`: the
likelihood-ratio test of all the columns of the term of interest at once
(as [`edger()`](https://cmmr.github.io/mieco/reference/edger.md)'s
`f_test`, with columns `feature`, `lr`, `df`, `p_value`, `p_adjusted`,
`reject`); `alpha`, `p_adjust` and `log_base` (2).

## Details

**Dispersions** (`estimateDisp()`). Each feature's log-likelihood is
computed on a grid of 21 dispersions, \\0.1 \times 2^k\\ for \\k = -10,
\ldots, 10\\: the Cox-Reid adjusted profile likelihood of its GLM
(`edger_lrt()`), or the conditional likelihood of its quantile-adjusted
pseudo-counts within each group (`edger_exact()`; Robinson & Smyth
2008), using the features with at least 5 counts in total. The common
dispersion maximizes the summed likelihood; the *trended* dispersions
maximize the likelihoods smoothed over the average log CPM (a local
average, edgeR's default `"locfit"` trend); and each feature's *tagwise*
dispersion maximizes its own log-likelihood plus \\n_0\\ times the
smoothed one, \\n_0\\ = `prior_n` set by limma's `squeezeVar()` from the
deviances at the trended dispersions. Maxima are found on cubic splines
through the grid. Features with fewer than 5 counts get the trend's
value at the least abundant feature used.

**Tests.** `edger_lrt()` refits each feature's GLM without the
coefficient (or contrast) at its tagwise dispersion and compares the
deviances with a \\\chi^2_1\\ distribution. `edger_exact()` rescales the
counts to equal library sizes (pseudo-counts) and computes the
probability of a split of the feature's total at least as uneven as the
observed one, given the total (two-sided: twice the smaller tail), with
a beta approximation when both groups' totals exceed 900.

**Filtering and normalization** as
[`edger()`](https://cmmr.github.io/mieco/reference/edger.md)
(`filterByExpr()` and TMM by default).

**Benchmarks.** As
[`edger()`](https://cmmr.github.io/mieco/reference/edger.md): edgeR's
false discovery rate is inflated on microbiome data (Nearing et al.
2022, who ran `exactTest()`; Hawinkel et al. 2019; Weiss et al. 2017).
The likelihood-ratio and exact tests treat the dispersions as known;
edgeR's quasi-likelihood tests
([`edger()`](https://cmmr.github.io/mieco/reference/edger.md)) account
for their uncertainty and are edgeR's recommendation.

**Differences from edgeR.** Every covariate is tested at once; every
feature is reported, filtered ones flagged; `filter = TRUE` by default.
GLMs other than one-way layouts are fitted to convergence (edgeR stops
its iterations at a tolerance of \\10^{-6}\\), so for such designs the
dispersions and statistics can differ from edgeR's by about \\10^{-4}\\
relative (for one-way layouts and `edger_exact()`, they agree to about
\\10^{-6}\\: edgeR's searches for `edger_exact()`'s common dispersion
and the prior's degrees of freedom stop near the maxima, and mieco's are
at them). Not offered: `robust = TRUE` for the dispersions, other trend
methods, prior or observation weights, `glmTreat()`, and the TMMwsp
normalization.

**Computation.** Each feature's fits run in parallel; the sums, the
trend and the empirical Bayes step run in a fixed order, so results are
identical for any number of `cpus`.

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

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

## References

McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
expression analysis of multifactor RNA-Seq experiments with respect to
biological variation. *Nucleic Acids Research*, 40, 4288-4297.
[doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)

Chen, Y., Lun, A. T. L., & Smyth, G. K. (2014). Differential expression
analysis of complex RNA-seq experiments using edgeR. In S. Datta & D.
Nettleton (Eds.), *Statistical Analysis of Next Generation Sequencing
Data* (pp. 51-74). Springer.
[doi:10.1007/978-3-319-07212-8_3](https://doi.org/10.1007/978-3-319-07212-8_3)

Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of
negative binomial dispersion, with applications to SAGE data.
*Biostatistics*, 9, 321-332.
[doi:10.1093/biostatistics/kxm030](https://doi.org/10.1093/biostatistics/kxm030)

Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for
assessing differences in tag abundance. *Bioinformatics*, 23, 2881-2887.
[doi:10.1093/bioinformatics/btm453](https://doi.org/10.1093/bioinformatics/btm453)

Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
Bioconductor package for differential expression analysis of digital
gene expression data. *Bioinformatics*, 26, 139-140.
[doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
microbial differential abundance strategies depend upon data
characteristics. *Microbiome*, 5, 27.
[doi:10.1186/s40168-017-0237-y](https://doi.org/10.1186/s40168-017-0237-y)

## See also

[`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
[`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
[edger_lrt_plots](https://cmmr.github.io/mieco/reference/edger_lrt_plots.md).

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    colnames(x) <- paste0('f', 1:80)
    grp <- rep(c('control', 'case'), each = 6)

    res <- edger_lrt(x, groups = grp, cpus = 1)
    res
#> # A data.frame: 80 × 8
#> # edgeR likelihood-ratio test
#>    feature covariate    log2_fc log_cpm      lr    p_value p_adjusted reject
#>    <chr>   <chr>          <dbl>   <dbl>   <dbl>      <dbl>      <dbl>  <lgl>
#>  1 f1      groupcontrol  -2.41     12    12.6     0.000381     0.0104   TRUE
#>  2 f2      groupcontrol  -2.47     12.4  13.2     0.000287     0.0104   TRUE
#>  3 f3      groupcontrol  -0.92     13.5   2.06    0.151        0.84    FALSE
#>  4 f4      groupcontrol  -1.66     16.3   5.67    0.0173       0.178   FALSE
#>  5 f5      groupcontrol  -1.71     11.3   6.09    0.0136       0.178   FALSE
#>  6 f6      groupcontrol  -2.42     16    12.2     0.000471     0.0104   TRUE
#>  7 f7      groupcontrol  -0.68     14.6   1.05    0.305        0.84    FALSE
#>  8 f8      groupcontrol  -0.234    13.2   0.153   0.696        0.873   FALSE
#>  9 f9      groupcontrol   0.776    13.4   1.57    0.21         0.84    FALSE
#> 10 f10     groupcontrol NaN       NaN   NaN     NaN          NaN       FALSE
#> # … 70 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, term, design, norm, filtered, lib_size,
#> #   norm_factors, dispersion, trended, tagwise, mean, prior_df, prior_n, span,
#> #   alpha, p_adjust, log_base, n_samples
    plot_dispersion(res)


    ex <- edger_exact(x, groups = grp, cpus = 1)
    head(ex)
#> # A data.frame: 6 × 7
#> # edgeR exact test
#>   feature covariate              log2_fc log_cpm  p_value p_adjusted reject
#>   <chr>   <chr>                    <dbl>   <dbl>    <dbl>      <dbl>  <lgl>
#> 1 f1      group: control vs case   -2.41    12   0.000476     0.0124   TRUE
#> 2 f2      group: control vs case   -2.47    12.4 0.000385     0.0124   TRUE
#> 3 f3      group: control vs case   -0.92    13.5 0.158        0.864   FALSE
#> 4 f4      group: control vs case   -1.66    16.3 0.019        0.194   FALSE
#> 5 f5      group: control vs case   -1.71    11.3 0.0165       0.194   FALSE
#> 6 f6      group: control vs case   -2.42    16   0.000566     0.0124   TRUE
#> # Attributes: method, groups, contrast, norm, filtered, lib_size,
#> #   norm_factors, dispersion, trended, tagwise, mean, prior_df, prior_n, span,
#> #   alpha, p_adjust, log_base, n_samples
```
