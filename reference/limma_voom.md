# limma and limma-voom: Moderated t-tests per Feature

Linear models per feature with limma's empirical Bayes moderation of the
residual variances (Smyth 2004): `limma()` on a normalized table, and
`limma_voom()` on counts, with voom's precision weights (Law et al.
2014).

## Usage

``` r
limma_voom(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  span = "auto",
  conf_level = 0.95,
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

limma(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "log",
  pseudocount = "auto",
  zeros = NULL,
  trend = FALSE,
  conf_level = 0.95,
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. For
  `limma_voom()`, counts (whole numbers are not required, but the column
  totals must be library sizes: not proportions, CPM or rarefied
  values).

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

  The grouping to compare: the name of a column of `data`, or a vector
  with one value per sample.
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md):
  one variable, as the whole model `~ groups`; not used with `formula`.

- term:

  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  with `formula`: the name of its term of interest (the one
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default), a variable of `data` that is a term of `formula`. `NULL`
  (the default) for the first term.

- contrast:

  `NULL` (the default) to test every coefficient of the design except
  the intercept, each against zero; or two levels of a categorical
  variable, `c(treatment, reference)` (of `groups`, or else the first
  factor of `formula` that has both), to test their difference (limma's
  `contrasts.fit()`).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  For `limma_voom()`: the library-size normalization, by name: `'tmm'`
  (the default: edgeR's TMM factors, Robinson & Oshlack 2010, as
  `normLibSizes()`), `'none'` (the column totals), or another
  size-factor norm of
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  (`'rle'`, `'rle_poscounts'`, `'css'`, `'gmpr'`), whose factors \\s_i\\
  become edgeR-style normalization factors \\s_i / N_i\\, scaled to a
  geometric mean of 1. (`'rle'` takes DESeq2's median of log ratios,
  edgeR's `"RLE"` the median of ratios: they differ slightly when an
  even number of features is positive in every sample.) For `limma()`:
  any `norm` of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  (default `'log'`: log relative abundances with the pseudocount rule
  below; see **Normalization**).

- filter:

  `TRUE` (the default) to keep only the features with enough counts
  first, as edgeR's `filterByExpr()` with its defaults (see
  **Filtering**); filtered features are reported with `NaN` statistics,
  never rejected, and flagged in the `filtered` attribute. `FALSE` keeps
  every feature.

- span:

  The span of voom's lowess curve (a proportion of the features).
  `"auto"` (the default) chooses it from the number of features \\G\\
  kept, as limma 4: \\0.3 + 0.7 (50 / G)^{1/3}\\, or 1 for \\G \le 50\\,
  and says which, to 3 digits (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. limma before version 3.61 (and Nearing et
  al. 2022) used `0.5`.

- conf_level:

  The confidence level of the intervals `ci_lower`, `ci_upper`
  (moderated \\t\\, as limma's `topTable(confint = TRUE)`). Default
  `0.95`.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for testing many features, within each
  covariate: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `'BH'`, as limma's `topTable()` (mieco's other DA methods default to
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

- pseudocount:

  For `norm = 'clr'` or `'log'`: the value added to every abundance
  before taking logs. `"auto"` (the default) adds nothing when `counts`
  has no zeros, else half the smallest value above zero, to two
  significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** below. Ignored for other
  norms.

- zeros:

  `limma()` only: a zero replacement to use instead of a pseudocount,
  the name of a method of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). The
  model is then fitted to
  `replace_zeros(counts, zeros, margin = margin)`, proportions without
  zeros, which need no pseudocount; so `zeros` can't be given with
  `pseudocount`.
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies it. Default: `NULL` (no replacement).

- trend:

  For `limma()`: `TRUE` to let the prior variance depend on each
  feature's mean value (*limma-trend*: limma's `eBayes(trend = TRUE)`),
  `FALSE` (the default) for one prior variance.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
of kind `c("limma_voom", "da", "features")` or
`c("limma", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[limma_voom_plots](https://cmmr.github.io/mieco/reference/limma_voom_plots.md))
with a row per feature and tested covariate (each design column but the
intercept; or one row per feature for a `contrast`):

- `feature`, `covariate`: as the design's column names
  ([`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)),
  or the contrast, such as `"status: case vs control"`.

- `log2_fc` (`limma_voom()`) or `estimate` (`limma()`): the coefficient,
  limma's `logFC`; in log2 counts per million for `limma_voom()`, in
  `norm` units for `limma()`.

- `ci_lower`, `ci_upper`: its confidence interval.

- `t`, `df_total`: the moderated t-statistic and its degrees of freedom.

- `ave_expr`: the feature's mean log2 CPM (`limma_voom()`) or mean
  normalized value (`limma()`), limma's `AveExpr`.

- `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

Attributes: `method`, `formula`, `term` (the term of interest, or
`NULL`), `contrast`, `design`, `norm`; `df_prior` and `s2_prior`
(limma's `df.prior` and `s2.prior`: one prior variance, or one per
feature with `trend = TRUE`); per feature `s2_post` (the moderated
variances), `df_residual` and `mean` (= `ave_expr`); `f_test`, a data
frame of the moderated F-test of all the columns of the term of interest
at once (`term`, else the first term; limma's `topTable(coef = )` F,
with columns `feature`, `f`, `df1`, `df2` (\\d_0 + d_g\\, which unlike
`df_total` limma doesn't cap), `p_value`, `p_adjusted`, `reject`; `NULL`
with a `contrast`); `conf_level`, `alpha`, `p_adjust` and `log_base` (2
for `limma_voom()`; for `limma()`, `exp(1)` with a log norm, else `NA`).
`limma_voom()` adds `filtered` (per feature), `lib_size` (the effective
library sizes) and `norm_factors`, `span`, and voom's mean-variance
points and curve, `voom_xy` and `voom_line` (data frames of `x`, `y`;
limma's `voom.xy`, `voom.line`). `limma()` adds `pseudocount` and
`trend`.

## Details

**The model.** For each feature \\g\\, the values \\y_g\\ (one per
sample) are fitted by least squares to the design \\X\\ of `formula`
(treatment contrasts, as
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)),
giving coefficients \\\hat \beta_g\\, their unscaled standard deviations
\\u\_{gj}\\ (the square roots of the diagonal of \\(X^\top W_g
X)^{-1}\\) and a residual variance \\s_g^2\\ on \\d_g\\ degrees of
freedom. The variances are then moderated (Smyth 2004): they are taken
to be scaled \\\chi^2\\ draws around true variances that follow a scaled
inverse \\\chi^2\\ prior with \\d_0\\ degrees of freedom and scale
\\s_0^2\\, estimated from all features' \\s_g^2\\ by the moments of
\\\log s_g^2\\ (limma's `fitFDist()`). Each feature's posterior variance
\\\tilde s_g^2 = (d_0 s_0^2 + d_g s_g^2) / (d_0 + d_g)\\ replaces
\\s_g^2\\ in the t-statistic, \\t\_{gj} = \hat\beta\_{gj} / (u\_{gj}
\tilde s_g)\\, on \\d_0 + d_g\\ degrees of freedom (at most the
features' total). Features with few samples borrow strength from the
others, so the test is more powerful than
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)'s
ordinary t-test when samples are few. The moderated F-test (`f_test`)
tests several coefficients at once from their t-statistics and the
correlation of the coefficients.

**limma-voom.** Counts are turned into log2 counts per million, \\y =
\log_2\\(x + 0.5) / (L + 1) \times 10^6\\\\ with the effective library
sizes \\L\\ (TMM by default). A first least-squares fit per feature
gives the square root of its residual standard deviation, and a
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html) curve of those
against each feature's average log count (its mean \\y\\ plus the mean
\\\log_2(L + 1)\\, minus \\\log_2 10^6\\; features with no counts left
out) captures how variability falls with abundance. Each observation's
fitted log count is read off the curve (interpolated linearly, constant
beyond its ends) to predict its standard deviation \\\sigma\\, and its
weight is \\1/\sigma^4\\: the features are then fitted again by weighted
least squares, and moderated as above. `plot(x, type = 'voom')` shows
the curve.

**Filtering.** `filter = TRUE` keeps the features that have at least 10
counts, in counts per million of the samples' totals \\N\\, in at least
\\k\\ samples (\\x_i 10^6 / N_i \ge 10 \cdot 10^6 /
\mathrm{median}(N)\\), and a total of at least 15: \\k\\ is the smallest
group size, or more generally the smallest inverse leverage of the
design, and for \\k \> 10\\, \\10 + 0.7 (k - 10)\\, at most 40 (edgeR
5's `filterByExpr()`). It uses the design only for \\k\\, so it doesn't
favour any comparison. Library sizes and normalization are then computed
over the kept features, as the edgeR User's Guide does
(`keep.lib.sizes = FALSE`).

**Normalization (`limma()`).** `limma()` fits the `norm`-transformed
table as it is. Wirbel et al. (2024) ran limma on log relative
abundances (`norm = 'log'`, the default) and found it among the few
methods that controlled false discoveries. With `norm = 'rclr'`, zeros
are missing, so features have their own residual degrees of freedom, and
the prior is then estimated as limma 4's `eBayes()` does by default for
unequal df, by `fitFDistUnequalDF1()` (weighted moments for the scale,
profile maximum likelihood for \\d_0\\, a weighted lowess trend with
`trend = TRUE`; see
[`edger()`](https://cmmr.github.io/mieco/reference/edger.md)); with
equal df, by the original moment estimator (`fitFDist()`).

**Benchmarks.** On microbiome data, limma-voom called the most
significant features of all methods on unfiltered tables and had high
false discovery rates under random labels in 5 of 8 unfiltered datasets,
but behaved after a 10% prevalence filter, and was the second most
consistent method across studies (Nearing et al. 2022, with TMM);
Hawinkel et al. (2019) found it controlled the FDR in non-parametric
simulations but not in all parametric ones. Keep `filter = TRUE`, or
filter by prevalence first, and compare with
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) and
`limma()`, which Wirbel et al. (2024) found well behaved. Like the other
DA methods here, these compare abundances relative to each sample's
(normalized) total, not absolute abundances.

**Differences from limma.** Every covariate is tested at once (limma's
`topTable()` reports one `coef` per call); every feature is reported,
filtered ones flagged; `filter = TRUE` by default (limma leaves
filtering to the user); `p_adjust` within each covariate over the
unfiltered features, as `topTable()`. Not offered: limma's B-statistic
(`lods`), `robust = TRUE` (Phipson et al. 2016), `voomLmFit()` (limma
4's recommended voom, with sample weights), blocking, array or sample
weights, `treat()`, and the TMMwsp normalization.

**Agreement with limma.** Matched to limma 4.0.0 (and its `voom()` with
limma 3.58's `span = 0.5`) on designed and simulated tables: voom's
weights, curve and span, the coefficients, standard errors, prior
degrees of freedom and variance (with and without `trend`), moderated t
and F, and the p-values agree to about \\10^{-10}\\ (where features have
different residual degrees of freedom, the prior's are the maximum of
their likelihood here, and limma's within its search's tolerance of it:
a few percent when they are in the thousands). The details the
documentation leaves open were settled from limma's and edgeR's outputs:
features with a residual variance of 0 or below \\10^{-5}\\ times the
median are raised to it for the prior only; features without residual
degrees of freedom get the prior variance; `trend = TRUE` fits a natural
cubic spline with 1, 2 or 3 degrees of freedom for 3-5, 6-29 or 30 and
more features (at most the number of distinct means minus one).

**Computation.** The per-feature fits run in parallel, each feature on
its own (one QR decomposition of the design for `limma()`, a weighted
one per feature for `limma_voom()`, whose weights are never stored);
voom's curve and the empirical Bayes step run once, in a fixed order.
Results are identical for any number of `cpus`.

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `"auto"` (the default), and zeros are detected, the
function uses half the smallest value above zero, to two significant
digits (`signif(min(x[x > 0]) / 2, 2)`, 0.5 for counts), and says so in
one line, a message of class `mieco_auto` (see
[`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
Without zeros nothing is added, and nothing is said.

To choose it yourself, give a value (e.g., `1`), or replace the zeros
first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/mieco/reference/aitchison.md)
for references.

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

Smyth, G. K. (2004). Linear models and empirical Bayes methods for
assessing differential expression in microarray experiments.
*Statistical Applications in Genetics and Molecular Biology*, 3(1),
Article 3.
[doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)

Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: precision
weights unlock linear model analysis tools for RNA-seq read counts.
*Genome Biology*, 15, R29.
[doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29)

Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., &
Smyth, G. K. (2015). limma powers differential expression analyses for
RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43,
e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)

Phipson, B., Lee, S., Majewski, I. J., Alexander, W. S., & Smyth, G. K.
(2016). Robust hyperparameter estimation protects against hypervariable
genes and improves power to detect differential expression. *Annals of
Applied Statistics*, 10, 946-963.
[doi:10.1214/16-AOAS920](https://doi.org/10.1214/16-AOAS920)

Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to
pathways: differential expression analysis of RNA-Seq experiments using
Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*, 5,
1438.
[doi:10.12688/f1000research.8987.2](https://doi.org/10.12688/f1000research.8987.2)

Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
for differential expression analysis of RNA-seq data. *Genome Biology*,
11, R25.
[doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
benchmark for differential abundance testing and confounder adjustment
in human microbiome studies. *Genome Biology*, 25, 247.
[doi:10.1186/s13059-024-03390-9](https://doi.org/10.1186/s13059-024-03390-9)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md),
[limma_voom_plots](https://cmmr.github.io/mieco/reference/limma_voom_plots.md).

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    colnames(x) <- paste0('f', 1:80)
    grp <- rep(c('control', 'case'), each = 6)

    res <- limma_voom(x, groups = grp, cpus = 1)
#> span = 0.938: limma 4's rule for 66 features.
    res
#> # A data.frame: 80 × 11
#> # limma-voom
#>    feature covariate    log2_fc ci_lower ci_upper       t df_total ave_expr
#>    <chr>   <chr>          <dbl>    <dbl>    <dbl>   <dbl>    <dbl>    <dbl>
#>  1 f1      groupcontrol  -2.21    -3.73   -0.682   -2.95      30.3     11.1
#>  2 f2      groupcontrol  -2.65    -4.14   -1.16    -3.63      30.3     11.5
#>  3 f3      groupcontrol  -1.48    -2.92   -0.0365  -2.09      30.3     13
#>  4 f4      groupcontrol  -0.545   -2.15    1.06    -0.695     30.3     15.4
#>  5 f5      groupcontrol  -1.59    -3.14   -0.0393  -2.09      30.3     10.5
#>  6 f6      groupcontrol  -2.72    -4.21   -1.24    -3.74      30.3     15
#>  7 f7      groupcontrol  -0.917   -2.46    0.624   -1.21      30.3     14
#>  8 f8      groupcontrol  -0.468   -1.71    0.771   -0.771     30.3     13
#>  9 f9      groupcontrol   1.09    -0.256   2.45     1.65      30.3     13
#> 10 f10     groupcontrol NaN      NaN     NaN      NaN        NaN      NaN
#> # … 70 more rows
#> # … 3 more columns: p_value <dbl>, p_adjusted <dbl>, reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, term, design, norm, filtered, lib_size,
#> #   norm_factors, span, voom_xy, voom_line, df_prior, s2_prior, s2_post,
#> #   df_residual, mean, f_test, conf_level, alpha, p_adjust, log_base,
#> #   n_samples
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_ma(), plot_forest(), plot_rank(), plot_voom().

    plot(res, type = 'voom')


    # limma-trend on log relative abundances.
    limma(x, groups = grp, trend = TRUE, cpus = 1)
#> pseudocount = 0.5: half the smallest value above zero.
#> # A data.frame: 80 × 11
#> # limma
#>    feature covariate    estimate ci_lower ci_upper      t df_total ave_expr
#>    <chr>   <chr>           <dbl>    <dbl>    <dbl>  <dbl>    <dbl>    <dbl>
#>  1 f1      groupcontrol   -1.4    -2.46     -0.339 -2.67      39.7    -6.15
#>  2 f2      groupcontrol   -1.7    -2.77     -0.642 -3.24      39.7    -5.89
#>  3 f3      groupcontrol   -0.886  -1.87      0.1   -1.82      39.7    -4.85
#>  4 f4      groupcontrol   -0.25   -1.26      0.763 -0.499     39.7    -3.15
#>  5 f5      groupcontrol   -0.985  -2.07      0.101 -1.83      39.7    -6.56
#>  6 f6      groupcontrol   -1.76   -2.72     -0.799 -3.7       39.7    -3.45
#>  7 f7      groupcontrol   -0.505  -1.53      0.521 -0.995     39.7    -4.16
#>  8 f8      groupcontrol   -0.196  -1.09      0.703 -0.441     39.7    -4.82
#>  9 f9      groupcontrol    0.88   -0.0692    1.83   1.87      39.7    -4.79
#> 10 f10     groupcontrol    0.266  -0.775     1.31   0.517     39.7    -7.82
#> # … 70 more rows
#> # … 3 more columns: p_value <dbl>, p_adjusted <dbl>, reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, term, design, norm, pseudocount, trend,
#> #   df_prior, s2_prior, s2_post, df_residual, mean, f_test, conf_level, alpha,
#> #   p_adjust, log_base, n_samples
```
