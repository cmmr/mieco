# Dirichlet-multinomial linear models with scale models (ALDEx3)

Fits a linear model to every feature's log abundance, carrying the
uncertainty of low counts and zeros (Dirichlet posterior draws) and of
the samples' unmeasured total loads (a **scale model**) through to the
estimates and p-values: the linear models of ALDEx3 (McGovern &
Silverman 2026; Nixon et al. 2025). It is the regression form of
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md):
any design, with covariates, numeric variables and an optional random
intercept, and a scale model that can use measured loads.

## Usage

``` r
dirmult_lm(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  margin = 1L,
  pseudocount = 0.5,
  scale_model = c("clr", "tss"),
  scale_sd = 0.5,
  load = NULL,
  load_sd = NULL,
  n_draws = 1000L,
  se_type = c("hc3", "hc0", "classical"),
  alpha = 0.05,
  p_adjust = "BH",
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. Raw
  counts are recommended: the Dirichlet posterior's spread depends on
  the counts' size, so proportions or rescaled values give wrong
  uncertainties.

- formula:

  The model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. It may hold interactions
  and functions, such as `log(age)`: see
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md).
  Every factor (and character or logical column) is coded with treatment
  contrasts, its first level (in sorted order, or a factor's own order)
  the reference. One random intercept may be added, as in lme4:
  `~ status + age + (1 | subject)` (see **Repeated measures**). `NULL`
  (the default) is `~ groups`.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  One variable, as the whole model `~ groups`: the name of a column of
  `data`, or a vector with one value per sample. Not used with
  `formula`.

- term:

  With `formula`, the name of its term of interest (a fixed effect; the
  one [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default). `NULL` (the default) for the first term.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  The Dirichlet prior: a positive number added to every value, zero or
  not, before drawing. Default: `0.5`, as ALDEx3 and
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md).

- scale_model:

  What is assumed about the samples' total loads, without measurements:
  `'clr'` (the default; ALDEx3's `clr.sm()`) centres them where the clr
  puts them, so that the typical feature doesn't change; `'tss'`
  (`tss.sm()`) assumes no systematic difference in total load, so that
  relative abundances (proportions) are compared. Either way `scale_sd`
  says how uncertain that is. See **Scale models**.

- scale_sd:

  The uncertainty of the scale model: the standard deviation, in log2
  units, of a random shift in log2 load drawn for each design column in
  each draw (ALDEx3's `gamma`). Default: `0.5`, as ALDEx3's `clr.sm()`.
  `0` takes the assumption as exact.

- load:

  Measured (or predicted) total loads, one per sample (flow cytometry,
  qPCR, spike-ins, or the load predicted from the profile as in
  Nishijima et al. 2025): numbers greater than 0, in any unit, matched
  to the samples by name when both are named; or the name of a column of
  `data`. Replaces `scale_model` and `scale_sd` (ALDEx3's
  `sample.sm()`). Default: `NULL` (none).

- load_sd:

  With `load`: the standard deviation of each sample's log2 load's
  error, one number for all samples or one per sample (or a column of
  `data`); `0` takes the loads as exact. Required with `load`.

- n_draws:

  The number of Monte Carlo draws from the Dirichlet posterior and the
  scale model (ALDEx3's `nsample`). Default: `1000`, the least ALDEx3
  recommends with a scale model (its default is 2,000).

- se_type:

  The standard errors of each draw's coefficients: `'hc3'` (the default,
  as ALDEx3) or `'hc0'`, heteroskedasticity- consistent ones (Long &
  Ervin 2000), or `'classical'` (ordinary least squares). With a random
  intercept the standard errors are the mixed model's, and only
  `'classical'` may be given.

- alpha:

  The significance level for `reject`, applied to `p_adjusted`. Strictly
  between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust each draw's p-values for testing every feature,
  separately for each covariate: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (`'BH'`,
  the default, as mieco's other DA methods and ALDEx3; `'holm'`,
  `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`, `'none'`).

- seed:

  An integer seed for the random draws. The same `seed` gives the same
  results, for any number of `cpus`.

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
of kind `c("dirmult_lm", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[dirmult_lm_plots](https://cmmr.github.io/mieco/reference/dirmult_lm_plots.md))
with a row per feature and design column (the intercept included), in
the order of `counts`:

- `feature`: the feature's name, or its index as text.

- `covariate`: the design column, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it (`"(Intercept)"`, `"statusmoderate"`, `"age"`, ...).

- `estimate`: the coefficient, in log2 units (a log2 fold change for a
  factor's level against its reference, per unit for a numeric
  variable), averaged over the draws.

- `se`: its standard error, averaged over the draws.

- `dof`: the degrees of freedom of each draw's t-tests: \\n - P\\
  (samples less design columns); with a random intercept,
  Satterthwaite's, averaged over the draws.

- `p_value`: the two-sided p-value, from the draws' one-sided ones (see
  **Details**).

- `p_adjusted`: the same from the draws' adjusted p-values.

- `reject`: `TRUE` when `p_adjusted <= alpha`.

Attributes: `method` (`"dirmult_lm"`), `formula`, `term` (the term of
interest, or `NULL`), `design` (the model matrix), `random` (the random
intercept's variable, if any), `scale_model` (`"clr"`, `"tss"` or
`"load"`), `scale_sd` (`NA` with `load`), `load_sd` (per sample, with
`load`), `se_type`, `n_draws`, `pseudocount`, `alpha`, `p_adjust`,
`seed`, `log_base` (`2`), and per feature `mean` (its mean clr value
over the samples, log2, averaged over the draws: the x axis of an MA
plot) and `resid_sd` (its residual standard deviation, log2, averaged
over the draws; for a model of one two-level factor, the pooled
within-group standard deviation).

## Details

With \\x\_{sf}\\ the abundance of feature \\f\\ in sample \\s\\, each of
the `n_draws` draws:

1.  Draws each sample's composition from its Dirichlet posterior,
    \\G\_{sf} \sim \mathrm{Gamma}(x\_{sf} +\\ `pseudocount`\\, 1)\\, and
    takes \\\log_2\\ of the proportions \\G\_{sf} / \sum_g G\_{sg}\\.

2.  Draws each sample's log2 scale (total load) from the scale model,
    and adds it: \\Y\_{sf} = \log_2 \mathrm{composition}\_{sf} + \log_2
    \mathrm{scale}\_s\\, an estimate of the feature's log2 absolute
    abundance.

3.  Fits the linear model \\Y\_{\cdot f} = X\beta_f + e\\ to every
    feature by least squares (or, with a random intercept, by REML),
    with the `se_type` standard errors and t statistics.

`estimate` and `se` average the draws' coefficients and standard errors.
The p-values follow ALDEx3's `aldex.pvals()`, which allows for draws in
which a coefficient changes sign (Nixon et al. 2025): each draw's
one-sided p-values for a negative and for a positive coefficient,
doubled and capped at 1, are averaged over the draws separately, and
`p_value` is the smaller average. For `p_adjusted`, each draw's doubled
one-sided p-values are first adjusted across the features (with
`p_adjust`, separately for each design column), then averaged and the
smaller taken. So `p_adjusted` is an average of adjusted p-values, as in
ALDEx2 and ALDEx3, where
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
adjusts its averaged p-values, as scikit-bio does. A feature is rejected
when `p_adjusted <= alpha`; there is no interval criterion (unlike
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)),
so decisions settle as `n_draws` grows.

**Scale models.** Sequencing gives each sample's composition, not its
total load (its scale), and a log fold change of absolute abundance is a
fold change of composition plus a fold change of load. Every
compositional method assumes something about the second term; a scale
model says what, and how sure that is (Nixon et al. 2025):

|  |  |
|----|----|
| Information available | Scale model |
| The clr's centre (the geometric mean of the features) is plausible: most features don't change | `scale_model = 'clr'` (default), `scale_sd = 0.5` |
| Total load plausibly doesn't differ systematically between groups | `scale_model = 'tss'`, `scale_sd = 0.5` |
| Measured or predicted total load per sample (flow cytometry, qPCR, spike-ins, a load predictor) | `load`, with `load_sd` its error (log2) |
| Certainty in either assumption (a normalization, as in most methods) | `scale_sd = 0` |

With `'clr'`, each sample's log2 scale is minus its mean log2 proportion
(the clr), plus \\x_s^\top\Lambda\\; with `'tss'`, it is
\\x_s^\top\Lambda\\ alone; in both, \\\Lambda \sim N(0,\\ `scale_sd`\\^2
I)\\ is drawn afresh in each draw, one value per design column, so that
samples with the same design share a shift and every coefficient gets
its own uncertainty, added to its estimate's spread over the draws. With
`load`, each sample's log2 scale is \\N(\log_2\\ `load`\\\_s,\\
`load_sd`\\\_s^2)\\, independently per sample. A larger `scale_sd` (or
`load_sd`) widens the averaged p-values, so only changes clear of
plausible changes in load are rejected; it controls false discoveries
when the assumed scale is wrong, at a cost in power (Nixon et al. 2025;
Dos Santos et al. 2026). Check how the results depend on it:
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
with `scale_sd = TRUE` (its default) reruns the model at `scale_sd = 0`,
`0.25`, `0.5` and `1`. With a scale model, use many draws: the p-values
average over the rare large shifts.

**Units.** Every estimate is in log2 units of absolute abundance, as the
scale model defines it (the `log_base` attribute). With `'clr'` and
`scale_sd = 0` the coefficients are those of a regression of each
feature's clr values (log2); the intercept is then a feature's mean clr
value in the reference samples. With `load`, they are log2 changes of
absolute abundance; the unit of `load` shifts only the intercept.

**Relation to
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md).**
For the same `seed` the two functions draw the same Gamma variables for
a sample (one random stream per draw and sample of the table), so with
`scale_model = 'clr'`, `scale_sd = 0` and `~ group` for two groups,
`estimate` for the group's column is
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)'s
`log2_fc` for `contrast = c(<second group>, <first group>)` (to
rounding), and `resid_sd` and `mean` are its `pooled_sd` and `mean`. The
tests differ: an OLS t-test with HC3 standard errors here
(`se_type = 'classical'` gives the pooled-variance t-test), Welch's
t-test there; and their scale models draw different shifts (one per
design column here, one for the contrast there).

**Repeated measures.** With a random intercept,
`~ status + (1 | subject)`, each draw's model is a linear mixed model,
fitted by REML, with Satterthwaite's degrees of freedom: ALDEx3's
`method = "lme4"`, whose fits use lme4 and lmerTest (McGovern &
Silverman 2026), with mieco's REML fit instead (as
[`linda()`](https://cmmr.github.io/mieco/reference/linda.md)'s): one
random intercept, of a column of `data`, with at least two values and
fewer values than samples; random slopes and several random terms are
not supported. mieco finds the exact REML optimum, where lme4's
optimizer stops close to it, so results agree with ALDEx3's to about
`1e-5`. A mixed model takes longer: about 0.1 ms of CPU time per feature
and draw for 100 samples in 25 groups, where a linear model takes a few
microseconds.

**Matching ALDEx3.** Given the same Dirichlet and scale draws, the
results are those of ALDEx3 1.4.0's `aldex()` (`method = "lm"`,
`test = "t.HC3"`, `"t.HC0"` or `"t"`) and
[`summary()`](https://rdrr.io/r/base/summary.html) to about `1e-12`: the
tests feed both the same draws. The draws themselves come from mieco's
own samplers (on PCG, not R's
[`rgamma()`](https://rdrr.io/r/stats/GammaDist.html) and
[`rnorm()`](https://rdrr.io/r/stats/Normal.html)), so for the same data
the results differ from ALDEx3's by Monte Carlo error only. Differences
from ALDEx3: least squares by a QR decomposition, not the normal
equations (more accurate for ill-conditioned designs); the default
`n_draws = 1000` (2,000); ALDEx3 needs a scale model to be named, here
`'clr'` with `scale_sd = 0.5` is the default; the intercept's rows are
kept (ALDEx3's [`summary()`](https://rdrr.io/r/base/summary.html) drops
them); a rank-deficient design is an error (as in ALDEx3, where
[`solve()`](https://rdrr.io/r/base/solve.html) fails); with HC3 standard
errors, a sample of leverage 1 (the only sample of a group) makes the
standard errors and p-values `NaN`, with a warning, where ALDEx3 gives
meaningless numbers; ALDEx3's `coefficient.sm()` (a prior on each
coefficient's shift), custom scale functions, correlated load errors
(`s.cov`), one-sided tests, the `nlme` and `blmm` mixed-model engines
and the effect-size diagnostics of `aldex.effect()` are not offered; and
there is no streaming, as no draws are kept.

**Computation.** The draws run in parallel C, one at a time, with memory
for one draw (8 bytes per value of the table); every sample of every
draw has its own random stream, so results are identical for any number
of `cpus`.

## Same names in other packages

ALDEx3's `aldex()` is the original method (see **Matching ALDEx3**).
ALDEx2's `aldex.glm()` (Bioconductor) also fits a linear model to each
clr draw, without a scale model by default: with `scale_sd = 0` and
`se_type = 'classical'`, its estimates and standard errors agree with
this function's to Monte Carlo error (its p-values are averages of the
draws' p-values, not ALDEx3's aggregation of their two tails).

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

McGovern, K. C., & Silverman, J. D. (2026). Scale reliant mixed effects
models enhance microbiome data analysis. *Microbiome*, 14, 117.
[doi:10.1186/s40168-026-02377-x](https://doi.org/10.1186/s40168-026-02377-x)

Nixon, M. P., Gloor, G. B., & Silverman, J. D. (2025). Incorporating
scale uncertainty in microbiome and gene expression analysis as an
extension of normalization. *Genome Biology*, 26, 139.
[doi:10.1186/s13059-025-03609-3](https://doi.org/10.1186/s13059-025-03609-3)

Dos Santos, S. J., Murariu, A. C., Silverman, J. D., & Gloor, G. B.
(2026). Not every gene is special: modelling scale controls the false
discovery rate when analysing high-throughput sequencing data. *PLOS
Computational Biology*, 22(9), e1014728.
[doi:10.1371/journal.pcbi.1014728](https://doi.org/10.1371/journal.pcbi.1014728)

Nishijima, S., Stankevic, E., Aasmets, O., et al. (2025). Fecal
microbial load is a major determinant of gut microbiome variation and a
confounder for disease associations. *Cell*, 188, 222-236.
[doi:10.1016/j.cell.2024.10.022](https://doi.org/10.1016/j.cell.2024.10.022)

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician*, 54, 217-224.

## See also

[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
[`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md) for
loads.

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Two groups and a numeric covariate.
    set.seed(1)
    x <- matrix(rpois(16 * 20, 50), 16, 20, dimnames = list(NULL, paste0('f', 1:20)))
    x[9:16, 1:3] <- x[9:16, 1:3] * 4
    meta <- data.frame(trt = rep(c('control', 'treated'), each = 8), age = 21:36)

    res <- dirmult_lm(x, ~ trt + age, meta, n_draws = 200)
    res
#> # A data.frame: 60 × 8
#> # Dirichlet-Multinomial Linear Model
#>    feature covariate   estimate     se   dof  p_value p_adjusted reject
#>    <chr>   <chr>          <dbl>  <dbl> <dbl>    <dbl>      <dbl>  <lgl>
#>  1 f1      (Intercept) -0.504   0.616     13 0.49        0.843    FALSE
#>  2 f1      trttreated   1.36    0.211     13 0.011       0.0442    TRUE
#>  3 f1      age         -0.00233 0.024     13 0.507       0.509    FALSE
#>  4 f2      (Intercept)  0.319   0.616     13 0.595       0.877    FALSE
#>  5 f2      trttreated   1.66    0.263     13 0.00156     0.0134    TRUE
#>  6 f2      age         -0.0379  0.0256    13 0.493       0.501    FALSE
#>  7 f3      (Intercept)  0.561   0.789     13 0.545       0.874    FALSE
#>  8 f3      trttreated   1.92    0.271     13 0.000759    0.00768   TRUE
#>  9 f3      age         -0.0487  0.0328    13 0.49        0.501    FALSE
#> 10 f4      (Intercept)  0.265   0.91      13 0.697       0.917    FALSE
#> # … 50 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, scale_model, scale_sd, se_type,
#> #   n_draws, pseudocount, alpha, p_adjust, seed, log_base, mean, resid_sd,
#> #   n_samples
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().


    # Measured loads, with a log2 error of 0.25.
    meta$load <- c(rep(1e9, 8), rep(2e9, 8))
    dirmult_lm(x, ~ trt, meta, load = 'load', load_sd = 0.25, n_draws = 200)
#> # A data.frame: 40 × 8
#> # Dirichlet-Multinomial Linear Model
#>    feature covariate   estimate    se   dof  p_value p_adjusted reject
#>    <chr>   <chr>          <dbl> <dbl> <dbl>    <dbl>      <dbl>  <lgl>
#>  1 f1      (Intercept)   25.6   0.141    14  3.9e-23    4.2e-23   TRUE
#>  2 f1      trttreated     2.36  0.178    14 2.38e-08   1.87e-07   TRUE
#>  3 f2      (Intercept)   25.6   0.15     14 4.09e-23   4.37e-23   TRUE
#>  4 f2      trttreated     2.37  0.187    14 4.28e-08   3.01e-07   TRUE
#>  5 f3      (Intercept)   25.6   0.136    14  2.8e-23   3.06e-23   TRUE
#>  6 f3      trttreated     2.54  0.177    14 7.68e-09   6.72e-08   TRUE
#>  7 f4      (Intercept)   25.6   0.141    14  1.5e-23   1.67e-23   TRUE
#>  8 f4      trttreated     0.534 0.197    14   0.0406     0.0656  FALSE
#>  9 f5      (Intercept)   25.6   0.128    14 1.72e-23   1.94e-23   TRUE
#> 10 f5      trttreated     0.554 0.185    14   0.0313     0.0552  FALSE
#> # … 30 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, scale_model, scale_sd, load_sd,
#> #   se_type, n_draws, pseudocount, alpha, p_adjust, seed, log_base, mean,
#> #   resid_sd, n_samples

    # Which decisions hold over a range of scale uncertainties.
    sens <- da_sensitivity(x, 'dirmult_lm', 'trt', meta, scale_sd = TRUE, n_draws = 100)
    plot(sens, 'curve')

```
