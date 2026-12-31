# Fold Differences Relative to the Typical Feature, with Robust Score Tests (radEmu)

Estimates how many times more abundant each feature is with one unit
more of a covariate, or in one group than another, relative to how much
the typical feature changes (Clausen, Teichman & Willis 2026). It needs
no pseudocount and no reference feature, allows each sample and each
feature its own detection efficiency, and tests each difference with a
robust score test, which keeps its error rate with few samples and
overdispersed counts.

## Usage

``` r
rademu(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  subjects = NULL,
  penalize = TRUE,
  score_tests = TRUE,
  constraint_param = 0.1,
  margin = 1L,
  alpha = 0.05,
  p_adjust = "BH",
  conf_level = 0.95,
  max_iters = 1000L,
  tol = 1e-04,
  max_abs_coef = 250,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. Any non-negative values are
  accepted, such as coverages, but not relative abundances: the penalty
  assumes that a value of 1 is about one observation. Every sample needs
  counts. Features that are zero in every sample are left out of the fit
  and get `NA` results (radEmu stops).

- formula:

  The model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. Factors (and character or
  logical columns) are coded with treatment contrasts, the first level
  (in sorted order, or a factor's own order) the reference. Fixed
  effects only, with an intercept. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. `NULL` (the default) is `~ groups`.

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

- subjects:

  For repeated measures: which samples are of the same subject (or cage,
  site, ...), as the name of a column of `data` or a vector with one
  value per sample (radEmu's `cluster`). The standard errors and tests
  then allow for correlation within subjects; the estimates do not
  change. `NULL` (the default): independent samples. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when not given.

- penalize:

  `TRUE` (the default) for estimates with Firth's bias reduction, which
  are finite even for a feature that is absent from a group; `FALSE` for
  maximum likelihood, where such a feature has no finite estimate (the
  one given is where the fit stopped) and no standard error or test, and
  the tests of the others can take long.

- score_tests:

  Which coefficients get a robust score test, the slow part: each test
  fits the whole model again without the difference it tests (see **Run
  time**).

         * `TRUE` (the default): every covariate of every feature.
         * `FALSE`: none. The p-values are then of robust Wald tests,
           which take no more time, but reject true null hypotheses too
           often in small samples.
         * Names of covariates (design columns, such as `"statussick"`)
           or of terms of the model (`"status"`): only those, for every
           feature.
         * A data frame with the columns `covariate` (either kind of
           name) and `feature`: only those pairs (radEmu's `test_kj`).

         The coefficients left untested have `NA` p-values, and do not
         count in the adjustment of the others'.

- constraint_param:

  What "the typical feature" is: the smoothing of the median (a
  pseudo-Huber median) of a covariate's coefficients over the features,
  which is set to 0. Differences from the median much larger than
  `constraint_param` count about as in a median, smaller ones as in a
  mean. Default `0.1`, as in radEmu; from `0.001` (nearly the median) to
  `1000` (the mean).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- alpha:

  The significance level behind `reject`. Default `0.05`.

- p_adjust:

  How to adjust the p-values over features, per covariate: `'BH'` (the
  default) or any other method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). `NA`
  p-values are left out of the family.

- conf_level:

  The confidence level of `ci_lower` and `ci_upper`. Default `0.95`.

- max_iters:

  The most rounds of the penalized fit (cycles of the likelihood fit
  when `penalize = FALSE`). Default `1000`. The null fits of the score
  tests keep radEmu's own limits and tolerances.

- tol:

  The estimates are final when no coefficient moves by `tol` or more in
  a round of the penalized fit. Default `1e-4`; at least `1e-8`.

- max_abs_coef:

  The largest coefficient allowed, in absolute value, relative to the
  reference that the fit uses internally. Default `250`. A warning says
  when an estimate comes near it.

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
of kind `c("rademu", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[rademu_plots](https://cmmr.github.io/mieco/reference/rademu_plots.md))
with a row per feature and covariate (every design column but the
intercept), in the order of `counts`:

- `feature`: the feature's name, or its index as text.

- `covariate`: the design column, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it (`'statussick'`, `'age'`).

- `estimate`: the log fold difference (natural log), relative to the
  typical feature: 1 means that the feature is \\e = 2.72\\ times more
  abundant, compared with the typical fold difference of the features in
  the table.

- `se`, `ci_lower`, `ci_upper`: its robust standard error and Wald
  confidence interval at `conf_level`.

- `statistic`: the robust score statistic (with `score_tests = FALSE`,
  the squared Wald statistic), \\\chi^2_1\\ without a difference.

- `p_value`: its p-value (`NA`: not tested, or a zero comparison).

- `p_adjusted`: adjusted with `p_adjust`, per covariate.

- `reject`: `p_adjusted <= alpha` (`FALSE` where `NA`).

- `zero_comparison`: whether the coefficient compares two groups where
  the feature has no counts in either (a factor with three levels or
  more). Their p-values can be misleadingly small, so those of 0.01 or
  less are `NA`, as in radEmu.

Attributes: `method` (`'rademu'`), `formula`, `term` (the term of
interest, or `NULL`), `design` (the model matrix), `test` (`'score'` or
`'wald'`), `penalize`, `constraint_param`, `conf_level`, `subjects`
(each sample's, or `NULL`), `alpha`, `p_adjust`, `log_base` (\\e\\),
`coef` (the coefficients, a design column \\\times\\ feature matrix,
intercept included), `sample_effects` (\\z_i\\, named by sample),
`fit_converged` (whether the estimates did), `converged` (whether each
score test's null fit did, a feature \\\times\\ covariate matrix, `NA`
where untested) and `mean` (the log10 mean relative abundance, per
feature).

## Details

**The model.** The mean count of feature \\j\\ in sample \\i\\ is
\\E(Y\_{ij}) = \exp(z_i + x_i^\top \beta_j)\\. Each sample has its own
effect \\z_i\\, for its sequencing depth and everything else that
multiplies all of its counts, and each feature's detection efficiency is
in its intercept, so both cancel out of the differences. Only the mean
is modelled: the fit uses the Poisson likelihood, but the standard
errors and tests come from how much the samples' scores vary, so the
counts may be overdispersed.

**What the estimates are relative to.** Counts can't tell a change in
all the features from a change in the depth: adding a constant to a
covariate's coefficients in every feature changes nothing. So the
estimates of each covariate are shifted to put their smoothed median at
0 (`constraint_param`), and each says how much more a feature changes
than the typical one. When most features do not change, that is the
change in absolute abundance; when more than half change the same way,
it is less. There is no reference feature, and no choice of one:
radEmu's option of another constraint (one feature, or a set of them) is
not offered.

**The tests.** The score test of a coefficient fits the model with that
feature's difference held to the typical one, and asks how strongly the
samples pull away from it (Guo et al. 2005, with their small-sample
factor \\n / (n - 1)\\, or that of the number of subjects). The
manuscript recommends it over the Wald test, whose intervals are
reported because they come at no cost: the two can disagree, so an
interval that leaves out 0 is not always a rejection. In simulations
without differences (40 overdispersed features in two groups), the score
test rejected at 0.05 in 6.7%, 4.4% and 4.2% of tests with 10, 20 and 50
samples, the Wald test in 18.7%, 11.6% and 7.8%.

The null fits stop at radEmu's tolerances, and some have more than one
solution, so a score p-value is less exact than its digits: fitting the
same null models by radEmu's different algorithms (which one runs
depends on the design and the number of features) moved most p-values by
less than 0.01 but some by up to 0.14. Do not read much into 0.04
against 0.06. A null fit that doesn't settle at all gives a cruder
p-value still: a warning says how many of the tests those are, and names
some; the attribute `converged` marks them.

**Run time.** One test is one fit of the whole model, so
`score_tests = TRUE` fits it once per feature and covariate. What
matters most is the design. With groups only, every sample of a group
has the same expected composition and the time hardly depends on the
number of samples; a numeric covariate makes every sample its own case.
On one core, testing one covariate of every feature took, on simulated
counts:

|          |                                  |                                 |
|----------|----------------------------------|---------------------------------|
| Features | Two groups (50 to 1,000 samples) | Two groups and a number         |
| 100      | 0.1 s                            | 1 s (50 samples)                |
| 200      | 1 to 3 s                         | 7 s (100 samples), 16 s (1,000) |
| 300      | 8 s                              | 30 s (200 samples)              |
| 1,000    | 2 minutes                        | 12 minutes (100 samples)        |

Four cores take about a third of that. A few null fits do not settle and
take much longer, mostly when there are hardly more samples than
coefficients, or without the penalty. To save time, name what you want
to test in `score_tests` (the covariates you adjust for need no tests),
drop rare features first
([`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)),
or look at the estimates with `score_tests = FALSE`. With a numeric
covariate, memory grows with the square of the number of samples (8
bytes per pair) and, per thread, with samples \\\times\\ features.

**Differences from radEmu.** A port of radEmu 2.3.2.0's `emuFit()`: the
same starts, steps and stopping rules, so the results agree although the
null fits stop early: estimates to about \\10^{-8}\\, score statistics
to about \\10^{-6}\\. With a numeric covariate, or 150 features or more,
a few statistics differ by up to 1%, as radEmu's own do when the samples
are given in another order. The linear algebra is mieco's own, and
hundreds of times as fast. Beyond that:

- Adjusted p-values and `reject` are added; radEmu reports raw p-values.

- `constraint_param` applies to every fit. radEmu's null fits for
  designs of groups with 20 to 149 features always use 0.1, whatever is
  asked for.

- `max_abs_coef` applies with `penalize = FALSE` too, where radEmu
  always uses 50: features absent from a group have other (equally
  arbitrary) estimates.

- Features without counts are left out, not an error, and features
  without names are numbered.

- Factors are coded with treatment contrasts whatever
  [`options()`](https://rdrr.io/r/base/options.html) say.

**Computation.** Samples with the same design row are fitted as one, and
the information matrix is solved by its structure (a small block per
feature), in C, threaded over the tests (`cpus`); results are identical
for any number of threads.

## Same names in other packages

None known: radEmu's own function is `emuFit()`.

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

Clausen, D. S., Teichman, S., & Willis, A. D. (2026). Estimating ratios
of means of multicategory data observed with sample and category
perturbations. *Biometrika*, 113(2).
[doi:10.1093/biomet/asag009](https://doi.org/10.1093/biomet/asag009)

Kosmidis, I., & Firth, D. (2011). Multinomial logit bias reduction via
the Poisson log-linear model. *Biometrika*, 98(3), 755-759.
[doi:10.1093/biomet/asr026](https://doi.org/10.1093/biomet/asr026)

Guo, X., Pan, W., Connett, J. E., Hannan, P. J., & French, S. A. (2005).
Small-sample performance of the robust score test and its modifications
in generalized estimating equations. *Statistics in Medicine*, 24(22),
3479-3495. [doi:10.1002/sim.2161](https://doi.org/10.1002/sim.2161)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md),
[`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
[`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md),
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[rademu_plots](https://cmmr.github.io/mieco/reference/rademu_plots.md).

## Examples

``` r
    # Counts of 30 features in 20 samples; features 1 to 3 four times as
    # abundant in 'case'.
    set.seed(1)
    n  <- 20
    g  <- rep(c('control', 'case'), each = n / 2)
    mu <- matrix(rep(exp(rnorm(30, 2)), each = n), n, 30)
    mu[g == 'case', 1:3] <- mu[g == 'case', 1:3] * 4
    x  <- matrix(rnbinom(n * 30, mu = mu, size = 2), n, 30)
    colnames(x) <- paste0('f', 1:30)
    meta <- data.frame(status = factor(g, c('control', 'case')), age = round(runif(n, 20, 70)))

    res <- rademu(x, groups = 'status', data = meta, cpus = 1)
    head(res)
#> # A data.frame: 6 × 11
#> # radEmu
#>   feature covariate  estimate    se ci_lower ci_upper statistic p_value
#>   <chr>   <chr>         <dbl> <dbl>    <dbl>    <dbl>     <dbl>   <dbl>
#> 1 f1      statuscase    1.62  0.377    0.882   2.36       7.27  0.00702
#> 2 f2      statuscase    1.17  0.329    0.526   1.82       5.71  0.0168
#> 3 f3      statuscase    0.888 0.4      0.105   1.67       3.81  0.051
#> 4 f4      statuscase   -0.329 0.301   -0.919   0.26       1.52  0.217
#> 5 f5      statuscase   -0.724 0.376   -1.46    0.0126     3.04  0.0812
#> 6 f6      statuscase    0.117 0.325   -0.521   0.754      0.153 0.695
#> # … 3 more columns: p_adjusted <dbl>, reject <lgl>, zero_comparison <lgl>
#> # Attributes: method, formula, term, design, test, penalize, constraint_param,
#> #   conf_level, alpha, p_adjust, log_base, coef, sample_effects,
#> #   fit_converged, converged, mean, n_samples
    res$feature[res$reject]
#> character(0)

    # Adjusted for age, testing status alone.
    rademu(x, ~ status + age, meta, score_tests = 'status', cpus = 1)
#> # A data.frame: 60 × 11
#> # radEmu
#>    feature covariate  estimate      se ci_lower ci_upper statistic  p_value
#>    <chr>   <chr>         <dbl>   <dbl>    <dbl>    <dbl>     <dbl>    <dbl>
#>  1 f1      statuscase  1.73    0.414     0.915    2.54       5.26   0.0218
#>  2 f1      age        -0.0098  0.0184   -0.0459   0.0263    NA     NA
#>  3 f2      statuscase  1.5     0.299     0.913    2.08       7.14   0.00753
#>  4 f2      age        -0.0442  0.00785  -0.0596  -0.0289    NA     NA
#>  5 f3      statuscase  0.767   0.428    -0.0709   1.61       2.67   0.102
#>  6 f3      age         0.0172  0.0146   -0.0114   0.0458    NA     NA
#>  7 f4      statuscase -0.328   0.278    -0.872    0.217      0.988  0.32
#>  8 f4      age         0.00332 0.0127   -0.0215   0.0282    NA     NA
#>  9 f5      statuscase -0.848   0.374    -1.58    -0.115      4.22   0.04
#> 10 f5      age         0.0174  0.0146   -0.0113   0.046     NA     NA
#> # … 50 more rows
#> # … 3 more columns: p_adjusted <dbl>, reject <lgl>, zero_comparison <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, test, penalize, constraint_param,
#> #   conf_level, alpha, p_adjust, log_base, coef, sample_effects,
#> #   fit_converged, converged, mean, n_samples

    # Estimates and intervals only.
    rademu(x, ~ status + age, meta, score_tests = FALSE, cpus = 1)
#> # A data.frame: 60 × 11
#> # radEmu
#>    feature covariate  estimate      se ci_lower ci_upper statistic  p_value
#>    <chr>   <chr>         <dbl>   <dbl>    <dbl>    <dbl>     <dbl>    <dbl>
#>  1 f1      statuscase  1.73    0.414     0.915    2.54     17.4    3.07e-05
#>  2 f1      age        -0.0098  0.0184   -0.0459   0.0263    0.284     0.594
#>  3 f2      statuscase  1.5     0.299     0.913    2.08     25.2    5.27e-07
#>  4 f2      age        -0.0442  0.00785  -0.0596  -0.0289   31.8    1.74e-08
#>  5 f3      statuscase  0.767   0.428    -0.0709   1.61      3.22     0.0728
#>  6 f3      age         0.0172  0.0146   -0.0114   0.0458    1.39      0.238
#>  7 f4      statuscase -0.328   0.278    -0.872    0.217     1.39      0.238
#>  8 f4      age         0.00332 0.0127   -0.0215   0.0282    0.0683    0.794
#>  9 f5      statuscase -0.848   0.374    -1.58    -0.115     5.14     0.0234
#> 10 f5      age         0.0174  0.0146   -0.0113   0.046     1.41      0.235
#> # … 50 more rows
#> # … 3 more columns: p_adjusted <dbl>, reject <lgl>, zero_comparison <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, test, penalize, constraint_param,
#> #   conf_level, alpha, p_adjust, log_base, coef, sample_effects,
#> #   fit_converged, converged, mean, n_samples
```
