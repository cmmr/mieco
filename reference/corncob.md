# Beta-binomial Regression of Abundance and Variability (corncob)

Tests each feature for differential abundance, and optionally for
differential variability, with corncob's beta-binomial regression
(Martin, Witten & Willis 2020): each feature's count out of its sample's
total is beta-binomial, with its mean relative abundance and its
over-dispersion each a logistic-linear model of the covariates. A
feature's abundance is then tested while its variability is modelled,
and the other way round.

## Usage

``` r
corncob(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  phi_formula = NULL,
  lrt = FALSE,
  variability = FALSE,
  n_draws = 0L,
  margin = 1L,
  alpha = 0.05,
  p_adjust = "BH",
  max_iters = 100L,
  tol = 1e-10,
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. Whole numbers only: corncob
  models each count out of its sample's total, the sum of the sample's
  counts over every feature of the table (corncob's `M`). Features that
  are zero in every sample get `NA` results.

- formula:

  The abundance model, a one-sided formula over the columns of `data`,
  such as `~ status + age`, or the same as a string (corncob's
  `formula`). Factors (and character or logical columns) are coded with
  treatment contrasts, the first level (in sorted order, or a factor's
  own order) the reference. Fixed effects only. See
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

- phi_formula:

  The variability (over-dispersion) model, a one-sided formula over the
  columns of `data` (corncob's `phi.formula`). `NULL` (the default) is
  the abundance model, as in corncob's examples, so that a feature's
  abundance is tested while its variability may differ with the same
  covariates. `~ 1` gives every sample the same over-dispersion.

- lrt:

  `FALSE` (the default) for Wald tests of the coefficients (from the
  observed information), `TRUE` for likelihood ratio tests, each
  refitting the model without the coefficient (corncob's `test = "Wald"`
  and `"LRT"`).

- variability:

  `TRUE` to also test the coefficients of `phi_formula` (differential
  variability), reported in the columns `phi_*`. Default `FALSE`.

- n_draws:

  `0` (the default) for the tests' asymptotic p-values, or the number of
  parametric bootstrap draws (corncob's `boot = TRUE` with `B`): each
  test's statistic is recomputed on data drawn from the model fitted
  without the coefficient, and the p-value is \\(b + 1) / (B + 1)\\,
  \\b\\ the draws at least as extreme as the data. Each test of each
  feature takes \\B\\ more fits (two with `lrt = TRUE`).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- alpha:

  The significance level behind `reject` (and `phi_reject`). Default
  `0.05`, as corncob's `fdr_cutoff`.

- p_adjust:

  How to adjust the p-values over features, per covariate (and
  separately for the variability tests): `'BH'` (the default; corncob's
  `fdr = "fdr"`) or any other method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). `NA`
  p-values are left out of the family.

- max_iters:

  The most Newton iterations of each fit. Default `100`.

- tol:

  The fits stop when a Newton step would raise the log-likelihood by
  less than `tol` (and take that step). Default `1e-10`.

- seed:

  An integer seed for the bootstrap draws. The same `seed` gives the
  same results, for any number of `cpus`.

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
of kind `c("corncob", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[corncob_plots](https://cmmr.github.io/mieco/reference/corncob_plots.md))
with a row per feature and covariate (every column of the abundance
design but the intercept; with `variability = TRUE`, also those of the
variability design that the abundance design lacks), in the order of
`counts`:

- `feature`: the feature's name, or its index as text.

- `covariate`: the design column, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it (`'statussick'`, `'age'`).

- `estimate`: the abundance coefficient, a log odds ratio (logit scale):
  for a rare feature, close to the natural log fold change of its
  relative abundance.

- `se`: its standard error.

- `statistic`: the Wald statistic \\z\\, or with `lrt = TRUE` the
  likelihood ratio \\2 (\ell_1 - \ell_0)\\.

- `p_value`: its p-value (normal, \\\chi^2_1\\, or the bootstrap's).

- `p_adjusted`: adjusted with `p_adjust`, per covariate.

- `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).

- With `variability = TRUE`: `phi_estimate`, `phi_se`, `phi_statistic`,
  `phi_p_value`, `phi_p_adjusted` and `phi_reject`, the same for the
  coefficient of the variability model (logit of the over-dispersion
  \\\phi\\).

- `reason`: why a feature has no tests (`NA` when it has them): `"zero"`
  (zero in every sample), `"separated"` (its presence is perfectly
  predicted by a design, so its estimates are infinite; corncob's
  discriminant taxa), `"not converged"`, or, with `variability = TRUE`,
  `"no over-dispersion"` (it has the tests of abundance and lacks one of
  variability).

Attributes: `method` (`'corncob'`), `formula`, `phi_formula`, `term`
(the term of interest, or `NULL`), `design` and `phi_design` (the model
matrices), `test` (`'wald'` or `'lrt'`), `variability`, `n_draws`,
`seed`, `alpha`, `p_adjust`, `log_base` (`NA`: the effects are on the
logit scale), `depth` (each sample's total, named by sample), and per
feature (named by feature): `loglik` (the log-likelihood, with the
binomial coefficients), `converged`, `coef_phi` (the variability model's
coefficients, a feature \\\times\\ column matrix, with `se_phi`; `NA`
for a coefficient without a finite estimate) and `mean` (the log10 mean
relative abundance). With `n_draws`, `n_draws_used` (feature \\\times\\
test: the draws whose fits could be used; draws whose presence pattern
makes a design separable are left out).

## Details

**The model.** The count \\W_i\\ of a feature in sample \\i\\, out of
the sample's total \\M_i\\, is beta-binomial: binomial with a
probability drawn from a beta distribution of mean \\\mu_i\\ and
over-dispersion \\\phi_i\\, so that \\E(W_i) = M_i \mu_i\\ and
\\\mathrm{Var}(W_i) = M_i \mu_i (1 - \mu_i) (1 + (M_i - 1) \phi_i)\\,
with \\\mathrm{logit}(\mu_i) = x_i^\top \beta\\ (`formula`) and
\\\mathrm{logit}(\phi_i) = z_i^\top \beta^\*\\ (`phi_formula`). The
coefficients \\\beta\\ describe differences in relative abundance;
\\\beta^\*\\ differences in how much it varies between samples beyond
sampling (the "Anna Karenina" pattern, where dysbiotic communities vary
more). Each is estimated while the other is modelled, so a change in
variability is not mistaken for one in abundance. Like the other DA
methods here, it compares abundances relative to each sample's total.

**Fitting.** The parameters maximize the likelihood, by Newton steps on
the observed information (damped where a step would lower the
likelihood), from a binomial GLM's coefficients and a moment estimate of
\\\phi\\. The standard errors come from the inverse of the observed
information (corncob's model-based standard errors), and the Wald test
compares \\\hat\beta_j / \mathrm{se}\_j\\ with the normal distribution,
as corncob's `differentialTest()` and `waldchisq()` do. The likelihood
ratio test refits the model without the coefficient.

**Separation.** When a feature is absent from every sample of a group,
or more generally when a direction of the design keeps the fit of the
samples where the feature is present and only lowers (raises) the mean
(variability) where it is absent, the likelihood has no maximum and the
estimates diverge. Such features are found exactly beforehand (by a
linear feasibility problem on the null space of the design over the
samples where the feature is present), and reported with
`reason = "separated"` and `NA` tests, as corncob filters its
discriminant taxa.

**No over-dispersion.** Where a feature's counts vary no more than
binomial ones do (over all samples, or within a group that `phi_formula`
tells apart), the likelihood is highest at \\\phi = 0\\, and
\\\mathrm{logit}(\phi)\\ has no finite estimate. The fit is then that
limit: those samples are binomial, the abundance coefficients and their
tests are as good as any other feature's, and the variability
coefficients that would be infinite are `NA`. (corncob reports the
number at which its optimizer stopped, about -15, with a standard error
of thousands.)

**Benchmarks.** corncob is one of the few methods that model
variability. In Nearing et al. (2022) its results resembled the other
count models', with many significant features and inflated false
discoveries on some data; Yang & Chen (2022) found it did not control
the FDR in some settings. Check its findings with
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
(which reruns it with `phi_formula = "~1"`) and with the plain tests
([`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)).

**Differences from corncob.** Written from corncob 0.4.2's documentation
and outputs (its code was not read). The fits are solved to full
precision (corncob's trust-region optimizer stops at its own tolerance),
so estimates and standard errors agree with corncob's to about
\\10^{-6}\\, not to rounding. Every coefficient is tested on its own,
with one row per feature and covariate (corncob's `differentialTest()`
tests the difference between two models, one p-value per feature; for a
term of one column, a two-level factor or a number, the two agree). The
Wald p-values are normal, as `differentialTest()`'s; corncob's
[`summary()`](https://rdrr.io/r/base/summary.html) of one fit uses a
t-distribution on \\n - p - q\\ degrees of freedom. A bootstrap draw
that would be separated is left out (its count is in `n_draws_used`).
Not offered: robust (sandwich) standard errors, Rao score tests,
contrasts (`contrastsTest()`), links other than the logit, and
non-integer counts.

**Computation.** The table is read by feature from its sparse form, and
every feature's fits run in C, threaded over features (`cpus`); results
are identical for any number of threads. The bootstrap draws of each
feature and test come from their own random number stream.

## Same names in other packages

None known: corncob's own functions are `bbdml()` and
`differentialTest()`.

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

Martin, B. D., Witten, D., & Willis, A. D. (2020). Modeling microbial
abundances and dysbiosis with beta-binomial regression. *Annals of
Applied Statistics*, 14(1), 94-115.
[doi:10.1214/19-AOAS1283](https://doi.org/10.1214/19-AOAS1283)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
differential abundance analysis methods: current status and potential
solutions. *Microbiome*, 10, 130.
[doi:10.1186/s40168-022-01320-0](https://doi.org/10.1186/s40168-022-01320-0)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
[`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
[corncob_plots](https://cmmr.github.io/mieco/reference/corncob_plots.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Counts of 40 features in 24 samples; features 1 to 4 more abundant
    # in 'case', features 5 and 6 more variable there.
    set.seed(1)
    n  <- 24
    g  <- rep(c('control', 'case'), each = n / 2)
    mu <- rep(exp(seq(-6, -3, length.out = 40)), each = n)
    mu <- matrix(mu, n, 40)
    mu[g == 'case', 1:4] <- mu[g == 'case', 1:4] * 3
    phi <- matrix(0.01, n, 40)
    phi[g == 'case', 5:6] <- 0.2
    p <- matrix(rbeta(n * 40, mu * (1 - phi) / phi, (1 - mu) * (1 - phi) / phi), n, 40)
    x <- matrix(rbinom(n * 40, 5000, p), n, 40, dimnames = list(NULL, paste0('f', 1:40)))
    meta <- data.frame(status = g)

    res <- corncob(x, groups = 'status', data = meta, variability = TRUE, cpus = 1)
    head(res)
#> # A data.frame: 6 × 15
#> # corncob
#>   feature covariate     estimate    se statistic p_value p_adjusted reject
#>   <chr>   <chr>            <dbl> <dbl>     <dbl>   <dbl>      <dbl>  <lgl>
#> 1 f1      statuscontrol    -1.94 0.665     -2.91 0.00359     0.0719  FALSE
#> 2 f2      statuscontrol    -1.8  0.552     -3.26 0.00111     0.0445   TRUE
#> 3 f3      statuscontrol    -1.19 0.768     -1.55 0.122       0.356   FALSE
#> 4 f4      statuscontrol    -1.07 0.604     -1.78 0.0749      0.356   FALSE
#> 5 f5      statuscontrol     1.8  1.47       1.22 0.221       0.442   FALSE
#> 6 f6      statuscontrol     3.08 2          1.53 0.125       0.356   FALSE
#> # … 7 more columns: phi_estimate <dbl>, phi_se <dbl>, phi_statistic <dbl>,
#> #   phi_p_value <dbl>, phi_p_adjusted <dbl>, phi_reject <lgl>, reason <chr>
#> # Attributes: method, formula, phi_formula, term, design, phi_design, test,
#> #   variability, n_draws, seed, alpha, p_adjust, log_base, depth, loglik,
#> #   converged, coef_phi, se_phi, mean, n_samples
    res$feature[res$reject]
#> [1] "f2"
    res$feature[res$phi_reject]
#> character(0)

    # Likelihood ratio tests, the variability the same in every sample.
    corncob(x, ~ status, meta, phi_formula = ~ 1, lrt = TRUE, cpus = 1)
#> # A data.frame: 40 × 9
#> # corncob
#>    feature covariate     estimate    se statistic  p_value p_adjusted reject
#>    <chr>   <chr>            <dbl> <dbl>     <dbl>    <dbl>      <dbl>  <lgl>
#>  1 f1      statuscontrol   -1.9   0.471    17.1   3.57e-05   0.000476   TRUE
#>  2 f2      statuscontrol   -1.05  0.435     5.84    0.0157   0.104     FALSE
#>  3 f3      statuscontrol   -1.96  0.47     18.1   2.08e-05   0.000417   TRUE
#>  4 f4      statuscontrol   -1.17  0.434     7.63   0.00575   0.046      TRUE
#>  5 f5      statuscontrol    2.26  0.772    12.3   0.000446   0.00446    TRUE
#>  6 f6      statuscontrol    3.23  1.04     20.2   6.92e-06   0.000277   TRUE
#>  7 f7      statuscontrol    0.508 0.384     1.73     0.189   0.468     FALSE
#>  8 f8      statuscontrol    0.254 0.434     0.341    0.559   0.746     FALSE
#>  9 f9      statuscontrol   -0.522 0.445     1.39     0.239   0.478     FALSE
#> 10 f10     statuscontrol   -0.505 0.394     1.62     0.204   0.468     FALSE
#> # … 30 more rows
#> # … 1 more column: reason <chr>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, phi_formula, design, phi_design, test,
#> #   variability, n_draws, seed, alpha, p_adjust, log_base, depth, loglik,
#> #   converged, coef_phi, se_phi, mean, n_samples
```
