# Analysis of Compositions of Microbiomes with Bias Correction (ANCOM-BC)

Estimates each feature's log fold change for every covariate of a linear
model, corrected for the bias that differing sampling fractions cause,
with standard errors and p-values (Lin & Peddada 2020, 2024).
`ancombc()` is ANCOM-BC; `ancombc2()` is ANCOM-BC2, which also corrects
each sample's logs for its estimated sampling fraction before refitting,
adds a variance floor for rare features, uses t tests, and by default
treats zeros as missing values instead of adding a pseudocount. Both
follow scikit-bio's `ancombc()` and `ancombc2()`.

## Usage

``` r
ancombc(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  margin = 1L,
  pseudocount = "auto",
  zeros = NULL,
  max_iters = 100L,
  tol = 1e-05,
  alpha = 0.05,
  p_adjust = "BH",
  sensitivity = FALSE,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

ancombc2(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  margin = 1L,
  pseudocount = 0,
  zeros = NULL,
  bias_counts = NULL,
  var_quantile = 0.05,
  max_iters = 100L,
  tol = 1e-05,
  alpha = 0.05,
  p_adjust = "BH",
  sensitivity = TRUE,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**. Counts,
  proportions, and the output of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  are all accepted: each sample's scale is absorbed by its sampling
  fraction.

- formula:

  The model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string (`'status + age'`, with or
  without the `~`). It may hold interactions (`status * age`), functions
  such as `log(age)`, and no intercept (`~ 0 + status`): see
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md).
  Every factor is coded with treatment contrasts (see **Covariates**).
  `NULL` (the default) is `~ groups`: give `formula`, `groups`, or both.

- data:

  A data frame of sample metadata, with the variables of `formula`. Its
  rows are matched to the samples of `counts` by name when both have
  names (rows for other samples are left out), else by position. A
  single vector or factor is taken as one variable named `group`. Not
  needed when `groups` is given as one value per sample. Samples with a
  missing value (`NA`) in a variable the call uses are left out, with a
  warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  One variable, as the whole model: `groups` alone is
  `formula = ~ groups`, given as the name of a column of `data` or as
  one value per sample (which becomes the variable `group`), as for
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)'s
  other methods. Not used with `formula`.

- term:

  With `formula`, the name of its term of interest: a variable of `data`
  that is a term of `formula`, the grouping the post-hoc tests
  ([`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md))
  compare by default (scikit-bio's `grouping`), which must then be
  categorical with at least three levels. It doesn't change the fit.
  Default: `NULL`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  The value added to every abundance before taking logs. For
  `ancombc()`, `"auto"` (the default) adds nothing when `counts` has no
  zeros, else half the smallest value above zero, to two significant
  digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. For `ancombc2()`, the default `0` adds nothing and
  treats zeros as missing values, as scikit-bio and ANCOMBC do; a
  positive value is added to every value instead.

- zeros:

  A zero replacement to use instead of a pseudocount: the name of a
  method of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). The
  method is then given `replace_zeros(counts, zeros, margin = margin)`,
  proportions without zeros, which need no pseudocount; so `zeros` can't
  be given with `pseudocount`.
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies it. Default: `NULL` (no replacement).

- max_iters:

  The most iterations of the bias-estimating EM algorithm, per
  covariate. Default: `100`.

- tol:

  The EM's convergence tolerance, on the Euclidean norm of the change in
  its eight parameters. Default: `1e-5`.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for multiple testing, over the features,
  separately for each covariate: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (`'BH'`,
  the default, `'holm'`, `'hochberg'`, `'hommel'`, `'bonferroni'`,
  `'BY'`, `'fdr'`, `'none'`).

- sensitivity:

  The pseudocount sensitivity analysis (see **False discoveries**):
  `TRUE` to refit with pseudocounts `0.1`, `0.5` and `1` added to every
  value, as ANCOMBC does (the default for `ancombc2()`, as in ANCOMBC);
  `FALSE` for none (the default for `ancombc()`, for which neither
  ANCOMBC nor scikit-bio offers it); or a vector of positive
  pseudocounts to use instead. The default pseudocounts are on the scale
  of counts: for proportions or other scaled values, give your own (a
  warning says so). With it, the table gains `passed_ss` and
  `reject_robust`. It takes one more fit per pseudocount. Not with
  `zeros`, which turns off `ancombc2()`'s default.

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
  level alone. With `'all'`, the sensitivity analysis adjusts each
  pseudocount's p-values over the levels too.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

- bias_counts:

  `ancombc2()` only: the table to estimate the biases and the sampling
  fractions from, when it isn't `counts`: `NULL` (the default) for
  `counts` itself, or a table of the same samples with other features,
  such as the ASVs that `counts`' genera were summed from (ANCOMBC's
  `data`, with `counts` its `aggregate_data` or `tax_level`;
  scikit-bio's `aggregator`). Its samples are matched to those of
  `counts` by name when both have names (others are left out), else by
  position; it is read with `margin`, unless it is an object that sets
  its own. It must be on the scale of `counts`, as the sampling
  fractions it gives are subtracted from the logs of `counts`: the
  counts that `counts` was summed or filtered from, not proportions or a
  table rarefied separately. Each `pseudocount` (and each of
  `sensitivity`'s) is added to both tables. Not with `zeros`, which
  closes `counts` to proportions. See **The bias table**.

- var_quantile:

  `ancombc2()` only: the quantile of each covariate's coefficient
  variances (over the features) added to every variance of that
  covariate, which keeps rare features with tiny standard errors from
  looking significant (ANCOMBC's `s0_perc`). Between 0 and 1; `0` turns
  it off. Default: `0.05`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
of kind `c("ancombc", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[ancombc_plots](https://cmmr.github.io/mieco/reference/ancombc_plots.md)),
one row per feature and covariate (the covariates of the first feature,
then those of the second, and so on), with columns:

- `feature`: the feature's name (its index, as text, when `counts` has
  no feature names).

- `covariate`: the column of the design, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it: `(Intercept)`, `statusmoderate`, `age`,
  `statusmoderate:age`, ... (scikit-bio's `Intercept`,
  `status[T.moderate]`, ...).

- `log_fc`: the bias-corrected coefficient, a natural-log fold change
  (scikit-bio's `Log(FC)`).

- `se`: its standard error.

- `w`: the test statistic, `log_fc / se`.

- `p_value`: two-sided, from the standard normal (`ancombc()`) or a t
  distribution (`ancombc2()`).

- `p_adjusted`: `p_value` adjusted with `p_adjust`, within each
  covariate.

- `reject`: `TRUE` when `p_adjusted <= alpha`.

- With `sensitivity`: `passed_ss`, `TRUE` when `reject` is the same in
  the fits at every pseudocount (ANCOMBC's `passed_ss`), and
  `reject_robust`, `reject & passed_ss` (ANCOMBC's `diff_robust`): the
  decisions to use.

A coefficient that can't be estimated (with zeros as missing values, a
feature whose observed samples leave a factor with fewer than two
levels, or no samples at all) has `NaN` for `log_fc`, `se` and `w`, a
`p_value` of 1 (which counts in the adjustment) and `reject = FALSE`, as
in scikit-bio and ANCOMBC.

Attributes:

- `method`: `'ancombc'` or `'ancombc2'`.

- `formula`, `term` (the term of interest, or `NULL`), `alpha`,
  `p_adjust`, `max_iters`, `tol`, `pseudocount` (the value used), and
  for `ancombc2()` `var_quantile`.

- `log_base`: `exp(1)`, the base of the logs in `log_fc` (natural logs).

- The fit, for the post-hoc tests: `coef` (features \\\times\\
  covariates: the bias-corrected coefficients, including those that
  can't be estimated), `var` (their variances; for `ancombc2()` adjusted
  for the bias's uncertainty and `var_quantile`), `vcov` (features
  \\\times\\ covariates \\\times\\ covariates: each feature's covariance
  matrix, with `var` on its diagonal), `dof` (`NULL` for `ancombc()`;
  each feature's residual degrees of freedom for `ancombc2()`),
  `estimable` (`NULL` when every coefficient could be estimated, else a
  logical features \\\times\\ covariates matrix), and `design` (the
  samples \\\times\\ covariates model matrix, with
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)'s
  `assign` and `contrasts` attributes, the formula's `term.labels`, and
  `xlevels`, the levels of each factor).

- `bias`: covariates \\\times\\ 3, each covariate's estimated bias
  (`delta_em`, subtracted from the coefficients), its weighted least
  squares estimate (`delta_wls`) and that estimate's variance
  (`var_delta`); `n_iters`: the EM iterations run per covariate. With
  `bias_counts`, these are of its fit.

- Per feature (named by feature), for the effect and MA plots
  ([ancombc_plots](https://cmmr.github.io/mieco/reference/ancombc_plots.md)):
  `resid_sd`, the residual standard deviation of the fit behind the
  variances, \\\sqrt{\mathrm{RSS} / (n\_{obs} - \mathrm{rank})}\\ over
  the feature's observed samples (ANCOM-BC: the initial fit, about each
  sample's estimated sampling fraction; ANCOM-BC2: the final fit), in
  natural logs; `NaN` for a fit that failed or has no residual degrees
  of freedom. For a design of one two-level factor, it is the pooled
  within-group standard deviation. And `mean`, the feature's mean clr
  value (natural logs, with `pseudocount`), or with zeros as missing
  values (`ancombc2()`, `pseudocount = 0`) its mean rclr value, over its
  observed samples.

- `sample_fractions` (`ancombc2()`): each sample's estimated log
  sampling fraction (from `bias_counts`, when given).

- With `sensitivity`: `sensitivity`, a list of `pseudocounts` and `fits`
  (the result of the same call at each of them, without a sensitivity
  analysis of its own), which the post-hoc tests repeat themselves on.

## Details

**The sampling fraction.** A sample's sequencing reads are an unknown
fraction of its community's absolute abundance, and that fraction
differs from sample to sample. In the log scale it shifts every feature
of a sample equally, so a naive log fold change between groups is off by
the groups' difference in mean log sampling fraction, the same for every
feature: ANCOM-BC estimates that shift (the bias) from the distribution
of all features' coefficients and removes it.

With \\L\\ the \\n \times D\\ table of logs (natural logs of the
abundance plus `pseudocount`) and \\X\\ the design:

1.  Each feature's coefficients are fitted by least squares,
    \\\hat\beta_f = X^+ L_f\\, and each sample's mean residual over the
    features estimates its log sampling fraction. Each coefficient's
    variance is a sandwich estimate from the residuals around those.

2.  For each covariate, an EM algorithm fits a three-part normal mixture
    to the features' coefficients: null features, centred on the bias
    \\\delta\\, and features that decrease or increase. The bias is
    subtracted from that covariate's coefficients.

3.  `ancombc()` tests \\W = \hat\beta / \mathrm{se}\\ against the
    standard normal.

`ancombc2()` centres each feature's logs first; after step 2 it
estimates every sample's sampling fraction, subtracts it from the
sample's logs, and fits again (now without sample effects); it then
widens each variance to \\(\mathrm{se} +
\sqrt{\mathrm{var}\_\delta})^2\\, for the bias's uncertainty, adds the
`var_quantile` quantile of the covariate's variances, and tests against
a t distribution with each feature's residual degrees of freedom
(observed samples minus the rank of its design). With zeros as missing
values, each feature is fitted on its observed samples, the sample
effects and coefficients being refined in turn (up to 20 rounds, to a
tolerance of 0.01), as in ANCOMBC. Because that fit stops early,
rescaling some samples' abundances moves the results a little (by up to
about 0.1 in `log_fc` in a test with 30 samples), as it does in
scikit-bio and ANCOMBC; without missing values, any per-sample scaling
is absorbed exactly.

**The bias table.** The bias and the sampling fractions are estimated
from the distribution of many features' coefficients: with few features
(ANCOMBC warns below 50), such as the genera or species of a 16S study,
the estimates are poor. `ancombc2()`'s `bias_counts` estimates them from
a finer table of the same samples instead, the ASVs say, and fits
`counts` with them, as ANCOMBC does with a `tax_level` or an
`aggregate_data`: steps 1 and 2 and the sampling fractions are of
`bias_counts`; then `counts`' logs, less those sampling fractions, are
fitted, and their variances widened with the biases' `var_delta`. The
features need not correspond: `counts` may be sums of `bias_counts`'
features, some of them, or others measured in the same samples on the
same scale. Aggregating first and calling `ancombc2()` on the sums
instead gives other results, as the bias is then estimated from the few
sums. `ancombc()` has no `bias_counts`: ANCOMBC's `ancombc()` estimates
everything from the aggregated table, which is what `ancombc()` on the
sums does.

The EM stops after `max_iters` iterations even if it hasn't converged
(as in scikit-bio and ANCOMBC, without a warning): where
`attr(, 'n_iters')` is as large as `attr(, 'max_iters')`, it stopped
there. Its estimate can then differ from ANCOMBC's by much more than
when it converges (by 0.02 in one test), and from the one it was
approaching by up to 0.7 in another (a small table). In simulated tables
with three covariates, some covariate stopped in 93% of calls at the
default `100`, 45% at `1000` and 3% at `10000`, which took 10 times as
long.

In each iteration the variances of the two non-null components are found
by maximizing their likelihood numerically: with the Nelder-Mead method,
as in scikit-bio, and then with Newton steps to the maximum itself, so
that the results don't depend on where the search happened to stop.

## False discoveries

the sensitivity analysis: **Without the sensitivity analysis,
ANCOM-BC2's (and ANCOM-BC's) decisions can include a high proportion of
false discoveries.** Taking logs needs something done about zeros, and
the results can depend on that choice: a feature can be significant only
because of how its zeros were treated. The analysis refits with each
pseudocount in `sensitivity` added to every value and keeps a decision
only if it is the same in every fit (`reject_robust`). ANCOMBC runs it
by default and its authors strongly recommend it, unless power matters
most; a 2026 benchmark (preprint) found ANCOM-BC2's false discovery rate
controlled with it and greatly inflated without it. Even so, in a
comparison over 69 gut microbiome datasets with ANCOMBC's default
settings (Pelto et al. 2025), ANCOM-BC2's findings replicated least
often of 14 methods: treat them with caution, and compare them with
another method's.

`ancombc2()` runs it by default, as ANCOMBC does; scikit-bio leaves it
to the user (its results are the main columns, which it doesn't change).
For `ancombc()` it is off by default, as neither reference offers it
there; set `sensitivity = TRUE`. It follows ANCOMBC 2.10.1 and later
(and scikit-bio's example): each pseudocount is added to every value
before the whole analysis, which is repeated, and the post-hoc tests
([`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
...) repeat themselves on each fit.

## Covariates

Character and logical variables become factors; every factor is coded
with treatment contrasts, even an ordered one, and its unused levels are
dropped. The **reference level** is a factor's first level, or for
character variables the first value in sorted order
(`sort(method = 'radix')`, C-locale order, as scikit-bio's), so that the
results match scikit-bio's. To choose the reference, make the variable a
factor with that level first, e.g. with
[`stats::relevel()`](https://rdrr.io/r/stats/relevel.html). A numeric
variable is one covariate, its slope.

With zeros as missing values (`ancombc2()`), a feature that is missing
from every sample of a factor's reference level is fitted against its
first observed level instead, and the coefficients re-expressed, as
ANCOMBC does (not for factors in an interaction). A feature whose
observed samples leave a factor with fewer than two levels can't be
estimated (see **Value**).

## Differences from scikit-bio and ANCOMBC

The results are those of scikit-bio's `ancombc()` and `ancombc2()`
(0.7.4), whose algorithm is followed step by step, including its
reproduction of ANCOMBC's handling of zeros, failed fits and missing
reference levels. The one difference is that mieco finishes the EM's
numerical maximizations (see **Details**), which scikit-bio (with
SciPy's Nelder-Mead) and ANCOMBC (with `nloptr`'s) leave a little short
of the maximum, and now and then at a variance of 0 when a larger one is
more likely. In simulated tables, that changes `log_fc` by less than
`1e-6` for 6 covariates in 7, by up to `4e-4` for the others when the EM
converges, and by up to `0.005` when it stops at `max_iters`. Also,
unlike ANCOMBC:

- `var_quantile = 0` adds nothing, as in scikit-bio; ANCOMBC's
  `s0_perc = 0` adds the smallest variance.

- The pseudoinverse is of the design itself, with numpy's cutoff;
  ANCOMBC inverts \\X'X\\ with
  [`MASS::ginv()`](https://rdrr.io/pkg/MASS/man/ginv.html), whose
  tolerance drops columns of a badly scaled design (e.g. a covariate in
  the tens of thousands), and then gives wrong standard errors.

- With zeros as missing values, a factor in an interaction is not
  re-expressed against a feature-local reference level (scikit-bio's
  choice), so such features' coefficients differ from ANCOMBC's.

And unlike both:

- The covariates are named as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names them, and ordered as in R (patsy puts categorical terms before
  numeric ones).

- Zeros in `ancombc()`: scikit-bio refuses them; mieco applies its
  shared pseudocount rule (see `pseudocount`).

- Aggregation (scikit-bio's `aggregator`, ANCOMBC's `tax_level` and
  `aggregate_data`) is `bias_counts`: give the aggregated table as
  `counts` and the table it came from as `bias_counts`. ANCOMBC's
  `struc_zero` finds structural zeros in the aggregated table and leaves
  those features out of it, not out of the table the bias comes from: to
  do the same, find them with
  [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)
  on `counts` and leave them out of `counts` only.

- Not carried over: random effects (ANCOMBC's `rand_formula`), ANCOMBC's
  data preprocessing (`prv_cut`, `lib_cut`; see the examples) and its
  structural-zero detection (see
  [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)).

- The sensitivity analysis is on by default for `ancombc2()`, as in
  ANCOMBC (scikit-bio: not built in), and available for `ancombc()` too
  (ANCOMBC: `ancombc2()` only).

- A design with as many columns as samples, or more, is an error (the
  residuals would all be zero), and so is a rank-deficient one, whose
  coefficients are not unique.

- The p-values of each covariate are adjusted with
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) over the
  features whose p-value isn't `NaN`, as scikit-bio does.

**Computation.** The per-feature fits and variances run in parallel C,
over blocks of features, and the EM in parallel over covariates. Results
are identical for any number of `cpus`, and for dense and sparse
`counts`. Memory: the \\n \times D\\ table of logs, plus \\P^2\\ doubles
per feature for the covariances (and, with zeros as missing, each
feature's masked-design decomposition).

## Same names in other packages

ANCOMBC (Bioconductor) has `ancombc()` and `ancombc2()`, the original
implementations, which take a phyloseq or TreeSummarizedExperiment
object and preprocess it; scikit-bio (Python) has the functions this
follows.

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

Lin, H., & Peddada, S. D. (2020). Analysis of compositions of
microbiomes with bias correction. *Nature Communications*, 11, 3514.

Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of
microbiomes with covariate adjustments and repeated measures. *Nature
Methods*, 21, 83-91.
[doi:10.1038/s41592-023-02092-7](https://doi.org/10.1038/s41592-023-02092-7)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

A configuration-resolved benchmark of differential abundance analysis
methods for human gut 16S rRNA microbiome data (2026). *bioRxiv*
(preprint). doi:10.64898/2026.09.01.748571

## See also

[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md).

## Examples

``` r
    # scikit-bio's example: three disease states and age.
    x <- rbind(
      c(2, 0, 7, 0, 0, 2, 3, 2), c(0, 2, 0, 1, 1, 2, 0, 0),
      c(3, 1, 0, 9, 0, 1, 1, 0), c(2, 0, 1, 8, 1, 0, 11, 46),
      c(1, 0, 1, 1, 0, 0, 2, 2), c(0, 3, 22, 1, 1, 1, 3, 0),
      c(1, 7, 16, 1, 0, 0, 2, 2), c(0, 5, 6, 1, 2, 1, 0, 1),
      c(1, 7, 0, 2, 1, 0, 3, 2), c(0, 6, 4, 2, 0, 2, 2, 1),
      c(3, 13, 7, 0, 0, 0, 3, 9), c(1, 8, 5, 1, 0, 0, 0, 0),
      c(0, 5, 14, 1, 0, 1, 0, 1), c(5, 26, 3, 2, 0, 3, 1, 3),
      c(0, 18, 7, 0, 0, 3, 1, 0) )
    dimnames(x) <- list(paste0('S', 1:15), paste0('F', 1:8))
    meta <- data.frame(
      status = rep(c('mild', 'moderate', 'severe'), each = 5),
      age    = c(39, 19, 20, 31, 15, 37, 27, 47, 26, 23, 39, 48, 46, 33, 36),
      row.names = rownames(x) )

    res <- ancombc(x + 1, ~ status + age, meta)
    res[res$reject & res$covariate != '(Intercept)', ]
#> # A data.frame: 3 × 8
#> # ANCOM-BC
#>    feature covariate      log_fc     se     w  p_value p_adjusted reject
#>    <chr>   <chr>           <dbl>  <dbl> <dbl>    <dbl>      <dbl>  <lgl>
#> 6  F2      statusmoderate 1.91   0.259   7.37 1.69e-13   1.35e-12   TRUE
#> 7  F2      statussevere   2.94   0.304   9.65 4.96e-22   3.96e-21   TRUE
#> 12 F3      age            0.0626 0.0218  2.87  0.00409     0.0328   TRUE
#> # Attributes: method, formula, alpha, p_adjust, log_base, max_iters, tol,
#> #   pseudocount, coef, var, vcov, design, bias, n_iters, resid_sd, mean,
#> #   n_samples

    # A volcano plot of one covariate, here the first: moderate vs mild.
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().

    plot(res, 'age')
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().


    # ANCOM-BC2, with zeros as missing values, and (by default) the
    # sensitivity analysis: only decisions that hold at pseudocounts 0.1,
    # 0.5 and 1 too are kept in `reject_robust`.
    res2 <- ancombc2(x, ~ status + age, meta, term = 'status')
    res2[res2$reject, ]
#> # A data.frame: 0 × 10
#> # ANCOM-BC2
#>  feature covariate log_fc    se     w p_value p_adjusted reject passed_ss
#>  <chr>   <chr>      <dbl> <dbl> <dbl>   <dbl>      <dbl>  <lgl>     <lgl>
#> # … 1 more column: reject_robust <lgl>
#> # Attributes: method, formula, term, alpha, p_adjust, log_base, max_iters,
#> #   tol, var_quantile, pseudocount, coef, var, vcov, dof, design, bias,
#> #   n_iters, resid_sd, mean, sample_fractions, n_samples, sensitivity

    # Features summed into groups (genera, say), with the biases and
    # sampling fractions estimated from the features themselves (ANCOMBC's
    # tax_level): give the sums as `counts` and the features as
    # `bias_counts`.
    genus <- c('G1', 'G1', 'G2', 'G2', 'G2', 'G3', 'G3', 'G4')
    sums  <- t(rowsum(t(x), genus))
    ancombc2(sums, ~ status + age, meta, bias_counts = x)
#> # A data.frame: 16 × 10
#> # ANCOM-BC2
#>    feature covariate       log_fc     se       w p_value p_adjusted reject
#>    <chr>   <chr>            <dbl>  <dbl>   <dbl>   <dbl>      <dbl>  <lgl>
#>  1 G1      (Intercept)    -0.816  0.877  -0.93    0.372      0.745   FALSE
#>  2 G1      statusmoderate  1.71   0.597   2.86    0.0154     0.0617  FALSE
#>  3 G1      statussevere    2.43   0.843   2.88    0.0149     0.0594  FALSE
#>  4 G1      age            -0.0232 0.0331 -0.7     0.499      0.854   FALSE
#>  5 G2      (Intercept)    -1.78   0.993  -1.79    0.101      0.405   FALSE
#>  6 G2      statusmoderate  0.868  0.752   1.15    0.273      0.546   FALSE
#>  7 G2      statussevere   -0.0122 0.865  -0.0141  0.989      0.989   FALSE
#>  8 G2      age             0.0403 0.0363  1.11    0.291      0.854   FALSE
#>  9 G3      (Intercept)    -0.0442 0.996  -0.0444  0.965      0.965   FALSE
#> 10 G3      statusmoderate  0.256  0.723   0.354   0.731      0.731   FALSE
#> 11 G3      statussevere   -0.0766 0.992  -0.0772  0.94       0.989   FALSE
#> 12 G3      age            -0.0077 0.0407 -0.189   0.854      0.854   FALSE
#> 13 G4      (Intercept)     0.62   1.23    0.504   0.632      0.843   FALSE
#> 14 G4      statusmoderate -0.831  1.03   -0.806   0.451      0.601   FALSE
#> 15 G4      statussevere   -0.351  1.48   -0.238   0.82       0.989   FALSE
#> 16 G4      age            -0.0121 0.0573 -0.211   0.84       0.854   FALSE
#> # … 2 more columns: passed_ss <lgl>, reject_robust <lgl>
#> # Attributes: method, formula, alpha, p_adjust, log_base, max_iters, tol,
#> #   var_quantile, pseudocount, coef, var, vcov, dof, design, bias, n_iters,
#> #   resid_sd, mean, sample_fractions, n_samples, sensitivity

    # ANCOMBC's preprocessing, done first: keep features present in at
    # least 10% of samples (prv_cut = 0.1), and samples with at least 10
    # reads (lib_cut = 10).
    x <- x[, colMeans(x > 0) >= 0.1, drop = FALSE]
    x <- x[rowSums(x) >= 10, , drop = FALSE]
```
