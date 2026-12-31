# Per-feature Wilcoxon, t and Linear Model Tests

Tests each feature of a normalized count table for differential
abundance with a classical test: Wilcoxon's rank-sum test
(`da_wilcoxon()`), Welch's t-test (`da_ttest()`), or a linear model
(`da_lm()`), with the p-values adjusted for testing every feature. Each
gives, feature by feature, the results of base R's
[`stats::wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html),
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html) or
[`stats::lm()`](https://rdrr.io/r/stats/lm.html), computed in parallel C
from a sparse table without a dense copy. They are
[`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
and
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
run on every feature's transformed values: the same code, so `da_lm()`
also takes a random intercept, `(1 | subject)`, or random slopes,
`(day | subject)`, F-tests of whole terms (`by`), and each feature's
model means and pairwise comparisons (`pairwise`, `at`, `trend`).

## Usage

``` r
da_wilcoxon(
  counts,
  groups,
  data = NULL,
  contrast = NULL,
  subjects = NULL,
  strata = NULL,
  strata_method = c("coin", "within", "van_elteren"),
  margin = 1L,
  norm = "clr",
  pseudocount = "auto",
  zeros = NULL,
  gfc_probs = seq(0.1, 0.9, 0.05),
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

da_ttest(
  counts,
  groups,
  data = NULL,
  contrast = NULL,
  subjects = NULL,
  margin = 1L,
  norm = "clr",
  pseudocount = "auto",
  zeros = NULL,
  var_equal = FALSE,
  conf_level = 0.95,
  alpha = 0.05,
  p_adjust = "BH",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

da_lm(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  by = "onedf",
  pairwise = FALSE,
  at = NULL,
  trend = NULL,
  mu = 0,
  alternative = "two.sided",
  margin = 1L,
  norm = "clr",
  pseudocount = "auto",
  zeros = NULL,
  conf_level = 0.95,
  alpha = 0.05,
  p_adjust = "BH",
  statistic = c("f", "lrt", "wald"),
  reml = TRUE,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**.
  Negative values are allowed with `norm = 'none'`, for a table that is
  already transformed.

- groups:

  The grouping to compare: the name of a column of `data`, or a vector
  with one value per sample. `da_lm()`: one variable, as the whole model
  `~ groups`; not used with `formula`.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position. Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- contrast:

  Which samples to compare, as `c(treatment, reference)`, two values of
  `groups`. A positive effect means more abundant in the treatment
  group. Use `NA` as the reference to compare the treatment group with
  all other samples pooled; with two named groups, samples in other
  groups are left out. With `NULL` (the default), the treatment is the
  **first** group (in sorted order, or a factor's first level) and the
  reference is all other samples, as for
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md).

- subjects:

  `da_wilcoxon()`, `da_ttest()`: for a paired test (before and after,
  two body sites of one person, twins), each sample's subject: the name
  of a column of `data`, or a vector with one value per sample, by the
  same rule as `groups`. Each subject must have at most one sample on
  each side of `contrast`; subjects with a sample on only one side are
  left out, with a message. Then `da_wilcoxon()` is Wilcoxon's signed
  rank test and `da_ttest()` the paired t-test, of each feature's
  differences between each subject's two samples (see
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  "Paired and stratified tests"). `NULL` (the default) for independent
  groups. With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when neither this nor `strata` is
  given: then the test is paired.

- strata:

  `da_wilcoxon()`: for a stratified (blocked) test, each sample's
  stratum (study, batch, country), as `subjects`: each feature is ranked
  within each stratum, and the strata's statistics combined, so that a
  difference between studies can't pass for a difference between groups,
  as in the meta-analyses of Wirbel et al. (2019). Not with `subjects`.
  For a t-test within strata, use `da_lm()` with the strata in
  `formula`. `NULL` (the default) for none.

- strata_method:

  `da_wilcoxon()`, with `strata`: which stratified test, as
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s:
  `'coin'` (the default; coin's `wilcox_test(y ~ g | stratum)`, as
  Wirbel et al. 2019), `'within'` (ranks within strata) or
  `'van_elteren'` (ranks within strata, weighted by \\1 / (N_b + 1)\\).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How to transform each sample before testing: `'clr'` (the default),
  `'log'` (log relative abundance, "log-TSS"), `'rclr'`, `'percent'`
  (relative abundance, "TSS"), a library-size normalization (`'css'`,
  `'tmm'`, `'rle'`, `'rle_poscounts'` or `'gmpr'`; see
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)),
  or any other choice of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  but `'chisq'`. With `'rclr'`, zeros are missing values, left out of
  their feature's test. See **Normalization**.

- pseudocount:

  For `norm = 'clr'` or `'log'`: the value added to every abundance
  before taking logs. `"auto"` (the default) adds nothing when `counts`
  has no zeros, else half the smallest value above zero, to two
  significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** below. Ignored for other
  norms.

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

- gfc_probs:

  `da_wilcoxon()`: the quantiles of the generalized fold change (`gfc`),
  probabilities from 0 to 1. Default: `seq(0.1, 0.9, 0.05)`, SIAMCAT's
  `probs.fc`.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for testing every feature (separately for
  each covariate or term, in `da_lm()`, and for each of its model means
  and pairs): any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (`'BH'`,
  the default, as mieco's other DA methods and the benchmarks below;
  `'holm'`, `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`,
  `'none'`). `NaN` p-values are left out of the family.

- split:

  To run the method separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample, as `groups`.
  The result then has the rows of every level, with p-values adjusted
  over all of them, and volcano and MA plots with a panel per level: see
  "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md),
  also for what it takes to run and for the features that a level lacks.
  Not the same as `strata`. `NULL` (the default) for one analysis of all
  the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over the features of all the levels together, `'level'` within each
  level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

- var_equal:

  `da_ttest()`: `FALSE` (the default) for Welch's t-test, `TRUE` for
  Student's, with a pooled variance
  ([`t.test()`](https://rdrr.io/r/stats/t.test.html)'s `var.equal`).

- conf_level:

  The confidence level of the intervals (`ci_lower`, `ci_upper`).
  Strictly between 0 and 1. Default: `0.95`.

- formula:

  `da_lm()`: the model, a one-sided formula over the columns of `data`,
  such as `~ status + age`, or the same as a string. It may hold
  interactions and functions, such as `log(age)`: see
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md).
  Every factor (and character or logical column) is coded with treatment
  contrasts, its first level (in sorted order, or a factor's own order)
  the reference. `NULL` (the default) is `~ groups`.

- term:

  `da_lm()`, with `formula`: the name of its term of interest (the one
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default), a variable of `data` that is a term of `formula`. `NULL`
  (the default) for the first term.

- by:

  `da_lm()`: what to test, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  `by`. `'onedf'` (the default) for a t-test of each coefficient: an
  effect with a direction and an interval, one row per feature and
  coefficient. The others give F-tests, one row per feature and term,
  which answer "does this term matter?" with one p-value however many
  coefficients it has (a factor with three levels, or a spline):
  `'margin'` for an F-test of each term that can be dropped from the
  model ([`stats::drop1()`](https://rdrr.io/r/stats/add1.html));
  `'terms'` for sequential F-tests, in the order of `formula`
  ([`stats::anova()`](https://rdrr.io/r/stats/anova.html)); `'joint'`
  for one F-test of the term of interest (`term`, else the first term)
  together with every term that contains it, such as `group` with
  `group:splines::ns(day, 3)`: do the groups' curves differ at all?;
  `'overall'` for one F-test of the whole model. Mixed models take
  `'onedf'`, `'margin'` or `'joint'`, and `'random'` for
  likelihood-ratio tests of the random effects (as lmerTest's
  `ranova()`; see
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).

- pairwise:

  `da_lm()`: if `TRUE`, also compare every pair of the term of
  interest's levels (`term`, or `groups`), feature by feature, within
  each feature's fitted model, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  `pairwise` (emmeans'
  [`pairs()`](https://rdrr.io/r/graphics/pairs.html)): the `pairwise`
  attribute, and each level's model mean in the `means` attribute (see
  "Model means, slopes and pairs" in
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  Their p-values are adjusted by `p_adjust` over the features, for each
  pair (at each `at` value). Default: `FALSE`.

- at:

  `da_lm()`: where to take the model means and pairs, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  `at`: positions on the x-axis, such as `at = c(7, 28)`, or a list
  naming variables, such as `at = list(day = c(7, 28), diet = 'high')`.
  `NULL` (the default): where the comparison depends on a numeric
  variable, at its median.

- trend:

  `da_lm()`: the name of a numeric variable of `formula`, such as
  `trend = 'day'`, for the slopes along it (each level's, and their
  pairwise differences) instead of the means, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  (emmeans' `emtrends()`). `NULL` (the default) compares means.

- mu:

  `da_lm()`: the value that the coefficients (`by = 'onedf'`), the model
  means or slopes, and their pairwise differences are tested against.
  Default: `0`.

- alternative:

  `da_lm()`, with `mu`: `'two.sided'` (the default), `'less'` or
  `'greater'`; one-sided tests get one-sided p-values and intervals, as
  [`stats::t.test()`](https://rdrr.io/r/stats/t.test.html).

- statistic:

  `da_lm()`: the statistic of the tests, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s.
  `'f'` (the default): t- and F-tests. `'lrt'`: likelihood-ratio
  chi-square tests of whole terms, of maximum likelihood fits (by
  `'margin'`, `'terms'`, `'joint'` or `'overall'`, not `'onedf'`; a REML
  fit is refitted by ML, as lme4's
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`anova()`](https://rdrr.io/r/stats/anova.html) do). `'wald'`: Wald
  chi-square tests of terms (as `car::Anova()`), and z-tests of the
  coefficients by `'onedf'`, and of the means and pairs. `'lrt'` has no
  test of coefficients, means or pairs (`pairwise`, `at`, `trend`). See
  "Likelihood-ratio and Wald chi-square tests" in
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).

- reml:

  `da_lm()`, for mixed models: `TRUE` (the default) to fit them by
  restricted maximum likelihood (REML), `FALSE` by maximum likelihood
  (ML), as `lme4::lmer(REML = )`. With random slopes, ML fits give no F-
  or t-tests: only `by = 'random'`, or `statistic = 'lrt'` or `'wald'`
  (see
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  No effect on models without random effects.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): a data frame
with a row per feature (`da_lm()`: per feature and covariate, or term),
in the order of `counts`, of kind `c("da_wilcoxon", "da", "features")`,
`c("da_ttest", "da", "features")` or `c("da_lm", "da", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
whose plots are described in
[da_ttest_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md).
Every result starts with `feature` (the feature's name, or its index as
text) and ends with `p_value`, `p_adjusted` (adjusted with `p_adjust`),
and `reject` (`p_adjusted <= alpha`; `FALSE` where `NaN`). In between:

- `da_wilcoxon()`: `w`, Wilcoxon's \\W\\
  ([`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s
  statistic: the treatment's rank sum minus its smallest possible
  value); `auc`, \\W / (n_1 n_2)\\, the probability that a treatment
  sample's value is above a reference sample's (ties count half);
  `median_diff`, the treatment's median minus the reference's; `gfc`,
  the generalized fold change (see **Generalized fold change**); and
  `mean`, the mean of both groups' values. With `strata`, `w` is the
  stratified test's statistic (see `strata_method`), followed by its
  `z`, and `auc` is within strata (the strata's \\U\\ summed, over their
  \\n_1 n_2\\ summed). With `subjects`: `v`, Wilcoxon's signed rank
  statistic \\V\\ (the sum of the ranks of the absolute differences that
  are positive); `median_diff`, the median of the differences; `gfc`;
  `mean`.

- `da_ttest()`: `diff`, the treatment's mean minus the reference's;
  `ci_lower`, `ci_upper`, its confidence interval; `t`; `dof`, the
  degrees of freedom (Welch-Satterthwaite's, or \\n_1 + n_2 - 2\\);
  `pooled_sd`, the pooled within-group standard deviation; and `mean`,
  the mean of both groups' values. With `subjects`: `diff` is the mean
  difference, `dof` is \\n - 1\\, and `sd_diff`, the differences'
  standard deviation, replaces `pooled_sd`.

- `da_lm()`: by `'onedf'`, `covariate`, the design column
  (`'(Intercept)'` first, then as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names them); `estimate`, its coefficient; `se`; `t`; for mixed models
  `dof` (Satterthwaite's degrees of freedom, or with random slopes
  Kenward-Roger's, which differ by coefficient); and `ci_lower`,
  `ci_upper`. Coefficients that can't be estimated (an aliased column,
  as [`lm()`](https://rdrr.io/r/stats/lm.html)'s `NA`) are `NaN`. By
  `'margin'`, `'terms'` or `'joint'`, `term` (for `'joint'`, the terms
  tested, such as `"group + group:splines::ns(day, 3)"`), `df`,
  `sum_sq`, `mean_sq`, `f` (the F statistic), `den_df` (its denominator
  degrees of freedom); by `'overall'`, `df`, `den_df` and `f`. Unlike
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  `'terms'` has no `"Residuals"` rows: their degrees of freedom and
  standard deviation are the `dof` and `resid_sd` attributes. By
  `'random'`, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  without its `"<none>"` rows (the model's own likelihood is in the
  attributes): `term` (the random term removed or reduced), `n_params`,
  `log_lik`, `aic` (of the reduced model), `lrt`, `df`. With
  `statistic = 'lrt'`, the tests of fixed terms have the same columns
  (of the model each test compares against); with `statistic = 'wald'`,
  `term`, `df`, `chisq` (by `'overall'`, no `term`), and by `'onedf'`
  `z` replaces `t`, with no `dof`.

  With `pairwise = TRUE`, the `pairwise` attribute has
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  pairs for each feature: `feature`, a column per variable that `at`
  sets, `group1`, `group2`, `estimate` (the difference between the two
  levels' model means, or slopes with `trend`, in the units of `norm`),
  `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`, `p_value`, then
  `p_adjusted` (adjusted over the features, for each pair at each `at`
  value) and `reject`. With `pairwise`, `at` or `trend`, the `means`
  attribute has `feature`, the `at` columns, `group` (each level of the
  term of interest, when categorical), `estimate` (the model mean, or
  slope), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`,
  `p_adjusted` (over the features, for each mean) and `reject`. Rows are
  by feature, then pair or mean. With `statistic = 'wald'`, `z` replaces
  `t`, with no `dof`. These tables are plain data frames:
  [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) and
  the plots read the main table only.

Effects are differences in the units of `norm`: of natural logs for
`'clr'`, `'rclr'` and `'log'` (log fold changes; `'clr'` and `'rclr'`
relative to each sample's geometric mean), of proportions for
`'percent'`.

Attributes: `method` (the function's name), `norm`, `pseudocount`,
`alpha`, `p_adjust`, `log_base` (`exp(1)` for the log norms, `NA`
otherwise), and for `da_wilcoxon()` and `da_ttest()`: `contrast` (the
treatment and reference groups; the reference is `NA` when all other
samples were pooled) and `n` (the number of samples on each side; with
`subjects`, of pairs), `paired` (`TRUE` with `subjects`) and
`strata_method` (with `strata`); `da_wilcoxon()`: `gfc_probs`;
`da_ttest()` and `da_lm()`: `conf_level`; `da_ttest()`: `var_equal`;
`da_lm()`: `formula`, `term` (the term of interest: the `term` argument,
or the variable of `groups`; `NULL` with `formula` and no `term`), `by`,
`statistic` (when not `'f'`, nor `by = 'random'`), `mu` and
`alternative` (when not `0` and `'two.sided'`), `trend`, `means` and
`pairwise` (above), `design` (the model matrix), and per feature (named
by feature): `dof` (the residual degrees of freedom; linear models),
`mean` (the mean of its transformed values) and `resid_sd` (the residual
standard deviation, [`sigma()`](https://rdrr.io/r/stats/sigma.html) of
its [`lm()`](https://rdrr.io/r/stats/lm.html) or `lmer()`), `log_lik`,
`n_params`, `aic` and `bic` (as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s:
[`logLik()`](https://rdrr.io/r/stats/logLik.html), its parameters,
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) of the feature's
[`lm()`](https://rdrr.io/r/stats/lm.html) or `lmer()`); for mixed models
also `reml` (`TRUE` for REML fits), `random` (the subjects' variable)
and per feature `random_sd` (the random intercept's standard deviation),
or with random slopes `random_effects` (a data frame as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s,
with a `feature` column).

## Details

**The tests.** For each feature, the transformed values of the treatment
and reference samples are compared:

- `da_wilcoxon()`: `wilcox.test(trt, ref)`, two-sided, with the defaults
  of R 4.6, whatever version of R is running: when both sides have fewer
  than 50 values, the exact p-value (with ties, from the exact
  distribution of the rank sum given the ties, as the Streitberg-Rohmel
  shift algorithm computes it; twice the smaller tail); otherwise the
  normal approximation, with the variance corrected for ties and a
  continuity correction. Before R 4.6,
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) used the
  normal approximation whenever there were ties, so its p-values differ
  there. Ties are equal values (with `norm = 'clr'`, all of a sample's
  zeros are one value, and zeros tie across samples only with
  `'percent'` or `'none'`). A feature whose values are all equal gets a
  p-value of 1.

- `da_ttest()`:
  `t.test(trt, ref, var.equal = var_equal, conf.level = conf_level)`.

- With `subjects`: `wilcox.test(trt, ref, paired = TRUE)` and
  `t.test(trt, ref, paired = TRUE)` of the subjects' values, as
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  with `subjects`, which say how the signed rank test treats ties and
  zeros: a feature absent from both of a subject's samples has a
  difference of 0 there, which is ranked. Differences that only rounding
  separates tie, so that samples of one depth give the same result as
  counts (`norm = 'none'`) and as shares (`'percent'`). A pair with a
  missing value (with `'rclr'`) is left out of that feature's test.

- With `strata`: the stratified rank-sum test of
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  on each feature (normal approximation, as coin's
  `wilcox_test(y ~ g | stratum)`).

- `da_lm()`: `lm(y ~ ...)` of the feature's values `y` on the design of
  `formula`, every coefficient tested against 0 with its t statistic
  ([`summary.lm()`](https://rdrr.io/r/stats/summary.lm.html)), with
  intervals as
  [`stats::confint()`](https://rdrr.io/r/stats/confint.html). A factor
  with several levels gets a test per level against the reference (as
  ANCOM-BC); `by = 'margin'` tests the factor as a whole (as
  `drop1(fit, test = 'F')`). With `norm = 'rclr'`, each feature is
  fitted to the samples it was observed in, so its degrees of freedom
  (and, if a level has none of them, its aliased coefficients) are its
  own.

- `da_lm()` with one random intercept in `formula`, such as
  `~ group + day + (1 | subject)`, for repeated samples of the same
  subjects: `lmerTest::lmer(y ~ ...)` per feature, fitted by REML (or
  with `reml = FALSE`, by maximum likelihood), with Satterthwaite's
  degrees of freedom, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (see there for the F-tests, singular fits and `by = 'random'`). Random
  slopes, such as `(day | subject)`, give each subject a line (or curve)
  of its own, with Kenward-Roger's degrees of freedom (see "Random
  slopes" in
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  A feature whose model can't be fitted (too few values or subjects
  left, with `'rclr'`) gets `NaN` results, with a warning. A natural
  spline term, such as `splines::ns(day, 3)`, fits a curve over time
  instead of a straight line (see "Curves over time" in
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).

Where base R stops with an error, these give `NaN` statistics and
p-values (never rejected) for that feature: a side with no values (with
`'rclr'`) or a single value (Welch's t-test, with a warning when a whole
side of the contrast has one sample), or, for the t-test, a feature
whose values are constant ("data are essentially constant").

**Normalization.** The tests compare relative abundances, not absolute
ones: with `'clr'`, relative to each sample's geometric mean, so that a
change in a few abundant features shifts every other feature a little
the other way; with `'percent'` or `'log'`, relative to each sample's
total. [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) and
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
deal with that differently. In the benchmarks of Wirbel et al. (2024) on
realistic simulations, the Wilcoxon test, t-test and linear models were
among the few methods to control false discoveries, and adjusting the
linear model for confounders (`formula = ~ group + confounder`)
mitigated them; they found the clr *lowered* the Wilcoxon test's
sensitivity, while log relative abundances (`norm = 'log'`) raised the
t-test's and the linear model's. Pelto et al. (2025) found the Wilcoxon
test on relative abundances (`norm = 'percent'`) and the t-test among
the most replicable methods across 69 gut datasets. The default
(`'clr'`) follows the compositional reading of the other DA methods; try
the others with
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md).

**Generalized fold change.** `gfc` is SIAMCAT's effect size (Wirbel et
al. 2019, 2021): the mean, over the quantiles \\q\\ of `gfc_probs`, of
the treatment's quantile minus the reference's, \\\frac{1}{\|Q\|} \sum_q
(Q\_{trt}(q) - Q\_{ref}(q))\\, each by R's `quantile(type = 7)` of the
side's values in the units of `norm`. Unlike a difference of medians, it
still moves when most values are zeros. SIAMCAT's `check.associations()`
takes it of \\\log\_{10}\\ relative abundances plus 1e-6: give those
values, `log10(rel + 1e-6)`, with `norm = 'none'` for SIAMCAT's `fc` and
`auc`. (`norm = 'log'` with `pseudocount = 1e-6` gives the same `gfc`
times \\\log 10\\, to rounding, but its zeros may not tie exactly across
samples, which changes `auc` and the p-values a little.) SIAMCAT's
p-values are always the normal approximation's
(`wilcox.test(exact = FALSE)`); these are exact for small groups. With
`strata`, the quantiles are of each side's values over all strata; with
`subjects`, of the paired samples.

**Computation.** The table is transformed per sample in C, without a
dense copy, and each feature is tested in parallel; each feature's
result depends only on its own values, so results are identical for any
number of `cpus`. The p-values, from the statistics, are those of base R
to rounding (about \\10^{-12}\\); `da_lm()` decomposes the design once
(a pivoted Householder QR, as
[`lm()`](https://rdrr.io/r/stats/lm.html)), and again per feature only
for features with missing values. The tests are those of the `alpha_`
functions, reading the transformed table feature by feature.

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

Streitberg, B., & Rohmel, J. (1986). Exact distributions for permutation
and rank tests: an introduction to some recently published algorithms.
*Statistical Software Newsletter*, 12, 10-17.

van Elteren, P. H. (1960). On the combination of independent two-sample
tests of Wilcoxon. *Bulletin of the International Statistical
Institute*, 37, 351-361.

Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of
fecal metagenomes reveals global microbial signatures that are specific
for colorectal cancer. *Nature Medicine*, 25, 679-689.
[doi:10.1038/s41591-019-0406-6](https://doi.org/10.1038/s41591-019-0406-6)

Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis
and cross-disease comparison enabled by the SIAMCAT machine learning
toolbox. *Genome Biology*, 22, 93.
[doi:10.1186/s13059-021-02306-1](https://doi.org/10.1186/s13059-021-02306-1)

Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
benchmark for differential abundance testing and confounder adjustment
in human microbiome studies. *Genome Biology*, 25, 247.
[doi:10.1186/s13059-024-03390-9](https://doi.org/10.1186/s13059-024-03390-9)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
[`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
[`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
[`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md).

## Examples

``` r
    # b1 and b2 are less abundant under treatment.
    x <- rbind(
      c( 20, 110, 100, 101, 100, 103, 104),
      c( 33, 110, 120, 100, 101, 100, 102),
      c( 12, 110, 100, 110, 100,  50,  90),
      c(202, 201,   9,  10,  10,  11,  11),
      c(200, 202,  10,  10,  13,  10,  10),
      c(203, 201,  14,  10,  10,  13,  12) )
    colnames(x) <- paste0('b', 1:7)
    grp <- rep(c('treatment', 'placebo'), each = 3)

    da_ttest(x, grp, contrast = c('treatment', 'placebo'))
#> # A data.frame: 7 × 11
#> # Welch t-test
#>   feature   diff ci_lower ci_upper      t   dof pooled_sd   mean  p_value
#>   <chr>    <dbl>    <dbl>    <dbl>  <dbl> <dbl>     <dbl>  <dbl>    <dbl>
#> 1 b1      -3.47    -4.36     -2.57 -16.1   2.07     0.263  0.358   0.0033
#> 2 b2      -1.76    -2.06     -1.45 -20.3   2.56     0.106  1.21  0.000673
#> 3 b3       1.13     0.762     1.5    9.75  3        0.142 -0.269   0.0023
#> 4 b4       1.18     0.746     1.62  10.3   2.29     0.14  -0.32   0.00569
#> 5 b5       1.06     0.703     1.43   8.36  3.78     0.156 -0.292  0.00142
#> 6 b6       0.808    0.183     1.43   4.7   2.44     0.211 -0.389   0.0284
#> 7 b7       1.04     0.875     1.21  17.7   3.89     0.072 -0.299 7.26e-05
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, contrast, n, norm, pseudocount, var_equal, conf_level,
#> #   alpha, p_adjust, log_base, n_samples

    # With relative abundances (TSS), as the benchmarks.
    da_wilcoxon(x, grp, norm = 'percent', p_adjust = 'BH')
#> # A data.frame: 7 × 9
#> # Wilcoxon Rank-Sum Test
#>   feature     w   auc median_diff    gfc   mean p_value p_adjusted reject
#>   <chr>   <dbl> <dbl>       <dbl>  <dbl>  <dbl>   <dbl>      <dbl>  <lgl>
#> 1 b1          9     1       0.408  0.407 0.237      0.1        0.1  FALSE
#> 2 b2          9     1       0.27   0.266 0.308      0.1        0.1  FALSE
#> 3 b3          0     0      -0.153 -0.149 0.0973     0.1        0.1  FALSE
#> 4 b4          0     0      -0.136 -0.142 0.0944     0.1        0.1  FALSE
#> 5 b5          0     0      -0.135 -0.136 0.0926     0.1        0.1  FALSE
#> 6 b6          0     0      -0.126 -0.115 0.0789     0.1        0.1  FALSE
#> 7 b7          0     0      -0.133 -0.134 0.0909     0.1        0.1  FALSE
#> # Attributes: method, contrast, n, norm, pseudocount, gfc_probs, alpha,
#> #   p_adjust, log_base, n_samples

    # Three subjects, sampled under treatment and placebo: paired tests.
    subj <- c('s1', 's2', 's3', 's1', 's2', 's3')
    da_wilcoxon(x, grp, subjects = subj, norm = 'log', pseudocount = 1)
#> # A data.frame: 7 × 8
#> # Wilcoxon Rank-Sum Test
#>   feature     v median_diff    gfc  mean p_value p_adjusted reject
#>   <chr>   <dbl>       <dbl>  <dbl> <dbl>   <dbl>      <dbl>  <lgl>
#> 1 b1          6       2.6    2.58  -2.12    0.25       0.25  FALSE
#> 2 b2          6       0.935  0.917 -1.28    0.25       0.25  FALSE
#> 3 b3          0      -1.98  -1.93  -2.72    0.25       0.25  FALSE
#> 4 b4          0      -1.89  -1.93  -2.77    0.25       0.25  FALSE
#> 5 b5          0      -1.88  -1.85  -2.75    0.25       0.25  FALSE
#> 6 b6          0      -1.82  -1.64  -2.84    0.25       0.25  FALSE
#> 7 b7          0      -1.83  -1.81  -2.75    0.25       0.25  FALSE
#> # Attributes: method, contrast, n, paired, norm, pseudocount, gfc_probs,
#> #   alpha, p_adjust, log_base, n_samples
    da_ttest(x, grp, subjects = subj, contrast = c('treatment', 'placebo'))
#> # A data.frame: 7 × 11
#> # Welch t-test
#>   feature   diff ci_lower ci_upper      t   dof sd_diff   mean  p_value
#>   <chr>    <dbl>    <dbl>    <dbl>  <dbl> <dbl>   <dbl>  <dbl>    <dbl>
#> 1 b1      -3.47   -4.32      -2.62 -17.5      2  0.343   0.358 0.00325
#> 2 b2      -1.76   -2.23      -1.29 -16.2      2  0.188   1.21  0.0038
#> 3 b3       1.13    0.898      1.37  20.9      2  0.094  -0.269 0.00229
#> 4 b4       1.18    0.59       1.78   8.59     2  0.239  -0.32  0.0133
#> 5 b5       1.06    0.314      1.81   6.11     2  0.302  -0.292 0.0258
#> 6 b6       0.808  -0.0597     1.68   4.01     2  0.349  -0.389 0.057
#> 7 b7       1.04    0.97       1.11  63.7      2  0.0283 -0.299 0.000247
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Attributes: method, contrast, n, paired, norm, pseudocount, conf_level,
#> #   alpha, p_adjust, log_base, n_samples

    # Two studies: compared within each.
    study <- c('A', 'A', 'B', 'A', 'B', 'B')
    da_wilcoxon(x, grp, strata = study, pseudocount = 1)
#> # A data.frame: 7 × 10
#> # Wilcoxon Rank-Sum Test
#>   feature     w     z   auc median_diff    gfc   mean p_value p_adjusted reject
#>   <chr>   <dbl> <dbl> <dbl>       <dbl>  <dbl>  <dbl>   <dbl>      <dbl>  <lgl>
#> 1 b1          9  1.94     1       3.41   3.39   0.346  0.0522     0.0833  FALSE
#> 2 b2          9  1.73     1       1.76   1.72   1.18   0.0833     0.0833  FALSE
#> 3 b3          0 -1.94     0      -1.16  -1.12  -0.26   0.0522     0.0833  FALSE
#> 4 b4          0 -1.73     0      -1.08  -1.12  -0.308  0.0833     0.0833  FALSE
#> 5 b5          0 -1.8      0      -1.04  -1.04  -0.284  0.0714     0.0833  FALSE
#> 6 b6          0 -1.74     0      -0.869 -0.815 -0.38   0.082      0.0833  FALSE
#> 7 b7          0 -1.73     0      -1.01  -1.01  -0.291  0.0833     0.0833  FALSE
#> # Attributes: method, contrast, n, strata_method, norm, pseudocount,
#> #   gfc_probs, alpha, p_adjust, log_base, n_samples

    # A linear model, adjusted for a covariate.
    meta <- data.frame(trt = grp, age = c(30, 41, 52, 33, 45, 50))
    res <- da_lm(x, ~ trt + age, meta, term = 'trt')
    res
#> # A data.frame: 21 × 10
#> # Linear Model
#>    feature covariate    estimate      se       t ci_lower ci_upper  p_value
#>    <chr>   <chr>           <dbl>   <dbl>   <dbl>    <dbl>    <dbl>    <dbl>
#>  1 b1      (Intercept)   2.56    0.614     4.18   0.61      4.52   0.025
#>  2 b1      trttreatment -3.49    0.227   -15.4   -4.21     -2.77   0.000596
#>  3 b1      age          -0.0111  0.0139   -0.796 -0.0553    0.0332 0.484
#>  4 b2      (Intercept)   1.96    0.26      7.52   1.13      2.78   0.00488
#>  5 b2      trttreatment -1.75    0.096   -18.3   -2.06     -1.45   0.000358
#>  6 b2      age           0.00317 0.00589   0.539 -0.0156    0.0219 0.627
#>  7 b3      (Intercept)  -1.35    0.2      -6.73  -1.98     -0.709  0.0067
#>  8 b3      trttreatment  1.15    0.0738   15.6    0.917     1.39   0.000572
#>  9 b3      age           0.012   0.00453   2.65  -0.00243   0.0264 0.0773
#> 10 b4      (Intercept)  -1.15    0.332    -3.46  -2.2      -0.0907 0.0408
#> # … 11 more rows
#> # … 2 more columns: p_adjusted <dbl>, reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, term, by, norm, pseudocount, conf_level, alpha,
#> #   p_adjust, log_base, design, dof, mean, resid_sd, log_lik, n_params, aic,
#> #   bic, n_samples
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().


    # Three samples from each of 8 mice: a random intercept per mouse,
    # and one F-test of diet's two coefficients per feature.
    set.seed(1)
    mice <- data.frame(
      mouse = rep(paste0('m', 1:8), each = 3),
      diet  = rep(c('chow', 'fat', 'fiber', 'chow'), each = 6),
      day   = rep(c(0, 7, 14), 8) )
    y <- matrix(rpois(24 * 10, 50), 24, dimnames = list(NULL, paste0('f', 1:10)))
    da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin')
#> # A data.frame: 20 × 10
#> # Linear Model
#>    feature term     df   sum_sq  mean_sq       f den_df p_value p_adjusted
#>    <chr>   <chr> <int>    <dbl>    <dbl>   <dbl>  <dbl>   <dbl>      <dbl>
#>  1 f1      diet      2   0.0261   0.0131 0.701       20   0.508      0.994
#>  2 f1      day       1   0.0115   0.0115 0.616       20   0.442      0.924
#>  3 f2      diet      2   0.0142  0.00712 0.382       20   0.687      0.994
#>  4 f2      day       1  0.00628  0.00628 0.337       20   0.568      0.924
#>  5 f3      diet      2  0.00425  0.00212 0.134       20   0.876      0.994
#>  6 f3      day       1  0.00181  0.00181 0.114       20   0.739      0.924
#>  7 f4      diet      2   0.0136  0.00679 0.364       20   0.699      0.994
#>  8 f4      day       1   0.0069   0.0069 0.37        20   0.55       0.924
#>  9 f5      diet      2   0.0201     0.01 0.699        5   0.54       0.994
#> 10 f5      day       1 3.56e-05 3.56e-05 0.00248     15   0.961      0.961
#> 11 f6      diet      2 5.19e-05  2.6e-05 0.00143     20   0.999      0.999
#> 12 f6      day       1  0.00624  0.00624 0.344       20   0.564      0.924
#> 13 f7      diet      2   0.0235   0.0118 0.658        5   0.557      0.994
#> 14 f7      day       1 7.36e-05 7.36e-05 0.00412     15   0.95       0.961
#> 15 f8      diet      2   0.0822   0.0411 1.93        20   0.171      0.994
#> 16 f8      day       1  0.00266  0.00266 0.125       20   0.727      0.924
#> 17 f9      diet      2  0.00408  0.00204 0.114        5   0.895      0.994
#> 18 f9      day       1    0.011    0.011 0.617       15   0.444      0.924
#> 19 f10     diet      2   0.0486   0.0243 0.746       20   0.487      0.994
#> 20 f10     day       1  0.00758  0.00758 0.233       20   0.635      0.924
#> # … 1 more column: reject <lgl>
#> # Attributes: method, formula, by, norm, pseudocount, conf_level, alpha,
#> #   p_adjust, log_base, design, mean, resid_sd, reml, random, random_sd,
#> #   log_lik, n_params, aic, bic, n_samples

    # Each mouse its own slope over the days, too.
    res <- da_lm(y, ~ diet + day + (day | mouse), mice, by = 'margin')
    attr(res, 'random_effects')
#>    feature        var1 var2       sd_cor singular
#> 1       f1 (Intercept) <NA>  0.074565953     TRUE
#> 2       f1         day <NA>  0.012877261     TRUE
#> 3       f1 (Intercept)  day -1.000000000     TRUE
#> 4       f2 (Intercept) <NA>  0.094056377    FALSE
#> 5       f2         day <NA>  0.014581306    FALSE
#> 6       f2 (Intercept)  day -0.901609787    FALSE
#> 7       f3 (Intercept) <NA>  0.080119127     TRUE
#> 8       f3         day <NA>  0.008084341     TRUE
#> 9       f3 (Intercept)  day -1.000000000     TRUE
#> 10      f4 (Intercept) <NA>  0.065116484    FALSE
#> 11      f4         day <NA>  0.010259030    FALSE
#> 12      f4 (Intercept)  day -0.964695440    FALSE
#> 13      f5 (Intercept) <NA>  0.020191391     TRUE
#> 14      f5         day <NA>  0.001799516     TRUE
#> 15      f5 (Intercept)  day  1.000000000     TRUE
#> 16      f6 (Intercept) <NA>  0.138323619     TRUE
#> 17      f6         day <NA>  0.013823856     TRUE
#> 18      f6 (Intercept)  day -1.000000000     TRUE
#> 19      f7 (Intercept) <NA>  0.106178801    FALSE
#> 20      f7         day <NA>  0.007747294    FALSE
#> 21      f7 (Intercept)  day -0.814721547    FALSE
#> 22      f8 (Intercept) <NA>  0.077727719     TRUE
#> 23      f8         day <NA>  0.009305668     TRUE
#> 24      f8 (Intercept)  day -1.000000000     TRUE
#> 25      f9 (Intercept) <NA>  0.103123227    FALSE
#> 26      f9         day <NA>  0.008238635    FALSE
#> 27      f9 (Intercept)  day -0.676459711    FALSE
#> 28     f10 (Intercept) <NA>  0.113556668     TRUE
#> 29     f10         day <NA>  0.016115771     TRUE
#> 30     f10 (Intercept)  day -1.000000000     TRUE

    # Do the mice differ at all? Likelihood-ratio tests of the random
    # intercept, of maximum likelihood fits.
    da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'random', reml = FALSE)
#> # A data.frame: 10 × 10
#> # Linear Model
#>    feature term        n_params log_lik    aic    lrt    df p_value p_adjusted
#>    <chr>   <chr>          <int>   <dbl>  <dbl>  <dbl> <int>   <dbl>      <dbl>
#>  1 f1      (1 | mouse)        5   15.9  -21.8  0          1   1              1
#>  2 f2      (1 | mouse)        5   15.9  -21.8  0          1   1              1
#>  3 f3      (1 | mouse)        5   17.8  -25.6  0          1   1              1
#>  4 f4      (1 | mouse)        5   15.9  -21.8  0          1   1              1
#>  5 f5      (1 | mouse)        5   18.6  -27.1  0          1   1              1
#>  6 f6      (1 | mouse)        5   16.3  -22.5  0          1   1              1
#>  7 f7      (1 | mouse)        5   14.6  -19.1  0.0324     1   0.857          1
#>  8 f8      (1 | mouse)        5   14.3  -18.7  0          1   1              1
#>  9 f9      (1 | mouse)        5   14.2  -18.3  0.101      1   0.751          1
#> 10 f10     (1 | mouse)        5    9.22  -8.44 0          1   1              1
#> # … 1 more column: reject <lgl>
#> # Attributes: method, formula, by, norm, pseudocount, conf_level, alpha,
#> #   p_adjust, log_base, design, mean, resid_sd, reml, random, random_sd,
#> #   log_lik, n_params, aic, bic, n_samples

    # Wald chi-square tests of each term (as car::Anova() of lme4's fit),
    # and likelihood-ratio tests, of maximum likelihood fits.
    da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin', statistic = 'wald', reml = FALSE)
#> # A data.frame: 20 × 7
#> # Linear Model
#>    feature term     df   chisq p_value p_adjusted reject
#>    <chr>   <chr> <int>   <dbl>   <dbl>      <dbl>  <lgl>
#>  1 f1      diet      2 1.68     0.431       0.863  FALSE
#>  2 f1      day       1 0.74     0.39        0.89   FALSE
#>  3 f2      diet      2 0.916    0.632       0.923  FALSE
#>  4 f2      day       1 0.404    0.525       0.89   FALSE
#>  5 f3      diet      2 0.32     0.852       0.947  FALSE
#>  6 f3      day       1 0.137    0.712       0.89   FALSE
#>  7 f4      diet      2 0.874    0.646       0.923  FALSE
#>  8 f4      day       1 0.444    0.505       0.89   FALSE
#>  9 f5      diet      2 1.87     0.393       0.863  FALSE
#> 10 f5      day       1 0.00286  0.957       0.957  FALSE
#> 11 f6      diet      2 0.00344  0.998       0.998  FALSE
#> 12 f6      day       1 0.413    0.52        0.89   FALSE
#> 13 f7      diet      2 2.11     0.349       0.863  FALSE
#> 14 f7      day       1 0.00439  0.947       0.957  FALSE
#> 15 f8      diet      2 4.64     0.0984      0.863  FALSE
#> 16 f8      day       1 0.15     0.699       0.89   FALSE
#> 17 f9      diet      2 0.365    0.833       0.947  FALSE
#> 18 f9      day       1 0.658    0.417       0.89   FALSE
#> 19 f10     diet      2 1.79     0.409       0.863  FALSE
#> 20 f10     day       1 0.279    0.597       0.89   FALSE
#> # Attributes: method, formula, by, statistic, norm, pseudocount, conf_level,
#> #   alpha, p_adjust, log_base, design, mean, resid_sd, reml, random,
#> #   random_sd, log_lik, n_params, aic, bic, n_samples
    da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin', statistic = 'lrt', reml = FALSE)
#> # A data.frame: 20 × 10
#> # Linear Model
#>    feature term  n_params log_lik    aic     lrt    df p_value p_adjusted reject
#>    <chr>   <chr>    <int>   <dbl>  <dbl>   <dbl> <int>   <dbl>      <dbl>  <lgl>
#>  1 f1      diet         4   15.1  -22.2  1.63        2   0.444      0.887  FALSE
#>  2 f1      day          5   15.5  -21.1  0.728       1   0.393      0.89   FALSE
#>  3 f2      diet         4   15.5  -22.9  0.899       2   0.638      0.93   FALSE
#>  4 f2      day          5   15.7  -21.4  0.401       1   0.527      0.89   FALSE
#>  5 f3      diet         4   17.7  -27.3  0.318       2   0.853      0.948  FALSE
#>  6 f3      day          5   17.8  -25.5  0.136       1   0.712      0.89   FALSE
#>  7 f4      diet         4   15.5  -23    0.858       2   0.651      0.93   FALSE
#>  8 f4      day          5   15.7  -21.4  0.44        1   0.507      0.89   FALSE
#>  9 f5      diet         4   17.7  -27.3  1.8         2   0.406      0.887  FALSE
#> 10 f5      day          5   18.6  -27.1  0.00286     1   0.957      0.957  FALSE
#> 11 f6      diet         4   16.3  -24.5  0.00344     2   0.998      0.998  FALSE
#> 12 f6      day          5   16    -22.1  0.41        1   0.522      0.89   FALSE
#> 13 f7      diet         4   13.7  -19.3  1.87        2   0.392      0.887  FALSE
#> 14 f7      day          5   14.6  -19.2  0.00439     1   0.947      0.957  FALSE
#> 15 f8      diet         4   12.2  -16.4  4.24        2   0.12       0.887  FALSE
#> 16 f8      day          5   14.3  -18.5  0.149       1   0.699      0.89   FALSE
#> 17 f9      diet         4   14    -20.1  0.356       2   0.837      0.948  FALSE
#> 18 f9      day          5   13.9  -17.8  0.645       1   0.422      0.89   FALSE
#> 19 f10     diet         4    8.36  -8.71 1.73        2   0.422      0.887  FALSE
#> 20 f10     day          5    9.08  -8.16 0.278       1   0.598      0.89   FALSE
#> # Attributes: method, formula, by, statistic, norm, pseudocount, conf_level,
#> #   alpha, p_adjust, log_base, design, mean, resid_sd, reml, random,
#> #   random_sd, log_lik, n_params, aic, bic, n_samples

    # Every pair of diets, feature by feature (BH over the features for
    # each pair), and compact letters per feature.
    res <- da_lm(y, ~ diet + day + (1 | mouse), mice, term = 'diet', pairwise = TRUE)
    head(attr(res, 'pairwise'))
#>   feature group1 group2    estimate         se dof          t    ci_lower
#> 1      f1   chow    fat  0.01302010 0.06829493  20  0.1906451 -0.12944063
#> 2      f1   chow  fiber -0.07089100 0.06829493  20 -1.0380127 -0.21335172
#> 3      f1    fat  fiber -0.08391110 0.07886019  20 -1.0640489 -0.24841057
#> 4      f2   chow    fat -0.04509464 0.06829212  20 -0.6603198 -0.18754952
#> 5      f2   chow  fiber  0.02182721 0.06829212  20  0.3196153 -0.12062766
#> 6      f2    fat  fiber  0.06692185 0.07885695  20  0.8486487 -0.09757087
#>     ci_upper     cohen_d   p_value p_adjusted reject
#> 1 0.15548082  0.09532257 0.8507255  0.9668482  FALSE
#> 2 0.07156972 -0.51900634 0.3116517  0.9287567  FALSE
#> 3 0.08058838 -0.61432891 0.2999854  0.8950618  FALSE
#> 4 0.09736023 -0.33015990 0.5165823  0.9668482  FALSE
#> 5 0.16428208  0.15980767 0.7525746  0.9644084  FALSE
#> 6 0.23141457  0.48996758 0.4061200  0.8950618  FALSE
    pairwise_letters(res)
#> # A data.frame: 30 × 3
#> # Compact Letter Display
#>    feature group letters
#>    <chr>   <chr> <chr>
#>  1 f1      chow  a
#>  2 f1      fat   a
#>  3 f1      fiber a
#>  4 f2      chow  a
#>  5 f2      fat   a
#>  6 f2      fiber a
#>  7 f3      chow  a
#>  8 f3      fat   a
#>  9 f3      fiber a
#> 10 f4      chow  a
#> # … 20 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: alpha, column, sweep
```
