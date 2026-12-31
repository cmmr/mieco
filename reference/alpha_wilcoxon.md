# Tests of Alpha Diversity

Classical tests of whether alpha diversity differs between groups of
samples, or changes with a numeric variable: Wilcoxon's rank-sum test
(`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`), the
Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`),
linear models, ANOVA and mixed models with a random intercept or random
slopes (`alpha_lm()`), and Spearman's or Pearson's correlation test
(`alpha_cor()`). Each tests every metric (column) of `x` separately, and
gives the results of base R's
[`stats::wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html),
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html),
[`stats::kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html),
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) (with
[`stats::anova()`](https://rdrr.io/r/stats/anova.html),
[`stats::drop1()`](https://rdrr.io/r/stats/add1.html) and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html)) or
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html), and for
mixed models those of lmerTest and emmeans, computed in parallel C.
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
runs any of them by name.

## Usage

``` r
alpha_wilcoxon(
  x,
  groups,
  data = NULL,
  contrast = NULL,
  pairwise = FALSE,
  subjects = NULL,
  strata = NULL,
  strata_method = c("coin", "within", "van_elteren"),
  p_adjust = "holm",
  conf_level = 0.95,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

alpha_ttest(
  x,
  groups,
  data = NULL,
  contrast = NULL,
  var_equal = FALSE,
  pairwise = FALSE,
  subjects = NULL,
  p_adjust = "holm",
  conf_level = 0.95,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

alpha_kruskal(
  x,
  groups,
  data = NULL,
  pairwise = FALSE,
  posthoc = "dunn",
  p_adjust = "holm",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

alpha_lm(
  x,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  by = "margin",
  pairwise = FALSE,
  at = NULL,
  trend = NULL,
  p_adjust = "holm",
  mu = 0,
  alternative = "two.sided",
  conf_level = 0.95,
  statistic = c("f", "lrt", "wald"),
  reml = TRUE,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)

alpha_cor(
  x,
  groups,
  data = NULL,
  method = "spearman",
  conf_level = 0.95,
  p_adjust = "holm",
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- x:

  The alpha diversity values: a numeric vector with one value per sample
  (such as from
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)),
  or a matrix or data frame with a row per sample and a column per
  metric (such as
  `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  or
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)).
  Samples are matched to `data` and `groups` by name when both have
  names, else by position. Values that are not finite (`NA`, `NaN`,
  `Inf`) are missing: each metric is tested on the samples where it is
  finite, with a warning.

- groups:

  The grouping to compare (`alpha_cor()`: the numeric variable to
  correlate with): the name of a column of `data`, or a vector with one
  value per sample. `alpha_lm()`: one variable, as the whole model
  `~ groups`; not used with `formula`. Samples with a missing value
  (`NA`) are left out, with a warning.

- data:

  A data frame of sample metadata, with a row per sample, holding
  `groups` and the variables of `formula`. Its rows are matched to the
  samples of `x` by name when both have names, else by position.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- contrast:

  `alpha_wilcoxon()`, `alpha_ttest()`: which two groups to compare, as
  `c(group1, group2)`; effects are `group1` minus `group2`. Use `NA` as
  `group2` to compare `group1` with all other samples pooled. `NULL`
  (the default) needs exactly two groups, and compares the first (in
  sorted order, or a factor's first level) with the second.

- pairwise:

  If `TRUE`, also compare every pair of groups, each with its p-values
  adjusted by `p_adjust` across the pairs of its metric. For
  `alpha_wilcoxon()` and `alpha_ttest()`, the result then has a row per
  metric and pair (each pair tested on its own two groups' samples); for
  `alpha_kruskal()` and `alpha_lm()`, the pairs are in the result's
  `pairwise` attribute (`alpha_lm()`: and each group's model mean in its
  `means` attribute; see "Model means, slopes and pairs" below).
  Default: `FALSE`.

- subjects:

  `alpha_wilcoxon()`, `alpha_ttest()`: for a paired test (before and
  after, two body sites of one person, twins), each sample's subject:
  the name of a column of `data`, or a vector with one value per sample,
  by the same rule as `groups`. Each subject must have at most one
  sample in each group compared; subjects with a sample in only one of
  them are left out, with a message. Then `alpha_wilcoxon()` is
  Wilcoxon's signed rank test and `alpha_ttest()` the paired t-test, of
  the differences between each subject's two samples (see "Paired and
  stratified tests" below). `NULL` (the default) for independent groups.
  With
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  on, a moxi file's `subject_key` when neither this nor `strata` is
  given: then the test is paired.

- strata:

  `alpha_wilcoxon()`: for a stratified (blocked) test, each sample's
  stratum (study, batch, country, sex), as `subjects`: the groups are
  compared within each stratum, and the strata's statistics combined, so
  that a difference between strata can't pass for a difference between
  groups (see "Paired and stratified tests" below). Not with `subjects`.
  For a t-test within strata, use `alpha_lm()` with the strata in
  `formula`, such as `~ group + study`. `NULL` (the default) for none.

- strata_method:

  `alpha_wilcoxon()`, with `strata`: which stratified test. `'coin'`
  (the default), coin's `wilcox_test(y ~ g | stratum)`, as in the
  meta-analyses of Wirbel et al. (2019): the ranks of all the values,
  their permutations restricted to within strata. `'within'`: ranks
  within each stratum, the strata's rank sums added. `'van_elteren'`:
  ranks within each stratum, each stratum's statistic weighted by \\1 /
  (N_b + 1)\\, \\N_b\\ its number of samples, van Elteren's (1960) test,
  which weighs small strata more. See "Paired and stratified tests"
  below.

- p_adjust:

  How to adjust the p-values of the pairs (`pairwise = TRUE`), and of
  the levels (`split`); only with one of them: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'bonferroni'`; `'none'`; ...). Each
  metric's pairs (for `alpha_lm()`, at every `at` value) are one family;
  to adjust across metrics too, call
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) on the
  table's `p_value` column.

- conf_level:

  The confidence level of the intervals (`ci_lower`, `ci_upper`).
  Strictly between 0 and 1. Default: `0.95`.

- split:

  To run the test separately within each level of a column of `data`
  (each body site, say): its name, or one value per sample, as `groups`.
  The result then has the rows of every level, with p-values adjusted
  over all of them, and its plots a panel per level: see "Splitting"
  below. Not the same as `strata`. `NULL` (the default) for one analysis
  of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many threads to use. Results are identical for any number.
  Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md)).

- var_equal:

  `alpha_ttest()`: `FALSE` (the default) for Welch's t-test, `TRUE` for
  Student's, with a pooled variance.

- posthoc:

  `alpha_kruskal()` with `pairwise = TRUE`: how to compare each pair of
  groups: `'dunn'` (the default), Dunn's (1964) z-tests on the ranks of
  all samples; or `'kruskal'`, the Kruskal-Wallis test on each pair's
  samples alone, as QIIME 2's `alpha-group-significance`.

- formula:

  `alpha_lm()`: the model, a one-sided formula over the columns of
  `data`, such as `~ treatment + age`, or the same as a string. Factors
  (and character or logical columns) are coded with treatment contrasts,
  their first level (in sorted order, or a factor's own order) the
  reference. One random intercept, such as `(1 | subject)`, makes it a
  linear mixed model, for repeated measures of the same subjects; random
  slopes, such as `(day | subject)`, also give each subject a line of
  its own over a numeric variable (see "Random slopes" below). A natural
  spline term, such as `splines::ns(day, 3)`, fits a smooth curve over a
  numeric variable instead of a straight line (see "Curves over time"
  below); mgcv's smooth terms (`s()`, `te()`, `ti()`, `t2()`) are
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)'s,
  and an error here. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. `NULL` (the default) is `~ groups`.

- term:

  `alpha_lm()`, with `formula`: the name of its term of interest (the
  one `pairwise = TRUE` compares and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows), a
  variable of `data` that is a term of `formula`. `NULL` (the default)
  for the first term.

- by:

  `alpha_lm()`: what to test, as
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)'s
  `by`: `'margin'` (the default, for every model) for an F-test of each
  term that can be dropped from the model, the others kept
  ([`stats::drop1()`](https://rdrr.io/r/stats/add1.html); for terms in
  no interaction, `car::Anova()`'s type II and III tests): a term inside
  an interaction, such as `group` in `group * day`, has no row of its
  own (use `'joint'`); `'terms'` for sequential F-tests of each term, in
  the order of `formula` (type I,
  [`stats::anova()`](https://rdrr.io/r/stats/anova.html), with a
  `"Residuals"` row); `'joint'` for one F-test of the term of interest
  (`term`, else the first term) together with every term that contains
  it, such as `group` with `group:splines::ns(day, 3)`: does `term` make
  any difference at all? (see "Curves over time" below); `'overall'` for
  one F-test of the whole model; `'onedf'` for a t-test of each
  coefficient
  ([`stats::summary.lm()`](https://rdrr.io/r/stats/summary.lm.html)).
  Mixed models take `'margin'`, `'joint'` or `'onedf'`, and `'random'`
  for likelihood-ratio tests of the random effects, as lmerTest's
  `ranova()` (see "Maximum likelihood, the likelihood and tests of the
  random effects" below). With `statistic = 'lrt'`, mixed models also
  take `'terms'` and `'overall'`; with `'wald'`, `'overall'`. (Until
  2026-12-16 the default was `'terms'` for linear models and `'margin'`
  for mixed ones; give `by = 'terms'` for the old tables.)

- at:

  `alpha_lm()`: where to compare the groups, or where to report the
  model's means: positions on the x-axis, such as `at = c(7, 28)` for
  days 7 and 28. The x-axis is `trend`'s variable; else `groups` itself,
  if numeric; else the numeric variable `groups` interacts with; else
  the formula's only numeric variable. To say which variable, or to fix
  several, give a list: `at = list(day = c(7, 28), diet = 'high')`.
  `NULL` (the default): where the comparison depends on a numeric
  variable, at its median (see "Model means, slopes and pairs" below).

- trend:

  `alpha_lm()`: the name of a numeric variable of `formula`, such as
  `trend = 'day'`, to compare the groups' slopes along it (how fast
  diversity changes per day) instead of their levels. A curve's slope
  changes along the curve, so it is taken at `at` (default: the
  variable's median). `NULL` (the default) compares levels.

- mu:

  `alpha_lm()`: the value that the coefficients (`by = 'onedf'`), the
  model's means or slopes, and their pairwise differences are tested
  against. Default: `0`.

- alternative:

  `alpha_lm()`, with `mu`: `'two.sided'` (the default), `'less'` (is the
  estimate below `mu`?) or `'greater'`. One-sided tests get one-sided
  p-values and confidence intervals (one end infinite), as
  [`stats::t.test()`](https://rdrr.io/r/stats/t.test.html).

- statistic:

  `alpha_lm()`: the statistic the tests use. `'f'` (the default):
  F-tests of terms and t-tests of coefficients, means and pairs, as
  above. `'lrt'`: likelihood-ratio chi-square tests of whole terms, the
  model refitted without them by maximum likelihood (as
  `drop1(test = 'Chisq')`, `lmtest::lrtest()` and lme4's
  `anova(m0, m1)`; for `by` other than `'onedf'`, without `pairwise`,
  `at` or `trend`). `'wald'`: Wald chi-square tests of terms (as
  `car::Anova()` and `car::linearHypothesis(test = 'Chisq')`), and
  z-tests of coefficients, means and pairs (as emmeans' asymptotic
  ones). With `by = 'random'`, the tests are likelihood ratios whatever
  `statistic` (`'wald'` is an error). See "Likelihood-ratio and Wald
  chi-square tests" below.

- reml:

  `alpha_lm()`, for mixed models: `TRUE` (the default) to fit them by
  restricted maximum likelihood (REML), `FALSE` by maximum likelihood
  (ML), as `lme4::lmer(REML = )`. Least squares is both for a model
  without random effects, which `reml` leaves as it is. With random
  slopes, ML fits give no F- or t-tests (Kenward-Roger's need REML):
  only `by = 'random'`, or `statistic = 'lrt'` or `'wald'` (see below).

- method:

  `alpha_cor()`: `'spearman'` (the default; rank correlation) or
  `'pearson'`.

## Value

A data frame, with a row per metric (and pair, term or coefficient), in
the order of `x`'s columns, then of the pairs (in the groups' order:
`"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"` with `"c"`, ...) or of
the terms. It is a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`c("alpha_wilcoxon", "alpha_test")` (and `alpha_ttest`, `alpha_kruskal`,
`alpha_lm` or `alpha_cor`; see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
whose plots are those of
[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md).
Every result starts with `metric` (the column name of `x`, or for a
vector, its variable name) and has a `p_value` column; pairwise results
also `p_adjusted`. Missing results (a group without values, a constant
metric) are `NaN`.

- `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's
  number of values), `w` (Wilcoxon's \\W\\: `group1`'s rank sum minus
  its smallest possible value), `auc` (\\W / (n_1 n_2)\\, the
  probability that a `group1` value is above a `group2` value, ties
  counting half), `median_diff` (`group1`'s median minus `group2`'s),
  `location_shift` (the Hodges-Lehmann estimate: the median of the \\n_1
  n_2\\ differences between the groups' values), `ci_lower`, `ci_upper`
  (its confidence interval), `p_value`.

- `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`,
  `diff` (`mean1 - mean2`), `ci_lower`, `ci_upper`, `t`, `dof`,
  `cohen_d` (`diff` divided by the pooled standard deviation, with
  \\n_1 + n_2 - 2\\ degrees of freedom), `p_value`.

- `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the
  subjects with a value in both groups), `v` (Wilcoxon's \\V\\: the sum
  of the ranks of the absolute differences that are positive; see
  "Paired and stratified tests" for zeros), `median_diff` (the median of
  the differences, `group1` minus `group2`), `pseudo_median` (the
  Hodges-Lehmann estimate: the median of the \\n (n + 1) / 2\\ Walsh
  averages of the differences), `ci_lower`, `ci_upper` (its interval),
  `p_value`.

- `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`,
  `mean1`, `mean2` (the paired samples' means), `diff` (the mean
  difference), `ci_lower`, `ci_upper`, `t`, `dof` (\\n - 1\\), `cohen_d`
  (`diff` divided by the differences' standard deviation, \\d_z\\),
  `p_value`.

- `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w`
  (`'coin'`: the unstratified \\W\\; else the strata's Mann-Whitney
  \\U\\, weighted and summed), `z`, `auc` (the strata's \\U\\ summed,
  over their \\n_1 n_2\\ summed: the probability that a `group1` value
  is above a `group2` value of the same stratum), `median_diff`,
  `p_value`.

- `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h`
  (Kruskal-Wallis' \\H\\, corrected for ties), `dof`, `epsilon_squared`
  (\\H (n + 1) / (n^2 - 1)\\, Tomczak & Tomczak 2014's effect size),
  `p_value`. With `pairwise = TRUE`, the `pairwise` attribute has
  `metric`, `group1`, `group2`, `n1`, `n2`, then for Dunn's tests
  `mean_rank1`, `mean_rank2`, `z`, and for `posthoc = 'kruskal'` `h`;
  then `p_value` and `p_adjusted`.

- `alpha_lm()`: by `'terms'`, `'margin'` or `'joint'`, `term`, `df`,
  `sum_sq`, `mean_sq`, `f`, `den_df` and `p_value` (`'terms'` adds a
  `"Residuals"` row per metric, as
  [`anova()`](https://rdrr.io/r/stats/anova.html); `'joint'` has one row
  per metric, whose `term` lists the terms tested, such as
  `"group + group:splines::ns(day, 3)"`); by `'overall'`, `df`,
  `den_df`, `f`, `p_value`; by `'onedf'`, `covariate` (the design
  column, `'(Intercept)'` first), `estimate`, `se`, `t`, `dof`,
  `ci_lower`, `ci_upper`, `p_value`; by `'random'`, as lmerTest's
  `ranova()`, a `"<none>"` row per metric (the model as fitted) and a
  row per random term removed or reduced (`"(1 | subject)"`,
  `"day in (day | subject)"`), with `term`, `n_params` (the model's
  number of parameters), `log_lik` (its log-likelihood, by the fit's
  criterion), `aic`, `lrt` (twice the difference of log-likelihoods from
  the full model's), `df` (the difference of their numbers of
  parameters) and `p_value` (`lrt` against \\\chi^2\\ with `df` degrees
  of freedom). With `statistic = 'lrt'`, `'terms'`, `'margin'`,
  `'joint'` and `'overall'` have `'random'`'s columns: a `"<none>"` row
  per metric (the model as fitted, by maximum likelihood; not for
  `'overall'`, which has no `term`) and a row per test, whose
  `n_params`, `log_lik` and `aic` are of the model the test compares
  against (without the term; for `'terms'`, with only the terms before
  it; for `'overall'`, the intercept alone, with the random term), then
  `lrt`, `df`, `p_value`. With `statistic = 'wald'`, `term`, `df`,
  `chisq` (the Wald chi-square) and `p_value` (`'overall'`: no `term`);
  by `'onedf'`, and in `pairwise` and `means`, `z` replaces `t`, and
  there is no `dof`. With `pairwise = TRUE`, the `pairwise` attribute
  has `metric`, a column per variable that `at` sets (such as `day`),
  `group1`, `group2`, `estimate` (the difference between the two groups'
  model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
  `ci_upper`, `cohen_d` (`estimate` divided by the residual standard
  deviation, as
  `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`,
  `p_adjusted`. With `pairwise`, `at` or `trend`, the `means` attribute
  has `metric`, the `at` columns, `group` (each level of `groups`, when
  categorical), `estimate` (the model's mean, or slope), `se`, `dof`,
  `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test
  against `mu`.

- `alpha_cor()`: `n`, `estimate` (Spearman's \\\rho\\ or Pearson's
  \\r\\), `statistic` (Spearman's \\S\\, or Pearson's \\t\\), `dof`
  (\\n - 2\\), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN`
  for Spearman's), `p_value`.

Attributes: `method` (the function's name); `values` (a list of `x`, the
samples' values as tested, a matrix with a column per metric, and
`groups`, their groups or variable, for
[plot()](https://cmmr.github.io/mieco/reference/alpha_test_plots.md));
and as they apply, `contrast` (the two groups compared, when not
pairwise), `conf_level`, `var_equal`, `paired` (`TRUE` with `subjects`),
`strata_method` (with `strata`), `p_adjust` and `posthoc` (with
`pairwise = TRUE`), `pairwise` (the pairs' table, `alpha_kruskal()` and
`alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of
interest: the `term` argument, or the variable of `groups`; `NULL` with
`formula` and no `term`), `by`, `statistic` (when not `'f'`, nor
`by = 'random'`), `mu` and `alternative` (when not `0` and
`'two.sided'`), `trend`, `means`, and per metric (named by metric)
`r_squared` and `adj_r_squared` (linear models) or `random` (the
subjects' variable), `random_sd` and `resid_sd` (the random intercept's
and the residuals' standard deviations; mixed models). With random
slopes, `random_sd` is replaced by `random_effects`, a data frame with a
row per metric and standard deviation or correlation, as
`as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a
standard deviation), `sd_cor` (the standard deviation of `var1`'s random
effects, or the correlation of `var1`'s and `var2`'s, `NaN` if either's
is 0) and `singular` (`TRUE` for a fit on the boundary; see "Random
slopes"). Every `alpha_lm()` result also has, per metric, `log_lik`
([`logLik()`](https://rdrr.io/r/stats/logLik.html) of its
[`lm()`](https://rdrr.io/r/stats/lm.html) or `lmer()` fit: of a REML
fit, the REML log-likelihood), `n_params` (its number of parameters,
`attr(logLik(), 'df')`), `aic` and `bic`
([`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html)); and mixed models `reml`
(`TRUE` for REML fits).

With `split`, the same table for every level, with the split column
first, `p_adjusted` after `p_value`, and `reason` last (why a level
couldn't be tested): see "Splitting" below and
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).

## Details

**The tests.** For each metric:

- `alpha_wilcoxon()`: `wilcox.test(a, b, conf.int = TRUE)` of `group1`'s
  values `a` and `group2`'s `b`, two-sided, with the defaults of R 4.6,
  whatever version of R is running: the exact p-value when both groups
  have fewer than 50 values (with ties, from the exact distribution
  given the ties), else the normal approximation, corrected for ties and
  continuity. Ties are equal values; if every value is the same, the
  p-value is 1, at any size. (Before R 4.6,
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) used the
  normal approximation whenever there were ties.) The Hodges-Lehmann
  estimate is the median of the differences; without ties and with both
  groups under 50, its interval is the exact one (Hollander, Wolfe &
  Chicken 2014), as
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s;
  otherwise it is the interval of shifts that the normal approximation
  (with continuity correction) doesn't reject, solved exactly as order
  statistics of the differences, where
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) searches
  for it numerically with
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) (so its
  ends, and its estimate, differ from these by up to about \\10^{-4}\\
  of the data's scale). With ties and both groups under 50,
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) from R 4.6
  on inverts the exact test given the ties instead, and can give a
  narrower or wider interval. When no interval of differences reaches
  `conf_level` (very small groups), the interval is \\(-\infty,
  \infty)\\, as
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s from R
  4.6 on (before, it gave the range of the differences).

- `alpha_ttest()`:
  `t.test(a, b, var.equal = var_equal, conf.level = conf_level)`. With a
  group of a single sample, Welch's test has no variance for it: its
  statistics are `NaN`, with a warning.

- `alpha_kruskal()`: `kruskal.test(values, groups)`: \\H = (12 / (n (n +
  1)) \sum_j R_j^2 / n_j - 3 (n + 1)) / (1 - \sum (t^3 - t) / (n^3 -
  n))\\, with \\R_j\\ group \\j\\'s rank sum and \\t\\ the sizes of the
  ties, against \\\chi^2\\ with (groups - 1) degrees of freedom.
  Dunn's (1964) test of groups \\a\\ and \\b\\ is \\z = (\bar R_a - \bar
  R_b) / \sqrt{(n (n + 1) / 12 - \sum (t^3 - t) / (12 (n - 1))) (1 /
  n_a + 1 / n_b)}\\, on the ranks of all samples, with a two-sided
  normal p-value, as scikit-posthocs' `posthoc_dunn()` and FSA's
  `dunnTest()`.

- `alpha_lm()`: `lm(values ~ ...)` with `formula`'s design; by
  `'terms'`, [`anova()`](https://rdrr.io/r/stats/anova.html); by
  `'margin'`, `drop1(test = 'F')`; by `'overall'`,
  [`summary()`](https://rdrr.io/r/base/summary.html)'s F-statistic; by
  `'joint'`, `anova(m0, m1)` of the model `m1` and the model `m0`
  without the terms tested; by `'onedf'`,
  [`summary()`](https://rdrr.io/r/base/summary.html)'s coefficients with
  [`confint()`](https://rdrr.io/r/stats/confint.html)'s intervals. With
  `pairwise = TRUE`, the differences between each pair of `groups`'
  levels in the one fitted model, with its residual degrees of freedom,
  as `emmeans::pairs(emmeans(fit, ~ groups), adjust = 'none')`:
  covariates are held at the same values for both levels, and every
  sample informs the residual variance (see "Model means, slopes and
  pairs" below).

- `alpha_lm()` with `(1 | subject)`: a linear mixed model fitted by REML
  (as `lme4::lmer()`), with Satterthwaite's degrees of freedom for each
  coefficient and contrast (as lmerTest and
  `emmeans(..., lmer.df = 'satterthwaite')`); by `'margin'`, lmerTest's
  [`drop1()`](https://rdrr.io/r/stats/add1.html): an F-test of each
  term's coefficients (by `'joint'`, of the coefficients of every term
  tested, as lmerTest's `contest(fit, L, joint = TRUE)`), with the
  denominator degrees of freedom of Fai & Cornelius (1996) for several
  (as lmerTest: 2 when a contrast's own degrees of freedom are 2 or
  fewer, and their common value when they are all equal). The subjects
  must not be determined by the fixed effects (as when each has a group
  of its own), or the random intercept's variance can't be estimated:
  that is an error. (Where only a metric's missing values make it so, or
  leave too few samples within subjects, its results are `NaN`, with a
  warning.) A fit whose random intercept has no variance (a singular
  fit) is the linear model's, with its standard errors.

- `alpha_lm()` with `reml = FALSE`: the same models fitted by maximum
  likelihood, as `lmerTest::lmer(REML = FALSE)`, with Satterthwaite's
  degrees of freedom from the ML fit (as lmerTest's for such a fit).

- `alpha_lm()` with random slopes, such as `(day | subject)`: the same
  REML fit as `lme4::lmer()`, with Kenward & Roger's (1997) standard
  errors and degrees of freedom (as lmerTest's `ddf = 'Kenward-Roger'`,
  pbkrtest's `vcovAdj()` and emmeans' default for `lmer()`): F-tests by
  `'margin'` and `'joint'` as lmerTest's
  [`anova()`](https://rdrr.io/r/stats/anova.html) and `contest()` with
  `ddf = 'Kenward-Roger'`.

- `alpha_cor()`: `cor.test(values, groups, method, exact = FALSE)`:
  Pearson's t-test, with Fisher's z interval (for at least 4 samples);
  or Spearman's \\\rho\\ of the average ranks, with the p-value of \\t =
  \rho \sqrt{(n - 2) / (1 - \rho^2)}\\ (as SciPy's `spearmanr()` and
  QIIME 2's `alpha-correlation`; R's exact p-value for small samples
  without ties isn't computed).

**Maximum likelihood, the likelihood and tests of the random effects**
(`alpha_lm()`,
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)).
REML, the default, estimates the variances without the bias that
estimating the fixed effects puts into them, and is what lme4 and
lmerTest fit by default. Maximum likelihood (`reml = FALSE`) estimates
them a little smaller (at the same random-effect variances, the residual
variance by a factor of \\(n - p) / n\\), and is needed to compare
models with different fixed effects by their likelihood or AIC (as
`lmerTest::step()` and `anova(m0, m1)` do).

- *The fit.* The REML criterion (lme4's `REMLcrit()`) is \\\log\|S\| +
  \log\|M\| + (n - p)(1 + \log(2 \pi r^2 / (n - p)))\\, the deviance of
  ML (lme4's [`deviance()`](https://rdrr.io/r/stats/deviance.html))
  \\\log\|S\| + n (1 + \log(2 \pi r^2 / n))\\ (Bates et al. 2015), with
  \\S\\ from the random effects, \\M\\ the fixed effects' information
  and \\r^2\\ the penalized residual sum of squares. The residual
  variance is \\r^2 / (n - p)\\ or \\r^2 / n\\. With a random intercept,
  either is minimized exactly; Satterthwaite's degrees of freedom then
  come from the same criterion's derivatives (Kuznetsova et al. 2017),
  as lmerTest's do for a fit of either kind. A singular ML fit (no
  subject variance) has \\n\\ degrees of freedom, as lmerTest's, where a
  singular REML fit has the linear model's \\n - p\\.

- *Random slopes.* Kenward and Roger's degrees of freedom and standard
  errors are defined for REML fits only, and lmerTest refuses them for
  an ML fit; so with random slopes and `reml = FALSE`, `by` must be
  `'random'` (and `pairwise`, `at` and `trend` are not available).

- *The likelihood.* `log_lik` is \\-1/2\\ the criterion (for a REML fit,
  the REML log-likelihood, as lme4's
  [`logLik()`](https://rdrr.io/r/stats/logLik.html)); `n_params` counts
  the fixed effects, the random effects' variance parameters (1 for
  `(1 | subject)`, 3 for `(day | subject)`, 2 for `(day || subject)`)
  and the residual variance; `aic` is \\-2\\ `log_lik` \\+ 2\\
  `n_params` and `bic` \\-2\\ `log_lik` \\+ \log(n)\\ `n_params`. A
  linear model's are
  [`logLik()`](https://rdrr.io/r/stats/logLik.html)'s,
  [`AIC()`](https://rdrr.io/r/stats/AIC.html)'s and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)'s of its
  [`lm()`](https://rdrr.io/r/stats/lm.html) (maximum likelihood,
  whatever `reml`). Compare REML likelihoods only between models with
  the same fixed effects.

- *Tests of the random effects* (`by = 'random'`), as lmerTest's
  `ranova()`: the model is refitted with the random term reduced or
  removed, by the same criterion (REML likelihood-ratio tests for a REML
  fit), and twice the difference in log-likelihood is compared with
  \\\chi^2\\ on the difference in the number of parameters.
  `(1 | subject)` is removed (leaving the linear model);
  `(day | subject)` and `(splines::ns(day, 2) | subject)` are reduced to
  `(1 | subject)` (2 and 5 degrees of freedom); `(day || subject)`,
  which lme4 writes as `(1 | subject) + (0 + day | subject)`, gets a row
  for each part. A variance of zero is on the boundary of its possible
  values, so the \\\chi^2\\ p-value is conservative (about twice too
  large for one variance; Self & Liang 1987); like lmerTest, these make
  no correction. A singular fit's likelihood ratio is 0, with p = 1.

**Likelihood-ratio and Wald chi-square tests** (`statistic`;
`alpha_lm()`,
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)).
F-tests on Satterthwaite's or Kenward and Roger's degrees of freedom are
lmerTest's; many papers instead test the fixed effects of a mixed model
with a chi-square (Fox & Weisberg 2019):

- `'lrt'`, the likelihood ratio: the model is refitted without the term
  (by `'margin'`), without the terms tested (`'joint'`), with the terms
  before it (`'terms'`, sequentially) or without any (`'overall'`), and
  twice the difference in log-likelihood is compared with \\\chi^2\\ on
  the difference in parameters, as `drop1(fit, test = 'Chisq')` and
  lme4's `anova(m0, m1, ...)`. Models with different fixed effects are
  compared by maximum likelihood, since their REML likelihoods aren't
  comparable: a REML fit (`reml = TRUE`) is refitted by ML for these
  tests, as lme4's [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`drop1()`](https://rdrr.io/r/stats/add1.html) do (so the tables equal
  those of `reml = FALSE`; the fit reported, its coefficients and
  `log_lik`, stays the REML fit). They are available with random slopes
  too.

- `'wald'`: \\\chi^2 = (L b)' (L V L')^{-1} (L b)\\ of the term's
  coefficients \\b\\ with the fit's own \\V\\, as
  `car::Anova(fit, test.statistic = 'Chisq')` and
  `car::linearHypothesis(fit, L, test = 'Chisq')` (with random slopes,
  \\V\\ is lme4's, not Kenward and Roger's adjusted one); and z-tests of
  coefficients, model means and pairs, with normal p-values and
  intervals, as [`summary()`](https://rdrr.io/r/base/summary.html) of an
  lme4 fit, `confint(method = 'Wald')` and emmeans'
  `lmer.df = 'asymptotic'`. Per-feature `lmer(REML = FALSE)` fits tested
  with `car::Anova()`, as some papers do, are
  `da_lm(by = 'margin', statistic = 'wald', reml = FALSE)`.

- *car's types.* `'margin'` tests the terms
  [`drop1()`](https://rdrr.io/r/stats/add1.html) can drop, those not
  contained in another term; for those, car's type II and type III tests
  are the same. In a model without interactions that is every term:
  `car::Anova()`'s default table (type II), and type III's without its
  intercept row. car's rows for a term inside an interaction (`group` in
  `group * day`) test other hypotheses, not computed here; `'joint'`
  tests the term with its interactions. `'terms'` is type I; mixed
  models have it only as likelihood ratios (`'wald'` with `'terms'` is
  an error).

- *Linear models* (no random effects; `reml` changes nothing). R has two
  "Chisq" tests of a linear model: `drop1(lm, test = 'Chisq')` and
  `lmtest::lrtest()` compare log-likelihoods, \\n \log(RSS_0 / RSS_1)\\,
  which is `'lrt'`; `anova(m0, m1, test = 'Chisq')`,
  [`anova()`](https://rdrr.io/r/stats/anova.html) of a gaussian
  [`glm()`](https://rdrr.io/r/stats/glm.html) and car's tests scale the
  change in RSS by the full model's residual variance, which is
  `'wald'`, exactly `df` times the F-test's `f`.

- Chi-square tests ignore the uncertainty in the variance estimates that
  the F-tests' degrees of freedom allow for, so with few subjects their
  p-values are too small (Pinheiro & Bates 2000, for likelihood ratios
  of fixed effects). They suit large samples, and reproducing analyses
  that used them.

- Not available: likelihood ratios of single coefficients, means or
  pairs (`'lrt'` with `by = 'onedf'`, `pairwise`, `at` or `trend`: no
  reference refits a model per contrast), Wald tests of the random
  effects, and Wald tests of a mixed model by `'terms'`.

**Paired and stratified tests.** With `subjects`, each subject's two
samples are paired, and the tests are of the differences \\d\\
(`group1`'s value minus `group2`'s), as
`wilcox.test(a, b, paired = TRUE, conf.int = TRUE)` and
`t.test(a, b, paired = TRUE)` of the subjects' values in the same order.
A pair with a missing value is left out of that metric's test.

- The signed rank test, by one definition whatever version of R is
  running. Differences of 0 are ranked with the others and then left out
  of \\V\\, at every number of pairs (Pratt 1959): each other
  difference's rank \\r_i\\ is its place among all \\n\\ of them, ties
  averaged. With fewer than 50 differences other than 0, however many
  the pairs, the p-value is exact, from the distribution of \\V\\ over
  the signs of those ranks; with 50 or more, it is the normal
  approximation's, with mean \\\sum r_i / 2\\, variance \\\sum r_i^2 /
  4\\ and a continuity correction. (The approximation is of a sum of as
  many terms as pairs differ, so it is not used for a feature found in a
  few of many subjects: 4 differences of 60, all of one sign, have an
  exact p-value of 0.125, and 0.046 by it.) Two differences also tie,
  and one is 0, if only rounding separates them: if they are within \\8
  \epsilon\\ (\\1.8 \times 10^{-15}\\) of the largest value tested. So
  0.3 - 0.1 and 0.9 - 0.7 tie, as 3 - 1 and 9 - 7 do, though as doubles
  they differ.
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) is the
  same, but for those last ties, in R 4.6 with fewer than 50 pairs; with
  50 or more, it uses the normal approximation whatever the number that
  differ, and leaves the zeros out before ranking up to R 4.6 (its later
  versions rank them). Without ties or zeros and under 50 pairs, the
  interval is the exact one (as
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s);
  otherwise, the Walsh averages that the normal approximation (with
  continuity correction) doesn't reject, as order statistics. Where
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) finds the
  approximate interval and estimate with
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html), they
  differ from these by up to about \\10^{-4}\\ of the data's scale; with
  ties or zeros and under 50 pairs,
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) from R 4.6
  on inverts the exact test given the ties instead, as for the rank-sum
  test above.

- The paired t-test: the one-sample t-test of the differences.

With `strata`, `alpha_wilcoxon()` compares the groups within strata, by
one of three tests (`strata_method`), each with the two-sided normal
p-value of \\z = (W - E W) / \sqrt{\mathrm{Var}\\ W}\\, without
continuity correction:

- `'coin'`, as coin's
  `wilcox_test(y ~ g | stratum, distribution = 'asymptotic')`: \\W\\ is
  the unstratified statistic, from the ranks \\r\\ of all the values,
  and its mean and variance are those of permutations within the strata:
  \\E W = \sum_b n\_{1b} \bar r_b - n_1 (n_1 + 1) / 2\\ and
  \\\mathrm{Var}\\ W = \sum_b n\_{1b} n\_{2b} \sum\_{i \in b} (r_i -
  \bar r_b)^2 / (N_b (N_b - 1))\\.

- `'within'` and `'van_elteren'`: the values are ranked within each
  stratum, and the strata's Mann-Whitney \\U_b = R\_{1b} - n\_{1b}
  (n\_{1b} + 1) / 2\\ (\\R\_{1b}\\ `group1`'s rank sum in the stratum)
  summed with weights \\w_b\\ (1, or van Elteren's \\1 / (N_b + 1)\\):
  \\W = \sum_b w_b U_b\\, with mean \\\sum_b w_b n\_{1b} n\_{2b} / 2\\
  and variance \\\sum_b w_b^2 n\_{1b} n\_{2b} / 12 \\ ((N_b + 1) - \sum
  (t^3 - t) / (N_b (N_b - 1)))\\.

The ranks of all the values carry the strata's differences in level into
\\W\\, which the permutations within strata then allow for; ranks within
strata leave them out, and are the classical stratified test (Hollander,
Wolfe & Chicken 2014). Strata with samples of only one group add nothing
to the statistic's variance (a message counts them). With one stratum,
all three are the unstratified test's normal approximation without
continuity correction, with its `w` and `auc`.

**Which test.** Wilcoxon's and Kruskal-Wallis' tests need no assumption
about the values' distribution; the t-test and linear models assume
roughly normal residuals, which Shannon diversity often has and richness
less often. Use `alpha_lm()` for covariates, and its random intercept
for repeated measures of the same subjects: their values are correlated,
and testing them as independent gives p-values that are too small. Alpha
diversity depends on sequencing depth, so test values that are
comparable across samples
([`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md),
[`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)),
or add log depth to the model. For ordered groups (doses, stages): a
trend across them, whether the means rise, fall or peak, is
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)'s
one-sided test; slopes along a numeric variable are `alpha_lm()`'s
`trend`.

**Curves over time.** A numeric variable such as `day` enters a model as
a straight line: diversity rising or falling at a steady rate. Diversity
often does something else, such as dropping after antibiotics and then
recovering. A natural spline in `formula`, `splines::ns(day, 3)`, fits a
smooth curve instead. A natural spline is a chain of cubic pieces that
join smoothly at points called knots, and that is straight beyond the
first and last days, so the curve doesn't swing wildly at the ends.
`ns(day, 3)` turns `day` into 3 columns of the design (its degrees of
freedom: more columns allow more bends), and their coefficients together
trace the curve.

- `~ group + splines::ns(day, 3)` gives the groups curves of the same
  shape, one shifted from the other; `~ group * splines::ns(day, 3)`
  gives each group a curve of its own. Add `(1 | subject)` when each
  subject was sampled several times.

- The spline's coefficients mean little one at a time: test terms as a
  whole. Two questions are common:

  - *Do the groups' curves differ at all?*
    `by = 'joint', term = 'group'` tests the group effect and every
    group-by-spline coefficient together, in one F-test with one
    p-value. It is the question to ask first.

  - *Do they differ in shape?* `by = 'margin'`, the default, tests the
    interaction `group:splines::ns(day, 3)` alone: whether the curves
    differ beyond one being shifted from the other.

  In simulated studies where both groups shared one curve (each subject
  sampled on 6 days, a random intercept per subject), `by = 'joint'`
  with `(1 | subject)` reported a difference 5.3% of the time with 6
  subjects and 5.6% with 12 (a correct test: 5%). A likelihood-ratio
  test of the same question, which
  [`anova()`](https://rdrr.io/r/stats/anova.html) of two `lme4::lmer()`
  fits gives, reported one 12.6% and 8.5% of the time, and the same
  F-test without `(1 | subject)`, treating every sample as a different
  subject, 21% and 18%. When each subject's curve also tilted its own
  way, which a random intercept doesn't describe, `by = 'joint'`
  reported a difference about 9% of the time. With `(day | subject)`
  (see "Random slopes" below), it reported one 3.9% of the time with 6
  subjects and 5.3% with 12.

- Each degree of freedom is one more coefficient for every group, so
  with few subjects keep it small: 2 to 4.

- `ns(day, 3)` and `splines::ns(day, 3)` are the same: mieco's own
  natural spline, with the columns of the splines package's (see
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)).

- *`ns()` here or a GAM?* `ns()` in `alpha_lm()` fixes the curvature in
  advance, with exact F- and t-tests: best with few time points. For
  many time points or a long gradient, where the data should choose the
  smoothness, or for counts and proportions,
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
  fits mgcv's GAMs (`s(day)`), whose tests of curves are approximate.

**Model means, slopes and pairs** (`alpha_lm()`). `pairwise = TRUE`
compares the groups within the one fitted model, as emmeans does. Each
group's *model mean* is the model's prediction for that group, with the
other variables held at the same values for every group: a numeric
variable at its mean, a categorical one averaged over its levels (each
level counting equally). The `means` attribute lists these means, and
the `pairwise` attribute their differences.

- *When the difference changes over time.* With `~ group * day` or
  `~ group * splines::ns(day, 3)`, the groups' difference depends on the
  day. It is then taken at the median day, or at the days `at` gives:
  `at = c(7, 28)` gives a row per pair and day, with a `day` column. The
  p-values are adjusted over all those rows. When `groups` interacts
  with a categorical variable (`~ group * diet`), choose its levels with
  `at = list(diet = 'high')`.

- *Slopes.* `trend = 'day'` compares how fast each group changes per
  day, rather than its level: the slope of its curve, taken at the
  median day or at `at`. A straight line (`~ group * day`) has one slope
  per group, the same on every day, and no `day` column.

- *One curve.* Without `groups`, or with `pairwise = FALSE`, `at` alone
  gives the curve's means (or with `trend`, slopes) at those days, in
  the `means` attribute.

- *A value other than zero.* `mu` and `alternative` test against `mu`,
  one- or two-sided: the coefficients (`by = 'onedf'`), the means, and
  the pairs.

- *Effect size.* `cohen_d` is the difference divided by the residual
  standard deviation: how many "noise widths" apart the groups are. For
  a model of two groups alone, it is `alpha_ttest(var_equal = TRUE)`'s
  `cohen_d`.

In simulated studies where both groups shared one curve (6 or 12
subjects, each sampled on 6 days, a random intercept per subject), with
`(1 | subject)` the pairs on day 7 or day 21 reported a difference 5.0%
to 5.7% of the time (a correct test: 5%), and the pairs of slopes 4.8%
to 5.2%. Without `(1 | subject)`, treating every sample as a different
subject, the pairs reported one 10% to 13% of the time, and the slopes
under 1% (a test that rarely finds anything, even when it is there).
When each subject's curve also tilted its own way, which a random
intercept doesn't describe, the rates ranged from 3.5% to 7.4%; with
`(day | subject)`, from 5.2% to 5.4% for the pairs on a day and 4.8% to
5.4% for the slopes.

**Random slopes** (`alpha_lm()`,
[`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)). A
random intercept lets each subject sit higher or lower than the rest,
but every subject still follows its group's curve. Often each subject
also changes at a rate of its own: one recovers faster than another.
`(day | subject)` lets each subject's line tilt as well (its *random
slope*), and estimates how much the subjects' intercepts and slopes
vary, and how the two go together (their correlation). The forms:

- `(day | subject)`, the same as `(1 + day | subject)`: an intercept and
  a slope per subject, correlated.

- `(day || subject)`: the same, uncorrelated (one parameter fewer).

- `(splines::ns(day, 2) | subject)`: a curve per subject, rather than a
  line. Each degree of freedom adds a random column per subject, and
  with it more variances and correlations to estimate: at most 4 columns
  with the intercept.

The variable must be numeric, the intercept is always included (`0 +` is
an error), and there must be more samples than random effects (subjects
times columns), as lme4 requires.

*Degrees of freedom.* With random slopes, Satterthwaite's degrees of
freedom (used for `(1 | subject)`) make the F-tests of several
coefficients too generous: in the simulated studies above, the test of
whole curves reported a difference 8% to 9% of the time. Kenward and
Roger's correct it, also widening the standard errors a little for the
uncertainty in the estimated variances. With them, the test of whole
curves reported a difference 3.9% of the time with 6 subjects and 5.3%
with 12 (`(day || subject)`: 4.7% and 5.2%); when the subjects had no
slopes of their own, 2.5% and 3.7% (a little cautious, and closer to 5%
with `(1 | subject)`). Models with only `(1 | subject)` keep
Satterthwaite's, so their results don't change.

*Boundary (singular) fits.* With few subjects, the best fit often puts a
variance at zero or a correlation at -1 or 1: the data can't tell the
subjects' slopes apart from noise. In the simulations above, 38% of the
fits of `(day | subject)` with 6 subjects were on the boundary and 11%
with 12 (`(day || subject)`: 20% and 4%); when the subjects had no
slopes of their own, about two thirds. Such a fit is lme4's estimate
too, and its tests are still valid; it is flagged in `random_effects`'
`singular` column (as `lme4::isSingular()`), without a warning. Consider
`(day || subject)`, or `(1 | subject)`, when most metrics are singular.

The fits are those of [`lm()`](https://rdrr.io/r/stats/lm.html) and
`lme4::lmer()` with the same formula, with one difference: the knots (by
default at quantiles of `day`) are placed once, on the samples tested,
and every metric shares them. So a metric with missing values keeps the
other metrics' knots, where [`lm()`](https://rdrr.io/r/stats/lm.html)
would place them on that metric's samples alone; and samples left out
for missing metadata are left out before the knots are placed, where
[`lm()`](https://rdrr.io/r/stats/lm.html) places them first.

**Differences from other implementations.**

- dunn.test reports one-sided p-values, \\P(Z \ge \|z\|)\\, unless
  `altp = TRUE`; these are two-sided, as FSA's and scikit-posthocs'.

- QIIME 2's `alpha-group-significance` adjusts the pairs' p-values with
  Benjamini-Hochberg (`p_adjust = 'BH'`); the default here is Holm's.

- emmeans' default degrees of freedom for mixed models are
  Kenward-Roger's; with `(1 | subject)` these are Satterthwaite's
  (`lmer.df = 'satterthwaite'`), and with random slopes Kenward-Roger's.

- lme4 fits random slopes with a derivative-free optimizer, which stops
  when the deviance changes by less than about \\10^{-6}\\, and on the
  boundary sometimes short of the best fit (with a warning that it
  failed to converge). These fits use the deviance's exact gradient and
  two starting points, and reach lme4's deviance or a lower one; so
  their estimates differ from lme4's by about \\10^{-6}\\, and by more
  where lme4 stopped short (in the simulations above, a sixth to a third
  of the studies, by more than \\10^{-6}\\ in the deviance).

- lme4 warns of a boundary fit ("boundary (singular) fit"); here it is
  the `singular` column of `random_effects`.

- lmerTest's `ranova()` accepts any random part; `by = 'random'` takes
  mieco's one random term, and with `||` only one variable's slope
  (mieco's `(splines::ns(day, 2) || subject)` makes every random column
  independent, which lme4's `||` doesn't, so lme4 has no such model).

- emmeans holds a numeric variable that `groups` interacts with at its
  mean, and averages over a categorical one (with a note that the
  results may mislead); here the first is at its median, and the second
  must be chosen with `at`.

- emmeans' `emtrends()` takes a slope as the change over a small step,
  `(f(x + h) - f(x)) / h`, which for a curve is off by about \\h f''(x)
  / 2\\ (about \\10^{-7}\\ of the slope of a 28-day spline); these
  slopes are exact to rounding (Richardson's extrapolation of central
  differences).

- The values that `at` doesn't set, such as other variables' means, come
  from all the samples tested, for every metric; emmeans, fitted to one
  metric with missing values, uses that metric's samples alone.

- rbiom's `adiv_stats()` adjusts the p-values of its whole table, and
  compares pairs by refitting the model to each pair's samples.

**Computation.** Each metric is a task of its own in C (the ranks, the
Hodges-Lehmann order statistics, selected from the \\n_1 n_2\\
differences without forming them, and the least-squares and REML fits),
so results are identical for any number of `cpus`. The p-values are
those of base R to rounding (about \\10^{-12}\\).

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

Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear
mixed-effects models using lme4. *Journal of Statistical Software*,
67(1), 1-48.
[doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)

Dunn, O. J. (1964). Multiple comparisons using rank sums.
*Technometrics*, 6, 241-252.
[doi:10.1080/00401706.1964.10490181](https://doi.org/10.1080/00401706.1964.10490181)

Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of
multiple degree of freedom hypotheses in generalized least squares
analyses of unbalanced split-plot experiments. *Journal of Statistical
Computation and Simulation*, 54, 363-378.
[doi:10.1080/00949659608811740](https://doi.org/10.1080/00949659608811740)

Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression*
(3rd ed.). Sage.

Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric
Statistical Methods* (3rd ed.). Wiley.

Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed
effects from restricted maximum likelihood. *Biometrics*, 53, 983-997.
[doi:10.2307/2533558](https://doi.org/10.2307/2533558)

Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion
variance analysis. *Journal of the American Statistical Association*,
47, 583-621.
[doi:10.1080/01621459.1952.10483441](https://doi.org/10.1080/01621459.1952.10483441)

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
lmerTest package: tests in linear mixed effects models. *Journal of
Statistical Software*, 82(13), 1-26.
[doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)

Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer. [doi:10.1007/b98882](https://doi.org/10.1007/b98882)

Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed
rank procedures. *Journal of the American Statistical Association*,
54(287), 655-667.
[doi:10.1080/01621459.1959.10501526](https://doi.org/10.1080/01621459.1959.10501526)

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Tomczak, M., & Tomczak, E. (2014). The need to report effect size
estimates revisited. *Trends in Sport Sciences*, 21, 19-25.

van Elteren, P. H. (1960). On the combination of independent two-sample
tests of Wilcoxon. *Bulletin of the International Statistical
Institute*, 37, 351-361.

## See also

[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md),
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) for
generalized additive models (mgcv),
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
for order-restricted trend tests across ordered groups,
[`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
for the same tests of each feature of a count table.

## Examples

``` r
    # Shannon diversity and richness of 24 samples in three groups.
    set.seed(1)
    counts <- matrix(rpois(24 * 30, 3), 24, 30)
    rownames(counts) <- paste0('S', 1:24)
    meta <- data.frame(
      row.names = rownames(counts),
      diet      = rep(c('A', 'B', 'C'), each = 8),
      subject   = rep(paste0('P', 1:8), 3),
      age       = rep(round(runif(8, 20, 60)), 3) )
    counts[meta$diet == 'C', 1:8] <- 0
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    # Two groups.
    alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'))
#> # A data.frame: 2 × 12
#> # Wilcoxon Rank-Sum Test
#>   metric   group1 group2    n1    n2     w   auc median_diff location_shift
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 shannon  A      C          8     8    64     1       0.287          0.282
#> 2 observed A      C          8     8    64     1       7              7
#> # … 3 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, n_samples, contrast, conf_level, values

    # Every pair of groups.
    alpha_ttest(adiv, 'diet', meta, pairwise = TRUE)
#> # A data.frame: 6 × 15
#> # Welch t-test
#>   metric   group1 group2    n1    n2 mean1 mean2   diff ci_lower ci_upper     t
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl>  <dbl>    <dbl>    <dbl> <dbl>
#> 1 shannon  A      B          8     8  3.22  3.26 -0.04   -0.0767 -0.00323 -2.34
#> 2 shannon  A      C          8     8  3.22  2.93  0.289   0.251   0.326   16.7
#> 3 shannon  B      C          8     8  3.26  2.93  0.329   0.288   0.369   17.3
#> 4 observed A      B          8     8 28.9  29.4  -0.5    -1.45    0.447   -1.14
#> 5 observed A      C          8     8 28.9  21.4   7.5     6.48    8.52    15.7
#> 6 observed B      C          8     8 29.4  21.4   8       7.1     8.9     19.2
#> # … 4 more columns: dof <dbl>, cohen_d <dbl>, p_value <dbl>, p_adjusted <dbl>
#> # Attributes: method, n_samples, var_equal, conf_level, p_adjust, values

    # The same 8 subjects on every diet: paired tests.
    alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'), subjects = 'subject')
#> # A data.frame: 2 × 10
#> # Wilcoxon Rank-Sum Test
#>   metric   group1 group2 n_pairs     v median_diff pseudo_median ci_lower
#>   <chr>    <chr>  <chr>    <int> <dbl>       <dbl>         <dbl>    <dbl>
#> 1 shannon  A      C            8    36       0.295         0.296    0.232
#> 2 observed A      C            8    36       7.5           7.5      6
#> # … 2 more columns: ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, n_samples, contrast, paired, conf_level, values
    alpha_ttest(adiv, 'diet', meta, pairwise = TRUE, subjects = 'subject')
#> # A data.frame: 6 × 14
#> # Welch t-test
#>   metric   group1 group2 n_pairs mean1 mean2   diff ci_lower ci_upper     t
#>   <chr>    <chr>  <chr>    <int> <dbl> <dbl>  <dbl>    <dbl>    <dbl> <dbl>
#> 1 shannon  A      B            8  3.22  3.26 -0.04   -0.0866   0.0067 -2.03
#> 2 shannon  A      C            8  3.22  2.93  0.289   0.239    0.338  13.8
#> 3 shannon  B      C            8  3.26  2.93  0.329   0.285    0.373  17.7
#> 4 observed A      B            8 28.9  29.4  -0.5    -1.5      0.499  -1.18
#> 5 observed A      C            8 28.9  21.4   7.5     6.32     8.68   15
#> 6 observed B      C            8 29.4  21.4   8       7.37     8.63   29.9
#> # … 4 more columns: dof <dbl>, cohen_d <dbl>, p_value <dbl>, p_adjusted <dbl>
#> # Attributes: method, n_samples, paired, conf_level, p_adjust, values

    # Samples sequenced in two runs: compared within each run.
    run <- rep(c('run1', 'run2'), 12)
    alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'), strata = run)
#> # A data.frame: 2 × 10
#> # Wilcoxon Rank-Sum Test
#>   metric   group1 group2    n1    n2     w     z   auc median_diff  p_value
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl> <dbl>       <dbl>    <dbl>
#> 1 shannon  A      C          8     8    64  3.31     1       0.287 0.000944
#> 2 observed A      C          8     8    64  3.37     1       7     0.000764
#> # Attributes: method, n_samples, contrast, strata_method, values

    # All groups, with Dunn's tests of each pair.
    res <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE)
    res
#> # A data.frame: 2 × 7
#> # Kruskal-Wallis Test
#>   metric       n n_groups     h   dof epsilon_squared  p_value
#>   <chr>    <int>    <int> <dbl> <dbl>           <dbl>    <dbl>
#> 1 shannon     24        3  18.2     2           0.793 0.000109
#> 2 observed    24        3  16.6     2           0.723 0.000245
#> # Attributes: method, n_samples, posthoc, p_adjust, pairwise, values
#> 
#> # A data.frame: 6 × 10
#> # Dunn's tests (p-values adjusted by Holm's method)
#>   metric   group1 group2    n1    n2 mean_rank1 mean_rank2      z  p_value
#>   <chr>    <chr>  <chr>  <int> <int>      <dbl>      <dbl>  <dbl>    <dbl>
#> 1 shannon  A      B          8     8       13.5       19.5 -1.7     0.0897
#> 2 shannon  A      C          8     8       13.5        4.5  2.55    0.0109
#> 3 shannon  B      C          8     8       19.5        4.5  4.24  2.21e-05
#> 4 observed A      B          8     8       15.3       17.7 -0.689    0.491
#> 5 observed A      C          8     8       15.3        4.5  3.14   0.00171
#> 6 observed B      C          8     8       17.7        4.5  3.83  0.000131
#> # … 1 more column: p_adjusted <dbl>
    plot(res, metric = 'observed')
#> Plotting with plot_box(). Also available for this object: plot_forest().


    # A linear model: an F-test of each term given the others (as
    # drop1(), the default), or sequential F-tests (as anova()).
    alpha_lm(adiv, ~ diet + age, meta)
#> # A data.frame: 4 × 8
#> # Linear Model: F-tests of each term (marginal)
#>   metric   term     df     sum_sq    mean_sq       f den_df  p_value
#>   <chr>    <chr> <int>      <dbl>      <dbl>   <dbl>  <dbl>    <dbl>
#> 1 shannon  diet      2   0.514      0.257    194         20 7.93e-14
#> 2 shannon  age       1   0.000169   0.000169   0.127     20    0.725
#> 3 observed diet      2 321        161        252         20 6.44e-15
#> 4 observed age       1   3.9        3.9        6.12      20   0.0224
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values
    alpha_lm(adiv, ~ diet + age, meta, by = 'terms')
#> # A data.frame: 6 × 8
#> # Linear Model: sequential F-tests (type I)
#>   metric   term         df     sum_sq    mean_sq       f den_df  p_value
#>   <chr>    <chr>     <int>      <dbl>      <dbl>   <dbl>  <dbl>    <dbl>
#> 1 shannon  diet          2   0.514      0.257    194         20 7.93e-14
#> 2 shannon  age           1   0.000169   0.000169   0.127     20    0.725
#> 3 shannon  Residuals    20   0.0265     0.00132  NaN        NaN      NaN
#> 4 observed diet          2 321        161        252         20 6.44e-15
#> 5 observed age           1   3.9        3.9        6.12      20   0.0224
#> 6 observed Residuals    20  12.7        0.636    NaN        NaN      NaN
#> # Attributes: method, n_samples, formula, by, conf_level, r_squared,
#> #   adj_r_squared, log_lik, n_params, aic, bic, values

    # Repeated measures of each subject: a random intercept.
    alpha_lm(adiv, ~ diet + age + (1 | subject), meta, term = 'diet', pairwise = TRUE)
#> # A data.frame: 4 × 8
#> # Linear Mixed Model: F-tests of each term (marginal)
#>   metric   term     df     sum_sq    mean_sq       f den_df  p_value
#>   <chr>    <chr> <int>      <dbl>      <dbl>   <dbl>  <dbl>    <dbl>
#> 1 shannon  diet      2   0.514      0.257    194         20 7.93e-14
#> 2 shannon  age       1   0.000169   0.000169   0.127     20    0.725
#> 3 observed diet      2 321        161        252         20 6.44e-15
#> 4 observed age       1   3.9        3.9        6.12      20   0.0224
#> # Attributes: method, n_samples, formula, term, by, conf_level, p_adjust,
#> #   means, pairwise, random, random_sd, resid_sd, reml, log_lik, n_params,
#> #   aic, bic, values
#> 
#> # A data.frame: 6 × 9
#> # Model means
#>   metric   group estimate     se   dof     t ci_lower ci_upper  p_value
#>   <chr>    <chr>    <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 shannon  A         3.22 0.0129    20 250       3.19     3.25 1.93e-36
#> 2 shannon  B         3.26 0.0129    20 253       3.23     3.29 1.51e-36
#> 3 shannon  C         2.93 0.0129    20 228       2.91     2.96 1.26e-35
#> 4 observed A        28.9  0.282     20 102      28.3     29.5  1.11e-28
#> 5 observed B        29.4  0.282     20 104      28.8     30    7.86e-29
#> 6 observed C        21.4  0.282     20  75.8    20.8     22    4.47e-26
#> 
#> # A data.frame: 6 × 12
#> # Pairwise contrasts (p-values adjusted by Holm's method)
#>   metric   group1 group2 estimate     se   dof     t ci_lower ci_upper cohen_d
#>   <chr>    <chr>  <chr>     <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1 shannon  A      B        -0.04  0.0182    20 -2.2   -0.0779 -0.00201  -1.1
#> 2 shannon  A      C         0.289 0.0182    20 15.9    0.251   0.327     7.93
#> 3 shannon  B      C         0.329 0.0182    20 18.1    0.291   0.367     9.03
#> 4 observed A      B        -0.5   0.399     20 -1.25  -1.33    0.332    -0.627
#> 5 observed A      C         7.5   0.399     20 18.8    6.67    8.33      9.4
#> 6 observed B      C         8     0.399     20 20.1    7.17    8.83     10
#> # … 2 more columns: p_value <dbl>, p_adjusted <dbl>

    # Fitted by maximum likelihood: does the subject matter (as
    # lmerTest's ranova())? Then the F-tests, and the likelihood.
    alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'random', reml = FALSE)
#> # A data.frame: 4 × 8
#> # Linear Mixed Model (maximum likelihood): likelihood-ratio tests of the random effects
#>   metric   term          n_params log_lik   aic   lrt    df p_value
#>   <chr>    <chr>            <int>   <dbl> <dbl> <dbl> <int>   <dbl>
#> 1 shannon  <none>               6    47.7 -83.3   NaN    NA     NaN
#> 2 shannon  (1 | subject)        5    47.7 -85.3     0     1       1
#> 3 observed <none>               6   -26.4  64.9   NaN    NA     NaN
#> 4 observed (1 | subject)        5   -26.4  62.9     0     1       1
#> # Attributes: method, n_samples, formula, by, conf_level, random, random_sd,
#> #   resid_sd, reml, log_lik, n_params, aic, bic, values
    res <- alpha_lm(adiv, ~ diet + age + (1 | subject), meta, reml = FALSE)
    attr(res, 'aic')
#>   shannon  observed 
#> -83.30674  64.88605 

    # Chi-square tests of the terms: likelihood ratios (as drop1(test =
    # 'Chisq')), and Wald's (as car::Anova()); z-tests of the pairs.
    alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'margin',
             statistic = 'lrt', reml = FALSE)
#> # A data.frame: 6 × 8
#> # Linear Mixed Model (maximum likelihood): likelihood-ratio tests of each term (marginal)
#>   metric   term   n_params log_lik   aic     lrt    df  p_value
#>   <chr>    <chr>     <int>   <dbl> <dbl>   <dbl> <int>    <dbl>
#> 1 shannon  <none>        6    47.7 -83.3 NaN        NA      NaN
#> 2 shannon  diet          4    11.5 -14.9  72.4       2  1.9e-16
#> 3 shannon  age           5    47.6 -85.2   0.153     1    0.696
#> 4 observed <none>        6   -26.4  64.9 NaN        NA      NaN
#> 5 observed diet          4   -65.7 139    78.4       2 9.35e-18
#> 6 observed age           5   -29.4  68.7   5.86      1   0.0155
#> # Attributes: method, n_samples, formula, by, statistic, conf_level, random,
#> #   random_sd, resid_sd, reml, log_lik, n_params, aic, bic, values
    alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'margin',
             statistic = 'wald', reml = FALSE)
#> # A data.frame: 4 × 5
#> # Linear Mixed Model (maximum likelihood): Wald chi-square tests of each term (marginal)
#>   metric   term     df   chisq   p_value
#>   <chr>    <chr> <int>   <dbl>     <dbl>
#> 1 shannon  diet      2 466     6.18e-102
#> 2 shannon  age       1   0.153     0.696
#> 3 observed diet      2 606     2.65e-132
#> 4 observed age       1   7.35    0.00671
#> # Attributes: method, n_samples, formula, by, statistic, conf_level, random,
#> #   random_sd, resid_sd, reml, log_lik, n_params, aic, bic, values
    res <- alpha_lm(adiv, ~ diet + age + (1 | subject), meta, term = 'diet',
                    pairwise = TRUE, statistic = 'wald')
    attr(res, 'pairwise')
#>     metric group1 group2    estimate        se         z   ci_lower   ci_upper
#> 1  shannon      A      B -0.03996655 0.0181973 -2.196290 -0.0756326 -0.0043005
#> 2  shannon      A      C  0.28866614 0.0181973 15.863131  0.2530001  0.3243322
#> 3  shannon      B      C  0.32863269 0.0181973 18.059421  0.2929666  0.3642987
#> 4 observed      A      B -0.50000000 0.3988650 -1.253557 -1.2817611  0.2817611
#> 5 observed      A      C  7.50000000 0.3988650 18.803353  6.7182389  8.2817611
#> 6 observed      B      C  8.00000000 0.3988650 20.056910  7.2182389  8.7817611
#>      cohen_d      p_value   p_adjusted
#> 1 -1.0981451 2.807117e-02 2.807117e-02
#> 2  7.9315654 1.140631e-56 2.281261e-56
#> 3  9.0297105 6.651652e-73 1.995495e-72
#> 4 -0.6267784 2.100031e-01 2.100031e-01
#> 5  9.4016763 7.089048e-79 1.417810e-78
#> 6 10.0284548 1.756683e-89 5.270050e-89

    # A numeric variable.
    alpha_cor(adiv, 'age', meta)
#> # A data.frame: 2 × 8
#> # Spearman's rank correlation
#>   metric       n estimate statistic   dof ci_lower ci_upper p_value
#>   <chr>    <int>    <dbl>     <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1 shannon     24   0.0473      2190    22      NaN      NaN   0.826
#> 2 observed    24   0.16        1930    22      NaN      NaN   0.454
#> # Attributes: method, n_samples, correlation, conf_level, values

    # Curves over time: 10 subjects in two groups, each sampled on six
    # days. Each group gets a curve of its own (a natural spline with 3
    # degrees of freedom), and each subject a random intercept. First:
    # do the groups' curves differ at all? Then: do they differ in shape
    # (the interaction's row)?
    long <- data.frame(
      subject = rep(paste0('P', 1:10), each = 6),
      group   = factor(rep(c('ctrl', 'abx'), each = 30), c('ctrl', 'abx')),
      day     = rep(c(0, 3, 7, 14, 21, 28), 10) )
    dip     <- ifelse(long$group == 'abx', -sin(pi * pmin(long$day, 21) / 21), 0)
    shannon <- 3 + dip + rnorm(10)[rep(1:10, each = 6)] / 3 + rnorm(60) / 4
    curves <- ~ group * splines::ns(day, 3) + (1 | subject)
    alpha_lm(shannon, curves, long, term = 'group', by = 'joint')
#> # A data.frame: 1 × 8
#> # Linear Mixed Model: joint F-test of a term and its interactions
#>   metric  term                                 df sum_sq mean_sq     f den_df
#>   <chr>   <chr>                             <int>  <dbl>   <dbl> <dbl>  <dbl>
#> 1 shannon group + group:splines::ns(day, 3)     4   3.48   0.869  11.9   19.3
#> # … 1 more column: p_value <dbl>
#> # Attributes: method, n_samples, formula, term, by, conf_level, random,
#> #   random_sd, resid_sd, reml, log_lik, n_params, aic, bic, values
    alpha_lm(shannon, curves, long)
#> # A data.frame: 1 × 8
#> # Linear Mixed Model: F-tests of each term (marginal)
#>   metric  term                         df sum_sq mean_sq     f den_df p_value
#>   <chr>   <chr>                     <int>  <dbl>   <dbl> <dbl>  <dbl>   <dbl>
#> 1 shannon group:splines::ns(day, 3)     3   1.76   0.587  8.05     44 0.00022
#> # Attributes: method, n_samples, formula, by, conf_level, random, random_sd,
#> #   resid_sd, reml, log_lik, n_params, aic, bic, values

    # Then: on which days do the groups differ? And on day 7, is
    # diversity changing faster in one group than the other?
    res <- alpha_lm(shannon, curves, long, term = 'group', pairwise = TRUE, at = c(7, 21, 28))
    attr(res, 'pairwise')
#>    metric day group1 group2  estimate        se      dof        t    ci_lower
#> 1 shannon   7   ctrl    abx 1.2276860 0.1846758 23.24868 6.647791  0.84588099
#> 2 shannon  21   ctrl    abx 0.4828594 0.1769876 20.31989 2.728211  0.11404208
#> 3 shannon  28   ctrl    abx 0.4010440 0.2044511 30.82426 1.961565 -0.01603312
#>    ci_upper  cohen_d      p_value   p_adjusted
#> 1 1.6094910 4.546596 8.328962e-07 2.498688e-06
#> 2 0.8516768 1.788215 1.283365e-02 2.566730e-02
#> 3 0.8181211 1.485221 5.889926e-02 5.889926e-02
    res <- alpha_lm(shannon, curves, long, term = 'group', pairwise = TRUE, at = 7, trend = 'day')
    attr(res, 'means')
#>    metric day group     estimate         se dof          t    ci_lower
#> 1 shannon   7  ctrl  0.006746295 0.01117125  44  0.6038979 -0.01576788
#> 2 shannon   7   abx -0.028903641 0.01117125  44 -2.5873238 -0.05141782
#>       ci_upper   p_value
#> 1  0.029260470 0.5490126
#> 2 -0.006389466 0.0130536

    # Each subject its own slope as well: Kenward-Roger's degrees of
    # freedom, and the subjects' standard deviations and correlation.
    slopes <- ~ group * splines::ns(day, 3) + (day | subject)
    res <- alpha_lm(shannon, slopes, long, term = 'group', by = 'joint')
    res
#> # A data.frame: 1 × 8
#> # Linear Mixed Model: joint F-test of a term and its interactions
#>   metric  term                                 df sum_sq mean_sq     f den_df
#>   <chr>   <chr>                             <int>  <dbl>   <dbl> <dbl>  <dbl>
#> 1 shannon group + group:splines::ns(day, 3)     4   3.04    0.76  10.5   17.2
#> # … 1 more column: p_value <dbl>
#> # Attributes: method, n_samples, formula, term, by, conf_level, random,
#> #   random_effects, resid_sd, reml, log_lik, n_params, aic, bic, values
    attr(res, 'random_effects')
#>    metric        var1 var2       sd_cor singular
#> 1 shannon (Intercept) <NA>  0.205072339     TRUE
#> 2 shannon         day <NA>  0.001426514     TRUE
#> 3 shannon (Intercept)  day -1.000000000     TRUE
```
