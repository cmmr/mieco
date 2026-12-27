# Order-Restricted Trend Tests of Alpha Diversity (CLME)

Tests whether the means of ordered groups (doses, stages, exposure
groups) follow a pattern: rise, fall, peak at one level, or all lie at
or above a control. The means are estimated under the pattern's
inequality constraints, with covariates and an optional random
intercept, and the p-value comes from a residual bootstrap: the
constrained linear mixed effects model (CLME) of Farnan, Ivanova &
Peddada (2014), the method of the R package CLME (Jelsema & Peddada
2016), for each metric (column) of `x` (see "Differences from CLME").

## Usage

``` r
alpha_clme(
  x,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  patterns = c("increasing", "decreasing"),
  nodes = NULL,
  statistic = c("williams", "lrt"),
  var_equal = TRUE,
  n_bootstraps = 1000L,
  p_adjust = "holm",
  conf_level = 0.95,
  seed = 0L,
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

- formula:

  The model: a one-sided formula over the columns of `data`, such as
  `~ dose + age`, or the same as a string. It holds the ordered term
  (`term`) as a main effect, in no interaction, and any covariates
  (factors coded with treatment contrasts, numeric variables, natural
  splines, interactions among covariates), and at most one random
  intercept, such as `(1 | subject)`, for repeated measures of the same
  subjects. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold. `NULL` (the default) is `~ groups`.

- data:

  A data frame of sample metadata, with a row per sample, holding
  `groups` and the variables of `formula`. Its rows are matched to the
  samples of `x` by name when both have names, else by position.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  One ordered variable, as the whole model `~ groups`: the name of a
  column of `data`, or a vector with one value per sample. A factor is
  tested in the order of its levels (ordered or not); a numeric variable
  in the order of its sorted values, each of them a group: more than 10
  are probably not meant as groups, and slow, so a warning says so
  before the bootstrap. Character and logical values have no order, and
  are an error. Not with `formula`.

- term:

  With `formula`: the name of its ordered variable, as `groups`
  describes it, such as `'dose'` in `~ dose + age`. `NULL` (the
  default): the formula's first term, when it is a variable.

- patterns:

  The patterns of the levels' means to test, as names, each against the
  null hypothesis that all the means are equal: `'increasing'` and
  `'decreasing'` (monotone), `'umbrella'` (rises to a peak at a node,
  then falls), `'valley'` (falls to a node, then rises), `'tree'` (every
  level at least the node, such as treatments against a control) and
  `'tree_decreasing'` (every level at most the node). Or constraint
  matrices, a column per level in their order and a row per constraint,
  each row a 1 for the level constrained to be larger and a -1 for the
  smaller (the rest 0), or a named list of names and matrices. With
  several patterns (and nodes), the one with the largest statistic is
  tested, and each bootstrap sample takes its own largest, as CLME does
  (see "Several patterns"). Default: `c('increasing', 'decreasing')`.

- nodes:

  The nodes of `'umbrella'`, `'valley'`, `'tree'` and
  `'tree_decreasing'`: levels of the term, by name or number (the
  umbrella's peak, the valley's lowest level, the tree's root). Several
  nodes are several patterns. `NULL` (the default): every level between
  the first and the last for umbrellas and valleys (an unknown peak),
  the first level for trees.

- statistic:

  The global statistic: `'williams'` (the default), Williams' type, the
  largest constrained difference over its standard error, or `'lrt'`,
  CLME's own default, its likelihood-ratio-type statistic, which is
  there to reproduce CLME analyses: it does not hold its false positive
  rate (see "Which statistic"). The individual tests of the constraints
  are always of Williams' type.

- var_equal:

  `FALSE` gives each level of the term a residual variance of its own
  (CLME's `gfix` set to the term), as Welch's t-test does for two
  groups; each level then needs at least two samples. Default: `TRUE`,
  one residual variance.

- n_bootstraps:

  How many bootstrap samples (resamples with replacement of the
  residuals, and of the random effects) give the p-values: a whole
  number from 1 to 1e5. Default: `1000`, CLME's. A p-value near 0.05 has
  a Monte Carlo error of about 0.007 with 1,000 samples: use 10,000 to
  report one.

- p_adjust:

  How to adjust the individual tests' p-values, over each metric's
  constraints: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'none'`; ...). The global test's
  p-value is not adjusted, unless over the levels of a `split`.

- conf_level:

  The confidence level of the levels' intervals in the `means`
  attribute. Strictly between 0 and 1. Default: `0.95`.

- seed:

  The random seed of the bootstrap: the same seed gives the same
  p-values, for any `cpus`. R's own random numbers are not used or
  changed. Default: `0`.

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

  How many threads to use: the bootstrap samples are spread over them.
  Results are identical for any number. Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md)).

## Value

A data frame with a row per metric (in the order of `x`'s columns):
`metric`, `pattern` (the pattern tested: the one with the largest
statistic, such as `"decreasing"` or `"umbrella (G3)"`), `w` or `lrt`
(the global statistic, by `statistic`) and `p_value` (the share of
bootstrap samples whose statistic is at least as large; 0 means below 1
/ `n_bootstraps`, see "P-values of 0"). It is a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`c("alpha_clme", "alpha_test")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
whose plot is
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
([alpha_clme_plots](https://cmmr.github.io/mieco/reference/alpha_clme_plots.md)).
A metric that can't be fitted (a level without values, a single value)
has `NaN` results, with a warning.

`as.data.frame(x, part = )` gives the global tests (`"tests"`, the
default), or the `"means"`, `"constraints"` or `"coef"` table below. The
tests' and constraints' tables have a last column more, `p_value_bound`
(see "P-values of 0"), and the constraints' also `p_adjusted_bound`.

Attributes: `method` (`"alpha_clme"`), `n_samples`, `formula` (the
model, random intercept included), `term`, `statistic`, `patterns` (a
named list of the constraint matrices of every pattern tried, a column
per level), `n_bootstraps`, `p_value_bound` (1 / `n_bootstraps`),
`seed`, `p_adjust`, `conf_level`, `var_equal` (when `FALSE`), and:

- `means`: a row per metric and level: `metric`, `group` (the level),
  `estimate` (the constrained mean, \\\tilde\theta\\), `unconstrained`
  (the unconstrained estimate, \\\hat\theta\\), `null` (the estimate
  under the null hypothesis: one mean for every level), `se` (the
  unconstrained estimate's standard error), and `ci_lower`, `ci_upper`
  (`estimate` plus or minus the normal quantile times `se`, as CLME's
  [`confint()`](https://rdrr.io/r/stats/confint.html)). With covariates,
  the means are the levels' intercepts at covariates of zero (reference
  levels for factors), as in CLME.

- `constraints`: the tested pattern's constraints, a row per metric and
  constraint: `metric`, `contrast` (`"G2 - G1"`: the level constrained
  to be larger, minus the smaller), `estimate` (the constrained
  difference, 0 where the levels were pooled), `w` (Williams-type
  statistic), `p_value` (bootstrap, unadjusted, as CLME's) and
  `p_adjusted` (by `p_adjust`, over the metric's constraints).

- `coef` (with covariates): `metric`, `covariate` (the model matrix's
  column), `estimate` (in the constrained fit) and `se`.

- Per metric, named by metric: `n` (samples), `resid_var` (the residual
  variance; with `var_equal = FALSE` a matrix, metrics by levels),
  `random_var` (with a random intercept: its variance) and `n_iters`
  (the iterations of the tested pattern's fit). `random` names the
  random intercept's variable.

- `values`: the values tested, the term's values, and (`offset`, with
  covariates) what to add to each metric's means to have them at the
  covariates' averages, for
  [plot()](https://cmmr.github.io/mieco/reference/alpha_clme_plots.md).

## Details

**Which test.** The common "test for trend" across ordered groups gives
each group a score (1, 2, 3, ...) and tests the slope of a linear model
([`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
with the score as a numeric term): it asks whether the means lie on a
straight line's slope. `alpha_clme()` asks whether they are ordered, in
any shape: a flat stretch then a jump is a strong increasing order and a
weak linear trend. The test is one-sided: a decrease is not evidence of
an increase. Give both directions (the default) unless the direction was
fixed in advance. Slopes along a numeric variable, such as days, are
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
`trend`; Jonckheere's rank test is not in mieco.

**The model.** For each metric, \\y = X_1\theta_1 + X_2\theta_2 + U\xi +
\epsilon\\: \\X_1\\ a column per level of the term (no intercept, so
\\\theta_1\\ are the levels' means given the covariates), \\X_2\\ the
covariates, \\U\\ the random intercept's subjects, with \\\xi \sim (0,
\tau^2 I)\\, and \\\epsilon \sim (0, \Sigma)\\, \\\Sigma\\ diagonal with
one variance, or one per level (`var_equal = FALSE`). A pattern is a set
of constraints \\\theta\_{1b} \ge \theta\_{1a}\\; the null hypothesis is
\\\theta\_{11} = \dots = \theta\_{1K}\\.

**The estimator** of Farnan et al. (2014, Algorithm A.1) starts from the
ordinary least squares fit, then in turn updates the residual variances,
the coefficients and \\\tau^2\\, and projects \\\theta_1\\ onto the
pattern, which pools levels that violate it into their weighted mean
(Robertson, Wright & Dykstra 1988). `alpha_clme()` gives the point where
these updates no longer change anything:

- *Without a random intercept*, the least-squares fit among those that
  satisfy the pattern, with residual variance \\RSS / n\\. With
  `var_equal = FALSE`, each level's variance is its own \\RSS_j / n_j\\,
  and the fit is weighted by their inverses (Hoferkamp & Peddada 2002).

- *With a random intercept*, \\\tau^2\\ and the residual variances have
  the largest likelihood given the coefficients (\\\tau^2\\ can be 0),
  and the projection weighs the levels by the diagonal of
  \\X_1'\Psi^{-1}X_1\\, \\\Psi = \tau^2UU' + \Sigma\\. Where the means
  already satisfy the pattern, this is the maximum likelihood fit of the
  linear mixed model.

- *With both a random intercept and `var_equal = FALSE`*, that
  projection is not sound: its updates may never settle. There the
  coefficients are the paper's alternative (its equation A5), the
  generalised least squares fit among those that satisfy the pattern,
  which is the same where no levels are pooled.

The covariance of \\\hat\theta\\ is \\(X'\Psi^{-1}X)^{-1}\\, and the
null estimate puts every level at the weighted mean of
\\\tilde\theta_1\\ (weights: the diagonal of \\X_1'\Psi^{-1}X_1\\), the
covariates as fitted.

**Statistics.** Williams' type (`'williams'`; Williams 1971, 1977) is
the largest of \\(\tilde\theta_b - \tilde\theta_a) /
\sqrt{\widehat{\mathrm{Var}}(\hat\theta_b - \hat\theta_a)}\\ over the
pattern's widest contrasts: last minus first level for a monotone order,
the node against each end for an umbrella or valley, every level against
the root for a tree, every row for a matrix. Each constraint has the
same ratio as its individual statistic. CLME's likelihood-ratio type
(`'lrt'`) is \\T = 2 (\tilde\theta - \tilde\theta_0)'
\widehat{\mathrm{Cov}}(\hat\theta) (\tilde\theta - \tilde\theta_0)\\. It
multiplies by the covariance, not by its inverse, so it is not a
likelihood ratio and has no scale: it grows with the fourth power of the
values' units, and weighs imprecise means more, and statistics of
different metrics are not comparable.

**Which statistic.** `'williams'` is the default because it holds its
false positive rate. `'lrt'`, CLME's default and the statistic of most
published CLME analyses, is for reproducing those: its rate is not the
one asked for: having no scale, its distribution depends on the
variances, which the bootstrap can only estimate. In data without any
difference (four groups of equal size, normal values, both directions
tested, 2,000 data sets), p \<= 0.05 came out this often (it should be
5%):

|  |  |  |  |  |
|----|----|----|----|----|
| Samples | `'lrt'` | `'williams'` | `'lrt'`, random intercept | `'williams'`, random intercept |
| 24 | 19% | 5% | 3% | 5% |
| 48 | 10% | 5% | 0.6% | 5% |
| 96 | 8% | 6% | 0.1% | 5% |
| 192 | 6% | 5% | 0.1% | 6% |

(The random intercept has the residual's variance, and four samples per
subject.)

The individual tests are one-sided tests of the pattern that fits best,
so with both directions in `patterns` each has twice its nominal false
positive rate; with one direction fixed in advance, they hold it. Read
them only after a significant global test.

**The bootstrap** (Farnan et al. 2014, Algorithm A.2; Jelsema & Peddada
2016, section 3.2): the residuals of the unconstrained generalised least
squares fit at \\\tau^2\\ (MINQUE) and the residual variances of the
least-squares fit, and its predicted random effects, are each divided by
their standard deviation (the residuals within their variance group),
resampled with replacement, rescaled, and added to \\X\tilde\theta_0\\:
samples under the null hypothesis. Each is refitted, every pattern, and
the p-value is the share of samples whose statistic is at least the
observed one (to a relative 1e-9): there is no "+1", as in CLME, so a
p-value can be 0, meaning below 1 / `n_bootstraps`. The individual tests
compare each constraint's statistic with the same samples'. Each metric
and sample has its own stream of random numbers (PCG), so results don't
depend on `cpus`.

**P-values of 0.** A p-value of 0 says that no bootstrap sample's
statistic reached the observed one, not that the probability is 0:
report it as below 1 / `n_bootstraps` (p \< 0.001 with 1,000 samples),
or run more samples. The number is kept as CLME gives it (mieco's
permutation tests add 1 to both counts instead, so theirs are never 0).
[`print()`](https://rdrr.io/r/base/print.html) and the plot's subtitle
show the bound (`<0.001`), and so does the adjusted p-value of such a
constraint, whose bound is the adjusted p-value it would have at 1 /
`n_bootstraps`; the plot's line is solid only where that bound is 0.05
or less. For other uses, the bound is the attribute `p_value_bound`, and
a column of the tables of
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

**Several patterns.** With several patterns (or an umbrella of unknown
peak, every inner level a pattern), each is fitted and the largest
statistic is the tested pattern (the first of equal ones); every
bootstrap sample takes its own largest over all of them (Jelsema &
Peddada 2016, section 3.1), which pays for the search. The individual
tests are those of the tested pattern's constraints. To reproduce CLME's
search without constraints, give
`patterns = c('increasing', 'decreasing', 'umbrella', 'valley')`.

**Pooled levels: p = 1.** When the data contradict the pattern
everywhere, every level is pooled into one mean, the constrained
estimate is the null estimate and the statistic is exactly 0, whose
p-value is 1. CLME computes a statistic of rounding noise there (1e-29),
and its p-value counts the bootstrap samples whose noise exceeds it:
about 0.8 for the richness of the case study of Lin et al. (2024).

**Differences from CLME** (version 2.0-13).

- **The fits are run to convergence.** CLME's stopping rule averages the
  coefficients' relative changes, dividing each by the previous value
  *with its sign*, so a negative coefficient can stop the iteration
  early, even after one step, wherever it then is; and its tolerance is
  1e-4 otherwise. `alpha_clme()` does not reproduce this. The means
  usually differ from CLME's by less than 0.001 of a residual standard
  deviation, and by up to 0.08 in simulated data of 40 samples. Run to
  convergence (`em.eps = -1e10` and a large `em.iter`), CLME gives the
  same estimates, statistics and standard errors, with or without a
  random intercept (but for a random intercept with `var_equal = FALSE`
  where levels are pooled: see "The estimator").

- The default statistic is `'williams'` (`tsf = w.stat` in CLME), not
  `'lrt'`.

- p = 1 when every level is pooled (above).

- The bootstrap draws come from `seed` by PCG, not from R's generator,
  so p-values agree to Monte Carlo error only. R's `.Random.seed` is
  never read or changed (CLME's `summary(seed = )` calls
  [`set.seed()`](https://rdrr.io/r/base/Random.html)).

- A factor's levels give the order, whether or not it is an ordered
  factor, and the term need not come first in `formula`.

- `p_adjusted` is added to the individual tests. (CLME 2.0-13 prints the
  global p-value beside each of them; the right ones are in its
  `p.value.ind`.)

- There is no `all_pair` mode (use
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  with `pairwise = TRUE`), one random intercept at most, `gfix` for the
  term's levels only, and no custom statistics.

**Speed.** The fits are in C, and the bootstrap samples are spread over
the threads. The default 1,000 samples of two patterns take, per metric
of 200 samples on one core, about 0.04 seconds without a random
intercept and 0.2 seconds with one (0.15 and 0.6 seconds for 1,000
samples). With `var_equal = FALSE`, very small designs with many
covariates are the slow ones, a few seconds per metric (18 samples in 6
levels with 4 covariates: 2.4 seconds, against 0.8 for 200 samples):
when the covariates can fit a level's few samples exactly, that level's
residual variance goes to its floor, a millionth of the overall one, and
the fits take many more steps. Such a level outweighs all the others, so
use `var_equal = TRUE`, or fewer covariates, there. CLME takes seconds
to minutes.

**Same names in other packages.** None is masked. CLME's `clme()` fits
the same models.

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

Jelsema, C. M., & Peddada, S. D. (2016). CLME: an R package for linear
mixed effects models under inequality constraints. *Journal of
Statistical Software*, 75(1), 1-32.
[doi:10.18637/jss.v075.i01](https://doi.org/10.18637/jss.v075.i01)

Farnan, L., Ivanova, A., & Peddada, S. D. (2014). Linear mixed effects
models under inequality constraints with applications. *PLOS ONE*, 9(1),
e84778.
[doi:10.1371/journal.pone.0084778](https://doi.org/10.1371/journal.pone.0084778)

Hoferkamp, C., & Peddada, S. D. (2002). Parameter estimation in linear
models with heteroscedastic variances subject to order restrictions.
*Journal of Multivariate Analysis*, 82(1), 65-87.
[doi:10.1006/jmva.2001.2010](https://doi.org/10.1006/jmva.2001.2010)

Rao, C. R. (1972). Estimation of variance and covariance components in
linear models. *Journal of the American Statistical Association*,
67(337), 112-115.
[doi:10.1080/01621459.1972.10481212](https://doi.org/10.1080/01621459.1972.10481212)

Robertson, T., Wright, F. T., & Dykstra, R. L. (1988). *Order Restricted
Statistical Inference*. Wiley.

Williams, D. A. (1971). A test for differences between treatment means
when several dose levels are compared with a zero dose control.
*Biometrics*, 27(1), 103-117.
[doi:10.2307/2528930](https://doi.org/10.2307/2528930)

Williams, D. A. (1977). Some inference procedures for monotonically
ordered normal means. *Biometrika*, 64(1), 9-14.
[doi:10.1093/biomet/64.1.9](https://doi.org/10.1093/biomet/64.1.9)

## See also

[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
for linear models (and slopes along a numeric variable, `trend`),
[`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
for differences among groups without an order,
[`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
for ordered patterns of each feature's abundance,
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[alpha_clme_plots](https://cmmr.github.io/mieco/reference/alpha_clme_plots.md).

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Shannon diversity of 60 samples in four ordered exposure groups,
    # falling from G2 on, with age as a covariate.
    set.seed(1)
    meta <- data.frame(
      group = factor(rep(c('G1', 'G2', 'G3', 'G4'), each = 15)),
      age   = round(runif(60, 20, 60)) )
    shannon <- 3 - c(0, 0, 0.3, 0.5)[meta$group] + meta$age / 100 + rnorm(60, 0, 0.4)

    res <- alpha_clme(shannon, ~ group + age, meta, term = 'group', n_bootstraps = 500)
    res
#> # A data.frame: 1 × 4
#> # Order-Restricted Trend Test (CLME): Williams-type statistic, 500 bootstrap samples
#>   metric  pattern        w p_value
#>   <chr>   <chr>      <dbl>   <dbl>
#> 1 shannon decreasing  4.26  <0.002
#> # Attributes: method, n_samples, formula, term, statistic, patterns,
#> #   n_bootstraps, p_value_bound, seed, p_adjust, conf_level, means,
#> #   constraints, coef, n, resid_var, n_iters, values
#> 
#> # A data.frame: 4 × 8
#> # The levels' means: constrained (estimate), unconstrained, and under the null
#>   metric  group estimate unconstrained  null    se ci_lower ci_upper
#>   <chr>   <chr>    <dbl>         <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 shannon G1        3.11          3.1   2.91 0.193     2.74     3.49
#> 2 shannon G2        3.11          3.13  2.91 0.192     2.74     3.49
#> 3 shannon G3        2.84          2.84  2.91 0.202     2.44     3.23
#> 4 shannon G4        2.57          2.57  2.91 0.184     2.21     2.94
#> 
#> # A data.frame: 3 × 6
#> # The winning pattern's constraints, by Williams-type tests (p-values adjusted by Holm's method)
#>   metric  contrast estimate     w p_value p_adjusted
#>   <chr>   <chr>       <dbl> <dbl>   <dbl>      <dbl>
#> 1 shannon G1 - G2     0      0      1          1
#> 2 shannon G2 - G3     0.277  2.19  <0.002     <0.006
#> 3 shannon G3 - G4     0.263  2.06   0.006      0.012
#> 
#> # A data.frame: 1 × 4
#> # Covariates, in the constrained fit
#>   metric  covariate estimate      se
#>   <chr>   <chr>        <dbl>   <dbl>
#> 1 shannon age        0.00848 0.00422
    attr(res, 'constraints')
#>    metric contrast  estimate        w p_value p_adjusted
#> 1 shannon  G1 - G2 0.0000000 0.000000   1.000      1.000
#> 2 shannon  G2 - G3 0.2771284 2.185105   0.000      0.000
#> 3 shannon  G3 - G4 0.2630290 2.057401   0.006      0.012
    plot(res)


    # One direction, fixed in advance.
    alpha_clme(shannon, groups = meta$group, patterns = 'decreasing', n_bootstraps = 500)
#> # A data.frame: 1 × 4
#> # Order-Restricted Trend Test (CLME): Williams-type statistic, 500 bootstrap samples
#>   metric  pattern        w p_value
#>   <chr>   <chr>      <dbl>   <dbl>
#> 1 shannon decreasing  4.28  <0.002
#> # Attributes: method, n_samples, formula, term, statistic, patterns,
#> #   n_bootstraps, p_value_bound, seed, p_adjust, conf_level, means,
#> #   constraints, n, resid_var, n_iters, values
#> 
#> # A data.frame: 4 × 8
#> # The levels' means: constrained (estimate), unconstrained, and under the null
#>   metric  group estimate unconstrained  null     se ci_lower ci_upper
#>   <chr>   <chr>    <dbl>         <dbl> <dbl>  <dbl>    <dbl>    <dbl>
#> 1 shannon G1        3.46          3.44  3.25 0.0922     3.28     3.64
#> 2 shannon G2        3.46          3.47  3.25 0.0922     3.28     3.64
#> 3 shannon G3        3.2           3.2   3.25 0.0922     3.02     3.38
#> 4 shannon G4        2.9           2.9   3.25 0.0922     2.72     3.08
#> 
#> # A data.frame: 3 × 6
#> # The winning pattern's constraints, by Williams-type tests (p-values adjusted by Holm's method)
#>   metric  contrast estimate     w p_value p_adjusted
#>   <chr>   <chr>       <dbl> <dbl>   <dbl>      <dbl>
#> 1 shannon G1 - G2     0      0      1          1
#> 2 shannon G2 - G3     0.255  1.96   0.002      0.006
#> 3 shannon G3 - G4     0.303  2.32   0.004      0.008

    # A peak at an unknown level, and the same through alpha_test().
    alpha_test(shannon, 'clme', 'group', meta, given = 'age',
               patterns = 'umbrella', n_bootstraps = 500)
#> # A data.frame: 1 × 4
#> # Order-Restricted Trend Test (CLME): Williams-type statistic, 500 bootstrap samples
#>   metric  pattern           w p_value
#>   <chr>   <chr>         <dbl>   <dbl>
#> 1 shannon umbrella (G2)   4.4  <0.002
#> # Attributes: method, n_samples, formula, term, statistic, patterns,
#> #   n_bootstraps, p_value_bound, seed, p_adjust, conf_level, means,
#> #   constraints, coef, n, resid_var, n_iters, values
#> 
#> # A data.frame: 4 × 8
#> # The levels' means: constrained (estimate), unconstrained, and under the null
#>   metric  group estimate unconstrained  null    se ci_lower ci_upper
#>   <chr>   <chr>    <dbl>         <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 shannon G1        3.1           3.1   2.91 0.193     2.72     3.48
#> 2 shannon G2        3.13          3.13  2.91 0.191     2.76     3.51
#> 3 shannon G3        2.84          2.84  2.91 0.202     2.44     3.23
#> 4 shannon G4        2.57          2.57  2.91 0.184     2.21     2.93
#> 
#> # A data.frame: 3 × 6
#> # The winning pattern's constraints, by Williams-type tests (p-values adjusted by Holm's method)
#>   metric  contrast estimate     w p_value p_adjusted
#>   <chr>   <chr>       <dbl> <dbl>   <dbl>      <dbl>
#> 1 shannon G2 - G1    0.0334 0.265   0.504      0.504
#> 2 shannon G2 - G3    0.294  2.32    0.008      0.024
#> 3 shannon G3 - G4    0.263  2.06    0.012      0.024
#> 
#> # A data.frame: 1 × 4
#> # Covariates, in the constrained fit
#>   metric  covariate estimate      se
#>   <chr>   <chr>        <dbl>   <dbl>
#> 1 shannon age        0.00849 0.00422
```
