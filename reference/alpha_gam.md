# Generalized Additive Models of Alpha Diversity

Fits a generalized additive model (GAM) to each metric (column) of `x`
with the mgcv package's
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html): smooth curves of
alpha diversity over time or along a gradient, whose smoothness is
chosen from the data, with parametric terms, random effects and
non-Gaussian outcomes. It is
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
companion, with the same argument names: the parametric coefficients
come in `alpha_lm(by = 'onedf')`'s columns, the smooth terms' tests in a
second table, and the fitted curves, with their confidence bands, in a
third, which
[plot()](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md)
draws. mgcv is one of R's recommended packages: it is in `Suggests`, and
`alpha_gam()` loads it (without attaching it) when it is called.

## Usage

``` r
alpha_gam(
  x,
  formula = NULL,
  data = NULL,
  groups = NULL,
  term = NULL,
  family = "gaussian",
  method = "REML",
  select = FALSE,
  gamma = 1,
  pairwise = FALSE,
  at = NULL,
  p_adjust = "holm",
  conf_level = 0.95,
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

  The model: a one-sided formula over the columns of `data` (or the same
  as a string), with mgcv's smooth terms written as for
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html): `s(day)`,
  `s(day, k = 5, bs = 'cr')`, `s(day, by = group)` (a curve per level of
  the factor `group`), `te(day, temperature)` (a smooth surface of two
  variables, also `ti()` and `t2()`), `s(day, subject, bs = 'fs')` (a
  curve per subject). Parametric terms as in
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  natural splines [`splines::ns()`](https://rdrr.io/r/splines/ns.html)
  included. Random effects in lme4's syntax, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  takes them, become mgcv's random-effect smooths (see "Random effects"
  below). [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html) may be
  written for `s()`. This formula is mgcv's, not one of
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)'s:
  R evaluates it, so it may also hold
  [`offset()`](https://rdrr.io/r/stats/offset.html) and any function of
  R's. `NULL` (the default) is the model of `groups` alone.

- data:

  A data frame of sample metadata, with a row per sample, holding
  `groups` and the variables of `formula`. Its rows are matched to the
  samples of `x` by name when both have names, else by position.
  Default: `NULL`. Samples with a missing value (`NA`) in a variable the
  call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- groups:

  One variable, as the whole model: the name of a column of `data`, or a
  vector with one value per sample. A numeric variable is the smooth
  curve `~ s(groups)` (mgcv's thin plate regression spline with
  `k = 10`, or one less than the number of different values when there
  are fewer); a categorical one, `~ groups`. Not with `formula`.

- term:

  With `formula`: the name of its term of interest, a variable of `data`
  that `formula` uses, such as `'group'` in
  `~ group + s(day, by = group)`. Its levels get a curve each, and
  `pairwise = TRUE` compares them. `NULL` (the default): the formula's
  first parametric term, when it is a variable.

- family:

  The distribution of the values: `'gaussian'` (the default; identity
  link), `'gamma'` (Gamma with a log link, for positive values such as
  Shannon diversity or Hill numbers), `'beta'` (beta regression,
  [`mgcv::betar()`](https://rdrr.io/pkg/mgcv/man/Beta.html), logit link,
  for values between 0 and 1 such as evenness), `'poisson'` or `'nb'`
  (negative binomial,
  [`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html), its theta
  estimated; both with a log link) for richness as whole-number counts.

- method:

  How the smoothness is chosen, as
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)'s `method`:
  `'REML'` (the default, restricted maximum likelihood, as mgcv
  recommends), `'ML'` (maximum likelihood, to compare models with
  different fixed effects by their likelihood or AIC), or `'GCV.Cp'`
  (generalized cross-validation, or Mallows' Cp for the families with a
  known scale: `'poisson'`). `'beta'` and `'nb'` estimate their extra
  parameter by REML or ML only.

- select:

  `TRUE` to let each smooth term be shrunk away entirely (an extra
  penalty on the part of a smooth that its own penalty leaves alone, as
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)'s `select`): a
  smooth that isn't needed then gets an `edf` near 0. Default: `FALSE`.

- gamma:

  A number above 0 that multiplies the model's degrees of freedom in the
  smoothness criterion, as
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)'s `gamma`:
  above 1 gives smoother curves (1.4 is a common choice with
  `'GCV.Cp'`). Default: `1`.

- pairwise:

  If `TRUE`, compare every pair of `term`'s levels: the difference
  between their curves at the values `at` gives, each with a z-test (see
  "Curves and pairs" below). Their p-values are adjusted by `p_adjust`
  over each metric's pairs. Default: `FALSE`.

- at:

  Where to compare the groups' curves (`pairwise`) and report their
  values (the `means` attribute): positions along the curve's variable,
  such as `at = c(7, 28)` for days 7 and 28, or a list naming variables,
  such as `at = list(day = c(7, 28))`. `NULL` (the default): with
  `pairwise`, at the variable's median.

- p_adjust:

  How to adjust the pairs' p-values (with `pairwise = TRUE`), and those
  of the levels (with `split`): any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'none'`; ...), over each metric's
  pairs (at every `at` value).

- conf_level:

  The confidence level of the intervals and the curves' bands. Strictly
  between 0 and 1. Default: `0.95`.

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

  Accepted, as by every test
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  runs, and checked; it changes nothing: mgcv fits each metric's model
  on one thread (see "Speed" below). Default:
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md).

## Value

A data frame of the parametric coefficients, with a row per metric and
coefficient (in the order of `x`'s columns, then of the model's
coefficients, `'(Intercept)'` first), as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
with `by = 'onedf'`: `metric`, `covariate`, `estimate`, `se`, then `t`
and `dof` (the model's residual degrees of freedom, \\n\\ minus its
effective degrees of freedom) for the families whose scale is estimated
(`'gaussian'`, `'gamma'`), or `z` for the others, then `ci_lower`,
`ci_upper` and `p_value`. It is a mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kinds
`c("alpha_gam", "alpha_test")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
whose plots are those of
[alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md).

Attributes: `method` (`"alpha_gam"`), `n_samples`, `formula` (the model
as fitted, random effects as mgcv's smooths), `term`, `family`, `link`,
`smoothing_method` (`method`), `select` and `gamma` (when not their
defaults), `conf_level`, `p_adjust` (with `pairwise`), and:

- `smooths`: a row per metric and smooth term: `metric`, `term` (mgcv's
  label, such as `"s(day):groupb"` for `s(day, by = group)`'s curve of
  level `b`), `edf` (its effective degrees of freedom: 1 is a straight
  line), `ref_df`, `f` (for the families with an estimated scale) or
  `chisq`, and `p_value`, as
  [`mgcv::summary.gam()`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)'s.
  `NULL` for a model without smooth terms.

- Per metric, named by metric: `n` (the samples in its model),
  `dev_expl` (the proportion of the deviance explained), `adj_r_squared`
  (the adjusted R-squared), `score` (the smoothness criterion at its
  optimum: with `'REML'` or `'ML'`, minus the restricted or full
  log-likelihood, which
  [`summary()`](https://rdrr.io/r/base/summary.html) prints as "-REML"
  or "-ML"; with `'GCV.Cp'`, the GCV or UBRE score), `scale` (the scale
  parameter: for `'gaussian'`, the residual variance), `aic`
  ([`stats::AIC()`](https://rdrr.io/r/stats/AIC.html)), and for `'beta'`
  and `'nb'` `theta` (the beta's precision, or the negative binomial's
  size).

- `fitted`: the fitted values, a matrix with a row per sample (as
  tested) and a column per metric, in the values' units, random effects
  included (`fitted(fit)`); `NA` where a metric was missing. The
  residuals are `attr(res, 'values')$x - attr(res, 'fitted')`.

- `curves`: the fitted curves along the curve's variable (see "Curves
  and pairs"): `metric`, the variable (such as `day`, 100 values over
  its range), `group` (each level of `term`, when it is categorical),
  `estimate`, `ci_lower` and `ci_upper` (in the values' units), and
  `link` and `se_link` (the same on the scale of the link function).
  `NULL` for a model without a numeric variable.

- `means` (with `pairwise` or `at`): the same columns at the values `at`
  gives.

- `pairwise` (with `pairwise = TRUE`): `metric`, a column per variable
  that `at` sets, `group1`, `group2`, `estimate` (`group1`'s curve minus
  `group2`'s, on the link scale: in the values' units for `'gaussian'`,
  a log ratio for `'gamma'`, `'poisson'` and `'nb'`, a log odds ratio
  for `'beta'`), `se`, `z`, `ci_lower`, `ci_upper`, `p_value`,
  `p_adjusted`.

- `values`: the values tested, the term of interest's values, and the
  curve's variable and its values, for
  [plot()](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md).

## Details

**What is fitted.** For each metric,
`mgcv::gam(values ~ <formula>, family, data, method, select, gamma)` on
the samples where the metric is finite, and
[`mgcv::summary.gam()`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)'s
tables of it. Each metric is a model of its own, with its own
smoothness, as mgcv fits it. Categorical variables are coded as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
codes them: factors in their own order (an ordered factor stays ordered,
for `by =`), character values sorted, `FALSE` before `TRUE`, and
treatment contrasts whatever `options('contrasts')` says.

**Which to use:
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
or `alpha_gam()`.**
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
with a natural spline, `splines::ns(day, 3)`, fixes the curve's
flexibility in advance and gives exact F- and t-tests: best with few
time points (say up to 6), and for random slopes with their correlation.
`alpha_gam()` chooses the smoothness from the data: best with many time
points or a long gradient, or values that are counts or proportions; the
p-values of its smooth terms are approximate.

**Random effects.** lme4's terms, as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
takes them, become mgcv's random-effect smooths (`bs = 're'`,
[`mgcv::smooth.construct.re.smooth.spec()`](https://rdrr.io/pkg/mgcv/man/smooth.construct.re.smooth.spec.html)):

- `(1 | subject)`: `s(subject, bs = 're')`, a random intercept per
  subject.

- `(day || subject)`:
  `s(subject, bs = 're') + s(subject, day, bs = 're')`, a random
  intercept and slope per subject, uncorrelated.

- `(0 + day | subject)`: the random slope alone.

- Several such terms, such as `(1 | site) + (1 | subject)`.

`(day | subject)`, with the intercept and slope correlated, is an error:
mgcv's random effects are independent of each other. Use
`(day || subject)`, a factor smooth (`s(day, subject, bs = 'fs')`, a
curve per subject), or
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).
With `family = 'gaussian'` and `method = 'REML'`, a model of random
effects and parametric terms only is lme4's REML fit:
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
estimates, to rounding. The curves leave the random effects out (see
below). Each random term has a row of the `smooths` table, whose test is
mgcv's test that its variance is zero: a likelihood ratio, with the
reference distribution for a variance on the boundary of its range (Wood
2013a).

**Curves and pairs.** The curves are along one numeric variable: the one
`at` names (the first, for a list), else the first numeric variable of
the first smooth term that isn't a random effect, else the formula's
first numeric variable. Each curve is computed at 100 values over that
variable's range in the samples, with mgcv's linear predictor matrix
(`predict.gam(type = 'lpmatrix')`, \\X_p\\) and the Bayesian covariance
of the coefficients (`vcov(fit)`, \\V_p\\): `link` is \\X_p \hat\beta\\,
`se_link` \\\sqrt{\mathrm{diag}(X_p V_p X_p')}\\, as
[`mgcv::predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html)
gives them with `se.fit = TRUE` (Wood 2017). The other variables are
held as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
model means hold them (emmeans' reference grid): numeric ones at their
mean over the samples, categorical ones averaged over their levels, each
level counting equally (rows of \\X_p\\ averaged); the random effects
and factor smooths are left out (`predict.gam(exclude = )`), so the
curves are the population's. `estimate`, `ci_lower` and `ci_upper` are
the inverse link of `link` and of `link` \\\pm z\\ `se_link`, so the
bands stay within the family's range.

`pairwise = TRUE` compares two groups' curves at each `at` value (by
default, the variable's median): the difference \\(x_a - x_b)'
\hat\beta\\ of their rows of \\X_p\\, its standard error \\\sqrt{(x_a -
x_b)' V_p (x_a - x_b)}\\, and a z-test (a normal reference, with no
degrees of freedom).

**Approximate p-values.** The tests of smooth terms are mgcv's (Wood
2013b; Wood 2013a for random effects), and approximate. Every p-value,
and the bands, treat the estimated smoothing parameters as known, so
they may be somewhat too small when those are poorly determined (smooths
nested in others, strongly correlated variables), as mgcv's
documentation says; mgcv finds them best with `method = 'ML'`, then
`'REML'`. Marra & Wood (2012) found the Bayesian intervals' coverage
across the function close to nominal. The pairs' z-tests also ignore the
uncertainty of an estimated scale. Treat p-values near the threshold
with care; to ask whether groups' curves differ at all, fit
`s(day) + s(day, by = ogroup)` with `ogroup` an ordered factor
(`ordered(group)`), whose `by` curves are the differences from the first
level, each with its test in `smooths` (Wood 2017). With
`select = TRUE`, a smooth term that isn't needed is shrunk to (nearly)
zero instead (Marra & Wood 2011).

**Missing values.** Samples with a missing value (`NA`) in a variable of
the model are left out, with a warning (see
[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md));
a metric's values that are not finite leave that sample out of that
metric's model, with a warning; a metric with a single value (after
those are left out) has `NaN` results and no curves, with a warning. A
metric without a value in one group is modelled in the others, and what
depends on that group is `NaN`, with a warning, as
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
does (an error for the few models that can't be fitted when that leaves
one group, such as one without an intercept). Values outside a family's
range (`'gamma'`: not above 0; `'beta'`: outside \[0, 1\]; `'poisson'`,
`'nb'`: not a whole number of 0 or more) are an error naming the metric.

**R's random numbers.** mgcv's thin plate splines use a random subset of
the values when a smooth has more than 2000 different ones. mgcv uses a
fixed seed for it, so the curves don't depend on R's random number
generator, and restores the generator's state, except that it creates
`.Random.seed` in a session that had none. `alpha_gam()` puts back
exactly what was there before (`.Random.seed`, or its absence, and
[`RNGkind()`](https://rdrr.io/r/base/Random.html)) when it returns, so
it never changes R's random numbers.

**Speed.** mgcv fits one model at a time, on one thread, so `cpus`
changes nothing. A model of 500 samples with a curve per group and a
random intercept takes about a third of a second per metric, 5,000
samples about a second. (Fitting the metrics in forked processes saved
about half the time of 20 metrics on 4 cores, too little for the risks
of forking an R session that holds threads; mgcv's own threads give
results that differ in the last digits from one thread count to
another.)

**Differences from mgcv.** None in the fits: they are mgcv's. mgcv reads
a variable named in `formula` but absent from the data from the
formula's environment; here, as in every mieco model, the variables come
from `data` (a constant in the formula's environment, such as `k = kk`,
is still found). [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)
silently fits `'beta'` and `'nb'` by REML when given
`method = 'GCV.Cp'`; here that is an error.

**Same names in other packages.** None is masked. mgcv's `gam()`,
gratia's and itsadug's functions fit and draw GAMs under other names.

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

Wood, S. N. (2011). Fast stable restricted maximum likelihood and
marginal likelihood estimation of semiparametric generalized linear
models. *Journal of the Royal Statistical Society: Series B*, 73(1),
3-36.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)

Wood, S. N. (2013). A simple test for random effects in regression
models. *Biometrika*, 100, 1005-1010.
[doi:10.1093/biomet/ast038](https://doi.org/10.1093/biomet/ast038)

Wood, S. N. (2013). On p-values for smooth components of an extended
generalized additive model. *Biometrika*, 100, 221-228.
[doi:10.1093/biomet/ass048](https://doi.org/10.1093/biomet/ass048)

Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
R* (2nd ed.). Chapman and Hall/CRC.
[doi:10.1201/9781315370279](https://doi.org/10.1201/9781315370279)

Marra, G., & Wood, S. N. (2011). Practical variable selection for
generalized additive models. *Computational Statistics & Data Analysis*,
55(7), 2372-2387.
[doi:10.1016/j.csda.2011.02.004](https://doi.org/10.1016/j.csda.2011.02.004)

Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
intervals for generalized additive model components. *Scandinavian
Journal of Statistics*, 39, 53-74.
[doi:10.1111/j.1467-9469.2011.00760.x](https://doi.org/10.1111/j.1467-9469.2011.00760.x)

## See also

[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
for linear and mixed models with natural splines,
[`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
[alpha_gam_plots](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md),
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html).

## Examples

``` r
    # Shannon diversity of 12 subjects in two groups, each sampled on 8
    # days: the second group's diversity dips after day 0 and recovers.
    set.seed(1)
    long <- data.frame(
      subject = rep(paste0('P', 1:12), each = 8),
      group   = rep(c('ctrl', 'abx'), each = 48),
      day     = rep(c(0, 2, 4, 7, 10, 14, 21, 28), 12) )
    dip <- ifelse(long$group == 'abx', -1.2 * sin(pi * pmin(long$day, 21) / 21), 0)
    long$shannon <- 3 + dip + rnorm(12)[rep(1:12, each = 8)] / 4 + rnorm(96) / 5

    # A curve per group, and a random intercept per subject.
    res <- alpha_gam(long$shannon, ~ group + s(day, by = group, k = 6) + (1 | subject),
                     long, term = 'group')
    res
#> # A data.frame: 2 × 9
#> # Generalized Additive Model (gaussian, identity link): parametric coefficients
#>   metric covariate   estimate     se     t   dof ci_lower ci_upper  p_value
#>   <chr>  <chr>          <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 x      (Intercept)    2.63  0.0811  32.4  79.4     2.47    2.79  1.51e-47
#> 2 x      groupctrl      0.378 0.115    3.3  79.4     0.15    0.607  0.00145
#> # Attributes: method, n_samples, formula, term, family, link,
#> #   smoothing_method, conf_level, smooths, n, dev_expl, adj_r_squared, score,
#> #   scale, aic, fitted, curves, values
#> 
#> # A data.frame: 3 × 6
#> # Smooth terms (approximate p-values)
#>   metric term               edf ref_df      f p_value
#>   <chr>  <chr>            <dbl>  <dbl>  <dbl>   <dbl>
#> 1 x      s(day):groupabx   4.6    4.92 73.4     0
#> 2 x      s(day):groupctrl  1.09   1.18  0.175   0.816
#> 3 x      s(subject)        8.9   10     8.1     0
    attr(res, 'smooths')
#>   metric             term      edf    ref_df          f   p_value
#> 1      x  s(day):groupabx 4.601915  4.918069 73.3923860 0.0000000
#> 2      x s(day):groupctrl 1.090867  1.175612  0.1750092 0.8164788
#> 3      x       s(subject) 8.900914 10.000000  8.0984667 0.0000000
    plot(res)
#> Plotting with plot_curve(). Also available for this object: plot_box().


    # On which days do the groups differ?
    res <- alpha_gam(long$shannon, ~ group + s(day, by = group, k = 6) + (1 | subject),
                     long, term = 'group', pairwise = TRUE, at = c(4, 10, 28))
    attr(res, 'pairwise')
#>   metric day group1 group2   estimate        se         z    ci_lower
#> 1      x   4    abx   ctrl -0.4677379 0.1258338 -3.717107 -0.71436763
#> 2      x  10    abx   ctrl -1.1259068 0.1259795 -8.937224 -1.37282203
#> 3      x  28    abx   ctrl  0.2261764 0.1444856  1.565391 -0.05701016
#>     ci_upper      p_value   p_adjusted
#> 1 -0.2211081 2.015169e-04 4.030338e-04
#> 2 -0.8789915 3.990701e-19 1.197210e-18
#> 3  0.5093630 1.174913e-01 1.174913e-01

    # Do the curves differ at all? The ordered factor's curve is the
    # difference from the control group's.
    long$ogroup <- ordered(long$group, c('ctrl', 'abx'))
    res <- alpha_gam(long$shannon, ~ ogroup + s(day, k = 6) + s(day, by = ogroup, k = 6) +
                     (1 | subject), long, term = 'ogroup')
    attr(res, 'smooths')
#>   metric             term      edf    ref_df          f   p_value
#> 1      x           s(day) 1.000026  1.000053  0.1309283 0.7184798
#> 2      x s(day):ogroupabx 4.601527  4.917916 72.4085353 0.0000000
#> 3      x       s(subject) 8.899542 10.000000  8.0871251 0.0000000

    # The same through alpha_test().
    alpha_test(long$shannon, 'gam', 'group', long,
               formula = ~ group + s(day, by = group, k = 6) + (1 | subject))
#> # A data.frame: 2 × 9
#> # Generalized Additive Model (gaussian, identity link): parametric coefficients
#>   metric covariate   estimate     se     t   dof ci_lower ci_upper  p_value
#>   <chr>  <chr>          <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 x      (Intercept)    2.63  0.0811  32.4  79.4     2.47    2.79  1.51e-47
#> 2 x      groupctrl      0.378 0.115    3.3  79.4     0.15    0.607  0.00145
#> # Attributes: method, n_samples, formula, term, family, link,
#> #   smoothing_method, conf_level, smooths, n, dev_expl, adj_r_squared, score,
#> #   scale, aic, fitted, curves, values
#> 
#> # A data.frame: 3 × 6
#> # Smooth terms (approximate p-values)
#>   metric term               edf ref_df      f p_value
#>   <chr>  <chr>            <dbl>  <dbl>  <dbl>   <dbl>
#> 1 x      s(day):groupabx   4.6    4.92 73.4     0
#> 2 x      s(day):groupctrl  1.09   1.18  0.175   0.816
#> 3 x      s(subject)        8.9   10     8.1     0
```
