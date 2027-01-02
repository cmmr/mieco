# Backward Elimination of Model Terms

Simplifies the linear or linear mixed model of
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
one term at a time, as `lmerTest::step()`: first the random term, by a
likelihood ratio test, then the fixed terms, dropping the least
significant (or the one whose removal lowers the AIC or BIC most) while
it is not significant, never a term inside an interaction that stays.
Each column of `x` (each metric) is selected separately. **Read "Why not
to trust the final model" below before using it.**

## Usage

``` r
backward_select(
  x,
  formula,
  data,
  statistic = c("f", "lrt", "wald"),
  criterion = c("p_value", "aic", "bic"),
  alpha = 0.05,
  alpha_random = 0.1,
  keep = NULL,
  reml = TRUE,
  cpus = n_cpus()
)
```

## Arguments

- x:

  The alpha diversity values, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s:
  a numeric vector with one value per sample, or a matrix or data frame
  with a row per sample and a column per metric. Samples are matched to
  `data` by name when both have names, else by position. Each metric
  gets a selection of its own, on its samples with a finite value.

- formula:

  The full model, a one-sided formula over the columns of `data` (or the
  same as a string), as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s:
  terms, interactions (`~ diet * age`), natural splines
  (`splines::ns(day, 3)`), and at most one random term: a random
  intercept such as `(1 | subject)`, or random slopes such as
  `(day | subject)` or `(day || subject)`. See
  [mieco_formula](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  for what a formula may hold.

- data:

  A data frame of sample metadata, with a row per sample, holding the
  variables of `formula`. Its rows are matched to the samples of `x` by
  name when both have names, else by position. Samples with a missing
  value (`NA`) in a variable of `formula` are left out, with a warning
  (see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)),
  before the first step: every model of a selection is fitted to the
  same samples.

- statistic:

  The tests of the fixed terms (with `criterion = 'p_value'`), as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  with `by = 'margin'`: `'f'` (the default), F-tests, as lmerTest's
  [`drop1()`](https://rdrr.io/r/stats/add1.html) (Satterthwaite's
  degrees of freedom with a random intercept, Kenward and Roger's with
  random slopes) and `drop1(test = 'F')` of a linear model; `'lrt'`,
  likelihood ratio tests of maximum likelihood fits, as
  `drop1(test = 'Chisq')`; `'wald'`, Wald chi-square tests, as
  `car::Anova()`. Not with `criterion = 'aic'` or `'bic'`.

- criterion:

  How the fixed terms are eliminated. `'p_value'` (the default): the
  term with the largest p-value is dropped while that p-value is above
  `alpha`, as lmerTest's [`step()`](https://rdrr.io/r/stats/step.html).
  `'aic'` or `'bic'`: the term whose removal lowers Akaike's or the
  Bayesian information criterion most is dropped while its removal does
  not raise it, as [`stats::step()`](https://rdrr.io/r/stats/step.html)
  and `MASS::stepAIC(direction = 'backward')` (with `k = log(n)` for
  BIC), from maximum likelihood fits.

- alpha:

  The significance level of the fixed terms (lmerTest's `alpha.fixed`):
  a term is dropped when its p-value is above `alpha`, and kept when it
  is at most `alpha`. Only with `criterion = 'p_value'`. Default:
  `0.05`.

- alpha_random:

  The significance level of the random term (lmerTest's `alpha.random`):
  it is removed (random slopes: reduced to the random intercept, which
  is then tested in turn) when the likelihood ratio test's p-value is
  above `alpha_random`, whatever `criterion`. `NULL` keeps it (it is
  still tested), as lmerTest's `reduce.random = FALSE`. Default: `0.1`.

- keep:

  Fixed terms never to drop (lmerTest's `keep`), as they are written in
  `formula`'s terms, such as `c('age', 'diet:age')`. They are still
  tested, and their tests are in the final rows. Default: `NULL`.

- reml:

  `TRUE` (the default) to fit mixed models by REML, `FALSE` by maximum
  likelihood, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  `reml` (and its default). The F- and Wald tests are those of the fit,
  and the random term's likelihood ratio test is by the fit's criterion;
  likelihood ratio tests of fixed terms, AIC and BIC always compare
  maximum likelihood fits (a REML fit is refitted, as lme4's
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`anova()`](https://rdrr.io/r/stats/anova.html) do). No effect on
  linear models.

- cpus:

  How many threads to use. Results are identical for any number.
  Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md)).

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`backward_select`: a data frame with a row per test made, metric by
metric, in the order made, and columns:

- `metric`: The column of `x`.

- `step`: The round of tests: each term dropped has a round of its own,
  the random term's rounds first; the rows of the last round (the terms
  that stayed) share its number.

- `term`: The term tested: the random term (`"(1 | subject)"`, or
  `"day in (day | subject)"` for the slopes), or a fixed term.

- `df`: Its degrees of freedom.

- The test's columns, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s:
  `f` and `den_df` (`statistic = 'f'`), `chisq` (`'wald'`), `lrt` (twice
  the log-likelihood ratio: the random term's tests, and `'lrt'`,
  `'aic'` and `'bic'`'s); with `criterion = 'aic'`, `aic` (the AIC of
  the model without the term) and `delta_aic` (that, less the current
  model's AIC); with `'bic'`, `bic` and `delta_bic`. A column that
  doesn't apply to a row (such as `f` for the random term) is `NA`.

- `p_value`: The test's p-value.

- `dropped`: `TRUE` for the term dropped at that step, `FALSE` for the
  rows of the last round.

Attributes:

- `formula`: The full model.

- `final_formula`: A list of the selected models' formulas, named by
  metric (the random term included, if it stayed; `~ 1` when every term
  was dropped).

- `final`: A list of the selected models'
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  results with `by = 'onedf'` (t-tests of the coefficients; z-tests with
  `statistic = 'wald'`, or with random slopes fitted by maximum
  likelihood), named by metric. Their p-values are not valid tests (see
  below).

- `stop`: Why each metric's selection stopped, named by metric:
  `'no term above alpha'`, `'no term lowers the criterion'`,
  `'no terms left'`, or `'only kept terms left'`.

- `n_samples`: The samples each metric's selection used.

- `criterion`, `statistic`, `alpha`, `alpha_random`, `keep`, `reml`: As
  given.

## Details

**Why not to trust the final model.** Backward elimination is for
reproducing analyses that used it, or for exploring. Its results are
optimistic:

- *The p-values of the final model are not valid tests.* They are
  computed as if the model had been chosen before seeing the data, so
  they are too small, and the intervals too narrow; terms survive
  elimination because their p-values happened to be small (Harrell
  2015). Stepwise selection on pure noise keeps "significant" terms far
  more often than the nominal 5% (Mundry & Nunn 2009).

- *The estimates are biased away from zero*, for the same reason: a term
  stays when its estimate happened to be large.

- *The selection is unstable*: a few samples more or less, another
  criterion, or another order of nearly tied terms can give another
  model.

- *p-value thresholds are not a model selection criterion*, and AIC
  chooses models for prediction, not for inference (Whittingham et al.
  2006; Burnham & Anderson 2002).

Prefer a model chosen in advance, keeping every term of interest, and
test its terms with `alpha_lm(by = 'margin')`; or compare a few
candidate models, fitted by maximum likelihood, by the `aic` attribute
of
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md).

**The procedure** (for each metric):

1.  *The random term.* `alpha_lm(by = 'random')`'s likelihood ratio test
    of the random term, as lmerTest's `ranova()`. If its p-value is
    above `alpha_random`, it is removed and the model is a linear model
    from then on; random slopes are reduced to the random intercept,
    which is then tested the same way. `(day || subject)` has a test for
    each of its parts, and the least significant goes first.

2.  *The fixed terms.* `alpha_lm(by = 'margin')`'s test of each term
    that can be dropped: those not contained in another term
    ([`drop1()`](https://rdrr.io/r/stats/add1.html)'s scope), so that
    `diet:age` goes before `diet` and `age` can. With
    `criterion = 'p_value'`, the term with the largest p-value is
    dropped if it is above `alpha`; with `'aic'` or `'bic'`, the term
    whose removal gives the lowest criterion is dropped if that is no
    higher than the current model's. `keep` terms are tested but never
    dropped. This repeats until no term is dropped, or none is left.

3.  *The final model*, fitted as `alpha_lm(by = 'onedf')`.

Ties (p-values, or changes in the criterion, equal to within a relative
\\10^{-8}\\) go to the term listed first in the formula's terms (in the
order [`stats::terms()`](https://rdrr.io/r/stats/terms.html) gives them:
main effects, then interactions), as
[`which.max()`](https://rdrr.io/r/base/which.min.html) over
[`drop1()`](https://rdrr.io/r/stats/add1.html)'s rows would choose. A
term whose test is `NaN` (a term of a linear model aliased with others,
which adds nothing) is dropped first. The AIC and BIC are \\-2 \log L +
k p\\, with \\\log L\\ the maximum log-likelihood, \\p\\ the number of
parameters, and \\k\\ 2 or \\\log n\\, as
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html). A tie with the
current model (to \\10^{-7}\\) drops the term.

**Differences from lmerTest's step()**

- The result is the table of the tests made, in order, with `step`
  counting both parts; lmerTest has a table for each part, numbering the
  terms eliminated and giving 0 to those kept. `final_formula` keeps the
  terms in the formula's order, where lmerTest puts the random term
  before the interactions.

- With random slopes, the F-tests use Kenward and Roger's degrees of
  freedom, as `step(ddf = 'Kenward-Roger')` (lmerTest's default is
  Satterthwaite's), so they need a REML fit (`reml = TRUE`) unless the
  slopes are dropped first.

- One random term (lmerTest takes several). `(day || subject)` whose
  random intercept is less significant than its slope would leave
  `(0 + day | subject)`, which
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  doesn't fit: an error.

- Samples with missing values in any variable of `formula` are left out
  before the first step.

- Likelihood ratio and Wald tests of the fixed terms, and AIC and BIC,
  are added; with them, the random term is still tested by its
  likelihood ratio at `alpha_random`.

- Several metrics at once, each its own selection.

Results are those of
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
at each step. On the test designs (data-raw/expected/backward_select.r
in the source), the same terms were dropped in the same order as by
lmerTest's [`step()`](https://rdrr.io/r/stats/step.html), with F
statistics, degrees of freedom and p-values within about \\10^{-7}\\ of
lmerTest's with a random intercept (its degrees of freedom come from
numerical derivatives) and \\10^{-4}\\ with random slopes (lme4's fit),
and those of linear models within rounding of R's.

**Same names in other packages.**
[`stats::step()`](https://rdrr.io/r/stats/step.html),
[`MASS::stepAIC()`](https://rdrr.io/pkg/MASS/man/stepAIC.html) and
`lmerTest::step()` do backward elimination; vegan's `ordistep()` and
mieco's
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
select the constraints of an ordination. None of them is named
`backward_select()`.

**Computation.** Each step is one call of
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
which fits the models in C; results are identical for any number of
`cpus`.

## References

Burnham, K. P., & Anderson, D. R. (2002). *Model Selection and
Multimodel Inference: A Practical Information-Theoretic Approach* (2nd
ed.). Springer, New York.
[doi:10.1007/b97636](https://doi.org/10.1007/b97636)

Harrell, F. E. (2015). *Regression Modeling Strategies: With
Applications to Linear Models, Logistic and Ordinal Regression, and
Survival Analysis* (2nd ed.). Springer, Cham.
[doi:10.1007/978-3-319-19425-7](https://doi.org/10.1007/978-3-319-19425-7)

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
lmerTest package: tests in linear mixed effects models. *Journal of
Statistical Software*, 82(13), 1-26.
[doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)

Mundry, R., & Nunn, C. L. (2009). Stepwise model fitting and statistical
inference: turning noise into signal pollution. *The American
Naturalist*, 173, 119-123.
[doi:10.1086/593303](https://doi.org/10.1086/593303)

Whittingham, M. J., Stephens, P. A., Bradbury, R. B., & Freckleton, R.
P. (2006). Why do we still use stepwise modelling in ecology and
behaviour? *Journal of Animal Ecology*, 75, 1182-1189.
[doi:10.1111/j.1365-2656.2006.01141.x](https://doi.org/10.1111/j.1365-2656.2006.01141.x)

## See also

[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
for the constraints of an ordination.

## Examples

``` r
    # Shannon diversity of 12 subjects, each sampled 5 times.
    set.seed(1)
    meta <- data.frame(
      subject = rep(paste0('P', 1:12), each = 5),
      diet    = rep(c('A', 'B', 'C'), 20),
      age     = rep(round(runif(12, 20, 60)), each = 5),
      bmi     = rnorm(60, 25, 3) )
    shannon <- 3 + 0.4 * (meta$diet == 'B') + rnorm(12)[rep(1:12, each = 5)] / 2 + rnorm(60) / 3

    # Fitted by maximum likelihood, as lmerTest::step() of an
    # lmer(REML = FALSE) fit.
    res <- backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta)
    res
#> Backward elimination of model terms: F-tests, dropped while p > 0.05
#> Random term: likelihood ratio test (REML), removed while p > 0.1
#> 
#> shannon (60 samples)
#>   step          term df        f den_df   lrt   p_value dropped
#> 1    1 (1 | subject)  1                 59.73 1.088e-14   FALSE
#> 2    2           bmi  1 0.001237  43.49          0.9721    TRUE
#> 3    3      diet:age  2    1.485  44.12          0.2375    TRUE
#> 4    4           age  1    1.066     10          0.3262    TRUE
#> 5    5          diet  2    28.48  46.14       8.808e-09   FALSE
#> Final model: ~diet + (1 | subject)
#> 
#> The final models' p-values ignore the selection: they are not valid tests (see ?backward_select).
    attr(res, 'final_formula')
#> $shannon
#> ~diet + (1 | subject)
#> <environment: 0x5576fbfdd5f0>
#> 

    # Never drop age; eliminate by AIC instead.
    backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta, keep = 'age')
#> Backward elimination of model terms: F-tests, dropped while p > 0.05
#> Random term: likelihood ratio test (REML), removed while p > 0.1
#> Never dropped: age
#> 
#> shannon (60 samples)
#>   step          term df        f den_df   lrt   p_value dropped
#> 1    1 (1 | subject)  1                 59.73 1.088e-14   FALSE
#> 2    2           bmi  1 0.001237  43.49          0.9721    TRUE
#> 3    3      diet:age  2    1.485  44.12          0.2375    TRUE
#> 4    4          diet  2    28.38  46.14       9.212e-09   FALSE
#> 5    4           age  1    1.066     10          0.3262   FALSE
#> Final model: ~diet + age + (1 | subject)
#> 
#> The final models' p-values ignore the selection: they are not valid tests (see ?backward_select).
    backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta, criterion = 'aic')
#> Backward elimination of model terms: AIC of maximum likelihood fits, dropped while it does not rise
#> Random term: likelihood ratio test (REML), removed while p > 0.1
#> 
#> shannon (60 samples)
#>   step          term df      lrt   aic delta_aic   p_value dropped
#> 1    1 (1 | subject)  1    59.73                 1.088e-14   FALSE
#> 2    2           bmi  1 0.001874 53.23    -1.998    0.9655    TRUE
#> 3    3      diet:age  2    3.165  52.4   -0.8349    0.2055    TRUE
#> 4    4           age  1    1.216 51.61   -0.7844    0.2702    TRUE
#> 5    5          diet  2    38.74 86.35     34.74 3.872e-09   FALSE
#> Final model: ~diet + (1 | subject)
#> 
#> The final models' p-values ignore the selection: they are not valid tests (see ?backward_select).
```
