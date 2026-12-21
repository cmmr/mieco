# `alpha_gam()`: generalized additive models of alpha diversity, with mgcv

**Priority:** 134 (the owner's request, 2026-12-16: "Add alpha_gam() using
mgcv"; added out of score order).
**Status:** done 2026-12-16, 4116c16 (see "As built"). **Tier:** mieco's own R code calling **mgcv** (a recommended package, in
`Suggests`: README "No new dependencies, with one exception"). mgcv is
GPL (>= 2): mieco calls its exported functions (`gam()`, `summary.gam()`,
`predict.gam()`, `vcov.gam()`, the smooth constructors `s()`, `te()`,
`ti()`, `t2()`, the families `betar()`, `nb()`) and never reads or copies
its source. Work from its Rd pages (`?gam`, `?summary.gam`,
`?predict.gam`, `?smooth.terms`, `?random.effects`, `?gam.selection`,
`?gam.models`, `?family.mgcv`) and its outputs, and from Wood (2011,
2013a, 2013b, 2017). Read [README.md](README.md),
[alpha_test.md](alpha_test.md) (D2: curves are `ns()` in `alpha_lm()`),
[lm_api_review.md](lm_api_review.md) and
[parameter_names.md](parameter_names.md) first.

Another session builds an ordination surface (vegan's `ordisurf()`,
item 133) on mgcv at the same time. Both may write small helpers for
calling mgcv without attaching it and for guarding R's random number
generator; this item's are prefixed `gam_` and live in `R/alpha_gam.r`, so
the supervisor can merge duplicates (see "Helpers").


## Why

`alpha_lm()` fits curves over time with natural splines, `ns(day, 3)`:
the curvature is chosen in advance (its degrees of freedom), and the
tests are exact F- and t-tests. Many studies instead fit generalized
additive models (GAMs) with mgcv: the smoothness is estimated from the
data (REML), the outcome may be non-Gaussian (richness as counts, evenness
in (0, 1)), and there are many time points. The owner decided
(2026-12-16) on a separate function of the same family:

- `alpha_gam()`, not a mode of `alpha_lm()`, with `alpha_lm()`'s
  argument names where they mean the same: `x`, `formula`, `data`,
  `groups`/`term`, `pairwise`, `at`, `p_adjust`, `conf_level`; the
  random-term syntax `(1 | subject)` translated to mgcv's.
- It calls `mgcv::gam()` once per column of `x`.
- Parametric terms in the columns of `alpha_lm(by = 'onedf')`; smooth
  terms in a second table; per-model statistics as attributes; the result
  attribute for the term of interest is `term`.
- `alpha_lm()` refuses `s()`, `te()`, `ti()`, `t2()` with a pointer to
  `alpha_gam()`; `ns()` stays in `alpha_lm()`. Each help page says when
  to use which.
- `alpha_test(test = 'gam')` runs it.
- mieco never changes `.Random.seed`: if mgcv doesn't restore the RNG
  state itself, `alpha_gam()` does (`on.exit()`), and it is tested.


## What mgcv does with the RNG (measured, mgcv 1.9.1)

Thin plate regression splines with more unique covariate values than
`max.knots` (2000) subsample them at random (`?smooth.construct.tp.smooth.spec`).
Measured with 3,000 points (`s(x, z)` and `s(x)`):

- `.Random.seed` present: unchanged after `gam()`, and `RNGkind()` too
  (also under L'Ecuyer-CMRG); the fit is the same whatever the seed, so
  mgcv uses a fixed internal seed and restores the user's.
- `.Random.seed` **absent** (a fresh session that never drew a random
  number): `gam()` **creates** it. That breaks mieco's promise, so
  `alpha_gam()` saves the state before any mgcv call and restores it on
  exit: the seed as it was, or removed if it was absent, and `RNGkind()`
  as it was. Below 2000 unique points nothing is created.


## API

```r
alpha_gam(x, formula = NULL, data = NULL, groups = NULL, term = NULL,
          family = 'gaussian', method = 'REML', select = FALSE, gamma = 1,
          pairwise = FALSE, at = NULL, p_adjust = 'holm', conf_level = 0.95,
          cpus = n_cpus())
```

- `x`, `data`, `groups`, `term`, `pairwise`, `p_adjust`, `conf_level`:
  as `alpha_lm()`'s (samples matched by name, else by position; `NA` in a
  variable the model uses leaves the sample out with a warning, non-finite
  values of a metric leave it out of that metric's model, with a warning:
  `?mieco_missing`).
- `groups` alone is the model of one variable: `~ s(groups)` when it is
  numeric (mgcv's thin plate spline, `k = min(10, unique values)`), and
  `~ groups` when it is categorical. So `alpha_test(adiv, 'gam', 'ph',
  meta)` fits a smooth curve of pH. (With `given`, the wrapper's
  covariates enter linearly; smooths are written in `formula`.)
- `formula`: a one-sided formula (or string) over the columns of `data`,
  with any of mgcv's smooth terms as written for `gam()`: `s()`, `te()`,
  `ti()`, `t2()`, with their own `k`, `bs` (`'tp'`, `'cr'`, `'cc'`,
  `'ps'`, `'re'`, `'fs'`, ...), `by =` (a factor gives a curve per level;
  an ordered factor gives curves of the differences from the first level,
  mgcv's way of testing whether curves differ), `m`, `id`, `fx`.
  `mgcv::s()` is accepted and read as `s()` (mgcv's own formula parser
  doesn't take the prefix). Parametric terms as in `alpha_lm()`,
  `splines::ns()` included.
  - **Random terms**, lme4's syntax, as in `alpha_lm()`: `(1 | subject)`
    becomes `s(subject, bs = 're')`; `(day || subject)` (uncorrelated
    intercept and slope) becomes `s(subject, bs = 're') + s(subject, day,
    bs = 're')`; `(0 + day | subject)` the slope alone. Several random
    terms are allowed (`(1 | site) + (1 | subject)`). **`(day | subject)`
    is refused**: mgcv's random effects are independent, so a correlated
    intercept and slope can't be fitted; the message offers `||` or a
    factor smooth, `s(day, subject, bs = 'fs')`. With a Gaussian family
    and REML, these fits are lme4's (`lmer()` REML; checked against
    `alpha_lm()` below: identical coefficients, and standard errors within
    1e-6 for a random intercept).
  - Factors use treatment contrasts whatever `options('contrasts')` says
    (set on each factor of the data given to mgcv); character columns
    become factors with sorted levels, logicals FALSE before TRUE (as
    `alpha_lm()`); an ordered factor stays ordered (for `by =`).
- `family`: `'gaussian'` (the default; identity link), `'gamma'` (Gamma,
  log link: positive values such as Shannon diversity or Hill numbers),
  `'beta'` (`mgcv::betar()`, logit link: values in [0, 1], such as
  Pielou's or Simpson's evenness; exact 0 and 1 are moved in by mgcv's
  `eps`), `'poisson'` (log link) and `'nb'` (`mgcv::nb()`, negative
  binomial with its theta estimated, log link) for richness as counts.
  Values outside a family's range are an error naming the metric; count
  families take whole numbers (`alpha_div_rarefied()`'s averaged richness
  isn't a count: use `'gaussian'` or `'gamma'`). Family objects and other
  families (Tweedie, scaled t, ...) are a later extension.
- `method`: how the smoothness is chosen, mgcv's `method`: `'REML'` (the
  default, as mgcv recommends and lme4 fits), `'ML'` (to compare models
  with different fixed effects by likelihood), `'GCV.Cp'` (mgcv's own
  default: GCV for an estimated scale, UBRE/Mallows' Cp for a known one).
- `select`: mgcv's `select`: also penalize each smooth's null space, so a
  smooth that isn't needed can be shrunk to zero (`edf` near 0): a way to
  drop terms (Marra & Wood 2011).
- `gamma`: mgcv's `gamma`, > 0: values above 1 make smooths smoother
  (1.4 is a common choice against overfitting with GCV).
- `pairwise`, `at`: the groups' curves compared at chosen values of the
  curve's variable (`at = c(7, 28)`, or `at = list(day = c(7, 28))`;
  `NULL`: its median), as `alpha_lm()`'s. See "Predictions and pairs".
- `cpus`: accepted and checked, no effect. See "Speed and `cpus`".
- **Not in the first version** (extensions): a model-comparison test
  (`anova.gam()`, likelihood ratios of ML fits with and without `term`,
  as `alpha_lm(by = 'joint')`); `gamm()` and correlation structures
  (`corAR1()`, ...); `bam()` for very large data; family objects;
  `trend` (slopes of curves); `mu`, `alternative`; offsets and weights;
  per-feature GAMs of a count table (`da_test()`).

Names: `family` is the glossary's (an outcome distribution, as
`coda_lasso()`); `method`, `select` and `gamma` are mgcv's own names for
these settings, which GAM users type; each already means something else
in other functions (`select`: `coda_lasso()`'s choice of lambda; `gamma`:
`species_accumulation()`'s pool estimate; `method`: a correlation or a
wrapper's method). They never meet in one function; glossary rows added.
`alpha_gam` is not a name R exports (checked over the base packages).
Wrapper rule (README): `alpha_test()` forbids prefixes of `test`,
`groups`, `data`, `given`, `formula`; none of these is one.


## Result

A data frame of kinds `c('alpha_gam', 'alpha_test')`, a row per metric
and parametric coefficient, as `alpha_lm(by = 'onedf')`:

- `metric`, `covariate` (`'(Intercept)'` first), `estimate`, `se`, `t`
  and `dof` (families with an estimated scale: gaussian, gamma, beta;
  `dof` is the model's residual degrees of freedom, `n - sum(edf)`,
  mgcv's) or `z` (poisson, nb: known scale), `ci_lower`, `ci_upper`
  (`estimate ± qt(., dof)` or `qnorm(.)` times `se`, as the t or z
  test), `p_value` (mgcv's `summary()`: conditional on the smoothing
  parameters).

Attributes (as `alpha_lm()`'s where they share a name):

- `method` (`'alpha_gam'`), `n_samples`, `formula` (as given to mgcv,
  random terms translated), `term`, `family`, `link`,
  `smoothing_method` (`method`'s value; `method` is the test's id, as
  every alpha test), `select` and `gamma` (when not the defaults),
  `conf_level`, `p_adjust` (with `pairwise`).
- `smooths`: a row per metric and smooth term: `metric`, `term` (mgcv's
  label, such as `"s(day):groupb"`), `edf`, `ref_df`, `f` (estimated
  scale) or `chisq` (known scale), `p_value`: `summary()`'s `s.table`
  (Wood 2013b's tests, approximate; for `bs = 're'` terms a likelihood
  ratio test that the variance is zero, Wood 2013a; all conditional on
  the smoothing parameters, so somewhat too small when those are poorly
  determined, as `?summary.gam` says).
- Per metric, named by metric: `n` (samples in its model), `dev_expl`
  (deviance explained), `adj_r_squared` (`summary()`'s `r.sq`), `score`
  (`gcv.ubre`: with REML or ML, minus the restricted or full
  log-likelihood, what `summary()` prints as `-REML` or `-ML`; with
  `GCV.Cp`, the GCV or UBRE score), `scale` (the scale parameter: the
  residual variance for gaussian), `aic` (`AIC()`), and for `'nb'`
  `theta`.
- `curves`: the fitted curves along the smooth's variable (see below):
  `metric`, the variable (such as `day`), `group` (when the term of
  interest is categorical), `estimate`, `ci_lower`, `ci_upper` (on the
  scale of the values), `link`, `se_link` (on the link scale).
- `means` (with `pairwise` or `at`): the same columns at the `at` values.
- `pairwise` (with `pairwise = TRUE`): `metric`, the `at` columns,
  `group1`, `group2`, `estimate` (the difference on the link scale: in
  the metric's units for gaussian, a log ratio for gamma, poisson and nb,
  a log odds ratio for beta), `se`, `z`, `ci_lower`, `ci_upper`,
  `p_value`, `p_adjusted` (`p_adjust` over each metric's pairs).
- `values` (for plots): the values tested, the term of interest's values
  and name, as every alpha test; and the curve's variable and its values.


## Predictions and pairs

The useful output of a GAM is its curves. `predict.gam(type =
'lpmatrix')` gives the linear predictor matrix \(X_p\) at new data; with
the coefficients \(\hat\beta\) and the Bayesian posterior covariance
\(V_p\) (`vcov(fit)`, `predict.gam()`'s default), a curve is \(X_p
\hat\beta\) with standard errors \(\sqrt{\mathrm{diag}(X_p V_p
X_p')}\) (Wood 2017, 6.10; Marra & Wood 2012 on their coverage).

- **The curve's variable** (the x axis): `at`'s variable when `at` is a
  list naming one; else the first numeric variable of the first smooth
  that is not a random effect (`bs = 're'`) or a factor smooth's factor;
  else (no smooth) the formula's first numeric variable; else none (no
  curves).
- **The grid:** 100 evenly spaced values over the samples' range of that
  variable; for each level of the term of interest when it is
  categorical (else one curve).
- **Everything else**, as emmeans' reference grid and `alpha_lm()`'s:
  other numeric variables at their mean over the samples tested; other
  categorical variables averaged over their levels with equal weights
  (rows of \(X_p\) averaged on the link scale); **random effects and
  factor smooths left out** (their columns of \(X_p\) set to 0, as
  `predict.gam(exclude = )`): population-level curves.
- **Scale:** `link`, `se_link` on the link scale; `estimate`, `ci_lower`,
  `ci_upper` the inverse link of `link` and of `link ± q se_link` (`q`
  the normal quantile of `conf_level`), so intervals stay in range.
- **Pairs** (`pairwise = TRUE`, categorical `term`): at each `at` value
  (default: the curve variable's median), the difference of two groups'
  rows of \(X_p\), \(d = (x_a - x_b)' \hat\beta\), its standard error
  \(\sqrt{(x_a - x_b)' V_p (x_a - x_b)}\), and a z-test (normal
  reference). **Approximate**: \(V_p\) treats the smoothing parameters as
  known (`unconditional = FALSE`), and the normal reference ignores the
  scale's estimation. Said in the docs.

The term of interest for curves and pairs: `term`; else with `groups`
alone that variable; else the formula's first parametric term if it is a
variable of `data` (as `alpha_lm()`'s plots).


## Errors and warnings

- mgcv missing: `requireNamespace('mgcv', quietly = TRUE)` is FALSE →
  `stop_input()`: "alpha_gam() needs the mgcv package, one of R's
  recommended packages, which isn't installed: install.packages('mgcv')."
- mgcv's own errors (such as "A term has fewer unique covariate
  combinations than specified maximum degrees of freedom") stop the call,
  prefixed with the metric: `Metric "shannon": mgcv::gam(): ...`; its
  warnings are passed on with the same prefix.
- `alpha_lm()` with `s()`, `te()`, `ti()` or `t2()` in `formula` (calls,
  not variables named `s`): "`formula` has a smooth term (s(day)): smooth
  terms are mgcv's, fitted by alpha_gam(). In alpha_lm(), use a natural
  spline, splines::ns(day, 3), for a curve of chosen flexibility."
  `ns()` is unchanged. The check runs only when such a call is present,
  so every other `alpha_lm()` result is bit-identical.


## Which to use (one line in each help page)

`alpha_lm()` with `ns()`: the curvature fixed in advance (2-4 df), exact
F- and t-tests, few time points, random slopes with their correlation.
`alpha_gam()`: the smoothness chosen from the data, many time points or a
long gradient, non-Gaussian values; p-values of smooth terms are
approximate.


## Speed and `cpus`

mgcv's fits are single-threaded R and C. Timed on this machine (4 cores,
shared), mgcv 1.9.1, `y ~ s(day)` and `y ~ group + s(day, by = group) +
s(subject, bs = 're')` (20 subjects):

| n | `s(day)` | by-group + random intercept |
|--:|--:|--:|
| 50 | 0.01 s | 0.14 s |
| 500 | 0.04 s | 0.38 s |
| 5,000 | 0.39 s | 1.13 s |

20 metrics at n = 500 (the second model): 2.80 s one after another, 1.66
s with 2 forked processes (`parallel::mclapply()`), 1.41 s with 4. With
`s(day)`: 0.80 s and 0.60 s. mgcv's own `gam.control(nthreads = )`
(OpenMP) gives results that differ in the 12th digit from one thread to
another (not identical for any `cpus`, mieco's promise) and was slower
with 4 threads on this machine.

**Decision: no parallel fits.** A tenfold-smaller gain than mieco's C
methods get, for a few seconds on typical alpha tables (2-10 metrics),
does not justify forking an R session that holds mieco's thread pool and
a threaded BLAS (fork safety varies by platform, and Windows can't fork,
so results would come serially there anyway). Results are deterministic:
mgcv's random subsampling uses its own fixed seed (measured above).

**`cpus` is still an argument** (decided while building): `alpha_test()`
callers pass `cpus` to whichever test they run, and the schema's checks
run every `alpha_test()` method with it, so an `alpha_gam()` without it
broke `alpha_test(x, 'gam', ..., cpus = 2)`. It is checked
(`validate_cpus()`) and documented as changing nothing. Parallel fits can
use it later without an API change.


## Helpers (internal, `R/alpha_gam.r`; may duplicate the ordination-surface session's)

- **Merged 2026-12-16:** the two helpers below were replaced by the ones
  `ord_surface()` already had, `need_package()` (error class
  `mieco_dependency_error`) and `surface_rng_state()` /
  `surface_rng_restore()`; `alpha_gam()` also sets `sample.kind =
  'Rejection'` while it fits, as `ord_surface()` does. As first written:
- `gam_need_mgcv(what, pkg = 'mgcv')`: `requireNamespace()` or a mieco
  error naming the caller.
- `gam_rng_save()`, `gam_rng_restore(state)`: the RNG state (`.Random.seed`
  or its absence, `RNGkind()`), restored exactly; used as `st <-
  gam_rng_save(); on.exit(gam_rng_restore(st), add = TRUE)`.
- `gam_formula_env(env)`: a child of the formula's environment in which
  `s`, `te`, `ti`, `t2` are mgcv's, so `gam()` finds them without
  `library(mgcv)`.
- `gam_smooth_calls(formula)`: the smooth calls (`s`, `te`, `ti`, `t2`,
  with or without `mgcv::`) in a formula, for `alpha_lm()`'s refusal and
  the schema.
- `gam_random_terms()`: lme4 bars to `bs = 're'` smooths.
- `gam_family(family)`: the mgcv/stats family object for a name.


## Parity and fixtures

`data-raw/expected/alpha_gam.r` (writes `tests/full/expected/alpha_gam.rds`)
generates the data (two groups of subjects sampled over 28 days, a
temperature, three metrics: Shannon-like positive values, an evenness in
(0, 1), richness counts; some missing values) and calls `mgcv::gam()`
directly on each design, saving `summary()`'s `p.table`, `s.table`,
`edf`, `r.sq`, `dev.expl`, `gcv.ubre`, `sig2`/`scale`, `AIC()`, `n`, the
fitted values, and `predict.gam(se.fit = TRUE)` on grids (and the pairs
computed from `lpmatrix` and `Vp` in the script):

1. One smooth: `~ s(day)`, three metrics, one with missing values.
2. Smooth by factor: `~ group + s(day, by = group)`; curves per group;
   pairs at days 7 and 21.
3. Smooth and a random intercept: `~ group + s(day) + (1 | subject)` (as
   `s(subject, bs = 're')`), curves without the random effect; and
   `(day || subject)`.
4. Tensor product: `~ te(day, temp)`.
5. Non-Gaussian: `'gamma'` (Shannon), `'beta'` (evenness), `'poisson'`
   and `'nb'` (richness).
6. `select = TRUE`.
7. `method = 'GCV.Cp'` and `'ML'`; `gamma = 1.4`.
8. A missing value in a variable (`temp`), samples left out.
9. `groups` numeric shorthand (`~ s(groups, k = min(10, u))`).

Tolerance: 1e-8 relative (the same mgcv on the same data; differences
would be data handling). Cross-checks in the tests, not fixtures: a model
without smooths equals `alpha_lm(by = 'onedf')` (estimates, se, t, dof,
p) to 1e-8; `(1 | subject)` with a Gaussian REML fit equals
`alpha_lm(~ ... + (1 | subject), by = 'onedf')`'s estimates to 1e-6.


## Tests (`tests/full/{build,validation}/test-alpha_gam.r`; skipped without mgcv)

- Every fixture design, every table and attribute, and the curves and
  pairs, against the fixture.
- RNG: `.Random.seed` and `RNGkind()` identical before and after with a
  seed set, with no seed (still absent), and with more than 2000 unique
  points (where mgcv creates one); also under another `RNGkind()`.
- A fresh R session (`Rscript` subprocess) with mieco attached and mgcv
  not: `alpha_gam(x, ~ s(day), d)` works and `'package:mgcv'` is not on
  the search path afterwards.
- mgcv unavailable: `gam_need_mgcv(pkg = 'notapackage')`'s message (the
  system library holds mgcv, so its absence can't be simulated for the
  whole function; stated).
- `alpha_lm()`: `s()`, `te()`, `ti()`, `t2()` refused with the message;
  `ns()` still fits; a variable named `s` is not a smooth.
- `alpha_test(x, 'gam', ...)` identical to `alpha_gam(...)`; the names
  `'gam'`, `'mgcv'`, `'additive model'` match.
- Sample matching by names (shuffled `data`), missing values in a metric
  and in a variable (warnings), input errors (family, method, select,
  gamma, `(day | subject)`, values out of a family's range, non-integer
  counts, `pairwise` with a numeric term), `plot()` (curve, box, forest),
  `print()`, `alpha_table()`, `pairwise_letters()`.
- CRAN smoke test: one call, when mgcv is installed.
- `alpha_lm()` bit-identical: a varied set of calls (every `by` and
  `statistic`, mixed and random slopes, means and pairs, `ns()`) on this
  build and on the build before it, compared with `identical()`.


## Registration and docs

NAMESPACE, DESCRIPTION (`Suggests: mgcv`), `ALPHA_TESTS` (id
`alpha_gam`, name "Generalized Additive Model", design `model`, groups
`categorical numeric`, aliases `gam mgcv generalizedadditivemodel
additivemodel smooth`), `METHOD_INFO`, the method guide, `METHODS_FNS`,
schema (`FN_PARAMS`, `FN_RETURNS`, `PAIRWISE_ONLY`, a model capability
`smooths` for `formula`, which also lets the schema refuse smooth terms
in other functions), schema probes, `MIECO_PLOTS` (`alpha_gam`:
`curve`, `box`, `forest`, `scatter`) with `plot_mieco_alpha_gam()` and its
page `alpha_gam_plots`, `TOPICS` (README and pkgdown regenerated), the
CRAN smoke test, NEWS, TODO item 134, references (Wood 2011, 2013a, 2013b, 2017;
Marra & Wood 2011, 2012), glossary rows, `plans/guides.md` (the guides
whose spline steps could use it), and a line in `vignettes/adiv.Rmd`
beside its `alpha_lm()` curves paragraph. Examples under `@examplesIf
requireNamespace('mgcv', quietly = TRUE)`; no `library(mgcv)` anywhere.


## Open questions

- Whether to add a model-comparison test (`by = 'joint'`-like: does
  `term` matter at all, ML likelihood ratio or `anova.gam()`), and
  difference curves with simultaneous bands (gratia's
  `difference_smooths()`), in a second step.
- Whether `alpha_test(test = 'gam', groups, given)` should put numeric
  `given` columns in `s()` (now linear, as the other model methods).
- `cpus` if alpha tables with many metrics become common.


## As built (2026-12-16)

- As planned, plus: a `fitted` attribute (the fitted values, samples x
  metrics, `NA` where a metric was missing), and `cpus` (above).
  `(0 + day | subject)` gives the random slope alone; several random terms
  are allowed; a numeric grouping variable of a random term becomes a
  factor. `ALPHA_TESTS` gets `alpha_gam` last, so `list_alpha_tests()`'s
  earlier rows are unchanged.
- Parity: 14 cases, 21 case-metric fits (all fixture designs above),
  against `mgcv::gam()` called directly: the parametric and smooth tables,
  the scores, AIC, scale, theta, the fitted values, the curves'
  `predict.gam(se.fit = TRUE)` and the pairs, to at most 5.6e-15 relative
  (1.8e-15 absolute); the tests hold them to 1e-8. The model without
  smooths equals `alpha_lm(by = 'onedf')` to 1e-8, and a Gaussian REML
  random intercept `alpha_lm()`'s estimates to 1e-6.
- RNG: tested with a seed set, with none (where mgcv itself creates one,
  shown in the test), with 2,500 unique values of a 2-d smooth, under
  L'Ecuyer-CMRG, after an error, and the guard against a changed
  `RNGkind()`.
- `alpha_lm()`: 28 varied calls (every `by` and `statistic`, random
  intercepts and slopes, means, pairs, `ns()`; `alpha_test()`,
  `alpha_table()`, `pairwise_letters()`, `backward_select()`, `da_lm()`)
  bit-identical to the build before (7262575), `.mieco` included.
- Not verified: `alpha_gam()` with mgcv absent (the system library holds
  it; only the helper's message is tested with a package name that
  doesn't exist); other mgcv versions than 1.9.1.
