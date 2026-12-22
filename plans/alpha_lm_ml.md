# Maximum likelihood, the likelihood, and tests of the random term in `alpha_lm()` and `da_lm()`

**Priority:** 127 (added 2026-12-15 out of score order, as item 125 was:
a case study needs it). **Status:** done 2026-12-15 (see "As built"); 3b and 3c decided by the owner on 2026-12-16 (`statistic = c('f', 'lrt', 'wald')`) and built as item 128, [alpha_lm_statistic.md](alpha_lm_statistic.md). **Tier:** clean room, extending mieco's own REML
code (`src/feature_lmm.c`, `src/lmm_slopes.c`) the way it was written:
from Bates, Mächler, Bolker & Walker (2015, the profiled deviance and REML
criterion, their eqs. 34 and 41) and Kuznetsova, Brockhoff & Christensen
(2017, Satterthwaite's degrees of freedom from the variance parameters'
covariance). lme4 2.1.0, lmerTest 3.2.1, pbkrtest 0.5.5 and car 3.1.5 are
**GPL: output-only** (README "Licensing"): their documentation (Rd pages:
`?lmer`, `?ranova`, `?step`, `?logLik.merMod`, `?drop1.merMod`) and their
outputs only, never their source. Read [README.md](README.md),
[alpha_test.md](alpha_test.md) (D2–D5) and [random_slopes.md](random_slopes.md)
first.


## Why

The elephant case study (`vignettes/articles/case_animal_elephants.Rmd`,
"Health and hormones: mixed models of richness and PD") could not
reproduce Keady et al. (2021): their models were `lmerTest::lmer(REML =
FALSE)`, reduced by `lmerTest::step()`, which first tests the random
intercept with `ranova()` (a likelihood-ratio test) and then drops fixed
terms by Satterthwaite F-tests of the ML fit; the per-ASV models were
`lme4::lmer(REML = FALSE)` with `car::Anova()` Wald chi-square tests.
mieco fits mixed models by REML only, reports no likelihood, and has no
test of the random term. So the article reproduced the Asian elephants
only because zoo dropped out (taking that decision from the reference),
and checked the African model by REML, which is not the paper's fit.

ML fits and likelihood-ratio tests of variance components are routine
in mixed-model work (`ranova()`, `anova(m0, m1)`, `step()`); AIC and BIC
are what users compare models with.


## Which functions

Every function that fits a mixed model through mieco's code, and whether
it takes the option:

| Function | Mixed-model code | `reml` | Why |
|:--|:--|:--|:--|
| `alpha_lm()` | `C_alpha_lmm` (random intercept), `C_alpha_lmm_slopes` | **yes** | lmerTest's `lmer(REML = )`; its users choose. |
| `da_lm()` | the same (`lm_models()`) | **yes** | the same models per feature (the paper's per-ASV models are ML). |
| `alpha_test()`, `da_test()` | pass `...` on | (through) | wrappers. |
| `linda()` | `lmm_fit()` | no | LinDA's reference fits by REML (`lmerTest::lmer()` default); an option would make it something LinDA isn't. |
| `maaslin2()`, `maaslin3()` | `lmm_fit()` | no | MaAsLin 2 and 3 call `lmer()` with REML. |
| `dirmult_lm()` | `lmm_fit()` | no | ALDEx3's mixed models are REML. |
| longitudinal functions (`first_differences()`, `volatility()`, `feature_volatility()`, `subject_summary()`) | none | no | they fit no mixed model; their docs point to `alpha_lm()`. |
| `alpha_power()` | `alpha_lm` without random terms | no | fixed effects only. |


## API

```r
alpha_lm(x, formula, data, groups, term, by = 'terms', pairwise, at, trend,
         p_adjust, mu, alternative, conf_level, reml = TRUE, cpus)
da_lm(counts, formula, data, groups, term, by = 'onedf', ..., reml = TRUE, cpus)
```

- **`reml`** (new name; nothing in parameter_names.md is reserved for
  this): `TRUE` (the default; results bit-identical to before) fits mixed
  models by REML, `FALSE` by maximum likelihood, as `lme4::lmer(REML = )`
  in snake case. It has no effect on models without random effects
  (least squares is both their ML and their REML fit), so a selection loop
  can pass `reml = FALSE` throughout. Added to the glossary (§1).
- **`by = 'random'`** (new value): likelihood-ratio tests of the random
  term, as `lmerTest::ranova()`. Why a `by` value and not a companion
  result: `by` already says *which* tests the table holds (`'terms'`,
  `'margin'`, `'joint'`, `'overall'`, `'onedf'`); `ranova()` is lmerTest's
  table of the random terms beside `drop1()`'s of the fixed ones, and
  `step()` runs one, then the other. A table per call keeps one shape per
  `by`. Only for mixed models (an error otherwise).
- **The likelihood**, for every fit (mixed and fixed-only), per metric
  (`alpha_lm()`) or feature (`da_lm()`), as named attributes beside
  `resid_sd`: `log_lik`, `n_params`, `aic`, `bic`; and `reml` (the fit's
  criterion, mixed models only).

### Columns of `by = 'random'`

ranova's table: `metric` (`feature`), `term`, `n_params`, `log_lik`,
`aic`, `lrt`, `df`, `p_value`. `alpha_lm()` has a `"<none>"` row per
metric first (the model as fitted; `lrt`, `df`, `p_value` `NaN`), as
ranova and as `by = 'terms'` has its `Residuals` rows; `da_lm()` leaves
it out (as its `Residuals` rows), and adjusts `p_value` over features.


## The conventions (✱ = pinned from outputs, `probe1.r` in the session's scratchpad)

From lme4's and lmerTest's documentation, checked against outputs:

1. **ML criterion.** With H = I + Z Λ Λ' Z', M = X'H⁻¹X, b = M⁻¹X'H⁻¹y and
   r² = (y − Xb)'H⁻¹(y − Xb) (each as the REML code already computes
   them), the profiled deviance is
   `d_ML(θ) = log|S| + n (1 + log(2π r² / n))` (Bates et al. eq. 34),
   against REML's `log|S| + log|M| + (n − p)(1 + log(2π r² / (n − p)))`;
   σ̂² = r²/n against r²/(n − p). b and Var(b) = σ̂² M⁻¹ have the same
   form. `logLik() = −d/2` for both (for a REML fit, the REML
   log-likelihood: `?logLik.merMod`, `?ranova` "Value").
2. **Number of parameters**: p + (θ's entries) + 1 (σ): `attr(logLik(),
   'df')`; a linear model's: rank + 1. **AIC** = −2 logLik + 2 npar,
   **BIC** = −2 logLik + log(n) npar (n the samples fitted). A linear
   model's log-likelihood is `logLik(lm)`'s ML one, whatever `reml`.
3. **Satterthwaite under ML** (random intercept): lmerTest's
   `summary()` and `drop1()` of an ML fit use the ML fit's Var(b) and the
   Hessian of the ML deviance in (θ, σ) (✱: the article's reference output
   for models 1 and 2 is lmerTest on ML fits). With β profiled out:
   `D_tt = Σ ∂²log(1 + n_j t²) + r²''/σ²`, `D_tσ = −2 r²'/σ³`,
   `D_σσ = −2n/σ² + 6r²/σ⁴` (REML adds log|M|'s second derivative to
   D_tt and has n − p for n). ✱ A singular ML fit (θ = 0) then has df =
   n exactly (the reference's Asian PD model: df 38 for 38 elephants),
   where a singular REML fit has n − p.
4. **Kenward-Roger under ML: refused** (✱). lmerTest: "Kenward-Roger's
   method is only available for REML model fits" (`summary(ddf =
   'Kenward-Roger')`, `anova()`, on an ML fit). mieco uses KR for random
   slopes (random_slopes.md, decision 1), so with random slopes and
   `reml = FALSE`, the F- and t-tests (`'margin'`, `'joint'`, `'onedf'`,
   `pairwise`, `at`, `trend`) are an error saying so; the fit, its
   likelihood and `by = 'random'` are available. (Satterthwaite's for
   random slopes, which lmerTest would use, was not built: decision 1.)
5. **`ranova()`** (`?ranova`, ✱ outputs):
   - REML fits get REML likelihood-ratio tests, ML fits ML ones; a
     reduced model with no random term is the linear model, with
     `logLik(lm, REML = TRUE)` for a REML fit (✱: equal to lmerTest's row).
   - `(1 | g)` is removed: one row, `"(1 | g)"`, df 1.
   - `(f | g)` (also `(1 + f | g)`, `(ns(f, 2) | g)`) is reduced to `(1 |
     g)`: one row, `"f in (f | g)"`, df = q(q + 1)/2 − 1 (✱ 2 for a slope,
     5 for `ns(day, 2)`).
   - `(f || g)` is lme4's `(1 | g) + (0 + f | g)`: two rows, `"(1 | g)"`
     (the random slope alone remains) and `"f in (0 + f | g)"` (reduced to
     `(1 | g)`), df 1 each (✱). mieco's `||` with a multi-column `rhs` is
     fully diagonal, which lme4 can't write with `||`, so `by = 'random'`
     there is an error.
   - LRT = 2 (logLik − logLik₀), p = `pchisq(LRT, df, lower.tail = FALSE)`,
     no boundary correction (✱ the Asian PD model: LRT 0, p = 1).
   - AIC of each row: −2 (logLik − npar).
6. The reduced models are fitted by the same code (`C_alpha_lmm`, and
   `C_alpha_lmm_slopes` with the slope columns only for `"(1 | g)"` of
   `||`), each metric on its own rows; the random-intercept kernel also
   returns its criterion at θ = 0 (the linear model's, on the metric's
   rows).


## C changes

- `feature_lmm.c`: `lmm_work_t` gets `reml`; `lmm_dev()`, `lmm_h()` and the
  Satterthwaite block branch on it (REML's expressions unchanged, so its
  results stay bit-identical); new `lmm_fit_reml()` with a `reml`
  argument and the criterion at θ = 0; `lmm_fit()` / `lmm_fit_ext()` call
  it with REML, so linda(), maaslin2(), maaslin3() and dirmult_lm() are
  untouched.
- `alpha_tests.c`: `C_alpha_lmm(X, Y, groups, reml, cpus)` returns
  `deviance` (the criterion at the fit) and `deviance0` (at θ = 0).
- `lmm_slopes.c`: `ls_t` gets `reml`; `ls_dev()` drops log|M| and its
  gradient term (B M⁻¹ B') and uses n for n − p under ML; σ̂² = r²/n.
  `C_alpha_lmm_slopes(..., reml, cpus)`. KR pieces are computed under REML
  only (refused under ML, above).


## Parity targets and fixtures

`data-raw/expected/alpha_lmm_ml.r` → `tests/full/expected/alpha_lmm_ml.rds`
(lme4 2.1.0, lmerTest 3.2.1): the alpha_curves / alpha_slopes data
(balanced) and an unbalanced version with a singular metric; designs with
factors, an interaction and `splines::ns()`; for each, REML and ML:
`logLik()`, `AIC()`, `BIC()`, `attr(logLik(), 'df')`, `fixef()`, `vcov()`,
θ, σ, `coef(summary())` (Satterthwaite df), `drop1()`, `contest(joint =
TRUE)`, `ranova()`; random slopes `(day | s)`, `(day || s)`,
`(ns(day, 2) | s)`: the same minus the KR tests under ML; `lm()`'s
`logLik()`, `AIC()`, `BIC()`.

Tolerances as the existing REML tests (alpha_test.md, random_slopes.md):
lme4 stops near flat minima (BOBYQA, about 1e-8 in the deviance), so the
estimates agree to about 1e-6: compare θ-dependent quantities at 1e-6
(df 1e-5), the criterion at mieco's estimates (lme4's `devfun(theta)`
evaluated at mieco's θ) to 1e-10, and mieco's criterion never above
lme4's (− 1e-9). Random slopes: the fixtures polish lme4's θ with
`nlminb()` on lme4's deviance function, as `alpha_slopes.r` does.

Also: `da_lm()` against `alpha_lm()` of its transformed table (dense and
sparse input, many features), `cpus` 1, 2, 4 identical, and the default
(REML) results bit-identical to the unmodified build on a varied set of
calls (a script under the scratchpad, run before and after).


## Tests (`tests/full/{build,validation}/test-alpha_lmm_ml.r`)

The fixtures above; `by = 'random'` for every random form and both
criteria, including the singular fit (p = 1); `n_params`, `aic`, `bic`
by hand from `log_lik`; errors (`reml` not TRUE/FALSE; `by = 'random'`
without a random term, or with `||` of a multi-column term; KR tests with
`reml = FALSE`); `reml = FALSE` changes nothing for linear models;
printing; threads. Smoke lines for `reml = FALSE` and `by = 'random'`.


## Docs

`?alpha_lm`: `reml`, `by = 'random'`, the new attributes, "Maximum
likelihood" under the tests, and what lmerTest refuses; `?da_lm` the
same in brief. NEWS. glossary row for `reml`, schema `reml`, `by`
choices. The elephant article: models 1 and 2 (ML fits, `ranova`, the
`step()` path of Table S5) and the `ranova` tests of zoo for both species.


## Not in this item (decided 2026-12-16: `statistic`, item 128, [alpha_lm_statistic.md](alpha_lm_statistic.md))

- **3b, likelihood-ratio tests of fixed terms** (`drop1(fit, test =
  'Chisq')`, `anova(m0, m1)` on ML fits). They don't fit `by` cleanly:
  `by` says which terms are tested, and these test the same terms as
  `'margin'` / `'joint'` with another statistic. Options: a `statistic =
  c('f', 'lrt', 'wald')` argument (`test` is the wrappers' selector, so
  it can't be named that), or `by` values `'margin_lrt'` / `'joint_lrt'`.
  Ask before building; the refits are cheap (`C_alpha_lmm` on X without
  the term's columns).
- **3c, Wald chi-square tests** (`car::Anova(type = 2)` on a mixed model,
  the paper's per-ASV models): the same `statistic` question; type II
  for factors in interactions needs car's marginality rules pinned from
  outputs. The per-ASV models stay in the article's "not reproduced".


## As built (2026-12-15)

As planned, with these details:

- **C.** `lmm_fit_crit()` in `src/feature_lmm.c` (`lmm_fit()` /
  `lmm_fit_ext()` call it with REML, so linda(), maaslin2(), maaslin3()
  and dirmult_lm() are untouched); `C_alpha_lmm(X, Y, groups, reml, cpus)`
  returns `deviance` and `deviance0`; `C_alpha_lmm_slopes(..., reml,
  cpus)` skips the Kenward-Roger pieces under ML (NaN) and returns Var(b)
  = σ² M⁻¹. Under REML every expression is the one it was, so default
  results are bit-identical: 44 varied calls (random intercepts and
  slopes, `|`, `||`, `ns()`, balanced and unbalanced, missing values,
  every `by`, pairs, `at`, `trend`, linear models, `da_lm()` dense,
  sparse and rclr, `da_test()`, `alpha_test()`, linda(), maaslin2(),
  maaslin3(), dirmult_lm(); `cpus` 1 and 3) are `identical()` to the
  unmodified build's, once the new attributes are set aside.
- **R.** `lm_models()` takes `reml`, returns `lik`, and builds `by =
  'random'`'s table. `alpha_lm()` keeps a `"<none>"` row per metric,
  `da_lm()` drops it and adjusts over features by term; `da_table()`'s
  effect for these results is `lrt`. With random slopes and `reml =
  FALSE`, anything but `by = 'random'` is an error naming lmerTest's
  refusal. The print header says "(maximum likelihood)".
- **Fixtures** (`data-raw/expected/alpha_lmm_ml.r`, lme4 2.1.0, lmerTest
  3.2.1): 52 fits (2 data sets, 5 models, 2 criteria, 2–4 metrics), lme4
  polished by `nlminb()` on its own deviance function. ranova() is taken
  of lme4's default fit (`ranova()` refits by `update()`, which a call
  with `start` breaks), and the reduced models' likelihoods from polished
  fits.
- **Agreement** (`tests/full/{build,validation}/test-alpha_lmm_ml.r`, 1,488 tests):
  log-likelihoods 2e-14 (random intercept) and 1e-10 (random slopes)
  from the polished fits'; reduced models' 6e-14; ranova p 3e-11;
  coefficients 8e-8, standard errors 1e-8, Satterthwaite df 4e-8, F and
  denominator df 4e-8 (relative); the slopes kernel at lme4's θ:
  deviance, σ, b and Var(b) to 1e-9. A singular ML fit: df n and LRT 0, p
  = 1, exactly. Linear models' `logLik()`, `AIC()`, `BIC()` 1e-12.
- **The article** reproduces the four `ranova()` tests (log-likelihoods
  to 1e-9 relative), `step()`'s ML selection of Table S5 (26 steps, same
  terms in the same order; F to 3e-7 relative, denominator df to the 7
  digits shown) and the final model
  (1e-9), and takes the Asian decisions from mieco.
- **Not done here**: 3b and 3c (above), built as item 128. `(splines::ns(day, 2) || subject)`
  has no `by = 'random'` (lme4 can't write the model).


## References

Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear
mixed-effects models using lme4. *Journal of Statistical Software*,
67(1), 1-48. \doi{10.18637/jss.v067.i01}

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest
package: tests in linear mixed effects models. *Journal of Statistical
Software*, 82(13), 1-26. \doi{10.18637/jss.v082.i13}

Keady, M. M., et al. (2021). Clinical health issues, reproductive
hormones, and metabolic hormones associated with gut microbiome structure
in African and Asian elephants. *Animal Microbiome*, 3, 85.
\doi{10.1186/s42523-021-00146-9}

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *JASA*, 82, 605-610. (Why the boundary makes the χ² p
conservative; lmerTest applies no correction, nor does mieco.)
