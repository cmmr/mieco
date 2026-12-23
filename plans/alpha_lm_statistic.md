# Likelihood-ratio and Wald chi-square tests in `alpha_lm()` and `da_lm()`: `statistic`

**Priority:** 128 (added 2026-12-16 out of score order, as items 125 and
127 were: the elephant case study needs it; the owner's decision on
[alpha_lm_ml.md](alpha_lm_ml.md)'s open questions 3b and 3c). **Status:**
done 2026-12-16 (see "As built"). **Tier:** clean room, in R, on mieco's own fits (`C_alpha_lm`,
`C_alpha_lmm`, `C_alpha_lmm_slopes`; no C changes). lme4 2.1.0, lmerTest
3.2.1, car 3.1.5, pbkrtest 0.5.5, lmtest 0.9.40 and emmeans 2.0.5 are
**GPL: output-only** (README "Licensing"): their documentation (Rd pages:
`?drop1.merMod`, `?anova.merMod` in `merMod-class`, `?Anova`,
`?linearHypothesis`, `?lrtest`, `?coeftest`) and their outputs only, never
their source. Fox & Weisberg (2019, *An R Companion to Applied Regression*,
3rd ed., ch. 4–5 on type II tests and Wald tests) for the definitions.
Read [README.md](README.md), [alpha_lm_ml.md](alpha_lm_ml.md),
[alpha_test.md](alpha_test.md) and [random_slopes.md](random_slopes.md)
first.


## Why

Keady et al. (2021) tested each ASV with `lme4::lmer(log(p + 1) ~ ...,
REML = FALSE)` and `car::Anova()` (type II Wald chi-square tests), then
adjusted with Benjamini-Hochberg (their Additional files 4 and 5). mieco
had only F-tests (Satterthwaite or Kenward-Roger), so the elephant article
listed the per-ASV models as not reproduced. Likelihood-ratio tests of
fixed terms (`drop1(test = "Chisq")`, `anova(m0, m1)`) are the other
standard way to test fixed effects of ML fits, and the one `step()`-style
selection by likelihood needs.

The owner's decision (2026-12-16): an argument **`statistic = c('f',
'lrt', 'wald')`** of `alpha_lm()` and `da_lm()`. (`test` is the wrappers'
selector, so it can't be the name.)


## API

```r
alpha_lm(x, formula, data, groups, term, by = 'terms', pairwise, at, trend,
         p_adjust, mu, alternative, conf_level,
         statistic = c('f', 'lrt', 'wald'), reml = TRUE, cpus)
da_lm(counts, formula, data, groups, term, by = 'onedf', margin, norm,
      pseudocount, zeros, conf_level, alpha, p_adjust,
      statistic = c('f', 'lrt', 'wald'), reml = TRUE, cpus)
```

`statistic` goes just before `reml` (added in item 127, unreleased), so no
released argument changes position. The first choice, `'f'`, is the
default: every result is bit-identical to before (no new attribute unless
`statistic` is `'lrt'` or `'wald'`, as `mu` and `alternative` appear only
when not their defaults).

**The name.** Results already use "statistic" for a *value*: `alpha_cor()`'s
`statistic` column, `alpha_table()`'s `statistic` column and
`statistic_name` attribute, and the `statistic` field of `test` results.
As an *argument* it is unused (no exported function has a formal of that
name), it shadows nothing in the wrappers (`s` is no prefix of their
arguments), and the meaning (which statistic to test with) is the same
word in the same sense, as `car::Anova(test.statistic = )`. Not ambiguous
enough to be unusable: kept, and the glossary row says both.


## What each combination does

Models: **lm** (no random term), **ri** (`(1 | g)`), **rs** (random
slopes). Every cell is implemented and tested against a reference, or an
input error that says why.

| `by` | `'f'` (unchanged) | `'lrt'` | `'wald'` |
|:--|:--|:--|:--|
| `'terms'` | lm: `anova()`; mixed: error | lm: `lmtest::lrtest(m0, m1, ..., mk)` (sequential); mixed: `anova(m0, m1, ..., mk)` of ML fits (lme4) | lm: `anova(glm(gaussian), test = 'Chisq')` (q F); mixed: **error** (Wald tests of a mixed model are of terms in the full model; sequential tests are `'lrt'`) |
| `'margin'` | `drop1(test = 'F')` / lmerTest `drop1()` | lm: `drop1(lm, test = 'Chisq')`; mixed: lme4 `drop1(test = 'Chisq')` | `car::Anova(test.statistic = 'Chisq')` (types II and III agree on these terms); lm: `linearHypothesis(test = 'Chisq')`, `anova(m0, m1, test = 'Chisq')` |
| `'joint'` | `anova(m0, m1)` / `contest(joint = TRUE)` | `lrtest(m0, m1)` / lme4 `anova(m0, m1)` | `linearHypothesis(fit, L, test = 'Chisq')` |
| `'overall'` | lm: `summary()`'s F; mixed: error | lm: `lrtest(fit)` (against the intercept alone); mixed: `anova(m_null, fit)`, the null model the intercept and the random term | lm and mixed: `linearHypothesis()` of every coefficient but the intercept |
| `'onedf'` | t-tests | **error** (a likelihood ratio per coefficient needs a constrained refit per row that no reference reports; use `'wald'` or `'f'`) | z-tests: `lmtest::coeftest(lm, df = Inf)`; `summary(lmer)`'s t value as z with normal p, `confint(method = 'Wald')` |
| `pairwise`, `at`, `trend` | emmeans' t-tests | **error** (as `'onedf'`) | emmeans' z-tests: `emmeans(lm, df = Inf)`, `emmeans(lmer, lmer.df = 'asymptotic')` |
| `'random'` | ranova (LR) | the same (accepted: it *is* the LR) | **error** (no Wald test of variance components is offered) |

Fit criterion:

- **lm**: `reml` has no effect (as now). `'lrt'` uses the ML likelihood
  `logLik(lm)`, \(2(\ell_1 - \ell_0) = n \log(\mathrm{RSS}_0 /
  \mathrm{RSS}_1)\); `'wald'` the scaled change \(\Delta\mathrm{RSS} /
  \hat\sigma^2 = q F\), \(\hat\sigma^2 = \mathrm{RSS}/(n - p)\) of the full
  model (`vcov(lm)`), so `'wald'` is exactly `df * f` against \(\chi^2_q\).
- **Mixed, `'lrt'`**: always maximum likelihood fits. `reml = FALSE`: the
  fit itself and ML refits of the reduced models. `reml = TRUE`: as lme4's
  `anova()` (which says "refitting model(s) with ML (instead of REML)") and
  its `drop1(test = 'Chisq')` (✱ which gives the same LRT for a REML fit as
  for the ML fit: it refits), the full model is refitted by ML as well; the
  fit reported (coefficients, `log_lik`, ...) stays the REML fit. A test on
  REML criteria of models with different fixed effects would be invalid,
  and is never made. `by = 'random'` keeps its REML LRT for a REML fit (as
  `ranova()`: valid, the fixed effects are the same).
- **Mixed, `'wald'`**: the fit's own Var(b) (REML or ML), unadjusted, as
  car (`vcov(mod, complete = FALSE)`): random intercept the
  Satterthwaite code's `vcov`; random slopes `C_alpha_lmm_slopes()`'s
  `vcov` (σ² M⁻¹), not Kenward-Roger's adjusted one. So **random slopes
  with `reml = FALSE` get Wald and LR tests** (only `'f'` needs KR, still
  refused under ML).

✱ = pinned from outputs (`probe1.r`, `probe2.r` in the session
scratchpad).

### Fixed-only models: which reference, and why

Two "chi-square tests" of a linear model exist, and R's own functions
disagree on which "Chisq" means (✱):

- `drop1(lm, test = 'Chisq')` and `lmtest::lrtest()` compare **log-
  likelihoods**: \(n \log(\mathrm{RSS}_0/\mathrm{RSS}_1)\) (example: 10.288,
  p 0.00583).
- `anova(lm0, lm1, test = 'Chisq')`, `anova(glm(gaussian), test =
  'Chisq')`, `car::Anova.default(test.statistic = 'Chisq')` and
  `linearHypothesis(test = 'Chisq')` scale the RSS change by the full
  model's \(\hat\sigma^2\): 10.559, p 0.00509, which is the Wald statistic
  (\(q F\)).

(The task brief said `drop1(lm, test = "Chisq")` was the scaled one; the
outputs say it is the likelihood ratio.) mieco's `'lrt'` is the
likelihood ratio, matching `drop1(lm, test = 'Chisq')` and `lrtest()`,
and continuous with the mixed models' LR (a singular ML fit is the linear
model's ML fit, so its LR is the linear model's); `'wald'` is the scaled
one, matching `anova(m0, m1, test = 'Chisq')`, car and
`linearHypothesis()`. The docs name both.

### `by` and car's types

- `'margin'` tests the terms `drop1()` can drop (none contained in another
  term). For those, car's type II and type III Wald tests are the same:
  \(b_T' V_{TT}^{-1} b_T\) of the term's coefficients in the full model.
  In a model without interactions (the paper's) that is every term, so
  `'margin'` is `car::Anova()`'s default (type II), and type III without
  its intercept row.
- car's type II row for a term contained in an interaction (`g` in `g *
  x`) is not computed: it tests `g` after the other terms ignoring `g:x`,
  a hypothesis `by` doesn't offer. Type III's rows for such terms depend on
  the contrasts (treatment here, so they test `g` at `x = 0`): not offered
  either. `'joint'` tests `g` with `g:x`.
- `'onedf'` with `'wald'` is type III for single-coefficient terms (z² =
  car's chi-square).
- `'terms'` is type I (sequential).

### Columns (honest for each statistic)

Wald tables put `chisq` where F tables have `f` and drop `den_df`,
`sum_sq`, `mean_sq`; LR tables take `by = 'random'`'s layout, so a
selection loop reads one shape for both kinds of LR test:

| table | columns |
|:--|:--|
| `'wald'`, by terms/margin/joint | `metric`, `term`, `df`, `chisq`, `p_value` (no `Residuals` row) |
| `'wald'`, by overall | `metric`, `df`, `chisq`, `p_value` |
| `'lrt'`, by terms/margin/joint | `metric`, `term`, `n_params`, `log_lik`, `aic`, `lrt`, `df`, `p_value`; `alpha_lm()` has a `"<none>"` row per metric first (the full model, by ML), as `drop1()` and `by = 'random'`; `da_lm()` drops it, as for `'random'` |
| `'lrt'`, by overall | `metric`, `n_params`, `log_lik`, `aic`, `lrt`, `df`, `p_value` |
| `'wald'`, by onedf | `metric`, `covariate`, `estimate`, `se`, `z`, `ci_lower`, `ci_upper`, `p_value` (no `dof`) |
| `'wald'` means / pairs | as now, `z` for `t`, no `dof` |

In an LR row, `n_params`, `log_lik` and `aic` are those of the model the
row's test compares against: the model without the term (`'margin'`),
without the terms tested (`'joint'`), with only the terms before it
(`'terms'`), or the null model (`'overall'`).

Mieco precedent: `alpha_table()` already looks for `chisq` and `z`;
`alpha_kruskal()`'s pairs have `z`; `by = 'random'` has `lrt`.
Consumers to update and test: `da_table()` (effect `chisq` or `lrt`),
`plot_volcano()` / `plot_ma()` of `da_lm()` (the statistic on the axis),
`alpha_lm()`'s plot subtitle (χ² instead of F), the column lists in
`plot_alpha.r`, `pairwise_letters.r` and `lm_grid.r` that tell `at`
columns from the table's own (add `z`), `print()`'s header, `alpha_test()`
and `da_test()` (pass `...`), `as.data.frame()`.

### Attribute

`statistic` (`'lrt'` or `'wald'`), only when not `'f'`; not set for `by =
'random'` (its tests are LR whatever `statistic`).


## Schema (R/schema_specs.r)

`statistic` is a choice read from the formals. Rules (the probe calls are
linear models, where every rule holds as for mixed models):

- `alpha_lm`: when `statistic` is `'lrt'`, forbids `by = 'onedf'`,
  `pairwise = TRUE`, `at`, `trend`; when `'wald'`, forbids `by =
  'random'`.
- `da_lm`: when `'lrt'`, requires `by` not `'onedf'` (its default); when
  `'wald'`, forbids `by = 'random'`.

Refusals that depend on the formula's random part can't be rules (a
condition reads argument values, not the formula): `'wald'` with `by =
'terms'` for mixed models, like the existing `'f'` refusals of `'terms'`
and `'overall'` for mixed models and of Kenward-Roger tests under ML. The
functions' errors cover them, and the test file tests each.


## Parity targets and fixtures

`data-raw/expected/alpha_lm_statistic.r` →
`tests/full/expected/alpha_lm_statistic.rds` (lme4 2.1.0, lmerTest
3.2.1, car 3.1.5, lmtest 0.9.40, emmeans 2.0.5), on `alpha_lmm_ml.rds`'
data sets (balanced and unbalanced, a singular metric, `m3` with missing
values) and models (`int` with a factor and an interaction, `curve` with
`ns(day, 3)`, `lin`, `diag`, `spl` random slopes), each by ML and REML,
with lme4's fits polished as alpha_lmm_ml.r does:

- LR: the polished log-likelihood of every reduced model `drop1()`,
  `anova()` sequentially and `'joint'` / `'overall'` compare, by ML (for
  REML fits too, as lme4 refits), and lme4's own `drop1(test = 'Chisq')`
  and `anova(m0, ..., mk)` tables of its default fits (looser check);
- Wald: `car::Anova(type = 2)`, `car::Anova(type = 3)`,
  `linearHypothesis(test = 'Chisq')` for `'joint'` and `'overall'`, on the
  polished fits; `summary()`'s z with normal p and `confint(method =
  'Wald')`;
- emmeans with `lmer.df = 'asymptotic'` (means and pairs of diet; the
  curve's group pairs at days 7 and 21; slopes);
- linear models: `drop1(test = 'Chisq')`, `lrtest()` sequential and of
  the model, `anova(glm, test = 'Chisq')`, `car:::Anova.default(test.statistic
  = 'Chisq')`, `linearHypothesis()`, `coeftest(df = Inf)`, `emmeans(df =
  Inf)`.

Tolerances as alpha_lmm_ml.md's: LR statistics from log-likelihoods that
agree to 1e-9 (random intercept) or 1e-6 (slopes) with the polished
fits', so the LR to 2e-7 absolute (slopes 2e-6); Wald statistics depend
on θ, to 1e-6 relative; p-values 1e-5 relative (floor 1e-3); linear
models to 1e-10.

Also: `'f'` bit-identical to the unmodified build on a varied set of calls
(a scratchpad script, as item 127's); `da_lm()` against `alpha_lm()` of
its transformed table (dense, sparse, many features); `cpus` 1, 2, 4
identical; `reml = TRUE` and `FALSE` give identical `'lrt'` tables.


## Tests (`tests/full/{build,validation}/test-alpha_lm_statistic.r`)

The fixtures above; every refusal with its message (`'lrt'` with
`'onedf'`, pairs, `at`, `trend`; `'wald'` with `'random'`; `'wald'` with
`'terms'` for mixed models; `'f'` refusals unchanged; `statistic` not one
of the three); `'f'` and `'lrt'` give the same `by = 'random'` table;
columns per table; `da_table()`, `plot_volcano()`, `plot_ma()`,
`alpha_test()`, `da_test()`, box plots with z pairs and their letters,
printing; threads. Smoke lines in the CRAN suite.


## Docs

`?alpha_lm`: `statistic`, a "Likelihood-ratio and Wald tests" part of
"Maximum likelihood ...", the columns, the type II/III mapping, the two
"Chisq"s of a linear model; `?da_lm` the same in brief. NEWS, glossary row
(§1), schema. The elephant article: the per-ASV models (the paper's
`lmer(REML = FALSE)` on log(proportion + 1), `car::Anova()`, BH), with
the reference script extended (the authors' loops rerun, their
significant ASVs compared with Additional files 4 and 5); its "not
reproduced" section, summary table and checks updated; alpha_lm_ml.md's
open question closed; TODO and the guides gap row.


## Open questions

None for the owner. Decided here (say so in the docs): REML fits get ML
refits for `'lrt'` (as lme4) rather than an error; `'lrt'` is accepted
with `by = 'random'`; `'wald'` with mixed `'terms'` is refused.


## As built (2026-12-16)

As planned, with these details:

- **R only**, `lm_models()` in `R/alpha_tests.r`: `lm_statistic()`,
  `lm_statistic_check()`, `lm_by_mixed(statistic = )`; the LR tests refit
  each compared design (cached by column set) with `C_alpha_lm`,
  `C_alpha_lmm` or `C_alpha_lmm_slopes` by ML; Wald of mixed models
  `lmm_wald()` on the fit's `vcov`; linear models' Wald is `f * df` of the
  F table; z-tables `lm_zstats()` in `R/lm_grid.r`. Consumers updated:
  `da_table()`, `plot_volcano()` / `plot_ma()`, the box plot's subtitle,
  the `at`-column lists of `plot_alpha.r`, `pairwise_letters.r`,
  `lm_grid.r`, `print()`.
- **One C fix found by the parity work** (`src/feature_lmm.c`,
  `lmm_theta()`): the random-intercept search returned the interior
  minimum of the profiled criterion even when the boundary (θ = 0) was
  lower. ASV105 of the Asian elephants has that shape by ML (lme4: θ = 0,
  deviance 0.51 lower); now the lower of the two is kept, as lme4's. It
  also applies to REML (linda(), maaslin2(), maaslin3(), dirmult_lm()
  share the code); the 62 varied default calls stay bit-identical; the
  case is a fixture (`boundary` in the rds).
- **Default results bit-identical**: 62 calls (the item-127 set plus ML,
  random-slope ML `by = 'random'`, linear `overall`/`margin`/`joint`,
  means against `mu`, `da_lm()` `terms` and `random`; `cpus` 1 and 3),
  whole objects including `.mieco`, before and after.
- **Fixtures** (`data-raw/expected/alpha_lm_statistic.r`, 67 mixed fits:
  2 data sets x 7 models x 2 criteria, and 22 linear models). lme4's own
  `drop1()`/`anova()` of default fits are compared for random intercepts
  only: with random slopes lme4's default refits stop short (by 0.015 in
  one LRT); the polished likelihoods are the reference there.
- **Agreement** (`tests/full/{build,validation}/test-alpha_lm_statistic.r`, 5,389 tests):
  LR 2e-7 absolute (slopes 2e-6), reduced models' log-likelihoods never
  below the polished ones (−1e-9); Wald chi-squares, z, se, intervals 1e-6
  relative (slopes 1e-5), p-values 1e-5 (slopes 1e-4); lme4's default
  `drop1()`/`anova()` 1e-4; linear models 1e-9 to 1e-12; car type II = III
  on `'margin'`'s terms; REML `'lrt'` tables identical to ML's.
- **The elephant article** reproduces the per-ASV models: every published
  ASV-variable pair (78 African, 285 Asian), chi-squares of the
  reference to 7 digits or more. The Asian table's "LH", "FSH" and "FGM"
  rows are the tests of FSH, FGM and LH (the authors' loop names
  variables by position); ASV112's lmer() fit stops on the boundary 4.2
  log-likelihood units below the maximum, so mieco calls 17 more Asian
  pairs, which polished lme4 fits also call. The published coefficient
  column for lameness and age (African) holds the GI and lameness
  coefficients (row positions shifted by BCS's two).
- Follow-ups asked during the item: [lm_api_review.md](lm_api_review.md)
  (names and structure of the `*_lm()` interface) and
  [backward_select.md](backward_select.md) (a `step()` function: plan
  only, recommended against for now; the owner then decided to
  implement it, item 129).


## References

Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression*
(3rd ed.). Sage.

Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear
mixed-effects models using lme4. *Journal of Statistical Software*,
67(1), 1-48. \doi{10.18637/jss.v067.i01}

Keady, M. M., et al. (2021). *Animal Microbiome*, 3, 85.
\doi{10.1186/s42523-021-00146-9}
