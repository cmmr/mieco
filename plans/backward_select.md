# `backward_select()`: backward elimination of model terms, as `lmerTest::step()`

**Priority:** 129 (added 2026-12-16 out of score order: the owner decided
to implement it, overruling this plan's first recommendation, kept below
as "The first recommendation"). **Status:** decided: implement
(2026-12-16); built 2026-12-16 (see "As built"). **Tier:** clean room, in R, on `alpha_lm()` (no C).
lme4, lmerTest, car, MASS and stats' `step()` are **GPL: output-only**
(README "Licensing"): their documentation (`?lmerTest::step`,
`?lmerTest::ranova`, `?lmerTest::drop1`, `?lme4::drop1.merMod`,
`?car::Anova`, `?stats::step`, `?stats::drop1`, `?MASS::stepAIC`) and
their outputs only, never their source.


## Why it came up

The elephant case study (`vignettes/articles/case_animal_elephants.Rmd`)
repeats Keady et al.'s (2021) `lmerTest::step()` with a 25-line base-R
helper, `lmm_step()`: test the random intercept with `alpha_lm(by =
'random')` (dropped if p > 0.1), then drop the fixed term with the largest
`alpha_lm(by = 'margin')` p-value, one at a time, while any is above
0.05. It reproduces Table S5 and S6's paths exactly. The question: should
mieco export that loop? The owner (2026-12-16): yes, as proposed here; the
article then uses it instead of its helper.


## Demand (Europe PMC, full text where open access, 2022–2026, retrieved 2026-12-16)

| Query | Hits |
|:--|--:|
| `"lmerTest" AND microbiome` | 716 |
| `"stepwise regression" AND (microbiome OR microbiota)` | 652 |
| `"backward elimination" AND microbiome` | 271 |
| `"ordistep" AND (microbiome OR microbiota)` | 131 |
| `"stepAIC" AND microbiome` | 51 |
| `"drop1" AND (microbiome OR microbiota)` | 33 |

These overstate and understate at once: "stepwise regression" includes
logistic and clinical models, and `lmerTest` mentions are mostly its
Satterthwaite tests, not `step()`; but code is rarely quoted, so a
`drop1()` loop or `step()` call in supplementary code doesn't show. The
usage that can be measured is moderate: an order of magnitude below
PERMANOVA or DESeq2. mieco already covers the ordination case
(`forward_select()`, vegan's `ordiR2step()`, 131 `ordistep` hits).


## The objections (stated in the docs, in a section of their own)

- **Inflated type I error and invalid p-values after selection.** The
  p-values, intervals and F statistics of the selected model are computed
  as if it had been specified in advance; they are too small and too
  narrow (Harrell 2015, §4.3; Mundry & Nunn 2009 showed that stepwise
  selection on pure noise returns "significant" predictors far above the
  nominal rate).
- **Biased estimates**: coefficients of retained terms are biased away
  from zero (selection keeps the terms whose estimates happened to be
  large).
- **Instability**: small changes to the data change the selected model;
  the result depends on the order of ties and on the criterion.
- **The criterion mixes purposes**: p-value thresholds (0.05, 0.1) are
  not a model-selection criterion; AIC-based elimination targets
  prediction, not inference (Whittingham et al. 2006; Burnham & Anderson
  2002).

Docs wording: "Backward elimination is for reproducing analyses that used
it, or for exploring. The p-values of the final model are not valid
tests: they ignore the selection. Prefer a model chosen in advance, with
every term of interest kept (`alpha_lm(by = 'margin')`), or compare a few
candidate models by AIC (`attr(res, 'aic')`)." The four references go in
`R/references.r` (`burnham2002`, `harrell2015`, `mundry2009`,
`whittingham2006`) and are cited with `mieco_refs()`.


## API (as decided)

```r
backward_select(x, formula, data, statistic = c('f', 'lrt', 'wald'),
                criterion = c('p_value', 'aic', 'bic'), alpha = 0.05,
                alpha_random = 0.1, keep = NULL, reml = TRUE,
                cpus = n_cpus())
```

- **Name.** `backward_select()`, the companion of `forward_select()` (the
  "Model building" family); `step` alone is base R's, and the README's
  rule forbids masking stats. Not in any base package (checked).
- **`x`**: alpha diversity values, as `alpha_lm()`'s `x`: a vector, or a
  matrix or data frame with a column per metric. **Each column is selected
  separately** (one path per metric, as `alpha_lm()` fits one model per
  metric); a single response is the common case.
- **`formula`** (required): the full model, as `alpha_lm()`'s: fixed terms,
  interactions, `splines::ns()`, and at most one random term (`(1 | s)`,
  `(day | s)`, `(day || s)`). **`data`** (required): its variables.
- **`statistic`**: the tests of the fixed terms, `alpha_lm(by = 'margin',
  statistic = )`: `'f'` (lmerTest's `drop1()`: Satterthwaite's F while a
  random intercept is in, Kenward-Roger's with random slopes, `drop1(test =
  'F')` of the linear model once it is gone), `'lrt'` (`drop1(test =
  'Chisq')`: likelihood ratios of ML fits), `'wald'` (`car::Anova()`'s
  Wald chi-square).
- **`criterion`**: `'p_value'` drops the term with the largest p-value
  while it is above `alpha`; `'aic'` / `'bic'` drop the term whose removal
  lowers the criterion most, while it does not raise it (`stats::step()`,
  `MASS::stepAIC(direction = 'backward')` with `k = 2` or `log(n)`), from
  the maximum likelihood fits of `statistic = 'lrt'`'s tables. With
  `'aic'` or `'bic'`, `statistic` is not used (giving it is an error) and
  `alpha` has no effect.
- **`alpha_random`**: the random term is tested first, by `alpha_lm(by =
  'random')`'s likelihood ratio (REML or ML by `reml`), and removed (or a
  random slope reduced to the random intercept, which is then tested in
  turn, as lmerTest's iterative `ranova()` reduction) while its p-value is
  above `alpha_random`, **whatever `criterion`**: this is lmerTest's rule,
  and the only reference for the random part. `NULL` keeps the random term
  (it is still tested and reported: lmerTest's `reduce.random = FALSE`).
  Once the random term is gone the model is a linear model, as in
  lmerTest.
- **`keep`**: fixed terms never dropped (lmerTest's `keep`), as `formula`'s
  term labels (`'a:b'`). They are still tested and reported in the final
  rows.
- **Marginality**: only terms `drop1()` can drop are candidates (a main
  effect inside a retained interaction is never dropped; the interaction
  goes first), which `by = 'margin'` already guarantees.
- **`reml = TRUE` by default** (the owner's decision, 2026-12-16: the same
  default as `alpha_lm()` and `da_lm()`; first built with `FALSE`, since
  the elephant paper's fits were ML, and the article now passes `reml =
  FALSE`) (lmerTest's
  `step()` itself works on the fit it is given: `reml = TRUE` reproduces
  `step()` of a REML fit). `'lrt'`, `'aic'` and `'bic'` compare ML fits
  either way (a REML fit is refitted by ML, as `alpha_lm(statistic =
  'lrt')` does).

### Rules the proposal left open (decided here)

1. **Samples.** For each metric, the samples with a finite value and no
   missing value in any variable of the *full* formula are used for every
   step (one warning, as `?mieco_missing`). Refitting on more samples once
   a variable with missing values is dropped would compare models fitted
   to different data (`stats::step()` refuses that: "number of rows in use
   has changed").
2. **Ties.** p-values (or criterion changes) equal to within a relative
   `1e-8` are tied; the tie goes to the term listed first in `alpha_lm(by
   = 'margin')`'s table (the formula's order), as `which.max()` over
   `drop1()`'s rows would choose for an exact tie. Near-ties within the
   reference's own rounding are then decided by the documented rule rather
   than by rounding error.
3. **Stopping.** `'p_value'`: a term is dropped when its p-value is
   strictly above `alpha` (kept at `p <= alpha`, as `forward_select()`'s
   `alpha`). `'aic'` / `'bic'`: dropped when the criterion of the model
   without it is no higher than the current model's (to `1e-7`, rounding):
   a tie goes to the smaller model. A term whose test is `NaN` (an aliased
   term of a linear model: no degrees of freedom) counts as the least
   significant, and is dropped first.
4. **One random term.** mieco fits one random term; `(f || s)` whose
   intercept part would be removed first leaves `(0 + f | s)`, which
   mieco can't fit: an error that says so (lmerTest goes on).
5. **Random slopes and ML.** With random slopes and `reml = FALSE`,
   `statistic = 'f'` has no tests (Kenward-Roger's need REML): an error
   before the fixed stage, unless the random stage has reduced the slopes.
6. **The final model's table**: `alpha_lm(by = 'onedf')` of the selected
   model (t-tests; z-tests with `statistic = 'wald'`, or with random slopes
   fitted by ML).

### Result

Kind `'backward_select'` alone (as `forward_select()`'s, not under
`alpha_test`: it is a table of steps, not a test per metric that
`alpha_table()` reads or the box plots draw; no plots). A data frame,
with a row per test made, in order:

- `metric`, `step` (the round of tests: one number per term dropped, the
  random term's rounds first; the final round's rows share the last
  number), `term` (`"(1 | s)"`, `"day in (day | s)"`, or a fixed term),
  `df`;
- the statistic's columns: `f`, `den_df` (`statistic = 'f'`), `chisq`
  (`'wald'`), `lrt` (`'lrt'`, `'aic'`, `'bic'`, and the random term's
  rows); `aic` and `delta_aic` (or `bic`, `delta_bic`): the criterion of
  the model without the term, and its change from the current model;
- `p_value`, `dropped` (`TRUE` for the term removed at that step; `FALSE`
  for the rows of the final round, kept terms and `keep` terms).

Attributes: `formula` (the full model), `final_formula` and `final`
(named by metric: the selected model's formula, with the random term if
kept, and its `alpha_lm(by = 'onedf')` result), `criterion`, `statistic`,
`alpha`, `alpha_random`, `keep`, `reml`, `n_samples` and `stop` (per
metric: `'no term above alpha'`, `'no term lowers the criterion'`, `'no
terms left'`, `'only kept terms left'`). Results are identical for any
`cpus` (`alpha_lm()`'s are).

`alpha_lm()` is called with `by` and `statistic` always given (its
default `by` and its term-of-interest attribute are changing in another
item; nothing here depends on them).


## Parity targets and fixtures (data-raw/expected/backward_select.r)

`lmerTest::step()` (its `random` and `fixed` tables, and `get_model()`) on
mixed designs, ML and REML: random intercept kept and dropped (then the
linear continuation), interactions and marginality, nothing dropped,
everything dropped, `keep`, random slopes (`ddf = 'Kenward-Roger'`, REML),
a near-tie; a matrix of responses (each column against its own `step()`).
Linear models: a `drop1(test = 'F')` loop (lmerTest's continuation) for
`'f'`, a `drop1(test = 'Chisq')` loop for `'lrt'`, a `car::Anova()` loop
for `'wald'`, `stats::step(k = 2)` and `step(k = log(n))` for AIC and BIC.
Mixed models: a `drop1(ML fit, test = 'Chisq')` loop for `'lrt'`, a
`car::Anova()` loop for `'wald'`, a loop over lme4's `drop1()` AIC for
`'aic'`. Tolerances: linear models 1e-10; mixed models' Satterthwaite F
and p to 1e-5 (lmerTest's numerical derivatives and BOBYQA), likelihood
ratios and AIC to 1e-6. The same terms must be eliminated in the same
order on every design. The elephant article's four selections are a
further check (its `stopifnot()` block).


## Tests (tests/full/{build,validation}/test-backward_select.r)

Every fixture design; `cpus` 1, 2, 4 identical; a matrix equal to its
columns run one at a time; `keep`; `alpha_random = NULL`; `alpha = 1`
(nothing dropped); missing values (one warning, samples fixed); input
errors (`keep` not a term, `statistic` with `'aic'`, no fixed terms,
`||` intercept removal, slopes with ML and `'f'`); print. One line in the
CRAN smoke test; schema spec, probe and returns; topics; NEWS; glossary
rows for `alpha_random` and `keep` (and `criterion`'s second sense).


## As built (2026-12-16)

- `R/backward_select.r`, R only: one `alpha_lm()` call per round (`by =
  'random'`, `'margin'`, `'onedf'`, with `by` and `statistic` always
  given), so results are identical for any `cpus`. The API, rules and
  result are as above.
- Agreement (tests/full/{build,validation}/test-backward_select.r, 32 selections): the same
  terms dropped in the same order, the same terms kept and the same final
  model in every case, against lmerTest's `step()` (13 designs, ML and
  REML; the tie went to the first term in both), a matrix of four
  responses against each column's `step()`, and the loops and
  `stats::step()` for `'f'` (linear), `'lrt'`, `'wald'`, `'aic'`, `'bic'`
  (15 cases: 10 linear, 5 mixed).
  Largest differences: Satterthwaite F 6e-8 relative and p 1e-8 (random
  intercept), Kenward-Roger F 2.4e-5 and p 4e-6 (random slopes kept),
  likelihood ratios and AIC/BIC changes 1e-13 (tight lme4 fits), Wald
  chi-squares of mixed models 4e-8 relative, linear models 1e-13.
- The elephant article's four selections (`af_sel` with both African
  responses in one call, and the two Asian ones) drop the same terms in
  the same order as the paper's `step()` output, under the article's
  unchanged `stopifnot()` checks, plus checks of the final formulas.
- Not compared: `(f || s)` whose intercept part is removed first (an
  error here), and AIC/BIC of mixed models fitted by REML against a
  reference (they are the ML refits' AIC, which the ML cases check).


## The first recommendation (2026-12-16, overruled)

"Leave it as the article's helper for now." Reasons given: measured demand
is moderate and mostly `step()` of linear models; an exported function
lends the procedure an authority the docs' warnings must undo; everything
it needs is exported, so the loop is 20 lines of user code. The owner
decided to add it; the docs state the objections plainly instead.


## References

Burnham, K. P., & Anderson, D. R. (2002). *Model Selection and Multimodel
Inference* (2nd ed.). Springer.

Harrell, F. E. (2015). *Regression Modeling Strategies* (2nd ed.).
Springer. §4.3.

Mundry, R., & Nunn, C. L. (2009). Stepwise model fitting and statistical
inference: turning noise into signal pollution. *The American
Naturalist*, 173, 119-123. \doi{10.1086/593303}

Whittingham, M. J., Stephens, P. A., Bradbury, R. B., & Freckleton, R. P.
(2006). Why do we still use stepwise modelling in ecology and behaviour?
*Journal of Animal Ecology*, 75, 1182-1189.
\doi{10.1111/j.1365-2656.2006.01141.x}

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
lmerTest package: tests in linear mixed effects models. *Journal of
Statistical Software*, 82(13). \doi{10.18637/jss.v082.i13}
