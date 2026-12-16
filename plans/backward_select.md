# `backward_select()`: backward elimination of model terms, as `lmerTest::step()`

**Priority:** not numbered (a proposal; see "Recommendation"). **Status:**
plan only, 2026-12-16, asked by the owner during item 128. **Tier:**
clean room on `alpha_lm()` (lmerTest, MASS, stats' `step()` are GPL:
output-only).


## Why it came up

The elephant case study (`vignettes/articles/case_animal_elephants.Rmd`)
repeats Keady et al.'s (2021) `lmerTest::step()` with a 25-line base-R
helper, `lmm_step()`: test the random intercept with `alpha_lm(by =
'random')` (dropped if p > 0.1), then drop the fixed term with the largest
`alpha_lm(by = 'margin')` p-value, one at a time, while any is above
0.05. It reproduces Table S5 and S6's paths exactly. The question: should
mieco export that loop?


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


## The objections (to be stated in the docs if it is added)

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
candidate models by AIC (`attr(res, 'aic')`)."


## Proposed API

```r
backward_select(x, formula, data, statistic = c('f', 'lrt', 'wald'),
                criterion = c('p_value', 'aic', 'bic'), alpha = 0.05,
                alpha_random = 0.1, keep = NULL, reml = FALSE, cpus = n_cpus())
```

- **Name.** `backward_select()`, the companion of `forward_select()` (the
  "Model building" family, README's scheme rule 2 would also allow
  `alpha_lm_step()`; `step` alone is base R's, and the rule forbids
  masking stats). One response (`x` one metric), as `step()`; several
  metrics would select several models.
- **Criteria.** `'p_value'`: drop the term with the largest p-value of
  `alpha_lm(by = 'margin', statistic = )` while it is above `alpha`
  (lmerTest's `step()` with `'f'`: Satterthwaite F while the random term
  is in, `drop1(test = 'F')` after; `'lrt'`: `drop1(test = 'Chisq')`;
  `'wald'`: `car::Anova()`); `'aic'` / `'bic'`: drop the term whose
  removal lowers the criterion most (`MASS::stepAIC(direction =
  'backward')`, `step()`), from the new `log_lik` / `aic` / `bic`
  attributes and `statistic = 'lrt'`'s refits. Backward only: forward
  and both-way searches need a scope of candidate terms, which
  `forward_select()` has for ordinations; out of scope here.
- **Random term**, as lmerTest's `step()`: tested first, by
  `alpha_lm(by = 'random')`'s likelihood ratio (REML or ML by `reml`),
  removed when p > `alpha_random`; `alpha_random = NULL` keeps it.
- **Marginality**: only `drop1()`'s scope is ever eligible (a main effect
  in a retained interaction is never dropped; the interaction goes
  first), which `by = 'margin'` already guarantees. `keep` names terms
  never dropped (lmerTest's `keep`).
- **`reml = FALSE` by default**: comparing models with different fixed
  effects needs ML fits (lmerTest's `step()` itself works on the fit it
  is given; the elephant paper's were ML).
- **Result**: kind `c('backward_select', 'alpha_test')`, a data frame of
  the elimination steps as `step()`'s tables: `step`, `term` (the random
  term first, then each fixed term tested at its step), `df`, the
  statistic's columns (`f`, `den_df` / `lrt` / `chisq`), `p_value` (or
  `aic`), `dropped` (`TRUE`/`FALSE`); attributes `final_formula` and
  `final` (the final `alpha_lm(by = 'onedf')` fit, of kind `alpha_lm`),
  `random_test` (the `by = 'random'` table).


## Parity targets

`lmerTest::step()` (its `random` and `fixed` tables, and `get_model()`)
on the elephant models and on alpha_lmm_ml.rds' designs, ML and REML;
`stats::step()` / `MASS::stepAIC(direction = 'backward', k = 2 or
log(n))` for AIC and BIC paths of linear models; a `drop1(test =
'Chisq')` loop for `'lrt'` and a `car::Anova()` loop for `'wald'`
(neither package has those built in). GPL: output-only fixtures.


## Recommendation

**Leave it as the article's helper for now; don't add it in this
session.** Reasons:

1. Measured demand is moderate, and most of it is `step()` of linear or
   generalized linear models, which `stats::step()` already does.
2. The objections are strong and well known; an exported function lends
   the procedure an authority that the docs' warnings would have to undo.
   The article's helper shows each test openly, which is the better
   teaching form for reproducing a paper.
3. Everything it needs is now exported: `by = 'random'`, `by =
   'margin'`, `statistic`, `reml`, and the `aic` / `bic` attributes, so a
   loop like `lmm_step()` is 20 lines of user code (the article keeps
   showing it).

Revisit if a second case study or user request needs it; the API above
is ready to build then (about a day: R only, no C).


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
