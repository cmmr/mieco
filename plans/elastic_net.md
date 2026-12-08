# `elastic_net()`: penalized (lasso / elastic-net) regression on log or CLR features

**Priority:** 100. **Tier:** port (zeroSum 2.0.7, MIT: the solver, lambda
path and CV driver already ported in `src/coda_lasso.c` for
`coda_lasso()`); glmnet (GPL-2) and SIAMCAT (GPL-3) are output-only. Read
[README.md](README.md) first, then [coda_lasso.md](coda_lasso.md) and
[random_forest.md](random_forest.md).


## Decisions (the user's, 2026-12-08) and what was built

- **Name:** `elastic_net()`.
- **Choosing lambda:** zeroSum's rules, as `coda_lasso()` (fold mean,
  sd/sqrt(K), zeroSum's 1se rule, the whole path fitted), not
  `cv.glmnet()`'s.
- **No `standardize = 'siamcat'`.** SIAMCAT's `train.model('lasso')` turns
  out (from its fitted learner) to call `cv.glmnet(x, y, alpha = 1,
  family = 'binomial')` with glmnet's default `standardize = TRUE`, which
  undoes its `log.std` scaling (and the log base). So SIAMCAT's model is
  `elastic_net(proportions, y, norm = 'log', pseudocount = 1e-6)`; the docs
  say so and the tests check it (the same linear predictor as glmnet on
  SIAMCAT's normalized table, to 1e-7). SIAMCAT then picks lambda with
  `s` from its own rule (accuracy, at least 5 features).
  `log.std` itself is confirmed from outputs: `log10(x + 1e-6)`, centred,
  divided by sd (n - 1) plus the type-7 10% quantile of the sds.
- **A fast solver without the constraint.** zeroSum's coordinate descent
  without the constraint was 13-70 times slower than `cv.glmnet()` (it
  refreshes the binomial approximation and the intercept after every
  coordinate move) and its cost-change stop limited agreement with glmnet
  to ~1e-5. The user chose to add glmnet's algorithm, written from
  Friedman et al. (2010), as `en_path()` in `src/coda_lasso.c`, used when
  `zero_sum = 0`; `coda_lasso()` is untouched. `tol` and `max_iters` take
  glmnet's meanings (`thresh` times the null deviance; sweeps per training
  set along the path, default 1e5). Found from glmnet's outputs: its
  `pmin` bound applies to the IRLS weights only (its fits satisfy the true
  KKT conditions), and constant columns are skipped.
- **Result:** 300 x 400, 10-fold CV, one thread: gaussian 0.16 s
  (`cv.glmnet()` 0.17 s), binomial 0.69 s (0.42 s), at `tol = 1e-8`, which
  is closer to the exact solution than glmnet's default `thresh = 1e-7`.
  Coefficients match glmnet 5.2 at `thresh = 1e-22` to 1e-8 (gaussian) and
  1e-6 (binomial; 1e-9 before the fit nears saturation).
- **Possible follow-up:** strong rules and covariance updates (Friedman et
  al. 2010; Tibshirani et al. 2012) would cut the binomial fit's CPU
  below glmnet's.


## What it is

The default classifier of the microbiome machine-learning papers that
don't use a random forest is a **lasso or elastic-net logistic regression
on log-transformed (or CLR) relative abundances**: SIAMCAT's default
pipeline (`normalize.features(norm.method = 'log.std')`, then
`train.model(method = 'lasso')`; Wirbel et al. 2021), and the L1/L2
logistic models Topçuoğlu et al. (2020) found as good as random forests
and far easier to interpret. Susin et al. (2020) call the CLR version
**clr-lasso** and compare it with coda-lasso and selbal.

mieco has the solver but not the method: `coda_lasso()` constrains the
coefficients to sum to zero (the log-contrast model), and `cl_run()`'s
`zero_sum = FALSE` path, which drops the constraint, is internal (only the
tests' glmnet cross-check uses it). Without the constraint the model is no
longer invariant to each sample's total, so the features need a
normalization first (`norm`), which `coda_lasso()` has no argument for.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `(LASSO AND "logistic regression")` 1,711;
`(("lasso" OR "elastic net") AND ("logistic regression") AND (CLR OR
"centered log-ratio" OR "log-transformed"))` **380**; `SIAMCAT` 118.
OpenAlex citations 2022-26: SIAMCAT (Wirbel et al. 2021, W3143324940) 272;
Topçuoğlu et al. (2020, W3033330873) 276; Susin et al. (2020,
W3025053000) 78. **Demand 3.** **Effort 1** (an exported front end to an
existing, tested path). **D - E = 2.**


## Names

- `elastic_net()`: the model's own name, as `random_forest()` is; the
  lasso is its default (`l1_ratio = 1`). Not a `coda_` name, because
  without the constraint it is not a log-contrast model (that is the
  point of the distinction Susin et al. draw). Alternatives considered:
  `coda_lasso(zero_sum = FALSE)` (hides a different model behind an
  argument; README's "one function per named variant"), `clr_lasso()`
  (wrong when `norm = 'log'`, SIAMCAT's choice). **Ask the user.**
- Same names elsewhere: none in R that mieco would mask (glmnet's is
  `glmnet()`; `elasticnet::enet()`).
- No base-R clash (checked over the packages README lists).


## Design

### Signature

```r
elastic_net(counts, y, data = NULL, given = NULL, family = NULL,
            margin = 1L, norm = 'log', pseudocount = NULL,
            l1_ratio = 1, lambda = NULL, n_lambdas = 100L,
            lambda_min_ratio = NULL, standardize = TRUE, n_folds = 10L,
            folds = NULL, select = c('min', '1se'), tol = 1e-8,
            max_iters = 100L, seed = 0L, cpus = n_cpus())
```

Every argument but `norm` and the `standardize` default means what it
means in `coda_lasso()`.

- `norm`: any of `normalize()`'s norms; default `'log'` (log relative
  abundance, `pseudocount` as `normalize()` sets it). `'clr'` gives
  clr-lasso. `'none'` for a table already transformed (or not counts).
  SIAMCAT's `log.std` is `norm = 'log'` with `log_base = 10`, its
  `log.n0` pseudocount (✱ 1e-5 on proportions) and its own robust
  standardization (each feature divided by its sd plus the 10% quantile
  of all sds, ✱ confirm from SIAMCAT's docs and outputs); offer that as
  `standardize = 'siamcat'` only if the user wants SIAMCAT's numbers
  reproduced (recommended: yes, it is one line).
- `standardize = TRUE` by default (glmnet's default; with
  log-abundances on different scales, the unstandardized lasso
  selects by variance). `coda_lasso()` keeps its own default.
- `given`: covariates, unpenalized, as in `coda_lasso()`.

### Algorithm

`cl_run(env, pairwise = FALSE, zero_sum = FALSE)` on the normalized table:
the zeroSum coordinate descent without the constraint, which is glmnet's
algorithm (the existing glmnet cross-check is the evidence). Folds,
strong rules, warm starts and threading are as in `coda_lasso()`.

### Result

The `coda_lasso()` result shape (kind `c('elastic_net', 'model')`,
`predict()` works on new tables, normalized the same way), with `method =
'elastic_net'` and attributes `norm`, `pseudocount`, `standardize` added.
`plot()` draws the signature ([plot_signature()]); `plot_path()`,
`plot_cv()` and (once item 101 lands) `plot_pr()` as for `coda_lasso()`.
The docs' "Machine learning" section (`ml_section`) applies.


## Reference implementations

- glmnet 4.1 / 5.x `cv.glmnet(x, y, family = 'binomial', alpha =
  l1_ratio, standardize = TRUE, foldid = ...)` on the same normalized
  matrix: coefficients at 1e-8 along a supplied lambda path (as
  `coda_lasso()`'s tests do for `zero_sum = FALSE`).
- SIAMCAT 2.18 `normalize.features('log.std')` + `train.model('lasso')`
  on a two-group example: the normalized matrix to 1e-12; the model only
  statistically (SIAMCAT's folds and mlr3 tuning differ), compare CV AUROC
  within its spread. `data-raw/expected/elastic_net.r`.


## Tests

- glmnet fixtures (gaussian and binomial; `l1_ratio` 1 and 0.5;
  `given`); predictions on held-out samples; `norm` choices; a constant
  feature; separable classes (path stops early, as glmnet).
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Low: an exported wrapper over code and tests that exist, plus the
`norm` step and the SIAMCAT standardization.


## References

- Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome
  meta-analysis and cross-disease comparison enabled by the SIAMCAT
  machine learning toolbox. *Genome Biology*, 22, 93.
- Topçuoğlu, B. D., Lesniak, N. A., Ruffin, M. T., Wiens, J., & Schloss,
  P. D. (2020). A framework for effective application of machine learning
  to microbiome-based classification problems. *mBio*, 11(3), e00434-20.
- Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable
  selection in microbiome compositional data analysis. *NAR Genomics and
  Bioinformatics*, 2, lqaa029.
- Zou, H., & Hastie, T. (2005). Regularization and variable selection via
  the elastic net. *Journal of the Royal Statistical Society B*, 67,
  301-320.
