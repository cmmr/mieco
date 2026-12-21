# `alpha_test()` wrapper, and `alpha_wilcoxon()`, `alpha_kruskal()`, `alpha_ttest()`, `alpha_lm()`, `alpha_cor()`

**Priority:** 48. **Tier:** formula + derived: classical tests on mieco's
own per-column kernels (`src/da_tests.c`, `src/feature_lm.c`,
`src/feature_lmm.c`); Dunn's test as scikit-posthocs (MIT) computes it;
q2-diversity's pairwise Kruskal-Wallis approach (BSD-3); base R, lme4,
lmerTest, emmeans, dunn.test and FSA output-only. Read
[README.md](README.md) first, then [da_test.md](da_test.md) (the same
shape for count tables), [pairwise_tests.md](pairwise_tests.md) and
[linda.md](linda.md) (the mixed model).


## What it is

The alpha counterpart of `dist_test()`: does a grouping or a covariate
explain differences in alpha diversity? Nearly every microbiome paper runs
one of these on Shannon or observed richness. Europe PMC microbiome full
texts 2022–26 (retrieved 2026-11-20): "alpha diversity" with
Wilcoxon/Mann-Whitney 15,920; with Kruskal-Wallis 12,841; with a mixed
model 2,852 (baselines: Bray-Curtis 28,581; LEfSe 19,755; MaAsLin2 2,232).

mieco computes alpha diversity but leaves the test to the user, who
reaches for base R plus FSA or dunn.test (Dunn), lme4/lmerTest (repeated
measures) and emmeans (pairwise contrasts). The sister package rbiom does
exactly this in `adiv_stats()` with emmeans and a mixed model; these
functions should let rbiom drop emmeans for alpha statistics, and give
QIIME 2 users `alpha-group-significance` (Kruskal-Wallis plus pairwise) and
`alpha-correlation`.

Several metrics are tested at once: `x` is a vector, or a matrix with one
column per metric (as `sapply(metrics, alpha_div, counts = counts)` builds;
`alpha_div()` itself takes one metric and always returns a vector, the
user's rule of 2026-11-24 that a return type must not depend on the
input's length), and the result has one row per metric (× pair, term or
coefficient). **Check that rule against this design before implementing:**
a result whose shape is fixed by `x`'s shape may be fine, but ask.


## Names

- **One function per named test, plus a wrapper with a registry,** as
  README's rule and the `da_test()` precedent: `alpha_wilcoxon()`,
  `alpha_kruskal()`, `alpha_ttest()`, `alpha_lm()` (linear model, ANOVA and
  the random-intercept mixed model), `alpha_cor()`. Five tests justify a
  wrapper (`dist_test()` has six), and rbiom's `adiv_stats(test = )`
  selector maps straight onto `alpha_test(test = )`.
- The prefix `alpha_` sorts the family with `alpha_div()` /
  `alpha_div_rarefied()` (rule 2). `alpha_kruskal`, not `alpha_kw` (rule
  4). The mixed model is `alpha_lm()` with `(1 | id)` in `formula`, as
  `linda()` does, not a separate `alpha_lmm()`: one model, and the formula
  says which.
- **Registry `ALPHA_TESTS`** in `R/alpha_test.r`, with `list_alpha_tests()`
  and `match_alpha_test()`, shaped as `DIST_TESTS` (columns `name, id,
  design, groups, alt_ids`):

  | id | name | design | groups | alt_ids |
  |:---|:-----|:-------|:-------|:--------|
  | `alpha_wilcoxon` | Wilcoxon Rank-Sum Test | groups | categorical | `wilcoxon wilcox mannwhitney mannwhitneyu ranksum` |
  | `alpha_kruskal` | Kruskal-Wallis Test | groups | categorical | `kruskal kruskalwallis kw dunn` |
  | `alpha_ttest` | Welch t-test | groups | categorical | `ttest welch studentttest` |
  | `alpha_lm` | Linear Model | formula | categorical numeric | `lm anova linearregression ols lmm lmer mixedmodel linearmixedmodel emmeans` |
  | `alpha_cor` | Correlation Test | groups | numeric | `cor correlation spearman pearson` |

- **Alias collision (ask the user):** `wilcoxon`, `ttest`, `lm`, ... and
  the display names "Wilcoxon Rank-Sum Test", "Welch t-test", "Linear
  Model" are also `DA_TESTS`'. README asks for aliases unique across
  registries. Recommended: allow the same names in `DA_TESTS` and
  `ALPHA_TESTS` (the same test on different inputs, behind different
  wrappers; each matcher looks in its own registry first), and exempt that
  pair in README's rule and in the alias-uniqueness test. Redirects: a
  `DIST_TESTS` or `COUNT_ORDS` name given to `match_alpha_test()` says "use
  dist_test()" etc.; `match_dist_test('kruskal')` says "a test of alpha
  diversity values: use alpha_test()".
- **Wrapper shadowing** (new README row): `alpha_test()` takes `x`, `test`,
  `groups`, `data`, `formula`, so a method must not take an argument named
  `test` or any prefix of `test`, `groups`, `data`, `formula` other than
  the pass-through ones (`t`, `te`, `g`, `gr`, `d`, `da`, `f`, `fo`, ...).
  `alpha_cor()`'s `method` is allowed (the selector is `test`, as in
  `dist_test()`). Extend `test-wrapper_args.r`.
- **Arguments:** reuse `groups`, `data`, `formula`, `contrast`, `pairwise`,
  `p_adjust`, `conf_level`, `var_equal`, `by` (permanova's meaning),
  `method` (mantel's: the correlation), `cpus`. New: `posthoc` (which
  pairwise procedure follows Kruskal-Wallis). The first argument is `x`
  (glossary: a first argument of more than one kind, here a vector or a
  matrix); `alpha` is taken (the significance level elsewhere).
- Same names in other packages: none known.


## Design

### Signatures

```r
alpha_test(x, test, groups = NULL, data = NULL, formula = NULL, ...)

alpha_wilcoxon(
  x, groups, data = NULL, contrast = NULL, pairwise = FALSE,
  p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() )

alpha_ttest(
  x, groups, data = NULL, contrast = NULL, var_equal = FALSE,
  pairwise = FALSE, p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() )

alpha_kruskal(
  x, groups, data = NULL, pairwise = FALSE, posthoc = 'dunn',
  p_adjust = 'holm', cpus = n_cpus() )

alpha_lm(
  x, formula = NULL, data = NULL, groups = NULL, by = 'terms',
  pairwise = FALSE, p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() )

alpha_cor(x, groups, data = NULL, method = 'spearman', conf_level = 0.95,
          cpus = n_cpus())
```

### Input (shared helper `alpha_input()`)

- `x`: a numeric vector (one value per sample, named by sample), or a
  numeric matrix or data frame with samples in rows and one column per
  metric. Column names are the metric labels (`'1'`, `'2'`, ... when
  absent); a vector is one metric, labelled by `deparse(substitute(x))`
  only when that is a plain name, else `'x'`. Attributes are ignored, so
  `alpha_div_rarefied()` output and [hill_extrapolation.md](hill_extrapolation.md)'s
  `hill_standardize()` matrix work.
- Samples are matched to `data` by name when both are named, else by
  position: `test_group_values()` / `da_design()`, with messages naming
  `x` (their `ref` argument).
- **Non-finite values** (`NA`, `NaN`, `Inf`, which `chao1()` gives when a
  sample has no doubletons) are missing: each metric's test uses the
  samples where it is finite, and one warning per metric says how many were
  left out. Samples with `NA` in `groups` or a model variable are left out of
  every metric (as `lm()`'s `na.omit`), with a warning.
- All results use the internal codes for `NaN`: the kernels already skip
  `NaN` (the rclr path of `da_tests.c`).

### `groups`, `formula`, `contrast`, `pairwise`

- As `da_test()`: group tests take `groups` (+ `data`); `alpha_lm()` takes
  `formula` (+ `data`), with `groups` naming its term of interest (the one
  `pairwise` compares), and `groups` alone meaning `~ groups`. The wrapper
  turns a one-term `formula` into `groups` for group tests, and errors for
  more terms, as `da_test()` does.
- **Two-sample tests** (`alpha_wilcoxon`, `alpha_ttest`): with two groups,
  one row per metric. `contrast = c(a, b)` picks two of several groups (`b
  = NA` pools the rest, as `da_wilcoxon()`); with more than two groups and
  neither `contrast` nor `pairwise = TRUE`, an error says to use one of them
  or `alpha_kruskal()`. `pairwise = TRUE` tests every pair of levels (level
  order, `"a-b"`, as pairwise_tests.md), each on its two groups' samples,
  and adds `p_adjusted` across the pairs **of each metric**.
- **Omnibus tests** (`alpha_kruskal`, `alpha_lm`): the overall test is the
  table; `pairwise = TRUE` adds a `pairwise` attribute (a data frame, as
  the dist tests' `pairwise` field) with `p_adjusted` across each metric's
  pairs.
- `p_adjust` follows `pairwise_method()` (R/pairwise.r): Holm by default;
  giving it without `pairwise = TRUE` is an error. Adjustment is never
  across metrics or covariates; rbiom, which adjusts its whole table, calls
  `p.adjust()` on `p_value` itself. The docs say so.

### The tests (per metric; effects are group1 minus group2)

1. **`alpha_wilcoxon()`** = `wilcox.test(a, b, conf.int = TRUE,
   conf.level)` as of R 4.6.0, through `C_da_tests` (W, ties, medians; the
   exact tie-aware distribution already in `wilcox_exact_ties()`), with
   `norm = 'none'`. Columns: `metric, group1, group2, n1, n2, w, auc,
   median_diff, location_shift, ci_lower, ci_upper, p_value` (+
   `p_adjusted`). `location_shift` is the Hodges-Lehmann estimate: the
   median of the \eqn{n_1 n_2} differences. Its interval in the exact
   no-ties branch is the order-statistic interval from `qwilcox()`
   quantiles (Hollander & Wolfe). ✱ In R's other branches (normal
   approximation; ties under R 4.6's exact conditional test), R documents
   only that the interval and estimate come from inverting the test; settle
   the rule from `wilcox.test()` outputs (as da_test.md did for ties), and
   say in the docs where mieco's estimate is the plain median of
   differences. Differences: O(\eqn{n_1 n_2}) memory per thread; above
   \eqn{10^7}, use a selection algorithm.
2. **`alpha_ttest()`** = `t.test(a, b, var.equal, conf.level)`, from
   `C_da_tests` (means, variances by R's algorithms) and `da_two_sample()`'s
   arithmetic. Columns: `metric, group1, group2, n1, n2, mean1, mean2, diff,
   ci_lower, ci_upper, t, dof, cohen_d, p_value` (+ `p_adjusted`).
   `cohen_d` = `diff` / the pooled SD (\eqn{n_1 + n_2 - 2} denominator), as
   rbiom's `.effect.size`.
3. **`alpha_kruskal()`** = `kruskal.test()` (= scipy's
   `mstats.kruskalwallis`, which q2 uses): \eqn{H = \frac{12}{N(N+1)}\sum
   R_j^2/n_j - 3(N+1)}, divided by \eqn{1 - \sum(t^3 - t)/(N^3 - N)};
   \eqn{\chi^2_{k-1}} p. Columns: `metric, n, n_groups, h, dof,
   epsilon_squared, p_value`; `epsilon_squared` = \eqn{H (N + 1)/(N^2 -
   1)} (Tomczak & Tomczak 2014). Pairwise, `posthoc`:
   - `'dunn'` (default): Dunn (1964) on the overall ranks,
     \eqn{z = (\bar R_a - \bar R_b) / \sqrt{(N(N+1)/12 - \sum(t^3 -
     t)/(12(N-1)))(1/n_a + 1/n_b)}}, two-sided normal p (scikit-posthocs'
     `posthoc_dunn()`, FSA's `dunnTest()`; dunn.test reports one-sided
     \eqn{P(Z \ge |z|)} unless `altp = TRUE`, its docs say). Columns `metric,
     group1, group2, n1, n2, mean_rank1, mean_rank2, z, p_value, p_adjusted`.
   - `'kruskal'`: Kruskal-Wallis rerun on each pair's samples, q2-diversity's
     `alpha-group-significance` (which adjusts with BH; mieco's default
     stays Holm). Columns `..., h, p_value, p_adjusted`.
   - **Ask the user** which is the default: Dunn is the textbook follow-up
     and what papers cite ("Kruskal-Wallis with Dunn's post hoc test");
     subset-and-rerun is q2's and mieco's own rule for the dist tests.
4. **`alpha_lm()`**: OLS per metric through `src/feature_lm.c` (its QR
   handles each metric's own rows, `NaN` = missing). `by`, as `permanova()`:
   - `'terms'` (default): sequential F-tests, `anova(lm())`. From Q'y
     (`flm_fit()`): each term's sum of squares is the sum of its pivoted
     columns' squared effects. Columns `metric, term, df, sum_sq, mean_sq,
     f, den_df, p_value`, plus a `Residuals` row per metric as `anova()`.
   - `'margin'`: `drop1(lm(), test = 'F')` for the terms `drop.scope()`
     allows (refit without each).
   - `'overall'`: `summary(lm())`'s F-statistic.
   - `'onedf'`: each coefficient's t-test, `summary(lm())$coefficients` and
     `confint()`: `metric, covariate, estimate, se, t, dof, ci_lower,
     ci_upper, p_value` (as `da_lm()`).

   Attributes `r_squared`, `adj_r_squared` (per metric). `pairwise = TRUE`:
   every pair of `groups`' levels as a contrast of **one** fitted model (as
   `emmeans::pairs(emmeans(fit, ~ g), adjust = 'none')`: with treatment
   coding, \eqn{L b} with \eqn{L} picking the two levels' coefficients),
   SE \eqn{\sqrt{L V L'}}, residual df. Requires that `groups` is a
   categorical term with no interaction in `formula` (error otherwise; see
   later steps for `at`). **Ask the user:** rbiom refits a model per pair;
   emmeans (and this plan) use the full model, so covariates and other
   groups inform the residual variance.
5. **Mixed model:** `formula` with one `(1 | id)` (parsed by
   `linda_random()`; move it to `R/da_design.r` as a shared
   `formula_random()`), fitted per metric by `C_feature_lmm` (REML, exact
   optimum, Satterthwaite df per coefficient). `by = 'onedf'` comes free.
   `'margin'` and `pairwise` need **contrasts**: add `lmm_contrast()` to
   `src/feature_lmm.c` returning \eqn{L b}, \eqn{L V L'} and the gradient
   of \eqn{L V L'} in \eqn{(\theta, \sigma)} (the same analytic
   derivatives as the per-coefficient df). One row: Satterthwaite's df.
   Several rows (an F-test): Fai & Cornelius (1996) as lmerTest documents
   it (Kuznetsova et al. 2017): eigen-decompose \eqn{L V L'}, a
   Satterthwaite df \eqn{\nu_k} per eigen-direction, \eqn{E = \sum
   \nu_k/(\nu_k - 2)} over \eqn{\nu_k > 2}, denominator df \eqn{2E/(E - q)}
   (✱ the rule when \eqn{E \le q}: settle from lmerTest outputs).
   `by = 'margin'` = lmerTest's `drop1()`; `by = 'terms'` (lmerTest's type I)
   and `'overall'` are an error for mixed models in the first version.
   Attributes `random`, `random_sd`, `resid_sd` (per metric), as `linda()`.
   A singular fit (random variance 0) gives the fixed-effects fit, as
   `linda()`.
6. **`alpha_cor()`** = `cor.test(x, y, method, exact = FALSE, conf.level)`
   per metric, with `method` `'spearman'` (default, q2's) or `'pearson'`:
   `metric, n, estimate, statistic, dof, ci_lower, ci_upper, p_value`
   (Pearson's Fisher-z interval; Spearman's p from the t approximation,
   which is scipy's `spearmanr` and so q2's). R's exact Spearman p (AS 89)
   is a later step, written from Best & Roberts (1975).

### C, threads, determinism

- **Ranks by group:** a small kernel beside `C_da_tests` (or a new mode
  of it): per metric, average ranks by exact equality, each group's rank
  sum and size, and the ties' \eqn{\sum(t^3 - t)}. Kruskal-Wallis and Dunn
  come from these; pairwise Wilcoxon reruns `C_da_tests` on each pair's
  samples (its own ranks).
- **Threads over metrics** (and over pairs for the pairwise reruns), each
  task's sums in a fixed order: results identical for any `cpus`. With few
  metrics this is cheap anyway; the C matters for large tables (e.g.
  10,000 samples, many pairs, the Hodges-Lehmann differences).
- p-values (`pwilcox`, `pt`, `pf`, `pchisq`, `pnorm`) on the main thread, as
  `da_tests.c` does.
- No randomness: no `seed`.

### Result

`c('mieco_alpha_<test>', 'data.frame')`, rows in metric order (then
pairs in level order, or terms in formula order). Attributes: `method`
(the function's id), `p_adjust` (when `pairwise`), `conf_level` where
intervals are given, `var_equal`, `posthoc`, `by`, `formula`, `groups`,
`pairwise` (the post-hoc table, omnibus tests), `r_squared`,
`adj_r_squared`, and the mixed-model ones above. Printing:
`print_table_result` with a `print_df_label()` header from the registry
name ("Kruskal-Wallis Test"); the `pairwise` attribute prints after the
main table with "Pairwise comparisons (p-values adjusted by Holm's
method):", as `print.mieco_test()` does.


## Reference implementations

- **Base R** (`stats`): `wilcox.test`, `t.test`, `kruskal.test`, `lm`,
  `anova`, `drop1`, `confint`, `cor.test`, `p.adjust`. Called directly in
  the tests (as da_test.md's tests do). R ≥ 4.6.0 for tied Wilcoxon
  p-values; older R through `da_tests.c`'s own count (as `da_wilcoxon()`'s
  tests do).
- **Dunn:** scikit-posthocs 0.18.0 (PyPI; MIT, "Copyright (c) 2026 Maksim
  Terpilovskii", LICENSE read), `posthoc_dunn()` in
  `src/scikit_posthocs/_posthocs.py` (read 2026-11-20): ties from the
  overall ranks, \eqn{\sum(t^3 - t)/(12(N-1))}, two-sided p. Only the
  formula is used (Dunn 1964), so no notice is needed; cite it.
  Output-only (GPL): dunn.test 1.4.2 (GPL-2; `altp = TRUE`), FSA 0.10.1
  (GPL ≥ 2; `dunnTest(method = 'none')`).
- **q2-diversity** (github.com/qiime2/q2-diversity, dev; BSD-3, "Copyright
  (c) 2016-2026, QIIME 2 development team"; `_alpha/_visualizer.py` read
  2026-11-20): `alpha_group_significance()` runs
  `scipy.stats.mstats.kruskalwallis` over all groups and on each pair,
  then `multipletests(method = 'fdr_bh')` over the pairs;
  `alpha_correlation()` runs `scipy.stats.spearmanr` / `pearsonr`. Approach
  only, nothing ported.
- **Mixed models, contrasts (GPL, output-only):** lme4 2.1-0, lmerTest
  3.2-1 (`summary()`, `drop1()`, `contest()`, `anova(type = 2)`), emmeans
  2.0.4 (`pairs(emmeans(fit, ~ g, lmer.df = 'satterthwaite'), adjust =
  'none')`; its default for `lmer` is Kenward-Roger, so set it). All
  versions from their CRAN `DESCRIPTION` (2026-11-20).
- **rbiom** 3.1.0 (MIT; the user's own): `adiv_stats()`'s documented
  outputs are the target for what rbiom needs; nothing to port.
- **Fixtures:** `data-raw/expected/alpha_test.r` (dunn.test, FSA, lme4,
  lmerTest, emmeans) and `alpha_test.py` (scikit-posthocs; q2's calls
  replayed with scipy and statsmodels), text under
  `data-raw/expected/alpha_test/`, into `tests/full/expected/alpha_test.rds`.
  Data: `ex_counts`-derived Shannon / observed / Pielou for 3–4 groups with
  ties; a repeated-measures design (15 subjects × 2–3 visits, unbalanced,
  one singular-fit metric).


## Plotting

Follows [README.md](README.md) § "Result attributes and plots". The input
`x` has no title, so these results set no `display`.

- `plot(res, metric = NULL)`: for a pairwise or two-sample result, a forest
  plot of each pair's effect (`location_shift`, `diff`, a contrast's
  `estimate`) with its interval, pairs labelled "a-b", significant ones
  (`p_adjusted`, else `p_value`, ≤ 0.05) highlighted; for Dunn, the `z`
  values. One metric per plot (default the first).
- Title: the registry name, " of " and the metric's `METRICS` display name
  when the metric label is a `METRICS` id ("Kruskal-Wallis Test of
  Shannon Diversity Index"), else the label as given.
- Reads: `conf_level` (interval label), `p_adjust` (legend), the effect and
  CI columns. No recomputation.
- Box or strip plots of the values by group need the values, which results
  don't keep; rbiom draws those. A later `plot()` could take `x` and
  `groups` again, as `plot(ord, groups, data)` does, if asked for.


## Tests (`tests/full/{build,validation}/test-alpha_test.r`)

- Each test equals base R per metric at 1e-12: Wilcoxon (exact without
  ties, n 5 vs 6; normal, 60 vs 60; ties), the Hodges-Lehmann estimate and
  exact interval; t-test (Welch and Student, `cohen_d` by hand);
  Kruskal-Wallis with ties; `lm` for every `by` with a 3-level factor, a
  numeric covariate and an interaction; `cor.test(exact = FALSE)` both
  methods.
- Dunn equals scikit-posthocs and FSA at 1e-12, dunn.test (`altp = TRUE`)
  too; `posthoc = 'kruskal'` equals q2's replayed pairwise H and p.
- Mixed model: coefficients, SEs, Satterthwaite df, `drop1()` F and df, and
  emmeans pairwise contrasts against the fixtures at about 1e-6 (as
  `linda()`: lme4 stops short of the optimum); a singular fit; unbalanced
  subjects.
- Matrix input = column-by-column vector calls (`identical()`); a data
  frame works; non-finite values are left out per metric, with the
  warning.
- `alpha_test(x, id, ...)` is `identical()` to the direct call for every
  registered test; one-term `formula` → `groups`; multi-term `formula` to a
  group test errors; aliases match; redirects from `dist_test()` and back.
- Errors: more than two groups without `contrast` or `pairwise`; `p_adjust`
  without `pairwise`; `pairwise` with an interacting or numeric `groups`;
  numeric `groups` for a categorical test and the reverse (via
  `test_group_type()`); a group with one sample (t-test `NaN`, warning, as
  `da_ttest()`); unknown `posthoc`, `by`, `method`.
- `identical()` for `cpus` 1, 2 and 4.
- Smoke: one line per export (`alpha_test`, `list_alpha_tests`,
  `match_alpha_test`, and the five tests).


## Docs

- One Rd page for the wrapper (`alpha_test`, with the test table, the
  `groups` / `formula` convention, the alias note) and one shared page
  for the five tests, as `da_wilcoxon()`'s. Explain which test for which
  design: Wilcoxon / Kruskal-Wallis for groups without covariates;
  `alpha_lm()` for covariates; `(1 | subject)` for repeated measures (the
  most common error in alpha statistics is treating repeated samples as
  independent); that alpha diversity depends on depth, so test rarefied
  (`alpha_div_rarefied()`) or coverage-standardized
  ([hill_extrapolation.md](hill_extrapolation.md)'s `hill_standardize()`)
  values, or add log depth as a covariate.
- "Differences from ...": dunn.test's one-sided default; q2's BH default;
  emmeans' Kenward-Roger default for `lmer`; rbiom's whole-table
  adjustment.
- `vignettes/stat_tests.Rmd` (or `adiv.Rmd`): a short "Testing alpha
  diversity" section. pkgdown: Hypothesis Tests. NEWS; NAMESPACE.
- parameter_names.md §1: `posthoc` (new); `x` gains the meaning "alpha
  values: a vector, or a matrix with a column per metric".


## Later steps (not in the first version)

- **Paired and one-sample tests** (rbiom's "mean compared with `mu`";
  paired tests scheduled as item 98, [paired_stratified_tests.md](paired_stratified_tests.md)):
  `subjects` (glossary, planned for `ctf()`) for the signed-rank test and
  the paired t-test, and `mu`.
- **`alternative`** (glossary) on the two-sample tests and `alpha_lm()`'s
  coefficients (rbiom's `alt`). `alpha_lm()`: done in D5 (below), with `mu`.
- **`at` and `trend`** (done in D5, below) on `alpha_lm()`, for what rbiom gets from emmeans:
  group differences at given values of a numeric covariate when it
  interacts with `groups` (`emmeans(fit, ~ g, at = )`), and slopes of a
  numeric term per group and their differences (`emtrends()`); both are
  contrasts \eqn{L b} on the same engine (and `lmm_contrast()` for mixed
  models).
- Exact Spearman p-values (Best & Roberts 1975, AS 89); the stratified (van
  Elteren) Wilcoxon, shared with `da_wilcoxon()`.
- The ranks-by-group kernel could serve a `da_kruskal()`.


## Open questions for the user

1. Shared names and aliases between `DA_TESTS` and `ALPHA_TESTS` (above).
2. Kruskal-Wallis post hoc default: Dunn or q2's rerun per pair.
3. `alpha_lm(pairwise = TRUE)`: contrasts of one model (emmeans) or a model
   per pair (rbiom today).


## References

- Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of the American Statistical Association*, 47, 583–621. doi:10.1080/01621459.1952.10483441
- Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241–252. doi:10.1080/00401706.1964.10490181
- Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.). Wiley. (Hodges-Lehmann estimate and interval)
- Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in Sport Sciences*, 21, 19–25.
- Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using lme4. *Journal of Statistical Software*, 67(1), 1–48. doi:10.18637/jss.v067.i01
- Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear mixed effects models. *Journal of Statistical Software*, 82(13), 1–26. doi:10.18637/jss.v082.i13
- Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of Statistical Computation and Simulation*, 54, 363–378. doi:10.1080/00949659608811740
- Best, D. J., & Roberts, D. E. (1975). Algorithm AS 89: the upper tail probabilities of Spearman's rho. *Applied Statistics*, 24, 377–379. doi:10.2307/2347111
- Bolyen, E., et al. (2019). Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 37, 852–857. doi:10.1038/s41587-019-0209-9


## Decisions made while implementing (2026-11-28)

The user's answers to the upfront questions:

- **Shared names with `DA_TESTS`: allowed.** `ALPHA_TESTS` keeps the
  classical tests' names and aliases (`wilcoxon`, `ttest`, `welch`, `lm`,
  `ols`, "Wilcoxon Rank-Sum Test", "Welch t-test", "Linear Model", ...);
  each matcher looks in its own registry first. README's alias rule records
  the exception, and the alias-check loop includes `ALPHA_TESTS`. The test
  checks that the shared set is exactly those names, and that no other
  registry (`METRICS`, `ORDINATIONS`, `COUNT_ORDS`, `DIST_TESTS`,
  `ZERO_REPLACEMENTS`) shares any.
- **Kruskal-Wallis post hoc default: Dunn** (`posthoc = 'dunn'`);
  `'kruskal'` reruns the test on each pair (q2-diversity's).
- **`alpha_lm(pairwise = TRUE)`: contrasts of the one model**, as
  emmeans' `pairs()` (Satterthwaite df for mixed models).
- **Plots: boxplots with brackets by default, and a forest plot.** The
  result keeps the values it tested (attribute `values`: `x`, the matrix
  of values as tested, `groups`, `name`), so that `plot()` draws boxplots
  of a metric by group (each sample a point, spread by rank, no random
  jitter) with brackets between the compared pairs labelled by their
  (adjusted) p-values (all pairs up to 10, else those at 0.05 or less);
  `type = 'forest'` draws the pairs' effects and intervals (Dunn's z for
  Kruskal-Wallis); `type = 'scatter'` the values against a numeric
  variable (`alpha_cor()`, and `alpha_lm()` with a numeric term of
  interest). Subtitles give the omnibus test (H, the term's F, rho).

Not asked (the brief said the design is consistent with the user's rule):
`alpha_div()` is unchanged; `x` is a vector or a matrix / data frame with a
column per metric, and the result's shape follows `x`'s columns.

Made while implementing:

- **Files:** `R/alpha_test.r` (registry, wrapper, `list_` / `match_`),
  `R/alpha_tests.r` (the five tests, printing), `R/plot_alpha.r`,
  `src/alpha_tests.c` (kernels: ranks by group, Hodges-Lehmann order
  statistics, OLS per metric, REML per metric, correlations). Wilcoxon's
  W, ties, medians and exact p, and the t-test's means and variances, come
  from `C_da_tests` on the values matrix with `norm = 'none'` (NaN =
  missing). `da_two_sample()`'s p-value and t-test arithmetic moved into
  `da_wilcox_p()` and `da_ttest_values()` (R/da_tests.r), shared.
  `linda_random()` / `linda_formula()` became `formula_random()` /
  `formula_with_random()` in `R/da_design.r` (linda, dirmult_lm, maaslin3
  updated). `lmm_fit_ext()` in `src/feature_lmm.c` also returns dV/dθ and
  2 Hess⁻¹ (`lmm_fit()` calls it), for contrasts' Satterthwaite df.
- **Wrapper:** `alpha_test(x, test, groups = NULL, data = NULL, formula =
  NULL, ...)`. It evaluates the test's call with `x`'s own expression, so a
  vector is labelled by its variable name and `alpha_test(x, id, ...)` is
  `identical()` to the direct call. Group tests: a one-variable formula
  becomes `groups`; both or a multi-term formula is an error; `groups`'
  type is checked against the registry (`test_group_type()` gained a
  `lister` argument). Redirects: `match_alpha_test()` sends distance, DA
  (non-shared), ordination names to their wrappers, and metric names to
  `alpha_div()`; `match_da_test('kruskal')` and `match_dist_test('kruskal')`
  say "use alpha_test()"; `match_dist_test('wilcoxon')` names both
  `da_test()` and `alpha_test()`.
- **Input:** a numeric vector, matrix or data frame (all-numeric columns);
  attributes ignored (`hill_standardize()`, `alpha_div_rarefied()` work).
  Metric labels: column names, else `'1'`, `'2'`, ...; a vector's: its
  variable name, else `'x'`. Non-finite values are NaN, left out of their
  metric, one warning per metric. NA in `groups` or a model variable: the
  samples are left out of every metric, one warning. Duplicate sample
  names are an error.
- **Two-sample tests:** without `contrast`, exactly two groups are
  compared (first level minus second); more groups is an error naming
  `contrast`, `pairwise = TRUE` and `alpha_kruskal()`. `contrast` and
  `pairwise` together is an error. A pooled reference has `group2 = NA`.
  Welch's test with a one-sample group warns once per group.
- **Hodges-Lehmann (✱ settled from outputs).** Estimate: the median of the
  n1 n2 differences (R's `median()`, so matches `wilcox.test()` exactly in
  its exact branch). Interval: in the exact no-ties branch, order
  statistics `qwilcox(α/2)` and `N + 1 -` that (verified on 300 random
  cases, exact equality). Otherwise (normal branch, and ties): the
  continuity-corrected normal test's acceptance region, solved exactly:
  lower = the `ceiling(N/2 - z σ - 0.5)`-th difference, upper = the `N + 1
  -` that, with σ corrected for the ties *within* each group (the only ties
  at a generic shift); R finds these with `uniroot()` (about 1e-4 off;
  194/200 random cases land on the same order statistic, the rest on a
  neighbour within uniroot's tolerance). R ≥ 4.6.0 inverts the exact test
  given the ties for small tied groups (its interval can differ; its rule
  depends on the shift's own tie pattern and wasn't reproduced exactly; an
  inversion of the shifted exact test matched 150/150 lower and 146/150
  upper ends) — documented as a difference. When no interval reaches the
  level (`qwilcox()` gives 0, or the normal rule's rank is below 1) the
  interval is (-Inf, Inf), as R 4.6.0 (R 4.3 gave the range with a
  warning). Order statistics are selected in C without forming the
  differences (rows of the sorted difference matrix, weighted median of
  the rows' middle candidates, counts by two pointers): O((n1 + n2) log N)
  memory-free, so 5,000 vs 5,000 needs no 200 MB buffer.
- **Kruskal-Wallis:** groups without values for a metric drop out of it
  (`n_groups`, `dof` per metric); all-tied values give NaN. Dunn's z is
  group1 minus group2; scikit-posthocs, FSA and dunn.test (`altp = TRUE`)
  agree to 2e-15.
- **`alpha_lm()`:** `by = 'terms'` (default) has a `Residuals` row per
  metric, as `anova()`; terms with no estimable column keep a row with
  `sum_sq` NaN (anova drops them). `'margin'` refits without each
  `drop.scope()` term (exactly `drop1()`). `'overall'` uses the effects
  (Q'y) for the model sum of squares. `r_squared`, `adj_r_squared` per
  metric for linear models. **Mixed models:** `by` defaults to `'margin'`
  when it isn't given (the plan's `'terms'` default would always error);
  `'terms'` / `'overall'` given explicitly are errors. Columns of
  `'margin'` for mixed models follow lmerTest's table: `sum_sq` and
  `mean_sq` are F × σ² × q and F × σ². Requirements as `linda()` (≥ 2
  subjects, fewer than samples, full-rank design), plus: the random
  intercept must not be confounded with the fixed effects (subject
  indicators in the span of the design; the REML criterion is then flat in
  θ, and lme4 and mieco stop at arbitrary θ) — an error.
- **Fai & Cornelius (✱ settled from lmerTest outputs):** the nu_k of the
  eigen-directions of L V L'; if they are all equal (within 1e-6), that
  value (a balanced between-subject factor); else if any nu_k ≤ 2, the
  denominator df is 2 (lmerTest gives 2 even when E > q there; checked on
  q = 2 and q = 3); else 2E / (E - q). A random sweep of 377 designs
  matched lmerTest's `drop1()` (F and DenDF) to 1.5e-5, except 14
  confounded designs (now an error) and one where lme4 stopped short (F =
  0.0016, 1.2e-3).
- **`alpha_cor()`:** `statistic` is R's (Pearson's t, Spearman's S);
  Spearman's p from the t approximation of ρ recomputed from S, as
  `cor.test(exact = FALSE)`; Spearman has no interval (NaN). Its
  correlation is in attribute `correlation` (`method` stays the id).
  Fewer than 3 values: NaN; Pearson's interval needs 4.
- **Printing:** `print()` shows the table, then for Kruskal-Wallis and
  linear models the `pairwise` table under "Dunn's tests" / "Kruskal-Wallis
  tests of each pair" / "Pairwise contrasts" with the adjustment named. The
  header is the registry name, with "Linear Mixed Model", the `by` type,
  "Student's t-test", "Spearman's rank correlation" where they apply. The
  print methods live in R/alpha_tests.r (no edit to R/print.r).
- **Credit:** q2-diversity's approach (nothing ported) is added to the
  QIIME 2 development team's `Authors@R` comment; scikit-posthocs, FSA,
  dunn.test, lmerTest and emmeans are cited in the docs (no code read or
  ported; GPL ones output-only), so no `inst/COPYRIGHTS` stanza.
- **Docs:** one page for the wrapper, one for `list_` / `match_`, one shared
  page for the five tests, one for the plots; pkgdown: Hypothesis Tests and
  Plotting; a "Testing Alpha Diversity" section in `vignette("adiv")`;
  NEWS; README row "Alpha diversity tests".
- **Fixtures:** `data-raw/expected/alpha_test.r` (three steps: inputs,
  Python, references) and `alpha_test.py` → `tests/full/expected/
  alpha_test.rds` (dunn.test 1.4.3, FSA 0.10.2, lme4 2.1.0, lmerTest
  3.2.1, emmeans 2.0.5; scikit-posthocs 0.18.0, SciPy 1.18.1, statsmodels
  0.15.0).


## Outcome (from the implementing session's final report)

**Item 48, done 2026-11-28.** Commit `810c57a` (work); this tick in a
second commit.

- Tests: 657 in test-alpha_test.r on R 4.6.2 (653 on R 4.3.3, which skips
  the R >= 4.6 comparisons), plus 10 smoke tests. Full suite: R 4.3.3 at
  home 40,027 and CRAN mode 562; R 4.6.2 at home 40,031; all ok (baseline
  39,354 / 547 on R 4.3.3). `R CMD check --no-manual --ignore-vignettes`:
  1 NOTE (installed size, as before).
- Reference comparisons (largest differences): `wilcox.test()` exact
  branch identical (W, estimate, interval), p 1e-15; normal branch p
  1e-15, estimate and interval within R's `uniroot()` tolerance (about
  1e-4); `t.test()`, `kruskal.test()`, `cor.test(exact = FALSE)` about
  1e-15; `lm()` / `anova()` / `drop1()` / `summary()` / `confint()`
  < 1e-10; Dunn vs dunn.test, FSA and scikit-posthocs 2e-15; q2's
  pairwise H, p and BH 6e-14; SciPy's spearmanr / pearsonr 1e-15;
  lmerTest coefficients, SEs, Satterthwaite df 1e-7 (singular fit 1e-11),
  drop1 F / DenDF 2e-7, emmeans pairs 1e-7 (CI 1e-6 near zero) — lme4
  stops short of the optimum; Fai-Cornelius ddf matched lmerTest on 362
  of 363 identifiable random designs (the last 1.2e-3, lme4's stopping).
- Results identical for cpus 1, 2, 4. Speed: Wilcoxon with Hodges-Lehmann
  intervals, 10,000 samples x 3 metrics, 0.1 s (base R 1.3 s); a mixed
  model on 10,000 samples x 50 metrics, 0.37 s on 1 thread.
- Open: R >= 4.6's interval for small tied groups (exact inversion given
  the ties) isn't reproduced (documented); R's exact Spearman p-value,
  paired / one-sample tests, `alternative`, `at` / `trend` remain later
  steps.


## Curves over time with `ns()` (D2, 2026-12-02)

The user's decision for this round of work (the rbiom statistics gaps,
items D1–D6): no GAM in C; curves are natural splines, `splines::ns()`,
inside `alpha_lm()`'s linear and mixed models. They already worked
through `da_design()`'s `model.frame()` / `model.matrix()`; D2 documented
and tested them.

- **Docs:** `formula` points to a "Curves over time" section of
  `?alpha_lm` (plain words: what a natural spline is, `+` versus `*`,
  test the spline term as a whole, keep df at 2 to 4 with few subjects,
  `splines::` or `library(splines)`), and an example with a random
  intercept.
- **Knots (behaviour as it was, now documented):** one design serves
  every metric, so the knots are placed once, on the samples tested.
  Two consequences, both differences from `lm()`: a metric with its own
  missing values keeps the shared knots (`lm()` would place them on that
  metric's samples); samples dropped for missing metadata are dropped
  before the knots are placed (`lm()`'s `model.frame()` places them, then
  `na.omit` drops the rows). The tests give `lm()` the knots explicitly
  for the first, and the complete rows for the second.
- **Fixtures:** `data-raw/expected/alpha_curves.r` →
  `tests/full/expected/alpha_curves.rds` (12 subjects in 2 groups, 4–6
  visits over 28 days, three metrics, one with missing values; lme4
  2.1.0, lmerTest 3.2.1, emmeans 2.0.4): `summary()`, `drop1()`, theta,
  sigma for `~ group * ns(day, 3) + (1 | subject)` and `~ group +
  ns(day, 3) + (1 | subject)`, and emmeans' `pairs()` for the second.
  `tests/full/{build,validation}/test-alpha_curves.r` (240 tests): every `by` against
  `lm()` / `anova()` / `drop1()` / `summary()` / `confint()` at 1e-10;
  lmerTest and emmeans at 1e-6 (lme4's stopping); string formulas; `df =`
  and `knots =`; the `ns` not-found error; `pairwise` and `term`
  errors; `cpus` 1, 2, 4 identical.


## Whole-curve test, `by = 'joint'` (D3, 2026-12-02)

One p-value for "do the groups' curves differ at all": the term of
interest and every term that contains it, tested together.

The user's choices (asked with the evidence below):

- **The test: an F-test**, not the likelihood-ratio test that `anova(m0,
  m1)` of two `lmer()` fits runs. Linear models: the model refitted
  without the tested columns, exactly `anova(lm0, lm1)`. Mixed models:
  `lmm_ftest()` on those coefficients (Satterthwaite for one, Fai &
  Cornelius for several), exactly lmerTest's `contest(fit, L, joint =
  TRUE)`; the brief said "check against anova() of the nested lmerTest
  models", which is the likelihood-ratio test, and the user chose the
  F-test after seeing its false positives.
- **The argument: `by = 'joint'`**, a fifth value of `by` (not `'term'`,
  one letter from the default `'terms'`). Without `term`, the first term
  of `formula` is tested. Mixed models take `'margin'` (default),
  `'joint'`, `'onedf'`.
- **The row label: the terms tested**, `"group + group:splines::ns(day,
  3)"`. One row per metric, with the `'margin'` columns (`term`, `df`,
  `sum_sq`, `mean_sq`, `f`, `den_df`, `p_value`).

Made while implementing:

- "Contains": term j contains the term of interest when every variable
  of the latter (its column of `attr(terms, 'factors')`) is in term j. A
  term in no interaction is its own `'margin'` test.
- `'margin'` and `'joint'` share one helper, `drop_test()`, in
  `alpha_lm_fit()`. The print header says "joint F-test of a term and
  its interactions"; the box plot's subtitle gives the joint F and p.
- **Fixtures:** `data-raw/expected/alpha_curves.r` adds, for `~ group *
  ns(day, 3) + (1 | subject)`, `contest(joint = TRUE)` of the `group`
  coefficients and of the `ns(day)` coefficients. Tests: anova() of
  nested `lm()` models at 1e-10 (two groups; three groups with a
  covariate; the first term by default), lmerTest at 1e-6, printing,
  plots, errors, `cpus` 1, 2, 4 identical (72 new tests; 312 in the
  file).

**Simulation** (`data-raw/simulations/alpha_curves.r`, results in
`alpha_curves.txt`): S subjects in two groups, days 0, 3, 7, 14, 21, 28,
one shared curve (so every "difference" is a false positive), a random
intercept per subject (SD 0.6), noise SD 0.4; in "slopes" each subject
also has a random slope (SD 0.6 over 28 days) that the model leaves out.
10,000 studies per row (likelihood ratio: 2,000); Monte Carlo SE near
5%: 0.2% (0.5%).

| Scenario | Subjects | `by = 'joint'`, mixed | same, no `(1 \| subject)` | LRT, `anova(m0, m1)` |
|:--|--:|--:|--:|--:|
| intercepts | 6 | 5.3% | 21.0% | 12.6% |
| intercepts | 12 | 5.6% | 18.3% | 8.5% |
| slopes | 6 | 8.7% | 22.2% | 19.2% |
| slopes | 12 | 9.0% | 19.2% | 12.3% |

An earlier run on lmerTest itself (2,000 studies) gave 4.8% / 5.5% for
the Satterthwaite F-test and 5.4% / 5.5% with Kenward-Roger's degrees of
freedom, so Satterthwaite's are kept. The "slopes" rows are D6's case:
subjects with trajectories of their own need random slopes.


## Model means, slopes and pairs: `at`, `trend`, `mu`, `cohen_d` (D5, 2026-12-02)

What rbiom gets from emmeans (`R/stats_emmeans.r`, `R/stats_table.r`):
a mean or a slope against `mu`, one- or two-sided (`alt`); pairwise
differences with `eff_size()`; pairs at a point on the x-axis, and
differences of slopes there. All are contrasts \(L b\) of the one fitted
model, so `alpha_lm()` computes them in R from the kernels' coefficients,
covariances and (mixed models) Satterthwaite's derivatives, in
`R/lm_grid.r`.

The user's choices (asked 2026-12-02):

- **`at` is where the comparison is made on the x-axis**: a numeric
  vector of positions, default the median of the x-axis values. The
  user's preference for finding the x-axis, "inferred from the
  interaction", with the list form left to my judgement: both are
  accepted. Order: the names of a list `at = list(day = c(7, 28))`;
  `trend`'s variable; `groups` itself if numeric; the one numeric variable
  `groups` interacts with; the formula's only numeric variable besides
  `groups`. Several candidates with a numeric `at` is an error asking for
  the list form. A list may also fix categorical variables (`diet =
  'high'`), and several values of each make a grid (every combination).
- **`trend = 'day'` plus a `means` table.** `trend` names the variable to
  take slopes along. Whenever `pairwise`, `at` or `trend` is used, the
  `means` attribute lists each level's model mean (or slope) at each grid
  point, tested against `mu`; without categorical `groups`, the one
  curve's. `trend` already means limma-trend (`limma(trend = TRUE)`); the
  user chose `trend = 'day'` here with both questions naming it, and the
  value's type keeps the two apart (`parameter_names.md` records both).
- **`cohen_d`**, alpha_ttest()'s name, in the pairs table before
  `p_value`: the difference over the residual standard deviation (mixed
  models: the residual's, not including the random intercept), as
  `eff_size(emm, sigma = sigma(fit), edf = ...)`'s point estimate.
- **`mu` and `alternative`** (t.test()'s names): on the coefficients
  (`by = 'onedf'`), the means and the pairs. One-sided tests get
  one-sided p-values and intervals. With F-tests only (no `'onedf'`, no
  `pairwise`, `at` or `trend`), a non-default `mu` or `alternative` is
  an error.

Made while implementing:

- **The reference grid** is emmeans': numeric variables not in the grid
  at their mean over the samples tested, categorical ones averaged with
  equal weights. Two departures: a numeric variable the comparison
  depends on (one `groups` interacts with; or `trend`'s variable when it
  enters through a function, such as `ns()`) defaults to its **median**
  (the user's default for `at`), where emmeans uses the mean; and a
  categorical variable `groups` interacts with must be fixed in `at`
  (error naming the list form), where emmeans averages over it with a
  note. Without an interaction, nothing changes: the pairs are the old
  ones (to rounding), with no grid column. The old error for `groups` in
  an interaction is gone.
- **New values of the variables** go through `model.frame(terms,
  newdata)` with the design's `terms` (now returned by `da_design()`),
  whose `predvars` keep `ns()`'s knots where the samples placed them.
- **Slopes** are Richardson's extrapolation of central differences with
  h = range / 1000: exact to rounding within a cubic piece of a spline
  and for polynomials up to degree 4. emtrends() uses a forward
  difference (h = range / 1000 by default), off by about h f''/2; the
  fixtures store emtrends() with h = 1e-6 and -1e-6, and the tests
  compare with their average (agreement about 1e-8, the fixtures'
  rounding). A straight line's slope doesn't depend on the position, so
  there is no grid column for it.
- **Tables:** `means`: `metric`, grid columns, `group` (categorical
  `groups`), `estimate`, `se`, `dof`, `t`, `ci_lower`, `ci_upper`,
  `p_value`. `pairwise`: `metric`, grid columns, `group1`, `group2`,
  `estimate`, `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`,
  `p_value`, `p_adjusted`. Rows by metric, then grid point, then level or
  pair; p-values adjusted within metric over every pair and grid point.
  Grid columns are named by their variable; a variable named like one of
  the tables' columns (`group`, `estimate`, ...) is an error. Attributes
  `mu` and `alternative` (only when not the defaults), `trend`, `means`.
- **Print:** "Model means" or "Slopes along day", and "Pairwise contrasts
  (of the slopes along day)", each with ", tested against 0.1 (less)"
  when not the defaults.
- **Plots:** the box plot draws no brackets for pairs at grid points or
  of slopes (they aren't differences between the boxes); the forest plot
  labels each pair with its grid point, `"ctrl - trt (day 7)"`, and says
  "slope" in the axis label.
- `da_lm()` doesn't take the new arguments (`lm_models()`'s `emm` is
  `NULL` for it).

Checks: `data-raw/expected/alpha_emmeans.r` →
`tests/full/expected/alpha_emmeans.rds` (alpha_curves' data with `diet`
and `age` added; lm() and lmerTest with emmeans 2.0.4): means and pairs
at the median day and at days 7 and 21 (also one-sided against 0.1 and
3), `eff_size()`, slopes at the median and at days 7 and 21 and their
pairs, straight-line slopes, a factor averaged over, a factor fixed by
`at`, one curve's means and slopes without groups.
`tests/full/{build,validation}/test-alpha_emmeans.r` (about 1,000 tests): linear models at
1e-10 (observed about 1e-15), mixed models at 1e-6 (observed about
1e-9), slopes of curves at 1e-7; the coefficients against `mu` (each
`alternative`) against summary() / confint() by hand; the old pairs;
`cohen_d` against `alpha_ttest(var_equal = TRUE)`; threads; printing;
plots; errors.

**Simulation** (`data-raw/simulations/alpha_emmeans.r`, results in
`alpha_emmeans.txt`): alpha_curves.r's studies (both groups share one
curve, so every difference is a false positive; "slopes" adds random
slopes the model leaves out), model `~ group * ns(day, 3) + (1 |
subject)`. 10,000 studies per row (Monte Carlo SE near 5%: 0.2%);
Kenward-Roger on the first 1,000 (SE 0.7%).

| Scenario | Subjects | day 7 | day 21 | either (Holm) | median day | day 7, one-sided | slope day 7 | slope, median | mean day 7 vs truth | day 7, no `(1 \| subject)` | slope day 7, no `(1 \| subject)` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| intercepts | 6 | 5.7% | 5.5% | 4.9% | 5.6% | 5.4% | 5.0% | 5.1% | 5.6% | 12.8% | 0.6% |
| intercepts | 12 | 5.1% | 5.0% | 4.1% | 4.9% | 5.1% | 5.2% | 4.8% | 4.9% | 10.4% | 0.1% |
| slopes | 6 | 4.1% | 7.1% | 4.9% | 4.4% | 4.1% | 5.9% | 4.0% | 4.4% | 9.4% | 0.7% |
| slopes | 12 | 4.0% | 7.4% | 5.0% | 4.6% | 4.1% | 5.4% | 3.5% | 3.9% | 8.3% | 0.4% |

On the same 1,000 studies, emmeans with Kenward-Roger's degrees of
freedom (its default for `lmer()`) gave exactly the rates of
Satterthwaite's (this balanced design makes them agree): 6.5%, 6.3%,
4.2%, 3.6% for day 7 and 5.5%, 5.6%, 4.9%, 5.9% for the slopes. Without
the random intercept, the pairs on a day are too often "significant"
(every sample counted as a different subject understates the
uncertainty of a between-subject difference), and the slopes almost
never (a within-subject change judged against between-subject noise).


## Random slopes (D6, 2026-12-02)

`(day | subject)`, `(day || subject)` and `(splines::ns(day, 2) |
subject)` in alpha_lm() and da_lm(), with Kenward-Roger's degrees of
freedom and the `random_effects` attribute: plan, the user's decisions,
what was built, checks and the simulation in `plans/random_slopes.md`.
`(1 | subject)` results are unchanged.
