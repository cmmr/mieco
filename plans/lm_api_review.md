# Review of the `*_lm()` interface: names and structure (2026-12-16)

**Asked by the owner** (via the supervisor, during item 128): have
`alpha_lm()`, `da_lm()` and the functions that share their interface
grown into the best names and structure? The package is in development,
so renames are possible. **Nothing is renamed in this session**: this is
for the owner to decide. Item 128's `statistic` is built as the owner
chose it; section 3 says whether that shape holds up (it does).

**Decided (the owner, 2026-12-16):** recommendations 1, 2 and 3 of
section 3 (`by = 'margin'` default, `da_lm()`'s means and pairs, the
attribute `term`), and the glossary row for `by`, as breaking changes
without deprecation (the package is unreleased). Item 130 of
[TODO.md](TODO.md); the decisions and how they were implemented are in
section 5. **Implemented 2026-12-16** (dadd58d, 66cbff1, 76b958b);
problems 1, 3, 4 and 5 of section 2 are closed, the others stand as
section 2 judged them.

Scope: `alpha_lm()`, `da_lm()`, `dirmult_lm()`, the `alpha_test()` and
`da_test()` wrappers' pass-through, the means and pairs options (computed
in `R/lm_grid.r`), and their result columns and attributes; compared with
the rest of mieco ([parameter_names.md](parameter_names.md)) and with what
R users know from `lm()`, `anova()`, `drop1()`, car, emmeans, lme4 and
lmerTest.


## 1. Inventory

### Arguments

| Argument | `alpha_lm()` | `da_lm()` | What it does | Applies when |
|:--|:--|:--|:--|:--|
| `x` / `counts` | values (vector, matrix, data frame) | count table (any input type) | the responses, one model per column | always |
| `formula` | `~ ...`, one random term `(1 \| s)`, `(f \| s)`, `(f \|\| s)`, `ns()` | same | the model | `formula` or `groups` |
| `data` | metadata | same | the variables | with `formula`, or `groups` as a name |
| `groups` | one variable: the model `~ groups` | same | shorthand for a one-variable model | without `formula` |
| `term` | term of interest | same | what plots show, `'joint'` tests, `pairwise` compares | with `formula` |
| `by` | `'terms'` (default; `'margin'` for mixed models when not given) | `'onedf'` (default) | which hypotheses the table holds (below) | always |
| `pairwise` | `FALSE` | — | pairs of `term`'s levels (emmeans `pairs()`) | categorical `term` |
| `at` | `NULL` | — | where means / pairs / slopes are taken (emmeans `at`) | with pairs, means or `trend` |
| `trend` | `NULL` | — | slopes along a numeric variable (`emtrends()`) | with a numeric variable |
| `mu`, `alternative` | `0`, `'two.sided'` | — | the null value and side of t (or z) tests | `by = 'onedf'`, pairs, `at`, `trend` |
| `p_adjust` | `'holm'`, over each metric's pairs | `'BH'`, over features per coefficient or term | multiplicity | `alpha_lm()`: with `pairwise`; `da_lm()`: always |
| `conf_level` | `0.95` | `0.95` | intervals | t / z tests |
| `alpha` | — | `0.05` | `reject = p_adjusted <= alpha` | always |
| `margin`, `norm`, `pseudocount`, `zeros` | — | as every DA method | the transformation | always |
| `statistic` (new) | `c('f', 'lrt', 'wald')` | same | F/t, likelihood ratio, or Wald chi-square / z | see matrix |
| `reml` | `TRUE` | `TRUE` | REML or ML fit | mixed models (no effect otherwise) |
| `cpus` | | | threads | always |

`dirmult_lm()` shares `counts, formula, data, groups, term` and
`margin, alpha, p_adjust, seed, cpus`, but has no `by`, `statistic`,
`reml`, `conf_level` or pairs: it is ALDEx3's model (one t-test per
coefficient over Monte Carlo draws, `se_type`), not a variant of
`da_lm()`. `linda()`, `maaslin2()`, `maaslin3()`, `ancombc2()`,
`deseq2()`, `limma()` share the same first five. The wrappers pass
`groups` (as `term` when `formula` is given), `data`, `given` (folded
into `formula`) and everything in `...`.

### `by`'s values

| `by` | table | `alpha_lm()` | `da_lm()` | linear | mixed | reference |
|:--|:--|:--|:--|:--|:--|:--|
| `'terms'` | a row per term, sequential (type I) | default for linear models | yes (no `Residuals` rows) | yes | `'lrt'` only | `anova()`; `anova(m0, ..., mk)` |
| `'margin'` | a row per droppable term | default for mixed | yes | yes | yes | `drop1()`; lmerTest `drop1()`; `car::Anova()` |
| `'joint'` | one row: `term` and every term containing it | yes | yes | yes | yes | `anova(m0, m1)`, `contest(joint = TRUE)` |
| `'overall'` | one row: the whole model | yes | yes | yes | `'lrt'`, `'wald'` only | `summary(lm)`'s F |
| `'onedf'` | a row per design column | yes | default | yes | yes | `summary()`; vegan `adonis2(by = 'onedf')` |
| `'random'` | likelihood ratio of the random term | yes | yes | no | yes | lmerTest `ranova()` |

### Valid combinations (after item 128)

| | `'f'` | `'lrt'` | `'wald'` |
|:--|:--|:--|:--|
| `terms` | linear only | all (ML fits) | linear only |
| `margin`, `joint` | all; random slopes only with `reml = TRUE` | all (ML fits) | all |
| `overall` | linear only | all | all |
| `onedf`, pairs, `at`, `trend` | all; random slopes only with REML | **refused** | all (z) |
| `random` | mixed | mixed (same table) | **refused** |

### Result columns and attributes

- F tables: `term, df, sum_sq, mean_sq, f, den_df, p_value`
  (`alpha_lm()`'s `'terms'` adds `Residuals` rows); `'overall'`: `df,
  den_df, f, p_value`.
- t tables (`'onedf'`, means, pairs): `estimate, se, t, dof, ci_lower,
  ci_upper, p_value` (+ `cohen_d` for pairs); `da_lm()` drops `dof` for
  linear models (an attribute).
- Wald: `term, df, chisq, p_value`; z tables: `z` for `t`, no `dof`.
- LR (`'lrt'` and `'random'`): `term, n_params, log_lik, aic, lrt, df,
  p_value`, `"<none>"` rows in `alpha_lm()` only.
- `da_lm()` adds `p_adjusted, reject`.
- Attributes: `formula`, `groups` (**the term of interest**), `by`,
  `statistic` (not `'f'`), `conf_level`, `p_adjust`, `mu`, `alternative`,
  `trend`, `means`, `pairwise`, per column `r_squared` / `adj_r_squared`
  or `random`, `random_sd` / `random_effects`, `resid_sd`, `reml`,
  `log_lik`, `n_params`, `aic`, `bic`; `da_lm()` also `design`, `dof`,
  `mean`.


## 2. Problems found

1. **`alpha_lm()`'s default `by` depends on the formula.** `'terms'`
   (type I) for a linear model, `'margin'` when a random term is added
   (and `'terms'` given explicitly is then an error). Adding `(1 |
   subject)` silently changes which hypotheses are tested, not just how.
   Type I tests "rarely test interesting hypotheses in unbalanced designs"
   (car's own documentation); `da_lm()`'s users pick `'margin'`, and the
   elephant article (which follows `step()`) uses `'margin'` throughout.
2. **`by` is doing three jobs**: which hypotheses about the fixed terms
   (`terms`/`margin`/`joint`/`overall`), the table's unit (terms or
   coefficients: `onedf`), and which part of the model (`random`). The
   third is the awkward one: `'random'` ignores `pairwise`, `statistic`
   (by necessity), has its own columns and is refused for linear models.
   It is still one table per call, as lmerTest's `ranova()` beside
   `drop1()`, and a separate function would duplicate every argument.
   On balance acceptable; it should be said plainly in the docs (it is).
3. **`by` is not in the glossary**, although `permanova()`, `dbrda()`,
   `capscale()`, `rda()`, `cca()`, `alpha_lm()` and `da_lm()` share it
   with the same meaning for `terms`/`margin`/`onedf`. `joint` and
   `random` are `*_lm()`-only. Defaults differ by reference (vegan's
   `'overall'`, `anova()`'s `'terms'`, `summary()`'s `'onedf'`).
4. **The attribute `groups` holds the term of interest**, the argument
   `term`. The audit (parameter_names.md §7) says `groups` "has one
   meaning everywhere: the one variable that is the whole model". The
   same attribute is read as the term of interest by `plot_da.r`,
   `plot_alpha.r`, `da_sensitivity.r`, `fastancom.r`, `plot_ancombc.r`,
   so it is a package-wide naming slip, not an `*_lm()` one.
5. **`da_lm()` lacks the means and pairs options** (`pairwise`, `at`,
   `trend`, `mu`, `alternative`) that `alpha_lm()` computes with the same
   code (`lm_models()` is called with `pairwise = FALSE`, `emm = NULL`).
   Pairwise comparisons of groups per feature are among the commonest DA
   requests (ANCOM-BC2's pairwise and Dunnett tests answer them here).
   `mu`/`alternative` therefore exist in one and not the other.
6. **Three names for degrees of freedom**: `df` (numerator, chi-square),
   `den_df` (F's denominator), `dof` (a t's, `alpha_ttest()`'s,
   `alpha_cor()`'s). `df` and `den_df` are `anova()`'s, `dof` avoids
   `stats::df()` as a column read with `$`. Defensible; a user who reads
   `f` with `den_df` and `t` with `dof` sees two names for one kind of
   number. Not worth a rename.
7. **`trend` has two meanings** (limma's logical, `alpha_lm()`'s variable
   name): already recorded as the user's choice (D5). Keep.
8. **`statistic` and the `statistic` column.** `alpha_cor()`'s column,
   `alpha_table()`'s column and `statistic_name` attribute, and test
   results' `statistic` field hold a statistic's *value*; the argument
   chooses *which* statistic. Same word, same sense (car's
   `test.statistic`); never both in one object (the result attribute
   `statistic` is set on `alpha_lm()`/`da_lm()` tables, which have no
   such column). Usable; no rename.
9. **Options that apply only in some modes**: `p_adjust` only with
   `pairwise` in `alpha_lm()` (schema: `PAIRWISE_ONLY`), `mu` and
   `alternative` only with t/z tests (schema rule), `reml` only with
   random terms (silently ignored, on purpose), `statistic` irrelevant
   for `'random'` (`'f'`/`'lrt'` accepted). The schema expresses the
   formula-independent ones; the formula-dependent refusals are the
   functions' (the schema can't read a formula's random part).
10. **`alpha_lm()` vs `da_lm()`** otherwise agree (same `by` values, same
    columns, `da_lm()` dropping `Residuals` and `"<none>"` rows and adding
    `p_adjusted`/`reject`), except problems 1 and 5 and `p_adjust`'s
    default and family (by the audit's rule: features vs pairs).
11. **`'onedf'` is an odd word** for "each coefficient", but it is vegan's
    (`adonis2(by = 'onedf')`) and mieco's `permanova()`'s: keep.


## 3. Recommended target API

```r
alpha_lm(x, formula, data, groups, term, by = 'margin', pairwise, at, trend,
         p_adjust, mu, alternative, conf_level, statistic = c('f', 'lrt', 'wald'),
         reml = TRUE, cpus)
da_lm(counts, formula, data, groups, term, by = 'onedf', pairwise = FALSE,
      at = NULL, trend = NULL, mu = 0, alternative = 'two.sided', margin,
      norm, pseudocount, zeros, conf_level, alpha, p_adjust,
      statistic = c('f', 'lrt', 'wald'), reml = TRUE, cpus)
```

| Old | New | Why |
|:--|:--|:--|
| `alpha_lm(by = 'terms')` default for linear models | `by = 'margin'` for every model | problem 1: one default, the hypotheses `car::Anova()` tests by default; `by = 'terms'` still gives `anova()` |
| `da_lm()` without means and pairs | `pairwise`, `at`, `trend`, `mu`, `alternative`, results in attributes as `alpha_lm()`'s (adjusted over features per pair, BH, by the audit rule) | problem 5; additive, no break |
| result attribute `groups` (term of interest) | `term`, in every model-based DA and alpha result | problem 4; package-wide |
| `by` (unlisted) | glossary row: `terms`, `margin`, `joint`, `overall`, `onedf`, `random`, with each function's subset and default | problem 3 |
| `statistic` | unchanged | see below |

**`statistic`'s shape holds up.** The references treat the statistic as
an argument orthogonal to which terms are tested (`drop1(test = )`,
`anova(test = )`, `car::Anova(test.statistic = )`); folding it into `by`
(`'margin_lrt'`, `'joint_wald'`, ...) would multiply `by`'s values by
three and repeat the hypothesis/statistic matrix in its names. A separate
function per statistic (as `deseq2_lrt()`) fits DESeq2, whose two tests
take different arguments (`reduced`), not these, whose tests share every
argument. It was built so that a later rename is cheap: one validator
(`lm_statistic()`), one checker (`lm_statistic_check()`), the attribute
only when not `'f'`, and default results bit-identical.

Rejected:

- **Split `by` into `tests = c('terms', 'margin', ...)` and a `random =
  TRUE/FALSE` switch, or a `ranova`-style companion function**: one table
  per call is simpler than two switches whose combinations mostly fail,
  and a companion would repeat all fifteen arguments.
- **`by = 'coefficients'` for `'onedf'`**: vegan's word, shared with
  `permanova()`.
- **Renaming `den_df`/`dof`** (problem 6): every t-test result in the
  package uses `dof`; `anova()` users know `den_df`'s meaning.
- **Renaming `statistic` to `test_statistic`** (car's) or `chisq`: longer
  or wrong for `'f'`; `test` is the wrappers' selector.


## 4. Migration cost

- **`by = 'margin'` default in `alpha_lm()`**: `R/alpha_tests.r` (one
  line, `lm_by_mixed()` simplifies), its docs and examples; tests that
  rely on the default (`grep -l "alpha_lm(" tests/full/*.r`: about 10
  files, among them test-alpha_test.r, test-alpha_emmeans.r,
  test-alpha_curves.r, test-alpha_lmm_ml.r, test-alpha_slopes.r,
  test-schema*.r via the probe), `alpha_test()`'s default table,
  `alpha_power()` (fits `alpha_lm` without random terms: check its
  F-test choice), the vignettes and articles that print `alpha_lm()`
  tables without `by` (grep `vignettes/`), NEWS. Results change for
  users of the default: needs a NEWS line under "breaking".
- **`da_lm()` pairs**: `R/da_tests.r` (pass `pairwise`, `emm`,
  `p_method` to `lm_models()`; per-feature BH over pairs), docs, schema
  (`PAIRWISE_ONLY`-style rules for `da_lm`), tests (against
  `alpha_lm()`'s tables of the transformed values, as now), `da_table()`
  (a pairs table has no `feature` x `covariate` row: decide whether
  `da_table()` reads it), plots. No break.
- **Attribute `groups` → `term`**: `R/alpha_tests.r`, `R/da_tests.r`,
  `R/ancombc*.r`, `R/linda.r`, `R/maaslin*.r`, `R/fastancom.r`,
  `R/dirmult_lm.r` and every reader (`plot_da.r`, `plot_alpha.r`,
  `plot_ancombc.r`, `da_sensitivity.r`, `fastancom.r`, `lefse.r`'s own
  `groups` is a real grouping and stays), roxygen return sections, the
  schema's result descriptions, tests that read `attr(, 'groups')`
  (grep), NEWS. Moderate; mechanical.
- **Glossary row for `by`**: plans/parameter_names.md only.


## 5. Decisions and implementation (item 130, 2026-12-16; implemented)

The owner chose recommendations 1, 2 and 3 of section 3 and the
glossary row for `by`; breaking changes are allowed, with no deprecation
shims. Each is one commit.

### 5.1 `alpha_lm(by = 'margin')` for every model (implemented, dadd58d)

- `alpha_lm()`'s default `by` is `'margin'` (as `da_lm()`'s users and the
  elephant article choose, and as `drop1()`); `by = 'terms'` still gives
  `anova()`'s sequential table. `lm_by_mixed()` loses its `by_given` and
  `default` arguments: no default depends on the formula any more.
- What changes for a call without `by`: a linear model's table has a row
  per droppable term (no `Residuals` rows, as `drop1()`), and a term
  inside an interaction (`group` in `group * day`) has no row of its own
  (as `drop1()`; `by = 'joint'` tests it with its interactions). For a
  model without interactions the rows are `car::Anova()`'s type II (and
  type III's without the intercept). One-way models give the same F-test
  as before, without the `Residuals` row.
- `alpha_test()` passes `...` through, so its default follows.
  `alpha_power()` does not call `alpha_lm()` (its F-test of a one-way
  ANOVA, computed by the same kernel, is the same by `'terms'` and
  `'margin'`): unchanged, numbers bit-identical.
- Tests that test type I output pass `by = 'terms'` explicitly, so no
  fixture is regenerated. New tests: the default equals `by = 'margin'`,
  and against the existing `drop1()` / `car::Anova()` fixtures of
  `alpha_lm_statistic.rds` (`'f'` F-tests by `'margin'` are `drop1(test =
  'F')`).
- Docs, examples and articles that print `alpha_lm()` tables without
  `by`; the article checks (`stopifnot`) still pass.

### 5.2 Means and pairs in `da_lm()` (implemented, 66cbff1)

```r
da_lm(counts, formula = NULL, data = NULL, groups = NULL, term = NULL,
      by = 'onedf', pairwise = FALSE, at = NULL, trend = NULL, mu = 0,
      alternative = 'two.sided', margin = 1L, norm = 'clr',
      pseudocount = 'auto', zeros = NULL, conf_level = 0.95, alpha = 0.05,
      p_adjust = 'BH', statistic = c('f', 'lrt', 'wald'), reml = TRUE,
      cpus = n_cpus())
```

- Computed by `lm_models()` and `R/lm_grid.r`, as `alpha_lm()`'s: the
  attributes `means` (with `pairwise`, `at` or `trend`) and `pairwise`
  (with `pairwise = TRUE`) are `alpha_lm()`'s tables of the transformed
  values with `feature` for `metric`, and two more columns: `p_adjusted`
  (`p_adjust`, default `'BH'`, over the features for each pair, or each
  mean or slope, at each `at` value: a discovery list per comparison, the
  audit's rule for features) and `reject` (`p_adjusted <= alpha`).
  `dof` stays in these tables (as `alpha_lm()`'s; t-tests), though the
  main table of a linear model by `'onedf'` keeps it as an attribute.
- `mu` and `alternative` apply to the t- (or z-) tests: `by = 'onedf'`
  and the means and pairs (an error otherwise, as `alpha_lm()`); `mu` and
  `alternative` attributes when not `0` / `'two.sided'`; `trend` when
  given. `statistic = 'wald'` gives z-tests; `'lrt'` is refused with
  `pairwise`, `at` or `trend` (as with `by = 'onedf'`). Linear and mixed
  models, random slopes too (REML).
- The main table (by `by`) and its `p_adjusted` are unchanged, so every
  existing call gives bit-identical results.
- `da_table()` and the DA plots read the main table, as before; they do
  not read the pairs or means (no `feature` x `covariate` row). Given a
  pairs or means table (a plain data frame with `group1`/`group2` or
  `group`), `da_table()` says so and names the attribute.
  `pairwise_letters()` reads `da_lm()`'s pairs: letters per feature (and
  `at` value), as `ancombc_pairwise()`'s.
- Schema: `da_lm`'s `trend` is a numeric column (as `alpha_lm`'s); the
  `mu`/`alternative` and `statistic = 'lrt'` rules of `alpha_lm` apply.
- Tests (`tests/full/{build,validation}/test-da_lm_pairs.r`): the tables equal
  `alpha_lm()`'s of the transformed values (reference-verified against
  emmeans in `alpha_emmeans.rds`, `alpha_curves.rds`, `alpha_slopes.rds`,
  `alpha_lm_statistic.rds`): linear, random intercept and random slopes,
  `at`, `trend`, `mu`/`alternative`, `'wald'`; `p_adjusted` against
  `p.adjust()` per pair; refusals; `cpus` 1, 2, 4 identical; the main
  table identical with and without the pairs; `pairwise_letters()`.

### 5.3 The result attribute `term` (implemented, 76b958b)

- **Rule:** a model-based result's attribute `term` holds the term of
  interest: the `term` argument, or with the `groups =` shorthand (the
  model `~ groups`) that variable's name (`"group"` when `groups` was
  given as values), or `NULL` with `formula` and no `term`. `groups` as an
  attribute is kept only for a real grouping of the samples or its levels
  (`ancom()`, `lefse()`, `indicator_species()`, `edger_exact()`,
  `titan()`, `assoc_network_compare()`, the discriminant ordinations).
- Renamed in: `alpha_lm()`, `da_lm()`, `ancombc()`, `ancombc2()`,
  `ancombc_global()`, `ancombc_pairwise()`, `ancombc_dunnett()`,
  `ancombc_trend()`, `linda()`, `maaslin2()`, `maaslin3()`, `fastancom()`,
  `dirmult_lm()`, `deseq2()` (and `deseq2_lrt()`), `limma()` (and
  `limma_voom()`), `edger()`, `edger_lrt()`, `metagenomeseq_zig()`; and the
  readers: `plot_da.r`, `plot_alpha.r`, `plot_ancombc.r`,
  `da_sensitivity.r`, `fastancom.r`, `ancombc_posthoc.r` (the post-hoc
  functions' `groups` argument now defaults to `attr(fit, 'term')`; the
  argument keeps its name, a separate question).
- Roxygen return sections, tests that read `attr(, 'groups')`, NEWS
  (breaking), parameter_names.md §1 and §7.

### 5.4 Verification

- Before and after (the commit before item 130, 3caeba9, against
  76b958b) on 75 varied calls (`alpha_lm()` with every `by` and
  `statistic`, linear, random intercept and random slopes, means and
  pairs; `alpha_test()`, `alpha_power()`, `alpha_table()`,
  `pairwise_letters()`; `da_lm()` with every `by`, `statistic` and
  several norms; `da_table()`, `da_test()`, `da_sensitivity()`; every
  model method whose attribute was renamed; `lefse()`, `ancom()` and
  `edger_exact()` as controls), `by` given explicitly for linear models:
  all 75 bit-identical once `term` is read as `groups` (38 had it
  renamed). `.mieco$history` differs in 12 `alpha_lm()` calls only in
  recording `by` (now given where it was the default, or the reverse).
- Left open: the ANCOM-BC post-hoc tests' argument is still named
  `groups` (it names a term of the fit; by §7 it would be `term`), a
  separate decision.
