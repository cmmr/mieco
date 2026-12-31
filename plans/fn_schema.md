# A machine-readable function schema: `mieco_schema()` and `mieco_check()`

**Status:** decisions taken by the owner (2026-12-03, see "Decisions"
below); Part A being implemented. Part B (registry columns, topics)
waits for Part A's review. The brief called the functions `mieco_schema()`
and `mieco_check()`, rbiom's names; the owner chose to rename them (decision
4), so this plan says `mieco_schema()` and `mieco_check()` from here on.
**Tier:** R only, no C. rbiom's `R/fn_schema.r` and `R/schema.r` (same
author, MIT) are the model and may be reused. No new dependencies.

**Since 2026-12-27** the entries are data of the C core and the evaluator is there
([core_schema.md](core_schema.md), which has the files). Below, `R/schema_specs.r` is
`tests/full/schema/specs.r`, `tests/full/schema_json.r` is `tests/full/schema/json.r`, and what is
said of the evaluator in `R/mieco_resolve.r` holds of `src/core/schema_*.c`.


## Why

atima (cmmr/atima), the lab's web interface, is being rebuilt on mieco in
place of rbiom. Today it draws every input control and checks every
request from `rbiom::fn_schema()` and `rbiom::fn_check()`. mieco has
method registries (`list_wrappers()`, `list_methods()`, `list_da_tests()`,
...) but nothing that describes a function's arguments, so atima's front
end would need a hand-written form for each of mieco's 298 exports.

What atima reads from rbiom's schema today (`R/schema.R`,
`inst/www/js/schema.js`), and so what mieco's must give in some form:

- per function: `returns`, `rules` (`one_of`, `any_of`, `when` +
  `requires` / `forbids`), `counts` (rarefied or not), `needs`, `params`;
- per argument: `name`, `type`, `desc`, `default`, `default_expr` /
  `default_note`, `required`, `null`, `choices` (strings, or objects with
  `id`, `name`, `phylo`, ...), `choices_when`, `choices_needs`, `min`,
  `max`, `max_n`, `class` (of a metadata column), `coerce`, `extra`,
  `when`, `r_only`, `deprecated`, `note`, and a few plot-only fields
  (`forms`, `aes`, `by`, `palettes`, `per_side`, `ops`).

mieco's version keeps these names where the meaning is the same, so that
atima's code changes as little as possible, and drops the ones that are
rbiom's alone (layers, ranks, aesthetics, palettes).


## Survey of the exported signatures (2026-12-03)

Dumped from an installed build of `main` at 83a4878 (`formals()` of every
export, and of every `plot()` method registered in `NAMESPACE`).

| | Functions | Formals | Distinct names | Names used once |
|:--|--:|--:|--:|--:|
| Exports (all are functions) | 298 | 2310 | 359 | 205 |
| `plot()` methods (S3, not exported) | 89 | 478 | 67 | (31 names that no export uses) |

- **154 names are shared** by two or more exports and cover 2105 of the
  2310 formals (91%). Described once by name, they leave 205 one-off
  arguments to describe per function, plus per-function overrides.
- **Every formal has an `\item`** in the installed help pages (2310 of
  2310), so `desc` can always be read from the roxygen text.
- The most shared: `cpus` (240), `counts` (218), `margin` (215), `data`
  (106), `groups` (82), `pseudocount` (76), `clust` (75), `seed` (75),
  `norm` (74), `pairs` (65), `alpha` and `p_adjust` (42), `formula` (36),
  `tree` (33), `n_axes` (27), `dm` and `permutations` (26).
- Defaults differ between functions for 60 shared names (`n_draws` has
  eight different defaults, `tol` six). That is fine: the schema reads
  defaults from `formals()` and never stores them.
- `validate.r` is used by 86 functions through `validate_args()`, but
  most of the 2310 arguments are checked inline in their own function.
  Only `alpha`, `cpus`, `cutoff`, `coverage`, `depth`, `digits`,
  `margin`, `norm`, `q`, `seed`, `theta`, `times` and a few others have
  a shared validator with fixed limits.

### Names that don't fit the glossary's "one name, one meaning"

[parameter_names.md](parameter_names.md) §1 already records several
deliberate second meanings (`threshold`, `trend`, `measure`, `criterion`,
`n_features`, `features`, `null_model`, `index`, `type`, `shrink`,
`delta`, `theta` in `composition_power()`). These are **not** in it:

| Name | Glossary meaning, or the usual one | The other meanings, not in §1 |
|:--|:--|:--|
| `alpha` | a significance level (37 functions; no §1 row at all) | the GUniFrac weight in `beta_div()`, `beta_div_rarefied()`, `generalized_unifrac()`; Coifman & Lafon's density normalization in `diffusion_map()` |
| `cutoff` | `mantel_correlogram()`: test only the classes vegan keeps (`TRUE`) | ACE's rare-feature abundance (`10L`) in `ace()`, `alpha_div()`, `alpha_div_rarefied()`, `rarefaction_curve()`, `species_pool()`, `species_pool_accumulation()` |
| `power` | the target power of `alpha_power()` | the Minkowski exponent (`1.5`) in `minkowski()`, `beta_div()`, `beta_div_rarefied()` |
| `theta` | BWPD's exponent; `composition_power()`'s overdispersion | ANCOM's W cutoff (`ancom()`, 0.1); t-SNE's Barnes-Hut accuracy (`tsne()`, scikit-learn's `angle`) |
| `method` | a correlation coefficient, or a wrapper's selector | `decontam()`'s scoring rule; `species_accumulation()`'s accumulator |
| `type` | the kind of plot | `permdisp()`'s group centre (`'centroid'`, `'median'`) |
| `weighted` | weight by abundance | a filter in `list_metrics()` and `match_metric()` |
| `labels` | (no row) | a switch or a count in `coda_dendrogram()`, a count in `ternary_plot()`, `NULL` in `tree_plot()` |
| `legend` | (no row) | a position (`'right'`, `'topright'`), or `TRUE` in `tree_plot()` |
| `test` | a wrapper's selector | `alpha_power()`: the test to plan for (an `alpha_test()` id, `NULL` for the default) |

All of these name settings their reference packages also name so
(vegan's `cutoff` and `type`, GUniFrac's and pydiffmap's `alpha`,
scikit-bio's `power`, ...). **Recommendation: rename nothing**; add the
rows to §1, and describe them in the schema as per-function overrides of
the name's spec. The schema copes either way; this is only about the
glossary.

Names whose *choices* or *limits* differ per function but whose meaning
is the same (`index`, `by`, `q`, `n_axes`, `init`, `scale`, `select`,
`standardize`, `prevalence`, `n_draws`, ...) are one spec with a
per-function override of `choices`, `min`, `max` or `max_n`.


## Design

### Files

| What | Where |
|:--|:--|
| The specs: by name, the per-function overrides, rules, returns | `R/schema_specs.r` |
| `mieco_schema()`, `mieco_check()`, the Rd reader, the model-term builder | `R/mieco_schema.r` |
| Tests | `tests/full/{build,validation}/test-mieco_schema.r` (coverage and drift), `tests/full/{build,validation}/test-mieco_check.r`; one smoke line each in `tests/cran/test-smoke.r` |
| Reference index | `pkgdown/_pkgdown.yml`, beside `list_wrappers()` |

### One spec per name (design point 1)

`PARAM_SPECS` is a named list, one entry per argument name, built with
rbiom's `arg()` and `like()` helpers:

```r
PARAM_SPECS <- list(
  cpus         = arg('integer', min = 1, max_n = 1, r_only = TRUE,
                     default_note = 'All the cores the process may use.'),
  seed         = arg('integer', min = -2147483647, max = 2147483647, max_n = 1),
  margin       = arg('choice', choices = 1:2, max_n = 1),
  norm         = arg('choice', from = 'norms', max_n = 1),
  pseudocount  = arg('number', min = 0, max_n = 1, null = 'Half the smallest non-zero value, when there are zeros.'),
  p_adjust     = arg('choice', choices = c(stats::p.adjust.methods), max_n = 1),
  alpha        = arg('number', min = 0, max = 1, max_n = 1),
  groups       = arg('samples', class = 'categorical', null = 'No groups.'),
  data         = arg('metadata', r_only = TRUE),
  ... )
```

`FN_SPECS` lists, per function, only what differs from the name's spec,
and the function-level fields:

```r
FN_SPECS <- list(
  beta_div = list(
    returns = 'mieco_dist', input = 'counts',
    params  = list(
      metric = arg('choice', from = 'metrics:beta', max_n = 1),
      alpha  = arg('number', min = 0, max = 1, max_n = 1,
                   when = list(when_is('metric', 'generalized_unifrac'))),
      power  = arg('number', min = 1, max_n = 1, when = list(when_is('metric', 'minkowski'))) )),
  ... )
```

A function's entry is its formals, in order, each with
`modifyList(PARAM_SPECS[[name]], FN_SPECS[[fn]]$params[[name]])`. A
formal with neither is an error at build time (and a test failure, below).

### Types

Kept from rbiom: `logical`, `integer`, `number`, `string`, `choice`,
`dots`. New, for mieco's inputs:

| Type | What a caller gives | Fields |
|:--|:--|:--|
| `counts`, `dist`, `tree`, `ordination`, `alpha`, `result` | an R object: the count table, a distance matrix, a `phylo`, a `mieco_ord`, alpha values, or a result of another function (`fit` of the `ancombc_*` post-hoc tests: `class` names it) | `class`; `from`: the functions that make it (so a front end can chain steps) |
| `metadata` | the data frame of sample metadata | |
| `samples` | one value per sample: a column name of `data`, or the values | `class` (`categorical`, `numeric`, `any`), `max_n` (columns) |
| `columns` | column names of `data` (`given`, `annotations`) | `class`, `max_n` |
| `features` | features of `counts`: names, indices or a logical vector (`numerator`, `parts`, `features`) | `max_n` |
| `levels` | levels of the `groups` column (`contrast`, `control`, `ref_batch`) | `of` (the argument whose levels they are), `max_n` |
| `model` | a model formula, built from parts (below) | `random`, `condition`, `splines` |
| `function` | an R function (`pairs` as a function, `null_model` as a function) | |

Every type that holds an R object, and `function`, `metadata` and `dots`,
is `r_only`: `mieco_check()` refuses it, and a front end supplies it from
the project instead. A `samples` argument names a column; its values are
R-only.

Where an argument takes several forms (`labels`: `TRUE` / `FALSE` or a
count; `pairs`: indices, a logical vector or a function), `forms` lists
them, as in rbiom.

### Selectors read the registries (design point 2)

A spec with `from` takes its choices from a registry at run time, never
from a second list:

| `from` | Choices |
|:--|:--|
| `'metrics:alpha'`, `'metrics:beta'` | `list_metrics()` rows |
| `'norms'` | `list_norms()` rows |
| `'dist_ords'`, `'count_ords'`, `'dist_tests'`, `'alpha_tests'`, `'da_tests'`, `'feature_assocs'`, `'zero_replacements'`, `'batch_corrections'` | `list_methods(<wrapper>)` rows |

Each choice is an object with the registry's columns (`id`, `name`,
`design`, `seed`, `tree`, `added` and the registry's own), so that
`metric`'s choices carry `phylo` and `int_only` as rbiom's did, and
`test`'s carry `design`. `choices_when` filters them by another
argument where a function takes only some (e.g. `alpha_power(test)`: the
four tests it supports).

A selector also gets `method_params`: for each choice, the arguments that
choice's function takes beyond the wrapper's own, so that a form can show
`da_test(test = 'linda')`'s `zero_handling` without a second entry. These
are the method function's own specs, by the same rule.

### Models and terms (design point 5)

A `model` argument (`formula` in `alpha_lm()`, `da_lm()`, `dbrda()`,
`permanova()`, ... 36 functions) is given to `mieco_check()` either as a
formula string or as parts a web form can build:

```json
{ "terms":        ["status", "age"],
  "interactions": [["status", "age"]],
  "splines":      [{ "var": "day", "df": 3 }],
  "random":       { "group": "subject", "slope": "day", "correlated": true },
  "condition":    ["batch"] }
```

Each name is checked against the columns of `data` (a random slope's and
a spline's variable must be numeric). `mieco_check()` returns the formula
string, `~ status + age + status:age + splines::ns(day, 3) + (day |
subject)` (`||` when `correlated` is `false`). The spec says what the
function accepts, so a form shows only those parts:

- `random`: `'none'`, `'intercept'` (one `(1 | g)`), or `'slopes'`
  (`alpha_lm()`, `da_lm()`: also one numeric slope), as
  `formula_random()` enforces;
- `condition`: `TRUE` for the ordinations, `permanova()` and the others
  that take `Condition()`;
- `splines`: `TRUE` where `ns()` terms are supported.

The wrappers' `groups` / `given` path stays the plain form: a design of
`'groups'` takes one `samples` argument, and `'model'` adds `given`.

### Function-level fields

| Field | Meaning |
|:--|:--|
| `fn` | the name |
| `returns` | `class` (the result's classes, own first), `kind` (`?mieco_kinds`: distances, ordination, test, ...), and `plot`, `as_data_frame`, `predict`: whether those methods exist for it. The last three are looked up in the S3 registry at run time, not stored |
| `input` | the first argument's type, and `counts`: `'any'`, `'integer'` (whole numbers only) where the function calls `assert_integer_counts()` |
| `wrapper` | for a method of a wrapper, the wrapper and its id |
| `rules` | as rbiom: `one_of`, `any_of`, `when` + `requires` / `forbids`; e.g. `tree` / `taxa_dm` is `one_of`, `rarefy(depth, coverage)` is at most one |
| `params` | one entry per formal |

Per argument, rbiom's fields as listed under "Why", with `desc` and
`default` read at run time. `default` is the value when the default is a
literal (`0.05`, `'BH'`, `c('a', 'b')`, whose first element is then the
effective default); otherwise `default_expr` (`n_cpus()`,
`attr(fit, "alpha")`) and `default_note`.

### Descriptions from the roxygen text (design point 4)

`desc` is the first sentence of the argument's `\item` in the installed
help (`tools::Rd_db('mieco')`), read once per session and cached, as
rbiom's `rd_arg_descs()` does. Where one page documents several functions
and the text starts with a function prefix (``` `alpha_lm()`: the
model, ... ```), the part for that function is taken. Nothing is copied
into `R/`.

### `mieco_check()`

```r
mieco_check(fn, args, data = NULL)
```

- `args`: a named list, as JSON would give it. Unknown names, R-only
  arguments and missing required ones are errors.
- `data`: `NULL`, the metadata data frame, or a summary list (so a
  server needs no data in the process that checks):
  `list(columns = list(<name> = list(class = 'numeric' | 'categorical', levels = ...)), features = <names>, tips = <names>, n_samples = <n>)`.
  Checks that need data it doesn't have are skipped.
- Checks: type, choices (with mieco's matching: exact id or alias, then
  prefix, through the registries' matchers), limits, number of values,
  columns and their class, levels, features, tree tips (for a
  phylogenetic metric or `tree = TRUE` method, that a tree is given), the
  model parts, and the `rules`.
- Returns the arguments it was given, converted as the function would
  convert them: matched ids (`'Mann-Whitney'` to `'da_wilcoxon'`), whole
  numbers as integers, a model as a formula string.
- An invalid argument is a `mieco_input_error` (`stop_input()`, as every
  function's own) whose message names the argument and, for a choice,
  the valid ones: ``"`norm` must be one of: none, percent, ... (got 'foo')."``.

`mieco_check()` sits **beside** the functions' own checks: the functions
keep checking their arguments as they do today, so an R caller is
checked exactly as before, and nothing slows down.

### The schema can't drift from the code (design point 3)

Tests in `tests/full/{build,validation}/test-mieco_schema.r`:

1. **Coverage.** Every export (and every covered `plot()` method) has an
   entry; every formal resolves to a spec; no spec names a formal that
   doesn't exist. A new export, or a formal gained, lost or renamed,
   fails here with the function and argument named.
2. **Defaults.** Each entry's `default` / `default_expr` equals what
   `formals()` gives (the schema reads them from `formals()`, so this
   checks the deparse/serialise round trip), and the effective default of
   a `choice` is one of its choices.
3. **Choices and limits, against the function.** A table of probe calls,
   one small valid call per function (most already in
   `tests/cran/test-smoke.r`), is run once per choice of each `choice`
   argument (each must run without an input error naming that argument)
   and with a value outside the choices and just outside each limit
   (each must give a `mieco_input_error` naming the argument). A
   choice the schema omits but the function accepts is found the same
   way, for arguments whose choices are a fixed list: the function's
   `match.arg()` / `match_name()` set is compared with the schema's.
4. **Returns.** Each probe call's result inherits `returns$class`.
5. **Descriptions.** Every `desc` is non-empty.
6. **JSON.** `jsonlite` (installed for the fixtures, not a Suggests) is
   not needed: a test checks that every entry is made of lists, character,
   numeric and logical vectors and `NULL`s only, which any JSON library
   writes.

Where an argument's choices or limits are fixed in a `match.arg()` default
(`c('min', '1se')`), the schema reads them from `formals()`, so they
can't drift at all.

**One source with `R/validate.r`.** The shared validators with fixed
limits (`validate_alpha()`, `validate_cpus()`, `validate_digits()`,
`validate_q()`, `validate_seed()`, `validate_theta()`, `validate_margin()`,
`validate_coverage()`, `validate_cutoff()`, and `validate_norm()`'s
choices, which `NORMS` already lists) read their limits from
`PARAM_SPECS`. Their messages stay word for word, so no test changes. The
inline checks in the functions themselves stay as they are; test 3 keeps
them and the schema in step.

### What it costs

- Specs: about 160 by name, 205 one-off, and per-function overrides for
  the second meanings above and for differing choices and limits. Roughly
  1500 lines of `R/schema_specs.r`.
- The probe table for test 3: 298 calls (plus the plot methods'), most
  copied from the smoke test. The choice and limit runs make it one of
  the slower files in the full suite (a minute or two at most, on the
  small inputs).


## Decisions for the owner

**Answered 2026-12-03:** (1) every export and the 89 `plot()` methods;
(2) an R list only; (3) beside the helpers, which read their limits
from the schema; (4) **rename the functions** (`mieco_schema()`,
`mieco_check()`), so that they don't mask rbiom's; (5) rename no
arguments (the glossary gets the missing meanings).

1. **Coverage.** Every export from the start, or the wrappers and plot
   functions first? *Recommended: every export, and the 89 `plot()`
   methods.* The per-name specs make the cost small, the drift tests
   need full coverage anyway, and atima draws figures through `plot()`.
   `print()` methods are left out (nothing to choose).
2. **JSON.** Should `mieco_schema()` emit JSON itself, as rbiom's does, or
   return only an R list that serialises cleanly? *Recommended: the list
   only.* atima has jsonlite, and mieco has no dependencies; a test
   checks the list's types.
3. **`mieco_check()` and the `validate_*()` helpers.** Replace them, or sit
   beside them? *Recommended: beside*, with the helpers reading their
   limits from the schema.
4. **The names `fn_schema` and `fn_check`**, which mask rbiom's when both
   packages are attached. *Recommended: keep them.* The masking rule
   (README, "Name clashes", 2026-12-02) allows a name shared with another
   package, and atima calls them with `mieco::` once it moves.
5. **The names that don't fit the glossary** (table above).
   *Recommended: rename nothing*, add them to parameter_names.md §1.


## Part B (after Part A is reviewed)

Registry columns `input`, design detail (continuous predictor,
covariates, paired or blocked samples, random effects), `citation` (one
shared references table), `cost`, `tier` and `use_when` (values proposed
to the owner one by one, not committed before approval), and a topics
registry placing every exported analysis function, from which the
README's "What's Included" table and the pkgdown index are generated.
Their columns join the selectors' choices in `mieco_schema()` with no
change to Part A.


## As built (Part A, 2026-12-03)

| What | Where |
|:--|:--|
| `mieco_schema()`, `mieco_check()`, the help-page reader, the checks | `R/mieco_schema.r` |
| The specs: `PARAM_SPECS` (by name), `FN_PARAMS` (per function), `FN_RULES`, `FN_RETURNS` | `R/schema_specs.r` |
| One probe call per export, and the checks a probe can't make (`SCHEMA_PROBE_SKIP`, with reasons) | `tests/full/schema_probes.r` |
| Coverage and drift tests (about 14,000 expectations, under a minute) | `tests/full/{build,validation}/test-mieco_schema.r` |
| `mieco_check()` tests | `tests/full/{build,validation}/test-mieco_check.r` |
| Glossary rows for the second meanings | [parameter_names.md](parameter_names.md) §1 |

- **389 functions** are described: the 300 exports (the 298 surveyed,
  and `mieco_schema()` and `mieco_check()` themselves) and the 89 `plot()`
  methods. Every one of their 2793 formals resolves to a spec. The whole
  schema takes about 4 seconds to build the first time in a session
  (reading the help pages), and is about 0.9 MB as JSON.
- **Descriptions** are read from the installed help pages
  (`tools::Rd_db()`) at run time and cached for the session; a part of a
  shared page written for one function ("`` `alpha_lm()`: ``", "For
  `` `f()` ``, ...") is picked out, and "As `` `edger()` ``." follows the
  reference. `null` is the sentence of the text that mentions `NULL`.
- **Defaults** come from `formals()`; a default that is an expression
  (`n_cpus()`, `attr(fit, "alpha")`) is given as `default_expr`.
- **Selectors** (`metric`, `norm`, `method`, `test`, `zeros`, `wrapper`)
  name a registry in `from`; their choices are its lister's rows, with
  `fn`. `mieco_check()` matches them with the registry's own matcher. A
  wrapper's `...` has `to`, the selector, and `mieco_check()` checks extra
  arguments against the chosen method's entry.
- **`returns$class`** is recorded in `FN_RETURNS` from the probes, and the
  tests check that each probe still returns it; `plot`, `as_data_frame`
  and `predict` are looked up in the S3 registry when asked.
- **`when`** conditions are given where a function refuses or ignores an
  argument unless another is set (`p_adjust` with `pairwise = TRUE`,
  `alpha_div()`'s `q`, `theta`, `cutoff`, `digits` with their metrics,
  `pseudocount` with `norm = 'clr'` in every function that has a `norm`,
  the DA plots' `n_features` with `type = 'forest'`, ...). The drift test
  sets them before checking the argument, so they are tested too.
- **`R/validate.r`** reads the limits of `alpha`, `cpus`, `cutoff`,
  `coverage`, `depth`, `digits`, `q`, `seed` and `theta`, and `margin`'s
  and `norm`'s choices, from `PARAM_SPECS` (`spec_min()`, `spec_max()`,
  `NORMS$id`); the messages are word for word as before.
- `FN_RULES` is empty so far: `mieco_check()` applies rules, and the tests
  check the mechanism, but no function's rules are written yet (the
  `tree` / `taxa_dm` pairs, `rarefy()`'s `depth` / `coverage`, ...).
  Candidates for Part B or a follow-up.

### Found while building (for the owner)

The drift test runs every listed choice and every limit against the
functions. Where the help text gives a limit that the function doesn't
check, the schema keeps the documented limit and the probe is skipped
("not checked" in `SCHEMA_PROBE_SKIP`). These accept out-of-range values
silently:

- `assembly_processes(rc_threshold > 1)`; `assoc_network()` and
  `assoc_pairs()` with `threshold > 1`; `sparcc(exclusion_threshold > 1)`;
  `secom_*(max_bias_corr)` outside [0, 1].
- `beta_div()`, `beta_div_rarefied()` and `minkowski()` with `power <= 0`;
  `beta_div()`'s and `beta_div_rarefied()`'s GUniFrac `alpha` outside
  [0, 1].
- Negative `permutations` in `mirkat()`, `species_accumulation()` and
  `varpart()`; `seed` beyond the integer range in `diablo_tune()`,
  `splsda_tune()` and `varpart()`.
- `composition_power(sizes = 1)`, `lefse()` with a negative
  `lda_threshold`, `maaslin2()` with negative `min_abundance` or
  `min_variance`, `pacmap(n_iters = 0)`, `umap(n_epochs = 0)`,
  `spiec_easi_mb(lambda = 0)`, `cross_assoc()`'s and
  `mantel_regression()`'s `alpha` outside (0, 1), `divergence()` with a
  negative `pseudocount`.
- `plot()` methods: `plot.mieco_diablo(axis, cutoff)`,
  `plot.mieco_envfit(p_max)`, `plot.mieco_fastancom(labels)`,
  `plot.mieco_rarefaction_curve(depth)`, the `alpha` of
  `plot.mieco_simper()`, `plot.mieco_mantel_correlogram()` and
  `plot.mieco_mantel_regression()`, and `n_features = 0` in
  `plot.mieco_indicator_species()`, `plot.mieco_lefse()` and
  `plot.mieco_types()`.

Two bugs:

- `coda_lasso_pairwise(max_iters = 1)` fails with R's "missing value
  where TRUE/FALSE needed" instead of a message.
- `validate_times()` accepts `times = 0` although its message says
  "greater than 0" (`rarefy(times = 0)`); the schema gives `rarefy()`'s
  `times` a minimum of 0, as the code does.

Choices that a function refuses in some contexts (a tree-only plot of a
result without a tree, `alternative = 'equivalence'` without an
`lfc_threshold`, ...) are listed as "context" in `SCHEMA_PROBE_SKIP`.
Some of these could become `when` conditions or `rules` in a later pass.


## Part B as built (2026-12-03)

The owner reviewed Part A and asked for Part B.

### One references table

- `R/references.r` holds every reference cited in the help pages, once:
  446 of them, keyed by first author's surname and year (`bray1957`, with
  a letter when that isn't enough, `chao2014a`; software by name,
  `vegan`; three Legendre & Legendre sections keep their own keys).
- Every `@references` block now reads `` `r mieco_refs('key', ...)` ``,
  roxygen's inline code, so the help pages print the table's text. The
  table was built from the 225 blocks that were there (642 entries);
  where one work was written differently on different pages, one text
  was kept: the one with a DOI and without `--`, and the commonest. 51
  pages changed text: added DOIs and issue numbers, consistent dashes, a
  few titles. Four were fixed by hand: Aitchison (1986) without the DOI
  of a review of the book; Lin & Peddada (2024), "adjustments"; Pedregosa
  et al. (2011) with its JMLR URL; Dos Santos et al. (2026), whose two
  pages gave two titles (the longer was kept; **check it**).
- `list_references(keys)` (exported) gives the table, each text parsed
  into authors, year, title, source and DOI.
  `tests/full/{build,validation}/test-references.r` checks that every reference is cited by
  some page, and that every dated one parses.

### Registry columns

Every lister (`list_methods()`, the `list_*()` of each registry,
`list_metrics()`, `list_norms()`), and so the schema's choices, gains,
before `seed`, `tree`, `added`:

| Column | Source |
|:--|:--|
| `input` | `METHOD_INFO` (`tests/full/schema/method_info.r`), observed by `data-raw/method_input.r`, and checked again by `tests/full/{build,validation}/test-method_info.r` |
| `continuous`, `covariates`, `blocked`, `random` | computed from the functions and the schema (`groups`'s class, `design`, `strata` / `subjects`, the `formula` model's random effects) |
| `cost` | `METHOD_INFO`, measured by `data-raw/method_cost.r` |
| `draws`, `cpus` | computed from the functions' formals |
| `citation` | `METHOD_INFO`: keys of `list_references()` |

- **`input`**: `counts` (refuses non-integers, or models counts:
  `int_only`, `zero_free_ok = FALSE`), `proportions` (the same result
  when each sample of a zero-free table is scaled by its own factor),
  `abundances` (neither), `absolute` (in the vocabulary, used by no
  registered method yet), and `distances` / `values` for the methods of
  `dist_ord()`, `dist_test()` and `alpha_test()`. The test reruns the
  classification, so a method that changes behaviour fails it. Some are
  empirical rather than theoretical: ANCOM-BC, LinDA and the PhILR
  distance are scale-invariant in principle but not to 1e-6, so they are
  `abundances`.
- **`cost`**: the exponents of n and p, rounded to a half, from timings
  at a base size (doubled until a run takes 50 ms) and at twice the
  samples and twice the features, one thread. Permutations and draws are
  held fixed (`draws` says which methods grow with them).
- **`citation`**: the method's own paper(s), chosen from its help page's
  references; empty for textbook tests (Welch's t-test, linear models,
  the plain per-feature DA tests).
- The registries' own columns stay; `int_only` and `zero_free_ok` are
  checked against `input`.
- Matchers (`match_*()`) are unchanged.

### `tier` and `use_when`

Proposed for all 179 methods (33 recommended, 74 standard, 72
specialist) on a review page, with the reason for each tier. **The owner
approved all of them as proposed on 2026-12-03.** They are
`METHOD_GUIDE` (`tests/full/schema/method_guide.r`), which `method_info_cols()` adds to
every lister as `tier` and `use_when`, after `citation`; the schema's
choices carry them too. `test-method_info.r` checks that every
registered method has both.

### Topics

- `R/topics.r`: `TOPICS` places every export (and every other page of
  the reference index: `plot()` methods, datasets, topics) in a pkgdown
  section and, for a function, under one README task;
  `TOPIC_SECTIONS` and `TOPIC_TASKS` give the sections and tasks in
  order. It was built from the README and `_pkgdown.yml` as they were.
- `data-raw/topics.r` writes the README's "What's Included" table
  (between `<!-- topics:start -->` and `<!-- topics:end -->`) and
  `_pkgdown.yml`'s `reference:` block. The index now lists pages instead
  of `has_concept()` selectors; the pages are the same.
- `tests/full/{build,validation}/test-topics.r` checks that every export is placed under a
  task, every index entry is a page, and both files are as generated.
- One new README task, "Programmatic access", for the listers,
  `mieco_schema()`, `mieco_check()` and `list_references()`.


## Merged with the one-class design (2026-12-03)

Results became `c('mieco', <base>)` with a `.mieco` attribute (kind
chain, plots), and plotting moved from `plot.mieco_<kind>()` methods to
the exported `plot_<type>()` routers and internal `plot_mieco_<kind>()`
drawers. The owner's rulings for the schema: describe no S3 methods; give
every exported `plot_*()` a full descriptor with each kind's own
arguments; the atima web UI calls `plot_<type>()` directly, never
`plot()`, so no entry has a `type` field. What changed:

- **Entries are the exports only** (342, with `is_mieco()`, the 40
  routers, `plot_tree()`, and the five count-table plots under their new
  names `plot_abundance()`, `plot_composition()`, `plot_frequency()`,
  `plot_ternary()`). `mieco_schema('plot.mieco_ord')` is an error.
- **Plot entries** have `plot` (the router's type) and `kinds`, named by
  result kind, each `list(page, default, plots, args)`:
  `mieco_schema('plot_scatter')$kinds$ord$args`. `args` are the drawer's
  formals minus `x` and `type`, keeping only those that apply to this
  plot; descriptions come from the kind's `<page>_plots` help page
  (section "Arguments", else "Plots", else `\arguments`), with the
  per-plot part picked out. `PLOT_PAGES` maps the kinds whose page isn't
  `<kind>_plots`. The router's own `...` has `to = "x"` (`"tree"` for
  `plot_tree()`).
- **Which arguments apply to which plot**: `PLOT_ARG_PLOTS` (and
  `DA_PLOT_ARGS` / `DA_KIND_ARGS` for the DA drawers) in
  `R/schema_specs.r` add `when_is('type', ...)` to the drawer specs;
  the entries turn that into inclusion and drop the condition. Decided
  from the `_plots` pages and checked empirically: the test passes
  `stop()` for each listed argument to the drawer and fails if a plot
  never reads one it lists ("unread" in `SCHEMA_PROBE_SKIP` for the
  context-dependent ones).
- **`returns`** is `class`, `kind` (the `.mieco$kind` chain), `plots`
  (default first; `plots_depend = TRUE` where the result's own
  `.mieco$plots` decides), `as_data_frame`, `predict`, `figure`.
  `FN_RETURNS` stores class, kind and, where it differs from the kind's
  plots, `plots`; it was regenerated from the probes. Routers return
  `list(figure = TRUE)`.
- **`mieco_check(fn, args, data, kind)`**: for a plot function, `kind`
  (a kind chain, or the result itself) selects the kind's args; without
  it, each argument is checked against the union of kinds. A kind the
  plot can't draw, or a result whose `.mieco$plots` lack the plot, is an
  error naming the plots it has.
- `LEGEND` is a choice of `graphics::legend()`'s keywords (or `NULL`).
  `SCHEMA_PLOT_PROBES` adds results for plots the main probes don't
  reach (core groups, a DA table, a LEfSe tree, ...).
- **Topics**: `plot.mieco_<page>` became `<page>_plots`,
  `plot_longitudinal` `longitudinal_plots`, `mieco_display` `mieco`;
  `plot.mieco`, `mieco_plots`, `mieco_norm` and the routers (page
  `mieco_plots`, task Plotting) were added; the `predict.mieco_*` rows
  became one `predict.mieco`. README and `_pkgdown.yml` regenerated.

The "As built" notes above about the 89 `plot()` methods and the S3
registry lookups describe Part A before this change.


## Open items closed (2026-12-03, after the review of `e688b3a`)

### `count_values`: what a function's count table may hold

- Every entry of a function that takes a count table (an argument of
  type `counts`, or that accepts one in `forms`; `diablo()`'s list) has
  `count_values`, in the registries' `input` vocabulary: `counts`,
  `proportions`, `abundances` (`absolute` is in the vocabulary, unused).
  This replaces the plan's `input: 'integer'`; the entry's `input` stays
  the first argument's type. The name isn't rbiom's `counts`, which meant
  rarefied or not.
- Where it comes from (`schema_count_values()`):
  - a method of a registry (`shannon()`, `deseq2()`, ...): its row's
    `input`, from `METHOD_INFO`;
  - a wrapper (`alpha_div()`, `beta_div()`, `normalize()`, `count_ord()`,
    `da_test()`, `da_sensitivity()`, ...): `"method"`, with
    `count_values_by` naming the selector, whose choices carry `input`;
  - every other function (71): `FN_COUNT_VALUES` in `R/schema_specs.r`,
    observed by `data-raw/fn_count_values.r`.
- The observation (`schema_observe_values()` in
  `tests/full/schema_probes.r`, shared by the script and the test) runs
  the function's probe with the table plus 0.5: an error, or a warning
  about whole numbers, makes it `counts`. Else each sample of the table
  plus 1 is multiplied by its own factor: the same numbers (to 1e-6) make
  it `proportions`, else `abundances`. A plot is compared on the numbers
  in the device's display list. `SCHEMA_VALUES_PROBES` gives
  `envfit()`, `assoc_network_compare()` and `first_differences()` a call
  with a count table. `test-mieco_schema.r` observes the 71 again and
  fails, naming the script, when one changes.
- A warning about whole numbers counts too, unlike in
  `data-raw/method_input.r`: `dmm()` warns that it models raw counts. So
  `assoc_network_compare()` is `counts` with the probe's SparCC networks
  (SparCC warns about fractions), while `sparcc()`'s registry row says
  `abundances`. The owner left `sparcc` to me (2026-12-03): it stays
  `abundances`. Counting warnings for the registries too would also have
  made `ancombc2` `counts`, whose warning is only about its optional
  sensitivity analysis, so a warning is no reliable sign that a method
  models counts; the registries keep their rule (a refusal, or
  `int_only` / `zero_free_ok`). **For the owner**: `replace_zeros()`'s
  `czm`, `gbm`, `sq` and `bl` warn "give it counts, not proportions"
  (they use each sample's total as its reads) but are `proportions` by
  that rule.

### Plain text

- 259 strings (253 `desc`, 6 `null`) held LaTeX from `\eqn{}`, 212 of
  them `\times`. `rd_text()` now gives an `\eqn{}`'s plain-text second
  argument where it has one, and otherwise renders the LaTeX with
  `latex_plain()`: symbols as Unicode (`LATEX_SYMBOLS`, written as code
  points so that the file stays ASCII), `\mathrm{}` and function names
  as words, `x_{ij}` as `x_ij`, `n^{1/3}` as `n^(1/3)`, `\sqrt{}` as a
  root sign with parentheses round more than one character.
- The test walks every string of every entry (choices and the kinds'
  arguments included) and fails on a backslash or a `_{` / `^{` group.

### Rules between arguments

- `FN_RULES` (`R/schema_specs.r`) has 108 rules for 56 functions, from
  an audit of the functions' checks that name two arguments:
  - a tree or `taxa_dm`, at most one (`at_most_one()`), for the 13
    functions that take both, and for `alpha_div()` and `beta_div()` only
    with the metrics that take `taxa_dm`. Not `one_of`, as planned: a tree
    can come with the counts, and a function may need neither;
  - `rarefy()`'s `depth` / `coverage`, `hill_standardize()`'s,
    `isomap()`'s `radius` / `n_neighbors`, `mantel_correlogram()`'s
    `breaks` / `n_classes`, `principal_response_curves()`'s `strata` /
    `plots`, `coda_dendrogram()`'s `basis` / `tree`: at most one;
  - the 16 models of `DA_MODELS`: `groups` or `formula`, not both, and
    `term` only with `formula`; `permanova()`: exactly one;
  - the wrappers: `given` or `formula`; `alpha_test()` and `da_test()`:
    `given` needs `groups`;
  - one-offs: `deseq2(alternative = 'equivalence')` needs `lfc_threshold`
    > 0; `maaslin3(warn_prevalence = TRUE)` needs `transform = 'log'` and
    not `norm = 'rclr'`; `alpha_lm()`'s `mu` and `alternative` need a
    t-test (`by = 'onedf'`, `pairwise`, `at` or `trend`); `coda_lasso()`
    with `n_folds` of 0 or 1 needs `lambda`; `da_sensitivity()`'s
    `scale_sds` needs a DA test that has `scale_sd` (gone 2026-12-08: the
    settings are now the methods' own arguments in `...`, see
    da_sensitivity.md; `zeros` and `pseudocount` are at most one for the
    DA methods with both);
    `composition_power()`'s pilot `counts` or `pi` with `theta`, `depths`
    and `sizes`; `dirmult_lm()`'s `load` and `load_sd` together;
    `envfit()`'s `data` or `counts`, and `margin`, `norm`, `pseudocount`
    only with `counts`; `plot_abundance()`, `plot_ternary()`,
    `plot_tree()`, `hill_extrapolation()`, `assoc_network_compare()`,
    `alpha_ttest()`, `alpha_wilcoxon()`, `alpha_power()`.
- The rule format grew, as little as these needed: `when` may scope any
  rule (not only `requires` / `forbids`); the elements of `one_of`,
  `any_of`, `requires` and `forbids` may be conditions as well as names;
  conditions gained `not` and `min` / `max` (with `exclusive_*`).
  `forbids` counts only values given, not defaults (`isomap()` accepts
  `radius` with the default `n_neighbors`). **atima's rule reader must
  learn these.**
- `mieco_check()` skips a rule whose `when` or `one_of` / `any_of` names
  an R-only argument, and R-only names in `requires` / `forbids`: it
  can't know them. Messages name the conditions:
  "`coverage` can't be given when `depth` is given."
- `test-mieco_schema.r`: for each rule, `schema_rule_calls()` builds from
  the probe a call with the rule kept (which must run) and one per way of
  breaking it (each must fail, in the function and, where no argument is
  R-only, in `mieco_check()`). `SCHEMA_RULE_VALUES` and
  `SCHEMA_RULE_SETUP` give the values and changes it needs. The choice and
  limit checks now keep the rules (`schema_rules_keep()`), so the
  "context" skips that were rules are gone: `alpha_lm$alternative`,
  `deseq2$alternative`, `maaslin3$transform`, `coda_lasso$n_folds`,
  `coda_lasso_pairwise$n_folds`, `da_sensitivity$scale_sds`,
  `envfit$pseudocount`.
- Left out, because the rule language can't say them: a `permutations`
  matrix with `strata` (a form, not a value), `random_forest()`'s single
  values with recursive feature elimination (a length), `enterotype()`'s
  `counts` only with distances (a type), `coda_lasso(family =
  'binomial')` and `random_forest(criterion = 'squared_error')` (the
  data). The remaining "context" skips depend on the data or on the
  result drawn (a plot of a result without a tree, permutation
  importance not computed): `.mieco$plots` and `mieco_check(kind = x)`
  cover the plots a result lacks.
- `isomap()`'s `n_neighbors` accepts `NULL` in the schema, as the
  function does with `radius`.

### The documented limits, enforced

Every "not checked" entry of `SCHEMA_PROBE_SKIP` is gone: the function
now refuses the value, or the limit was the schema's mistake and is
fixed there.

- **Now refused**, with a message naming the limit. The new
  `check_limits(value, name, fn)` in `R/validate.r` reads the limit from
  the schema (`schema_spec(fn, name)`), as `validate_*()` already did
  for theirs: `secom_*()`'s negative `max_bias_corr`; `beta_div()`'s,
  `beta_div_rarefied()`'s and `minkowski()`'s `power <= 0`
  (`validate_power()`); `cross_assoc()`'s `alpha`
  of 0 or 1 (it used `validate_alpha()`, which is inclusive, for GUniFrac);
  negative `permutations` in `mirkat()`, `species_accumulation()` and
  `varpart()`, now checked whether or not they are used; `seed` outside
  the integer range in `diablo_tune()`, `splsda_tune()` and `varpart()`
  (`validate_seed()`; their message changed from "a whole number");
  `divergence()`'s negative `pseudocount`; and plot arguments:
  `envfit` results' `p_max` outside [0, 1],
  `simper`'s `alpha`, and `n_features = 0` for `indicator_species`,
  `lefse` and `types` results.
- **Bugs**: `coda_lasso_pairwise(max_iters = 1)` stopped with R's
  "missing value where TRUE/FALSE needed" when every fold's
  cross-validation error was `NA`; it now says that `max_iters` was
  reached in every fold, and to raise it (its `min` probe moved to
  "context", like `combat()`'s). `validate_times()` accepted `times = 0`
  against its own message: it now reads the minimum, 1, from
  `PARAM_SPECS$times` ("`times` must be NULL or a whole number of at
  least 1"), and `rarefy()`'s `times` override is gone.
- **The schema was wrong** (the help or the code says otherwise; **for
  the owner**):
  - `assoc_network()`'s and `assoc_pairs()`'s `threshold`,
    `sparcc()`'s `exclusion_threshold`, `assembly_processes()`'s
    `rc_threshold`: at least 0, no maximum. The code says "a single
    non-negative number", and `test-assoc_pairs.r` checks that
    `threshold = 2` keeps no pair. Above 1, nothing passes.
  - `secom_*()`'s `max_bias_corr`: at least 0, no maximum: the help says
    `Inf` turns the filter off.
  - `maaslin2()`'s `min_abundance` and `min_variance`: any number.
    `test-maaslin2.r` gives `-1` to count zeros as present and keep
    constant features, as MaAsLin 2 allows.
  - `composition_power()`'s `sizes`: at least 1, as `power_sizes()`
    says; `test-power_analysis.r` simulates groups of one sample, as
    HMP's `MC.Xmcupo.statistics()` does.
  - `lefse()`'s `lda_threshold`: any number: `test-lefse.r` checks that a
    negative one reports every feature that passes the tests (scores of
    exactly 0 too). The help now says so.
  - `umap()`'s `n_epochs` and `pacmap()`'s `n_iters`: at least 0, as the
    code's messages say; 0 returns the starting layout. The help now says
    so.
  - `beta_div()`'s and `beta_div_rarefied()`'s GUniFrac `alpha`: from 0
    to 1 inclusive, as the help says (it was the significance level's
    open interval).
  - `mantel_regression()`'s `alpha`, and the `alpha` of
    `mantel_correlogram` and `mantel_regression` plots: from 0 to 1
    inclusive, as the code says (`alpha = 1` keeps every term).
  - `rarefaction_curve` plots' `depth`: at least 0, as the code says.
- `spiec_easi_mb$lambda`, `plot_mieco_diablo$axis` / `$cutoff` and
  `plot_mieco_fastancom$labels` were stale: the functions already refused
  those values.

### Locale-independent references test

`test-references.r` rendered each page's references with
`tools::Rd2txt()`, which writes accented letters differently without a
UTF-8 locale, so `gini1912`, `hellinger1909` and `palareaalbaladejo2015`
were "not cited" there. It now reads the parsed Rd's text with
`rd_text()` and compares UTF-8 bytes.


## What a method needs of the data; one evaluator (2026-12-08)

A review found that the schema described arguments well but said little of
what a method needs from the dataset, and that its conditions were
evaluated in three places that differed (mieco's `rule_holds()`, and an R
and a JavaScript copy in atima). A probe of 4,732 atima page runs over 14
stress datasets found that every run-time failure was a choice the schema
had offered as valid. What changed:

| What | Where |
|:--|:--|
| `mieco_resolve()`, `mieco_data()`, the evaluator (conditions, rules, needs, the wrappers' design) shared with `mieco_check()` | `R/mieco_resolve.r` |
| `FN_NEEDS`, `DATA_RULES`, `PLOT_ARG_METHODS` | `R/schema_specs.r` |
| The needs against the functions, on datasets that each fail one need | `tests/full/schema_needs.r`, `tests/full/validation/test-schema_needs.r`, `data-raw/schema_needs.r` |
| The conditions' test vectors | `inst/schema/conditions.json`, made by `data-raw/schema_conditions.r`, checked by `tests/full/build/test-schema_conditions.r` |
| `mieco_resolve()` and the rest | `tests/full/{build,validation}/test-mieco_resolve.r` |

- **The data summary** (`data` of `mieco_check()` and `mieco_resolve()`)
  gains, all optional: per column `n` (samples per level, in the order of
  `levels`) and `n_missing`; `n_features` (default: the features'
  number), `tree` (default: `tips` given) and `values` (`"counts"`,
  `"proportions"`, `"abundances"`). `mieco_data(counts, data, tree)` makes
  it from the objects.
- **Needs** not about an argument are an entry's and each registry
  choice's `needs`: `values` (derived from `input` / `count_values`;
  FN_NEEDS may say more), `tree` (from the registry's `tree` / `phylo`,
  and FN_NEEDS), `min_samples`, `min_features`,
  `more_samples_than_features`.
- **Conditions about the data**, for rules on a `samples` argument (the
  column it names, or the values): `n_levels`, `max_levels` (as before),
  `min_levels`, `class`, `min_per_level`, `complete` (on `data`: every
  column), `levels_below_samples` (fewer levels than a share of the
  samples, a number or an argument's name: `lefse()`'s `boot_fraction`).
  `constant_within` (the same in all the samples of each value of another
  argument's column: `permanova()`'s tested variables in its `plots`; read
  from the summary's `constant` field of that column, which `mieco_data()`
  gives; of a `formula`, about its tested terms).
  `DATA_RULES` holds the rules that use them; an entry's `rules` are its
  FN_RULES and its DATA_RULES. A condition the summary can't settle holds.
- **Conditions about several values, and two arguments** (2026-12-23):
  `some` and `none` for an argument that takes several values (at least one,
  or none, of them is one of these; `is` never holds for several), and
  `above`, a number greater than another argument's, which holds when
  either isn't a number ("auto"). They are each other's negations (`some`,
  `none`), so a rule with one turns round into a `when` with the other:
  `alpha_clme()`'s `nodes`.
- **Parts** (2026-12-23): `FN_PARTS` has the tables that a function's
  results can have where they are not all those of its kind
  (`RESULT_PARTS`): tests, ordinations, source tracking. `test-probes.r`
  compares both with the probes' results.
- **Under a wrapper**, the method's rules apply, with the wrapper's names
  (`WRAPPER_ARG_NAMES`: `dist_test()`'s `groups` is `mantel()`'s `y`),
  except those about how the method is called (`groups` / `formula` /
  `term`, which the wrapper's design check covers); and the class the
  registry's `groups` column gives, which the wrapper checks. The design
  check is complete: "groups" needs `groups` (or, for `alpha_test()` and
  `da_test()`, a formula of one term); "model", `groups` or `formula`.
  `da_sensitivity()`'s settings come from the chosen row's `settings`,
  now a character vector (the `DA_SETTINGS` special case in
  `mieco_check()` is gone).
- **`when` includes rules turned round** (`rules_as_when()`): a rule that
  forbids an argument when its conditions hold adds their negation (an
  `any` of the negations, for several) to the argument's `when`; a rule
  "when A is given, B must be ..." adds B's conditions to A's `when`. Only
  conditions that can be negated (`is`, `not`, `is_null`, `not_null`;
  not `min` / `max` or the data's). atima's `rules_as_when()` and
  `requires_when_given()` can go.
- **`mieco_resolve()`** reports every problem (`missing`, `invalid`,
  `data`), each argument's `active` / `why` / `required` / `default`, and
  per registry choice why the data or the other arguments rule it out
  (its needs, its method's rules, the entry's rules that name the
  selector, judged with the candidate's defaults and the shared values).
  `mieco_check()` is `mieco_resolve()`'s first problem, so they can't
  disagree.
- **Verified by running.** `test-schema_needs.r` runs every method of
  `alpha_test()`, `da_test()`, `dist_test()`, `dist_ord()`, `count_ord()`,
  `alpha_div()` and `beta_div()`, and the other functions atima's pages
  call that have data needs, on eight datasets (a base one; six groups;
  a numeric `grp`; missing values; a level of one sample; more features
  than samples; proportions; no tree), and fails where
  `mieco_resolve()` and the run disagree. Allowed (`NEEDS_LENIENT`): the
  DA methods that model counts but don't refuse proportions
  (`dirmult_ttest`, `dirmult_lm`, `maaslin3`, `indicator_species`,
  `metagenomeseq`, `metagenomeseq_zig`), and `hill_extrapolation(incidence
  = TRUE)`.

### What the rule language still can't say

- Failures that depend on the values, not on what a summary holds: edgeR's
  and limma-voom's filter leaving no feature, a sample with one non-zero
  value for CSS, a random intercept confounded with the fixed effects,
  a singular covariance beyond "more samples than features" (LDA needs
  more samples than features *plus groups*, and no collinear feature).
- Relations between a number and the data other than levels:
  `n_folds` against the number of samples or the smallest class
  (`random_forest()`, `coda_lasso()`); `log_ratio_features()`'s `n`
  against the features ranked. Their defaults now adapt instead (see
  "Defaults chosen from the data" below); a number given is still not
  judged against the data.
- A numeric column given where categorical groups are taken: the summary
  now has `n_distinct`, which `n_levels` and `levels_below_samples`
  count; `min_per_level` still holds for a numeric column (no counts per
  value), and `min_levels` / `max_levels` don't count it (an outcome may
  be numbers).

- `values` conditional on another argument (`hill_extrapolation()` reads
  proportions with `incidence = TRUE`).
- Results' contents (a network with no edges, no core features to plot).

## Defaults chosen from the data (2026-12-08)

Where a default failed on ordinary but awkward data and a working value
follows from the data, the default is now `"auto"` (it was `NULL` at
first, with a warning; `NULL` still means the same), and the function says
what it chose: `say_auto()` signals a condition of class `c("mieco_auto",
"message", "condition")` (`fn`, `arg`, `value`, `columns`) and prints its
one line to stdout, once per call; the history records the value chosen.
The schema gives such an argument `auto`, and `mieco_check()` accepts
`"auto"` for it. A value given is never changed.

Also `"auto"` now: `rarefy()`'s, `alpha_div_rarefied()`'s and
`beta_div_rarefied()`'s `depth`, `alpha_power()`'s `test`; already
`"auto"` and now said: `tsne()`'s `learning_rate` and `gradient`,
`decontam()`'s `method`. Considered and left for the owner: the
pseudocount of the log-ratio methods (`NULL`: half the smallest value
above zero; 42 functions, and its own `mieco_pseudocount` warning),
`coda_lasso()`'s `family` and `lambda_min_ratio`, `random_forest()`'s
`criterion` and `max_features`, `limma_voom()`'s `span`, `nestedness`'s
`n_swaps`, `mantel_correlogram()`'s `n_classes`, `tsne()`'s `perplexity`
and `umap()`'s `n_neighbors` (clamped silently), `dmm()`'s `n_types`
(cut silently), `assoc_pairs()`'s `threshold`.

| Default | Now | Commit |
|:--|:--|:--|
| `n_folds` of `random_forest()`, `coda_lasso()`, `coda_lasso_pairwise()`, `elastic_net()`, `splsda_tune()`, `diablo_tune()`; `feature_volatility()`'s `rfe_folds` | 5 or 10, or as many as the smallest class has samples (or the samples, for numbers; for RFE, half the training set), at least 2 | ee7b7d3 |
| `formula = NULL` of `forward_select()`, `bioenv()` | every (numeric) column, but those with one value or none among the samples | 1f2101d |
| `log_ratio_features()`'s `n` | 5, or half of a ranking of fewer than 10 | b9136ea |

Not adapted: the power analyses' `sizes` for groups of 2 (`replace =
TRUE` would give one, but overstates power; 7bbead9 says so in the error
and adds the schema rule for `alpha_power()`'s resampling).
`assembly_processes()` now follows `?mieco_missing` (be135e0). The data
summary's `n_distinct`: 52add6c.

Missing values: `envfit()`'s `na.rm` now defaults to `TRUE`, and
`volatility()` and `feature_volatility()` leave out samples with a
missing subject, state or group (they compare means and pair no samples),
each with the `mieco_na_dropped` warning. `first_differences()`,
`first_distances()` and `nmit()`, which pair samples, still refuse NA.

### More "auto" (2026-12-09)

What was "left for the owner" above is now `"auto"`, with the same
message: the `pseudocount` of every function that had `NULL` (68 exports,
through one helper, `auto_pseudocount()`: none without zeros, and then
nothing said; else half the smallest value above zero to two significant
digits, so the value said is the value used; `mmuphin()` keeps MMUPHin's
exact value), `family` and `lambda_min_ratio` of the lasso functions,
`random_forest()`'s `criterion` and `max_features`, `limma_voom()`'s
`span`, `nodf_test()`'s `n_swaps`, `mantel_correlogram()`'s `n_classes`,
`tsne()`'s `perplexity`, the `n_neighbors` of `umap()`, `isomap()` and
`diffusion_map()`, `umap()`'s `n_epochs`, `dmm()`'s and `enterotype()`'s
`n_types`, the `threshold` of `assoc_pairs()` and `assoc_network()`, and
the power analyses' `sizes`. A value not round (`perplexity`,
`learning_rate`, `span`) is said to 3 or 4 digits, and the history keeps
it whole. `say_auto()`'s `fn` is the outermost function running that takes
the argument, and an argument is said once per call. Rules on a value not
given use `when_auto()`, `any(is_null, is "auto")`.

Not made "auto": `n_axes` (the user's choice of axes; cut to what the
data allow, as now), `pacmap()`'s `n_neighbors` (its reduction is
PaCMAP's own), `dbmem()`'s `threshold` and `replace_zeros_mult()`'s
`delta` (rules whose values can't be said and given back exactly),
`hill_standardize()`'s `coverage`, the DA methods' `contrast`,
`conqur()`'s `ref_batch`, `alpha_lm()`'s `at` (choices the user owns), and
the fixed pseudocounts that are a reference's own (`ancombc2()`,
`log_ratio()`, SECOM: 0; `dirmult_*()`: 0.5; SPIEC-EASI: 1).

### Four gaps atima found (2026-12-08, after the "auto" work)

- `da_sensitivity()`'s `...` is its base run, `da_test()`'s arguments
  after `test` too: the `...` spec has `via = "da_test"`, and the core
  takes that wrapper's arguments, rules, design check and argument names.
- `params` has every argument but `...`, R-only ones marked `r_only`.
- `supplies` (of `mieco_check()` and `mieco_resolve()`): the R-only
  arguments the caller gives. With it, rules on them are judged (one
  supplied is set, with a value not known here; one not supplied is not
  given); without it, they are left to the function as before, but `...`
  is never given, so an `any_of` / `one_of` with `...` asks for the rest
  ("`formula` is needed.").
- The design check refuses `groups` with a `formula` where the wrapper
  does: a method of one grouping, and the model methods of `dist_test()`,
  `dist_ord()` and `count_ord()` except `mirkat`, whose formula holds
  covariates of `groups` (`MODEL_COVARIATES`). A one-term formula of a
  backticked column (`` ~ `Body Site` ``) is that column; the functions
  that read the term's label (`da_formula_groups()`, `fastancom()`) now
  drop the backticks.
- Still not said: `fastancom()` needs `groups` (its term) when `formula`
  has more than one term; the rule language has no condition on a
  formula's number of terms.


## Choices the functions take (2026-12-09)

atima offered `core_features(norm = "clr")`, which the schema listed and
`mieco_resolve()` passed, and the function refused at run time. Every
`norm` (and `y_norm`) took its choices from all of `list_norms()`, and the
drift test ran only fixed choices, not a registry's. An audit ran every
offered choice of every `choice` argument of every export through its
probe, and then each choice with every other logical or fixed-choice
argument set to each of its values.

- **`FN_NORMS`** (`R/schema_specs.r`): the 38 functions that take only
  some norms; their `norm` is `from = "norms"` with a `subset`, so the
  others are not offered and `mieco_check()` refuses them ("`norm` must be
  one of: ..."). Groups: `none`/`percent` (core and decontam functions),
  no log-ratio norms (abundance partitions, SIMPER), size factors (DESeq2,
  edgeR, voom, metagenomeSeq, `size_factors()`), each sample on its own
  (the models that predict or score held-out samples), MaAsLin's own, all
  but `chisq` (`da_lm()`, `da_ttest()`, `da_wilcoxon()`, `limma()`), and
  for `lda()` and `mahalanobis_distance()` all but the norms whose
  features add up to a constant (`percent`, `clr`, `rclr`, `chisq`: the
  covariance is always singular). `pseudocount`'s `when` now names only
  the norms the function offers.
- **Rules** for the norms refused with another setting: `maaslin2()`
  (`transform` "logit"/"ast" need "percent" or "none"; "log" not with
  "clr"), `maaslin3()` ("log" not with "rclr"), `varpart(chisquare =
  TRUE)` (only "none"), `beta_partition()` and `beta_partition_multi()`
  (the incidence indices take no norm; `norm` has `when` on the abundance
  indices), `beta_div()` and `beta_div_rarefied()` (a metric of
  `BETA_METRIC_NORMS` refuses the norms it never takes, under the
  wrapper's own `norm`; rarefied counts all add up to the depth, so
  `beta_div_rarefied()`'s Mahalanobis distance refuses `"none"` too),
  `indicator_species(negative = TRUE)` (only the correlation indices), `alpha_power(analytic = TRUE)` (no Wilcoxon or
  Kruskal-Wallis test), `ancombc()` (`sensitivity = TRUE` not with
  `zeros`).
- **`mieco_resolve()`'s `choices`** now also cover every fixed-choice
  argument that a rule names (`maaslin2()`'s `transform`, ...), and a
  choice is marked by a rule that refuses it, or that it sets off (an
  "invalid" problem on the argument, or from a rule whose `when` names
  it), as well as by the data. A method's own rules count under its
  wrapper (`da_test(test = "maaslin2")`'s `norm`).
- **Functions changed**: `da_lm()`, `da_ttest()`, `da_wilcoxon()`,
  `limma()` and the other `da_input()` users refuse `norm = "chisq"` with
  an input error (it was R's `match.arg()` error); `forward_select()` and
  `principal_response_curves()` with `norm = "clr"` or `"log"` failed on a
  table without zeros (the "auto" pseudocount, 0, was passed on as a value
  given; their `pseudocount`, and `lda()`'s and `mahalanobis_distance()`'s,
  are now in the drift test, no longer skipped); `varpart()`'s chi-square refusal and `alpha_power()`'s
  `analytic` refusal now name their argument; `clust` refuses infinite
  distances with an input error (Bray-Curtis of clr values gave R's
  `hclust()` error).
- **The test**: `tests/full/{build,validation}/test-schema_choices.r` runs every offered
  choice, and every registry row left out, through the probes, and the
  wrappers' `norm` with every metric. A choice refused must be ruled out
  by `mieco_resolve()` for the same call, or listed in
  `SCHEMA_PROBE_SKIP` with the reason the probe's data can't take it.
- **Found and left** (for the owner): `bray()`, `motyka()` and the other
  abundance metrics accept log-ratio norms and return negative or
  infinite "distances" (vegan warns); `maaslin2(norm = "none")` with
  `transform = "logit"` or `"ast"` needs values within [0, 1] or [-1, 1],
  which the rule language can't say (no condition on `values`); `varpart()`
  refuses a norm with distances as `x` (a type, which a rule can't say); `splsda()`
  and `diablo()` take every norm, but `predict()` refuses those that
  depend on the whole table.


## Messages in the caller's words (2026-12-09)

A form labels its controls ("Normalization", "Transform") and its choices
("CLR", "Log"); the messages named R's arguments (`` `norm` can't be
"clr" when `transform` is "log". ``). `mieco_resolve()` and
`mieco_check()` take `labels`:

- `NULL` (the default): every message is word for word as before;
  `tests/full/{build,validation}/test-schema_labels.r` pins a representative set (problems of
  each kind, `params`' `why`, `choices`' reasons, the needs of the data).
- A list named by argument, each a label (`"Normalization"`) or
  `list(label = , choices = c(<id> = <label>, ...))`. Then an argument is
  named by its label, else as R does; a choice by its label, else, for a
  registry's choice, by the registry's `name` ("Centered Log Ratio"),
  else quoted as before; a setting chosen (`` `test = "deseq2"`: ``) reads
  "Test DESeq2:"; and the wrappers' design messages drop "(see the
  `design` column of the methods' list)".
- One mechanism: while a call of theirs runs, `MSG_LABELS` holds the
  labels and the arguments' specs, and `msg_arg()`, `msg_val()`,
  `msg_setting()` (`R/mieco_resolve.r`) write every argument and choice
  that `rule_text()`, `rule_must()`, `rule_problems()`, the design and
  needs messages and `schema_value()`'s checks (`R/mieco_schema.r`)
  compose. Errors a function raises when it runs keep R's words, labels or
  not.


## Plot options for the web app (2026-12-09)

- **`plot_curve()`** of `rarefaction_curve()` and `hill_extrapolation()`
  results: `x_max` (the x axis's upper limit, `NULL` for the largest x;
  the y axis fits what is shown) and `x_scale` (`"linear"`, `"log"`,
  `"sqrt"`), named as `p_max` and `col_scale` are. No "auto" limit: a log
  or square-root axis already shows the shallow samples beside a very
  deep one, and a limit chosen from the data would hide that sample.
- **`plot_box()`** of the alpha tests: `p_max` (0.05), brackets only for
  the pairs at most that, the caption saying so. `metric` chooses among
  the metrics of a result of several; `mieco_resolve(kind = <result>)`
  marks an argument whose choices are in the result (`choices_in`)
  inactive when the result has one.
- **`colors`** replaces `col` as the plots' color argument (schema,
  help, messages), and the default qualitative palette is Okabe-Ito
  (`plot_palette()`), "Dark 3" only beyond 8 categories.


## Objects as `counts` (2026-12-10)

- A table made from an rbiom, phyloseq or (Tree)SummarizedExperiment
  object has its samples in rows, however the object stores them:
  normalize(), rarefy(), count_rollup(), alr(), ilr(), philr(),
  replace_zeros*(), qmp_*(), batch_correct() and its methods
  (mieco_table() and batch_result(), from mieco_begin()'s `object`). A
  table given as such keeps its orientation (`margin`). rbiom keeps its
  taxa-by-samples layout by calling `mieco::rarefy(biom$counts, margin =
  2)`; the record (`.mieco`) it stores on `biom$counts` continues the
  history of what is made from the object.
- `margin` is recorded in the history but not shown in the methods text:
  it says how the input is laid out, not how the method was run.
- An object's sample metadata is `data` when `data` isn't given and an
  argument names one of its columns (data_from_counts()); not for
  envfit(), forward_select() and bioenv().


## schema.json (2026-12-24)

`inst/schema/schema.json` is `mieco_schema()` for every export, written out
for programs that have no R: the Python package, the command-line program,
the wrapper generators, atima's front end
([core_library.md](core_library.md), "Review and revised approach"). R stays
the source.

| What | Where |
|:--|:--|
| What makes the file's text, in base R | `tests/full/schema/json.r` |
| Writes the file | `data-raw/schema_json.r` (install mieco first: the descriptions come from its help pages) |
| Fails when it is stale | `tests/full/build/test-schema_json.r` |

### Layout

```
{ "format":     1,              the layout's version
  "about":      "...",
  "mieco":      "0.1.0",        the version described
  "functions":  { "<fn>": an entry }
  "arguments":  { "<key>": an argument }
  "registries": { "<from>": { "<id>": a row } }
  "references": { "<key>": a row of list_references() } }
```

- The fields of an entry, an argument and a row are `mieco_schema()`'s, in
  its words (`?mieco_schema`), with two differences, which avoid repeats:
  - `params`, and the `args` of `kinds` and `split`, are **keys of
    `arguments`**, in order, not the arguments themselves. 4,051 arguments
    are 1,645 distinct ones. In JavaScript:
    `s.functions.da_test.params.map(k => s.arguments[k])`. A key is the
    argument's name and the first place it is found (`cpus@abundance_classes`,
    `n_features@plot_bar:lefse`); it can change with any version, so a
    program reads the argument's `name` and never stores the key.
  - the `choices` of an argument with `from` are **ids of
    `registries[from]`**, in order (those the function takes, so `subset` is
    applied), not the rows.
- `mieco predict`, a command and no function, is not in the file, whose `functions` are the exports. The core has its entry
  (`MI_SCHEMA_COMMANDS`), which `mieco_schema("predict")` and `mieco schema predict` give by that name alone; the wrappers'
  generators have what files it takes in `data-raw/bindings/common.py` (`PREDICT`).
- `registries` has every one that a `from` names (`SCHEMA_REGISTRIES`: 13),
  each row with `fn`, `aliases` and `needs`; `references` has those that a
  row's `citation` names (153 of the 547).
- **Arrays.** R doesn't tell a value from a vector of one, so the file does:
  a field that can hold several values is always an array
  (`"class": ["mieco", "dist"]`, `"forbids": ["coverage"]`). `default` is
  the exception: an array only when the default is several values. (In
  `conditions.json`, a condition's `is` with one value is not an array: an
  evaluator should take both.)
- **null** as a `default` is `NULL`. No `default` at all means `required`
  (or `...`). R's `NA` is null too: a default only where null is also one
  of the `choices` (`nm` and `div` of the `list_*()` functions); in a row,
  no value.
- **Infinity** is the string `"Inf"`, as JSON has no number for it
  (`plot_bar()`'s `n_features` for `lefse()`; `upper` of two associations).
- Numbers have 15 significant digits where those give the number back, else
  17 (the steps of a `seq()`: `0.030000000000000002`).

### What in it is R's

A reader without R should treat these so:

- `default_expr`: R code for a default that the function works out:
  `n_cpus()`, `attr(fit, "alpha")` (the value of the ANCOM-BC fit given),
  `depth` (that argument's value), `interactive()`, `list()`,
  `valencia_centroids`, `if (progressive) 'level' else 'all'`. Never
  evaluate or pass it. `default` is then null, which is not a value to pass
  either: **leave the argument out**, and show `default_note` when there is
  one. A native port of a function has to work it out itself.
- `r_only` arguments take an R object (`counts`, `dm`, `tree`, `data`, a
  result) or a setting of the session (`cpus`). `type` says which; the
  program maps its own inputs (files, arrays) onto them.
- `type` `"model"`, and `forms` with `"formula"`: the text of an R formula
  (`"~ status + (1 | subject)"`), or the parts under "Models" in
  `?mieco_schema`, which only `mieco_check()` turns into text.
- `returns$class`, `as_data_frame` and `predict`, `kinds$page`, a row's
  `fn`, and the `wrappers` registry's `lister` and `matcher`: names of R
  classes, methods, help pages and functions.
- `choices_in`, `choices_part`, `choices_not`, `choices_attr`: where choices
  are in a result (`as.data.frame(x)`), which exists only at run time.
- The texts are plain but speak R (`` `NULL` ``, `` `TRUE` ``,
  `` `pcoa()` ``). A reference's `text` keeps Rd's `\doi{}` and `\url{}`.

It has the data of `mieco_check()`, not its code: the matching of names
(exact, then an unambiguous prefix, letters only), the conditions
(`conditions.json` tests an evaluator), and how a wrapper applies its
method's rules (`WRAPPER_ARG_NAMES`, `MODEL_COVARIATES`, the design check)
are in `R/mieco_resolve.r` alone.

### What the test catches

It makes the file's text again and compares it line by line, so any
difference is stale: a function, argument, default, choice, limit, rule,
registry row, reference or version, and a changed help text. It names the
lines. It needs no jsonlite; where that is installed, it also checks that
the file is JSON and is the same after being read and written.

- The text of `desc`, `null` and `auto` comes from the installed help pages,
  through R's Rd parser. R 3.6.3, 4.3.3 and 4.5.2 on Linux, in the C, UTF-8,
  Latin-1 and Estonian (another alphabet's order) locales, gave the same
  bytes (2026-12-24), so it is compared on every release of R. On a version
  still in development those three texts are left out. If a later release
  differs, make the file with the newest release and leave the texts out on
  the others.
- Numbers are compared to 15 digits.
- It compares the file with the installed mieco, not with `man/`: roxygen
  comments changed without running `roxygenise()` go unseen, as they do in
  the help.

The file is 0.98 MB (156 KB compressed, as in the tarball). With every
argument written out in its function it would be about 1.4 MB, and with the
registries' rows too, as `mieco_schema()` has them, 1.9 MB.
