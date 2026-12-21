# `dysbiosis_score()`: distance-to-controls dysbiosis score (Lloyd-Price et al. 2019)

**Priority:** 106. **Tier:** derived (the median of rows of an existing
`dist`, and a quantile cut-off; no reference code is needed: the IBDMDB
analysis scripts are output-only if used at all). Read
[README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- No open questions. Built as planned.


## Decisions made while implementing (2026-12-21)

- **`average`, not `statistic`**, for `'median'` / `'mean'`: item 128 has
  since given `statistic` to the models' tests (F, LRT, Wald), and the
  glossary's `average` already means "how values are combined" (`'mean'`,
  `'median'`) in `alpha_div_rarefied()`. Default `'median'`.
- **`groups` + `control`** (the pair item 114, `percentile_norm()`, takes
  too): `groups` is the usual per-sample argument (`per_sample()`'s rule;
  a column name of `data` or values; schema `samples`, categorical,
  required); `control` is **one** value of `groups`, **required, no
  default** (also when `groups` is logical: `control = TRUE`), compared as
  text (`as.character(groups) == as.character(control)`, so a factor or
  logical `control` works); its schema is `CONTROL_OF_GROUPS` in
  `R/schema_specs.r`, `arg('levels', of = 'groups', max_n = 1)`, set per
  function in `FN_PARAMS` (PARAM_SPECS' `control` stays a level of
  `treatment` for `principal_response_curves()`). A value that is not one
  of `groups`' is an input error on `control` listing the values.
- **Result:** kinds `c('dysbiosis_score', 'alpha')` (as `core_abundance()`
  is), so the alpha tests take it; its own print (the values, then one
  line with the cut-off and the numbers dysbiotic), `as.data.frame()`
  (`sample`, `group`, `control`, `dysbiosis_score`, `dysbiotic`) and
  plot (`plot_box()`: a box per group, controls first, dashed cut-off).
  Attributes `method`, `cutoff`, `quantile`, `average`, `control`,
  `groups` (named per-sample values, as `edger_exact()`'s), `dysbiotic`.
  Title by the package rule, `title_of('Dysbiosis Score', <dm's title>)`
  ("Dysbiosis Score of Bray-Curtis Dissimilarity"), not the plan's
  "Dysbiosis Score (Bray-Curtis)".
- **Missing values** in `groups` / `subjects`: left out with the
  `mieco_na_dropped` warning (`na_rule()`), as for the tests.
- **No control with a score** (a single control, or every control of one
  subject): scores as defined (NA where no control is left), cut-off and
  `dysbiotic` NA, with a plain warning.
- **Cut-off quantile type 7** (R's default). The IBDMDB analysis scripts
  were not consulted (output-only, and they need the HMP2 data). The
  paper's Methods (PMC6650278) confirm: reference set = non-IBD samples
  after week 20, same-subject samples excluded, threshold the 90th
  percentile of the non-IBD samples' scores. That threshold is over all
  non-IBD samples, while `dysbiosis_score()` takes it over the controls
  (the reference set); the docs show the one-line equivalent of the
  paper's.
- **No C, no `cpus`:** one R pass per sample over the controls' packed
  positions (\eqn{O(n \cdot n_c)}, no full matrix); 0.02 s for 50 samples, 0.2 s for
  1,000, 1.8 s for 5,000 (half controls). Deterministic by construction, so there is no cpus test.


## What it is

A per-sample number for "how far is this sample's community from a
healthy one", used to flag dysbiotic samples in longitudinal and
case-control studies:

- **Dysbiosis score** (Lloyd-Price et al. 2019, the iHMP IBD study): the
  median Bray-Curtis dissimilarity of a sample to the control (non-IBD)
  samples, leaving out the controls from the **same subject**; a sample
  is **dysbiotic** when its score is above the 90th percentile of the
  controls' own scores. Papers since apply it with other distances
  (Aitchison, UniFrac) and other control groups.
- The **microbial dysbiosis index** (MD-index; Gevers et al. 2014), the
  other widely used score, is the log of the total abundance of the taxa
  increased in disease over that of the taxa decreased. mieco already
  computes it: `log_ratio(counts, numerator = up, denominator = down)`
  (in natural log; Gevers used \eqn{\log_{10}}, a constant factor). The
  docs of `dysbiosis_score()` show that call, so users find both; no new
  function for it.

The workflow review lists "a dysbiosis score (median distance to a
reference group; trivially derivable from `beta_div` but no helper)"
among the longitudinal steps mieco lacks; the subject exclusion and the
percentile rule are where hand-written versions go wrong.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("dysbiosis score" OR "dysbiosis index" OR
"microbial dysbiosis index")` 927 (the family); `("dysbiosis score")`
**109**; `("microbial dysbiosis index" OR "MD-index")` 348 (covered by
`log_ratio()`). OpenAlex citations 2022-26: Lloyd-Price et al. (2019,
W2947189704) 2,632 and Gevers et al. (2014, W2085284704) 1,416, both
cited mostly for their cohorts. **Demand 2** (the score itself). **Effort
1.** **D - E = 1.**


## Names

- `dysbiosis_score()`: the paper's term. The MD-index stays
  `log_ratio()`.
- Arguments: `dm`, `groups`, `data`, `subjects` (glossary), `control`
  (the glossary's "control treatment (a level of ...)", from
  `principal_response_curves()`; `reference` is not used, see
  parameter_names.md §5), `quantile` (glossary, item 33: "the quantile a
  ... is above"), `statistic` (new: `'median'` or `'mean'`).


## Design

### Signature

```r
dysbiosis_score(dm, groups, control, data = NULL, subjects = NULL,
                quantile = 0.9, statistic = 'median')
```

- `dm`: any `dist` of the samples (Bray-Curtis in the paper).
- `groups` + `control`: the control samples are those whose `groups` value
  is `control` (e.g. `groups = 'diagnosis', control = 'nonIBD'`). A
  logical vector as `groups` with `control = TRUE` also works.
- `subjects`: when given, a sample's score leaves out the controls of its
  own subject (Lloyd-Price's rule, for controls and cases alike); without
  it, a control's score leaves out only itself.
- Score of sample \eqn{i}: `statistic` of \eqn{d(i, j)} over the
  controls \eqn{j \ne i} not of \eqn{i}'s subject; `NA` when none remain.
- Cut-off: the `quantile` quantile (R's `quantile(type = 7)`, ✱ confirm
  which type the IBDMDB scripts used, if they are available) of the
  controls' scores; `dysbiotic = score > cutoff`.

### Result

A named numeric vector of kind `alpha` (`?mieco_alpha`: per-sample values
with `method` and a title), `method = 'dysbiosis_score'`, title
"Dysbiosis Score (<the distance's name>)", with attributes `cutoff`,
`quantile`, `control`, and `dysbiotic` (a logical vector by sample). So
`alpha_test()`, `alpha_lm()` (with `(1 | subject)` over time) and the
alpha box plots work on it unchanged. ✱ Check that the `alpha` kind's
printing and plots accept a non-diversity value (README says the
`alpha_*` tests accept any per-sample number; the title must not claim
diversity). If not, use a plain data frame of kind
`c('dysbiosis_score')` with `sample`, `score`, `dysbiotic`.

The computation is one pass over the `dist`'s columns of controls, in R
(\eqn{O(n \cdot n_{control})}); no C unless profiling asks for it.


## Reference implementations

- Base R: `apply()` over the full matrix with the exclusions (the test's
  own reference, exact).
- If the IBDMDB analysis code (Lloyd-Price et al. 2019, its data portal)
  is downloadable and licensed, rerun its score on the HMP2 example as an
  output-only fixture; otherwise the paper's text is the specification.


## Tests

- Hand-computed scores with and without `subjects`; a subject whose only
  controls are its own (`NA`); a single control; `statistic = 'mean'`;
  ties at the cut-off (strict \eqn{>}); `groups` as values or a column
  name; `log_ratio()` reproduces a hand-computed MD-index (in the docs'
  example only).
- Smoke line.


## Effort

Low: about 60 lines of R.


## References

- Lloyd-Price, J., Arze, C., Ananthakrishnan, A. N., et al. (2019).
  Multi-omics of the gut microbial ecosystem in inflammatory bowel
  diseases. *Nature*, 569, 655-662.
- Gevers, D., Kugathasan, S., Denson, L. A., et al. (2014). The
  treatment-naive microbiome in new-onset Crohn's disease. *Cell Host &
  Microbe*, 15, 382-392.
