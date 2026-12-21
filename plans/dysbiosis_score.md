# `dysbiosis_score()`: distance-to-controls dysbiosis score (Lloyd-Price et al. 2019)

**Priority:** 106. **Tier:** derived (the median of rows of an existing
`dist`, and a quantile cut-off; no reference code is needed: the IBDMDB
analysis scripts are output-only if used at all). Read
[README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- No open questions. Built as planned.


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
