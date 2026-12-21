# `percentile_norm()`: percentile normalization of cases against controls, per batch (Gibbons et al. 2018)

**Priority:** 114. **Tier:** port (q2-perc-norm, **BSD-3**: "Copyright
(c) 2016, Claire Duvallet", `LICENSE` and the header of
`q2_perc_norm/_methods.py`, checked 2026-12-03; SciPy's
`percentileofscore(kind = 'mean')`, BSD-3). Gibbons' original
`percentile_normalization` repository has no licence (output-only, if
used at all). Read [README.md](README.md) and
[batch_correction.md](batch_correction.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Name: `percentile_norm()`; it joins `batch_correct()` as the plan recommends (supervisor's choice).
- `min_prevalence` stays an argument: the threshold is part of the method (supervisor's choice).


## What it is

For case-control studies pooled across batches or studies, Gibbons et al.
(2018) remove batch effects without a model: within each batch, every
feature's value in every sample (cases and controls) is replaced by its
**percentile in that batch's control distribution**. Controls become
roughly uniform on 0-100 in every batch, cases show how far they sit from
their own batch's controls, and the pooled table is then tested with a
non-parametric test (Wilcoxon, or the blocked Wilcoxon of item 98).
Zeros are first replaced by tiny uniform noise, so tied zeros get
distinct percentiles.

The workflow review lists it among the meta-analysis steps mieco lacks
(beside the blocked Wilcoxon and generalized fold change); `mmuphin()`,
`combat()` and `conqur()` are model-based alternatives that need
covariates and enough samples per batch.

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Gibbons
et al. (2018, W2892875286): **101** (22, 26, 17, 12, 24 a year). Europe
PMC microbiome full-text mentions 2022-26 (queries end `AND (microbiome OR
microbiota) AND PUB_YEAR:[2022 TO 2026]`): `"percentile normalization"`
**25**. **Demand 1.** **Effort 1.** **D - E = 0.** Kept despite the low
demand because it is a short port that completes the meta-analysis guide
(the only model-free option for case-control pooling).


## Names

- `percentile_norm()`: the method's name ("percentile normalization"),
  shortened as mieco's `norm` arguments are. Alternatives:
  `percentile_normalize()`. **Ask the user**, and whether it joins
  `batch_correct()` (recommended: yes, as a `BATCH_CORRECTIONS` row with
  id `percentile_norm`, alias `percentilenormalization percnorm`, `means`
  `percentile`; its extra argument `control` passes through `...`).
- Arguments: `counts`, `batch` (as the batch-correction functions take
  it), `groups` + `control` (the case/control column and its control
  level, as `dysbiosis_score()` (item 106) takes them), `data`,
  `min_prevalence` (q2-perc-norm's `otu_thresh`; **ask the user**: data
  filtering otherwise stays in rbiom, but here the threshold is part of
  the method's definition), `min_controls` (q2's `n_control_thresh`),
  `seed`, `margin`, `cpus`.


## Design

### Signature

```r
percentile_norm(counts, batch, groups, control, data = NULL,
                min_prevalence = 0.3, min_controls = 10L, margin = 1L,
                seed = 0L, cpus = n_cpus())
```

### Algorithm (q2-perc-norm 2025, `_percentile_normalize_one_df()` and `percentile_normalize()`)

1. Relative abundances per sample.
2. Per batch with at least `min_controls` controls (others are dropped
   with a message; ✱ check q2's handling, it may error):
   1. Keep features present (non-zero) in at least `min_prevalence` of the
      batch's cases **or** of its controls (q2 filters per batch, so
      different batches keep different features; ✱ check how q2 merges
      them afterwards, and match).
   2. Zeros become draws from Uniform(0, m / 10), m the smallest non-zero
      value in the batch's table. mieco draws from PCG (one stream per
      batch and feature, so results don't depend on `cpus`); q2 uses
      NumPy's global RNG, so these values match only statistically (the
      README's "seed-like differences" rule).
   3. Each value becomes SciPy's `percentileofscore(controls, value, kind
      = 'mean')`: \eqn{(100 / n_c)(\#\{c < v\} + \#\{c \le v\}) / 2} over
      the batch's control values \eqn{c} of that feature. Sort the
      controls once per feature: \eqn{O(n \log n)}.
3. Cases and controls of every batch, concatenated; samples that are
   neither case nor control are dropped (q2 keeps only those two labels).

Threaded over features within batches.

### Result

A samples x features matrix of percentiles (0-100), the batch-correction
result shape (kind `batch`, `method = 'percentile_norm'`), with
attributes `batch`, `control`, `kept` (features kept per batch). The
`batch` plots apply (the "means" plot shows percentiles). The docs show
the follow-up test: `da_wilcoxon(pn, groups, norm = 'none')`, or with
`strata = batch` once item 98 lands.


## Reference implementations

- q2-perc-norm (Python, BSD-3; the port source): run
  `_percentile_normalize_one_df()` on a two-batch example with zeros
  replaced beforehand by fixed values (so the RNG is out of the way) and
  compare at 1e-12; then with its own RNG, compare distributions only.
  `data-raw/expected/percentile_norm.py`.


## Tests

- Fixture; a batch below `min_controls`; a feature absent from a batch's
  controls; all-zero features; ties among controls (`kind = 'mean'`);
  one batch.
- `identical()` for cpus 1, 2, 4; `batch_correct(method = 'percentile')`
  routes here; smoke line.


## Effort

Low: about 100 lines, a port.


## References

- Gibbons, S. M., Duvallet, C., & Alm, E. J. (2018). Correcting for batch
  effects in case-control microbiome studies. *PLoS Computational
  Biology*, 14(4), e1006102.
