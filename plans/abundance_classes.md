# `abundance_classes()`: abundant, rare and conditionally rare or abundant taxa

**Priority:** 103. **Tier:** formula (published thresholds; no reference
package: papers apply the rules with their own scripts). Read
[README.md](README.md) and [core_features.md](core_features.md) first:
this item reuses its per-feature prevalence and abundance kernel
(`C_feature_prevalence()`, `src/feature_prevalence.c`).


## What it is

Environmental microbiome papers routinely split the community into
**abundant** and **rare** sub-communities, then repeat the whole analysis
chain (diversity, ordination, assembly processes, networks, niche breadth)
on each, to ask whether the "rare biosphere" (Lynch & Neufeld 2015) is
assembled differently. The workflow review found it in 3 of 20 recent
environmental pipelines and in 4.1% of 12,777 environmental papers'
Methods, as a factor the downstream chain is repeated over.

The common scheme classifies each taxon by its relative abundance in
**every** sample (Dai et al. 2016; Xue et al. 2018; Chen et al. 2019;
Jiao & Lu 2020), with two thresholds, abundant \eqn{\ge a} (usually 1%)
and rare \eqn{< r} (usually 0.01%; some papers 0.1%):

| Class | Rule |
|:------|:-----|
| `AAT` always abundant | \eqn{\ge a} in all samples |
| `ART` always rare | \eqn{< r} in all samples |
| `MT` moderate | \eqn{\ge r} and \eqn{< a} in all samples |
| `CRT` conditionally rare | \eqn{< a} in all samples and \eqn{< r} in some |
| `CAT` conditionally abundant | \eqn{\ge r} in all samples and \eqn{\ge a} in some |
| `CRAT` conditionally rare or abundant | \eqn{< r} in some samples and \eqn{\ge a} in others |

Papers then usually pool them: abundant = AAT + CAT + CRAT, rare = ART +
CRT (✱ confirm the pooling and the \eqn{\ge} / \eqn{<} edges from Dai et
al. 2016 and Chen et al. 2019; some papers pool CRAT with neither). A
simpler "regional" rule classifies by the mean relative abundance over
all samples (abundant \eqn{> a}, rare \eqn{< r}).

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `(("abundant taxa" OR "abundant subcommunities"
OR "abundant sub-communities") AND ("rare taxa" OR "rare subcommunities"
OR "rare sub-communities"))` **900**; `("rare biosphere")` 366;
`("conditionally rare")` 106. OpenAlex citations 2022-26: Lynch & Neufeld
(2015, W2070826422) 730; Jiao & Lu (2020, W2980208409) 371; Shade et al.
(2014, conditionally rare taxa, W2136660715) 351. **Demand 3.** **Effort
1.** **D - E = 2.**


## Names

- `abundance_classes()`: says what it returns. Alternatives:
  `rare_biosphere()` (catchy but describes half of the result),
  `abundant_rare()`. **Ask the user.**
- Class labels as the papers abbreviate them (`AAT`, `ART`, `MT`, `CRT`,
  `CAT`, `CRAT`), a factor in that order, with a `pooled` column
  (`abundant`, `moderate`, `rare`).
- New glossary rows: `abundant`, `rare` (thresholds, as fractions), and
  `rule` (`'all_samples'`, `'mean'`).


## Design

### Signature

```r
abundance_classes(counts, groups = NULL, data = NULL, abundant = 0.01,
                  rare = 1e-4, rule = 'all_samples', margin = 1L,
                  cpus = n_cpus())
```

- Relative abundance per sample (`norm = 'percent'` as a fraction); the
  thresholds are fractions (0.01 = 1%). Validate \eqn{0 < r < a < 1}.
- `rule = 'mean'`: the regional rule on mean relative abundance; only the
  pooled classes then.
- `groups`: classify within each group (habitat, season) separately, as
  papers do when they compare habitats; one row per feature and group.
- Features absent from every sample (in a group) get `NA` class and are
  kept, so rows match the table's columns.

### Result

A data frame of kind `c('abundance_classes', 'features')`: `feature`,
(`group`), `class`, `pooled`, `min`, `max`, `mean` (relative abundances),
`n_abundant`, `n_rare` (samples above / below the thresholds). Attributes
`abundant`, `rare`, `rule`. `print` adds a count of each class.
`plot()`: the `'scatter'` type, as `core_features()` draws it (mean
abundance against occupancy), coloured by class with the two thresholds
marked; no new plot type. Plot types follow `MIECO_PLOTS` in `R/plot_types.r`, which now names
plots generically (`'bar'`, `'scatter'`, `'curve'`, `'null'`, ...): reuse a
generic type wherever one fits, and add a new `plot_<type>()` only when
none does (README, "Result attributes and plots").

Subsetting the table by class is one line (`counts[, res$feature[res$pooled
== 'rare']]`), shown in the example; no splitting helper (data handling
stays in rbiom).

### Algorithm

One pass per feature over its column: min, max, mean and the two counts,
threaded by feature blocks, sparse-aware (zeros count as below every
threshold). This is `C_feature_prevalence()`'s pass with two detection
limits; extend it rather than add a kernel.


## Reference implementations

No package: fixtures are hand-built tables where each class occurs, with
values exactly on the thresholds (to pin \eqn{\ge} versus \eqn{>}), and a
plain-R reference in the test file (rules are one line each). If a paper's
supplementary script with a permissive or no licence is found, cite it in
the docs; don't port unlicensed code.


## Tests

- Every class on a crafted table; thresholds on the boundary; a sample
  with zero total (error, as `core_features()`); `groups`; `rule =
  'mean'`; sparse and dense input agree; cpus 1, 2, 4 identical; smoke
  line.


## Later

- Shade et al.'s (2014) **conditionally rare taxa** by the bimodality of a
  taxon's time series (coefficient of bimodality > 0.9, maximum relative
  abundance \eqn{\ge} 0.5%, ✱ from the paper): a different, named
  method, so a separate function if asked (`conditionally_rare()`); check
  the licence of Shade's script first (outputs only if none).


## References

- Lynch, M. D. J., & Neufeld, J. D. (2015). Ecology and exploration of
  the rare biosphere. *Nature Reviews Microbiology*, 13, 217-229.
- Dai, T., Zhang, Y., Tang, Y., et al. (2016). Identifying the key taxonomic
  categories that characterize microbial community diversity using
  full-scale classification: a case study of microbial communities in the
  sediments of Hangzhou Bay. *FEMS Microbiology Ecology*, 92(10), fiw150.
- Xue, Y., Chen, H., Yang, J. R., Liu, M., Huang, B., & Yang, J. (2018).
  Distinct patterns and processes of abundant and rare eukaryotic plankton
  communities following a reservoir cyanobacterial bloom. *ISME Journal*,
  12, 2263-2277.
- Chen, W., Ren, K., Isabwe, A., Chen, H., Liu, M., & Yang, J. (2019).
  Stochastic processes shape microeukaryotic community assembly in a
  subtropical river across wet and dry seasons. *Microbiome*, 7, 138.
- Jiao, S., & Lu, Y. (2020). Soil pH and temperature regulate assembly
  processes of abundant and rare bacterial communities in agricultural
  ecosystems. *Environmental Microbiology*, 22, 1052-1065.
- Shade, A., Jones, S. E., Caporaso, J. G., et al. (2014). Conditionally
  rare taxa disproportionately contribute to temporal changes in microbial
  diversity. *mBio*, 5(4), e01371-14.
