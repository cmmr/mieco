# `filter_features()`: keep the features of a table by abundance and prevalence

**Priority:** 132 (done: 0f83f9d). **Tier:** mieco's own code on the shared kernel
`C_feature_prevalence()` (`src/feature_prevalence.c`, already a port of
q2-feature-table, BSD-3, and microbiome, BSD-2, for `core_features()`).
Nothing new is ported. The references are **output-only**: phyloseq
1.46.0 (`filter_taxa()`, AGPL-3), genefilter 1.84.0 (`kOverA()`,
`pOverA()`, `filterfun()`, Artistic-2.0), microbiome 1.24.0 (`core()`,
`core_members()`, BSD-2) and microViz 0.13.2 (`tax_filter()`, GPL >= 3),
licences read from their `DESCRIPTION` files in `/opt/rlib-filter`
(2026-12-16). Work only from their Rd pages and outputs; never print a
function body. Read [README.md](README.md) first, then
[core_features.md](core_features.md), whose `detection` and `prevalence`
this reuses.

Added 2026-12-16 out of score order: the owner asked for it ("Also add a
function for filtering a matrix by prevalence. E.g. 'OTUs with more than 25
reads (1%) in at least one sample and present in at least three
samples'"). That example is the `aquatic_saline_lakes` case study's filter
before `indicator_species()` (Szabo et al. 2025). The other three case
studies filter with base R too (see "Case studies" below).


## What papers and packages do

Published filters combine, with AND, three kinds of condition on each
feature's values over the samples:

1. **Prevalence**: above an abundance `x` in at least `n` samples, or in
   at least a fraction `p` of them ("present in at least three samples",
   "> 0.1% relative abundance in at least 10% of samples"). `x` is a count
   or a relative abundance; "present" is `x = 0`.
2. **Peak** (maximum): above `x` in at least one sample ("more than 25
   reads in at least one sample", "> 1% in at least one sample"). This is
   condition 1 with `n = 1`, but papers state it on its own, beside a
   presence condition, so it needs its own argument to be said in one call.
3. **Total**: the feature's sum over the samples above `x` ("singletons
   removed", "fewer than 10 reads in total", "summed proportions > 0.05").

| Reference | Prevalence | Peak | Total | Strict or inclusive |
|:----------|:-----------|:-----|:------|:--------------------|
| genefilter `kOverA(k, A)`, `pOverA(p, A)` with phyloseq `filter_taxa(ps, filterfun(...), prune)` | `k` samples, or fraction `p`, above `A` | `kOverA(1, A)` | any function, e.g. `function(x) sum(x) > t` | `> A`; `>= k`, `>= p` (Rd: "at least") |
| microbiome `core(x, detection, prevalence, include.lowest = FALSE)`, `core_members()` | fraction above `detection` | | | `> detection`; `> prevalence` (both `>=` with `include.lowest`) |
| microViz `tax_filter(min_prevalence, prev_detection_threshold, min_total_abundance, min_sample_abundance, names_only)` | count, or fraction when below 1 | `min_sample_abundance` | `min_total_abundance` | all `>=` (Rd: "at least", "min required") |
| QIIME 2 `feature-table filter-features --p-min-frequency --p-min-samples` | samples with the feature (`> 0`) | | `--p-min-frequency` | `>=` |
| QIIME 2 `filter-features-conditionally --p-abundance --p-prevalence` | relative abundance in a fraction of samples | | | `>=` |
| metagMisc `phyloseq_filter_prevalence(prev.trh, abund.trh, threshold_condition, abund.type)` | fraction present | | total, mean or median; AND or OR | |
| ANCOM-BC `prv_cut` (and `lib_cut` on samples) | fraction present | | | `>=` (prevalence below it is excluded) |
| MaAsLin 2 `min_abundance`, `min_prevalence` (mieco's `maaslin2()`) | fraction above `min_abundance` | | | both `>` |
| LinDA `prev.filter`, `mean.abund.filter`, `max.abund.filter` | fraction present | `max.abund.filter` | mean | |
| edgeR `filterByExpr(min.count, min.total.count, min.prop)` (mieco's `edger(filter = TRUE)`) | CPM above a cutoff in the smallest group's size of samples | | `min.total.count` | `>=` |
| mieco `core_features(detection, prevalence)` | fraction above `detection` | | | `> detection`; `>= prevalence` |
| mieco `assoc_cohesion(persistence, min_abundance)` | present in more than `ceiling(persistence * n)` | | mean relative abundance `>=` | |

Papers mostly write "more than x reads" (strict) for abundances and "in at
least n samples" (inclusive) for samples; totals are written both ways
("fewer than 10 reads" removed, "singletons" removed).


## Names

- **`filter_features()`.** QIIME 2's `filter-features` does the same job,
  phyloseq's is `filter_taxa()`, and mieco's other functions on the feature
  axis are `core_features()`, `shared_features()`,
  `log_ratio_features()`. Not `prevalence_filter()` (it filters on totals
  and peaks too) nor `keep_features()` (reads as a selector by name). Not
  a name R exports (checked over base, stats, utils and the other base
  packages; `stats::filter()` is a different name).
- **Features only, not samples.** Filtering samples by depth (ANCOM-BC's
  `lib_cut`, QIIME 2's `filter-samples`) is `x[rowSums(x) >= 1000, ]`, and
  `rarefy()` already drops shallow samples. Both in one call would make the
  order matter (ANCOM-BC filters features first, then samples by their
  depth over the features kept) and the prevalence fractions depend on the
  samples kept. Kept out to keep one function one job; listed as an open
  extension.


## API

```r
filter_features(counts, detection = 0, min_samples = 1L, prevalence = 0,
                peak = NULL, total = NULL, norm = 'none', groups = NULL,
                data = NULL, other = FALSE, value = 'table', margin = 1L,
                cpus = n_cpus())
```

**One rule for every threshold: abundances are strict, samples are
inclusive.** A feature is kept when **all** of these hold:

- it is **above** `detection` (`> detection`) in **at least**
  `min_samples` samples (`>=`) **and** in **at least** a fraction
  `prevalence` of the samples (`>= prevalence * n`, rounded as
  `core_features()` rounds, so 0.1 of 30 samples asks for 3, not 4);
- its largest value is **above** `peak` (`> peak`), when `peak` is given;
- its sum over the samples is **above** `total` (`> total`), when `total`
  is given.

The owner's example, in one call:

```r
filter_features(counts, peak = 25, min_samples = 3)
# or, as relative abundances: more than 1% in at least one sample
filter_features(counts, peak = 0.01, min_samples = 3, norm = 'percent')
```

`peak = 25` is "more than 25 reads in at least one sample" and the
defaults `detection = 0, min_samples = 3` "present in at least three
samples". With every sample rarefied to 2,500 reads, `peak = 0.01` with
`norm = 'percent'` keeps exactly the same features: 25 / 2500 is 0.01, and
the rule is strict for both. The defaults alone,
`filter_features(counts)`, drop the features absent from every sample (the
`x[, colSums(x) > 0]` that the case studies write).

**The one-line translations**, documented under "Thresholds":

- "at least t reads in total" (inclusive) is `total = t - 1` for counts,
  which are whole numbers; "fewer than 10 reads removed" is `total = 9`;
  "singletons removed" is `total = 1`.
- "at least m reads in one sample" is `peak = m - 1`; microViz's
  `prev_detection_threshold = d` is `detection = d - 1`.
- "present in more than n samples" (strict) is `min_samples = n + 1`;
  microbiome's strict `prevalence = p` is the next whole number of samples,
  `min_samples = floor(p * n) + 1`.
- A mean relative abundance above m is `total = m * n` (n samples) with
  `norm = 'percent'`.

**`min_samples` and `prevalence` are separate arguments**, a whole number
of samples and a fraction of them, both always applied: no "below 1 is a
fraction" rule (microViz's), so `min_samples = 1` and `prevalence = 1` can
never be confused. `prevalence = 0.1` with `min_samples = 3` asks for both.

**Arguments**

- `counts`: what every mieco count function takes (`validate_counts()`):
  a base matrix, `dgCMatrix`, `dgTMatrix`, `dgeMatrix`, slam
  `simple_triplet_matrix`, a numeric data frame, or a phyloseq, rbiom or
  (Tree)SummarizedExperiment object.
- `detection`, `min_samples`, `prevalence`: glossary names
  ([parameter_names.md](parameter_names.md): `detection` and `prevalence`
  are `core_features()`'s, strict and inclusive there too; `min_samples` is
  `cross_assoc()`'s "fewest samples"). Defaults 0, `1L`, 0.
- `peak`, `total`: new names (glossary rows). `NULL` (the default): no
  condition. Not `min_*`, which would read as inclusive; not `max_*`, a cap
  in mieco (and QIIME 2's `--p-max-frequency`). `total` is also
  `lefse()`'s target sum per sample: a different thing, and the two never
  meet in one function (recorded in the glossary, as for `rule` and
  `criterion`).
- `norm`: the units of `detection`, `peak` and `total`: `'none'` (the
  table's own values, the default, so counts are counts) or `'percent'`
  (each sample's relative abundance, its values over its total, computed
  over every feature before any is dropped). `core_features()` takes the
  same two, with `'percent'` as its default because the core is defined on
  relative abundances; a filter states thresholds in reads more often, so
  `'none'` here. The returned table holds the input's values either way.
- `groups`, `data` (cheap, so included): with `groups`, the prevalence
  condition (`detection`, `min_samples`, `prevalence`) must hold **within
  at least one group** (n is then the group's samples), as "present in at
  least half the samples of at least one group"; `peak` and `total` stay
  over every sample. `groups` is one value per sample or a column of
  `data` (`per_sample()`, as `core_features()`). A sample whose group is
  `NA` is an error of class `mieco_na_error`: an exception to
  `?mieco_missing`, as for `batch_correct()`, because the result keeps
  every sample of `counts`.
- `other`: `TRUE` adds a feature `"Other"`, last, holding each sample's sum
  of the features dropped, so sample totals are preserved (ampvis2's
  "remaining taxa", the step before compositional methods that need
  closed totals). The glossary's `other` (`plot_abundance()`: a row
  "Other" for the features not drawn) means the same. Added only when a
  feature is dropped; an error if a kept feature is already named
  `"Other"`. Default `FALSE`.
- `value`: `'table'` (default) the filtered table; `'logical'` a logical
  vector, one per feature, `TRUE` for those kept (phyloseq's
  `filter_taxa(prune = FALSE)`, ready for `prune_taxa()`); `'names'` the
  names of the features kept (microViz's `names_only`). New name (glossary
  row), as `grep(value = TRUE)`.
- `margin`, `cpus`: as everywhere.

**Values.** Thresholds compare the values as given (`norm = 'none'`) or as
relative abundances. `NA` in the table counts as absent and adds nothing
to a peak or total (genefilter's `na.rm = TRUE`), and is kept in the
returned table; `"Other"` is `NA` in a sample where a dropped feature is
`NA` (as `count_rollup()` sums). Infinite values are an error. With
`norm = 'percent'` values must be at least 0, and a sample whose values
are all 0 has relative abundance 0 for every feature (it is never
"present") and still counts in `n` for `prevalence`, as it does in
`colMeans(x > 0)`. The denominator of `prevalence` is always the number of
samples (of the group), `NA` or not (genefilter's `pOverA()` drops `NA`s
from it; documented).

**Result** (`value = 'table'`).

- The same class as `counts`, with the same samples and orientation and
  the kept features in their order, sparse kept sparse (built from the
  stored entries for `dgCMatrix`, `dgTMatrix` and slam, without `Matrix`'s
  `[`), dimnames kept. A data frame stays a data frame. An object (rbiom,
  phyloseq, SummarizedExperiment) gives its count table with samples in
  rows (`mieco_table()`'s rule, as `rarefy()` and `count_rollup()`);
  `value = 'names'` is how to filter the object itself
  (`phyloseq::prune_taxa(filter_features(ps, ..., value = 'names'), ps)`).
- `mieco_table(x, NULL)`: kind `table`, the input's `norm` record kept (a
  filter records no transformation: the values are unchanged), the call
  in the history for `methods_text()`. A base matrix gets the class
  `c('mieco', 'matrix', 'array')`.
- Attributes `n_kept`, `n_dropped` (integers) and `rule` (one line, e.g.
  `"> 0 in >= 3 samples; peak > 25"`), which `print()` and `as.matrix()`
  leave out (`table_plain()`).
- A table's `tree` attribute is kept as it is: tips that are not features
  count as absent and don't move the root (`?documentation`'s `tree`), so
  phylogenetic metrics of the filtered table are those of the same
  features with the full tree; prune it with `prune_tree()` for phyloseq's
  values. With `other = TRUE` it is dropped (`"Other"` is no tip), as
  `count_rollup()` drops it.
- Nothing kept: a table with no features (or only `"Other"`), with a
  warning.

`value = 'logical'` and `'names'` return plain vectors (named by feature
for `'logical'`; `'names'` is an error for features without names).


## Implementation

R (`R/filter_features.r`). One call to `C_feature_prevalence()` with one
group gives every feature's samples above `detection`, its sum and its
maximum, threaded over features and identical for any `cpus`, for dense
and sparse tables and both margins (as `core_features()` uses it). With
`groups`, a second call with the groups gives the per-group counts (the
totals and peaks stay those of the one-group call, summed in sample
order). `NA`s are set to 0 in a copy of the stored values before the call.
The output is built from the stored entries (dense: `[`; sparse: the
triplets, rebuilt as `rollup_output()` does; `"Other"` appended). No new C.


## Parity targets and fixtures

`data-raw/expected/filter_features.r` (any package; run once) writes
`tests/full/expected/filter_features.rds`: a synthetic table of 30 samples
x 80 features (negative binomial counts, every sample at 2,500 reads, so
that 25 reads is exactly 1%; features with values tied at the thresholds;
a feature absent everywhere), its relative abundances, a grouping of the
samples, and for each rule the reference's kept features (and the pruned
table for some):

| Rule | Reference call | mieco call |
|:-----|:---------------|:-----------|
| owner's example, counts | `filter_taxa(ps, filterfun(kOverA(1, 25), kOverA(3, 0)), TRUE)` | `peak = 25, min_samples = 3` |
| owner's example, proportions | the same with `kOverA(1, 0.01)` on `transform_sample_counts(ps, function(x) x / sum(x))` | `peak = 0.01, min_samples = 3, norm = 'percent'` |
| k over A | `kOverA(k, A)` for (1, 0), (3, 0), (5, 10), (2, 25), (30, 0) | `detection = A, min_samples = k` |
| p over A | `pOverA(p, A)` for (0.1, 0), (0.25, 5), (0.5, 0) and (0.2, 0.001) on proportions | `detection = A, prevalence = p` |
| total | `function(x) sum(x) > t` for t = 100, 1000 | `total = t` |
| elephants (proportions) | `filter_taxa(p, function(x) sum(x) > 0.05)` then `sum(x > 0) >= 5` | `total = 0.05, min_samples = 5` |
| microbiome | `core_members(ps, detection, prevalence)` (strict), and on `microbiome::transform(ps, 'compositional')` | `detection`, `min_samples = floor(p * n) + 1` (counts and `norm = 'percent'`) |
| microViz | `tax_filter(ps, min_prevalence, prev_detection_threshold, min_total_abundance, min_sample_abundance, names_only = TRUE)` (inclusive), counts and fractions | `detection = d - 1`, `peak = m - 1`, `total = t - 1`, `min_samples` or `prevalence` |
| grouped | `core_members()` of each group's samples (`subset_samples`), united | `groups`, `prevalence` (fractions off the ties) |
| case studies | the articles' base-R expressions (`colMeans(x > 0) >= 0.1`, `colSums(x > 25) >= 1 & colSums(x > 0) >= 3`, ...) | as in the articles |

Pruned tables (`otu_table()` of the pruned phyloseq) are compared value
for value, with the feature order.

**Result (2026-12-16):** all 29 rules keep exactly the reference's
features (the logical vector, and the names), and the 14 pruned phyloseq
tables are identical, including the planted ties (a peak of exactly 25
reads, exactly 1%, dropped by both; 3 of 30 samples at `prevalence = 0.1`
kept by `pOverA()` and here; microViz's inclusive thresholds through the
`- 1` translations). The three case studies' filtered tables and every
printed result, figure and `stopifnot()` check are unchanged (their HTML
text and figures compared with a build of the unchanged articles).


## Tests (`tests/full/test-filter_features.r`)

- Every fixture rule: the kept features identical to the reference's; the
  pruned tables equal.
- Classes: base, `dgCMatrix`, `dgTMatrix`, `dgeMatrix`, slam, data frame,
  each with both margins: the same features kept, class kept, sparse kept
  sparse, dimnames kept, values identical to `x[, keep]`.
- Edge cases: nothing kept (warning, zero features), everything kept, a
  feature exactly at each threshold (strict: dropped), zero-sum samples
  with `norm = 'percent'`, `NA` values (absent; kept in the table;
  "Other" `NA`), a single sample, unnamed features, `other = TRUE` (sample
  totals preserved; an existing "Other" is an error), `value = 'logical'`
  and `'names'`, `groups` (one group equals no groups; an `NA` group is a
  `mieco_na_error`), the `tree` attribute kept (dropped with `other`), the
  attributes, `methods_text()`.
- Invalid arguments and their messages.
- `identical()` results for `cpus` 1, 2 and 4.
- CRAN smoke test: one call, class and shape.


## Registration and docs

`NAMESPACE`; `R/schema_specs.r` (`peak`, `total` (the feature filter's,
in `FN_PARAMS`), `value`; `FN_PARAMS` for `min_samples` (min 0),
`detection`, `norm`; the input class; `FN_RETURNS`); `R/topics.r` (Data
preparation, beside `count_rollup()`), README and `pkgdown/_pkgdown.yml`
regenerated (`data-raw/topics.r`); `tests/full/schema_probes.r`;
`methods_text()`'s sentence; `RESULT_TITLES` ("Filtered Counts"); the
`?mieco_missing` exceptions table; NEWS; glossary rows (`peak`, `total`,
`value`, and `min_samples`, `detection`, `prevalence`, `other` gaining
`filter_features`); [guides.md](guides.md) ("Gaps the case studies
found": a closed row). roxygen docs with a "Thresholds" section (the
rule and the translations), "Compared with other packages", "Same names
in other packages" (none masks a function of the references:
`filter_taxa`, `core`, `tax_filter`).


## Case studies

Each keeps its live checks and results:

- `aquatic_saline_lakes`: the indicator OTUs' table,
  `colSums(counts > 25) >= 1 & colSums(counts > 0) >= 3`, becomes
  `filter_features(counts, peak = 25, min_samples = 3)`, and the OTUs that
  rarefaction emptied, `colSums(counts) > 0`, `filter_features(counts)`.
- `human_macs_hiv`: ANCOM-BC's `prv_cut = 0.10`,
  `colMeans(x > 0) >= 0.1`, becomes `filter_features(x, prevalence = 0.1)`
  (twice). The `lib_cut` sample filter stays base R.
- `animal_elephants`: the per-ASV models' and TITAN's tables (proportions
  summing to more than 0.05, in at least five samples) become
  `filter_features(x / rowSums(x), total = 0.05, min_samples = 5)`, and
  the subsets' `x[, colSums(x) > 0]` become `filter_features(x)`.
- `soil_succession`: filters only samples (by depth, before rarefying);
  nothing to change.


## Follow-ups (not now)

- The methods whose docs tell users to filter first could point to
  `filter_features()`: `ancombc()`'s example (`prv_cut`, `lib_cut`),
  `secom_*()`'s **Filtering**, `linda()`'s differences (`prev.filter`),
  `maaslin2()`'s `min_abundance` / `min_prevalence` (whose own filter is
  strict on prevalence, so not the same rule), `assoc_cohesion()`'s
  `persistence` / `min_abundance`. Their internal filters could call it,
  but each follows its reference's exact rule; refactor only where the
  rule is the same.
- `edger(filter = TRUE)` and `limma_voom(filter = TRUE)` run edgeR's
  `filterByExpr()` internally; exporting it as a rule of
  `filter_features()` (CPM cutoff, smallest group size) is possible.
- Open extensions: filtering samples by depth (`filter_samples()`);
  a mean or median condition (now `total = m * n`); OR between
  conditions (metagMisc's `threshold_condition`); `groups` for `peak` and
  `total`; filtering an object in place (phyloseq, SummarizedExperiment).


## Open questions for the owner

- Strict abundances and inclusive samples everywhere (the paper's
  wording), against microViz's and QIIME 2's inclusive totals: chosen for
  one rule to remember, with the translations documented.
- `norm = 'none'` as the default (thresholds in reads), against
  `core_features()`'s `'percent'`.
