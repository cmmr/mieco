# `filter_features()`: keep the features of a table by abundance and prevalence

**Priority:** 132 (done: 49c8305; simplified by the owner's decision of
2026-12-16, below). **Tier:** mieco's own code on the shared kernel
`C_feature_prevalence()` (`src/feature_prevalence.c`, already a port of
q2-feature-table, BSD-3, and microbiome, BSD-2, for `core_features()`).
Nothing new is ported. The references are **output-only**: phyloseq
1.46.0 (`filter_taxa()`, AGPL-3), genefilter 1.84.0 (`kOverA()`,
`pOverA()`, `filterfun()`, `genefilter()`, Artistic-2.0), microbiome
1.24.0 (`core_members()`, BSD-2) and microViz 0.13.2 (`tax_filter()`, GPL
>= 3), licences read from their `DESCRIPTION` files in `/opt/rlib-filter`
(2026-12-16). Work only from their Rd pages and outputs; never print a
function body. Read [README.md](README.md) first, then
[core_features.md](core_features.md), whose argument names this reuses.

Added 2026-12-16 out of score order: the owner asked for it ("Also add a
function for filtering a matrix by prevalence. E.g. 'OTUs with more than 25
reads (1%) in at least one sample and present in at least three
samples'"). That example is the `aquatic_saline_lakes` case study's filter
before `indicator_species()` (Szabo et al. 2025). The other three case
studies filter with base R too (see "Case studies" below).


## Decision (2026-12-16): a simpler signature

The first version (49c8305) took `detection`, `min_samples`,
`prevalence`, `peak`, `total`, `norm`, `groups` and `data`, with strict
abundances and inclusive numbers of samples. The owner reviewed it and
decided (verbatim):

> filter_features' function signature is too complicated. Drop norm,
> groups, data, peak, total, and min_samples. Change detection and
> prevalence so they switch behavior depending on whether they're given a
> count (0 or >= 1) or a fraction (>0 and <1). E.g., passing detection =
> .1 means keep features that are >= 10% of the community in any sample.
> prevalence = .1 means keep features that are non-zero in at least 10% of
> the samples. detection = .1, prevalence = 4 means keep features that are
> >= 10% of the community in at least 4 samples. Forget my original
> example.

So `filter_features(counts, detection = 0, prevalence = 1, other = FALSE,
value = 'table', margin = 1L, cpus = n_cpus())`. The dropped arguments
went without deprecation (a development package; the function was added
the same day). Decisions taken in applying it:

- **Inclusive thresholds**, as the owner wrote ("`>=` 10% of the
  community", "in at least 4 samples"), for both arguments and both
  kinds.
- **`detection = 0` is "non-zero" (`> 0`)**, the one strict threshold, so
  that the default and `prevalence = 0.1` alone mean "non-zero in at least
  10% of the samples". For whole counts it equals `detection = 1`.
- **Exactly 1 is always a count** (one read, one sample), never 100%. So
  100% of the samples can't be given as a fraction: give the number of
  samples. A non-whole `prevalence` of 1 or more is an error; a non-whole
  `detection` of 1 or more is in the table's units (normalized values).
- **`prevalence = 0` is no condition** and keeps every feature (the owner's
  rule lets a count be 0; this is its consistent reading, as microViz's
  `min_prevalence = 0`), rather than an error.
- **A fraction of the samples** is `n_detected >= p * n`, with `p * n`
  rounded to remove floating-point error (`0.1 * 30` is a little above 3
  in binary; it asks for 3), as `core_features()` counts it, and at least
  one sample.
- **A fraction of the community** is of each sample's total over every
  feature of the table given, before any is dropped; a sample of zeros has
  share 0 everywhere and still counts in `n`. A table of relative
  abundances gives the same shares (the kernel leaves a table whose
  samples sum to 1 as it is), so a fraction works on it; a count can't be
  applied to it (the warning when nothing passes says so).
- **Two thresholds are two calls.** "More than 25 reads in at least one
  sample and present in at least three samples" is
  `filter_features(filter_features(counts, detection = 26), prevalence =
  3)`: each call keeps the features meeting its condition, which depends
  on nothing else for a count `detection`. A fractional `detection`
  depends on the features in the table, so the call with one goes first.
  A total or mean condition (the elephants' "proportions summing to more
  than 0.05") is base R.
- **"More than x" for counts** is `detection = x + 1` (documented, one
  sentence); microbiome's strict fraction `p` of `n` samples is
  `prevalence = floor(p * n) + 1`.

## What papers and packages do

Published filters combine, with AND, three kinds of condition on each
feature's values over the samples (the survey that the first version of
the function was designed from; since the owner's decision below,
`filter_features()` states the first, and the second as its first with
`prevalence = 1`):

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
  `log_ratio_features()`. Not `prevalence_filter()` (it filters by
  abundance too: `detection` alone) nor `keep_features()` (reads as a selector by name). Not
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
filter_features(counts, detection = 0, prevalence = 1, other = FALSE,
                value = 'table', margin = 1L, cpus = n_cpus())
```

A feature is kept when it is **detected** in **at least** `prevalence`
samples, where detected means its value is **at least** `detection`:

| `detection` | detected when |
|:------------|:--------------|
| `0` (default) | non-zero (`> 0`) |
| above 0, below 1 | its share of the sample's total is `>= detection` |
| 1 or more | its value (reads, or the table's units) is `>= detection` |

| `prevalence` | samples needed |
|:-------------|:---------------|
| `0` | none: every feature is kept |
| above 0, below 1 | `ceiling(p * n)`, `p * n` rounded to remove floating-point error, at least 1 |
| whole number, 1 or more (default 1) | that many |

The help page's worked examples ("Thresholds"): `detection = 0.1` (at
least 10% in any sample), `prevalence = 0.1` (non-zero in at least 10% of
samples), `detection = 0.1, prevalence = 4`, `detection = 5, prevalence =
3` (at least 5 reads in at least 3 samples), `detection = 0.001,
prevalence = 0.05` (0.1% in 5% of samples), the bare call (features absent
everywhere dropped); "more than x" is `x + 1`; two thresholds are two
calls.

**Arguments**

- `counts`: what every mieco count function takes (`validate_counts()`):
  a base matrix, `dgCMatrix`, `dgTMatrix`, `dgeMatrix`, slam
  `simple_triplet_matrix`, a numeric data frame, or a phyloseq, rbiom or
  (Tree)SummarizedExperiment object.
- `detection`, `prevalence`: as above; single finite numbers of at least
  0 (errors of class `mieco_input_error` otherwise). A fractional
  `detection` on a table whose record says it is not counts or proportions
  (logs, CLR) is refused by `norm_gate()` (`mieco_norm_error`); negative
  values are refused with a fractional `detection`.
- `other`: `TRUE` adds a feature `"Other"`, last, holding each sample's
  sum of the features dropped, so sample totals are preserved (ampvis2's
  "remaining taxa"). Added only when a feature is dropped; an error if a
  kept feature is already named `"Other"`. Default `FALSE`.
- `value`: `'table'` (default) the filtered table; `'logical'` a logical
  vector, one per feature, `TRUE` for those kept (phyloseq's
  `filter_taxa(prune = FALSE)`); `'names'` the names of the features kept
  (microViz's `names_only`).
- `margin`, `cpus`: as everywhere.

**Values.** `NA` in the table is not detected and adds nothing to its
sample's total; it is kept in the returned table, and `"Other"` is `NA` in
a sample where a dropped feature is `NA`. Infinite values are an error.
The denominator of a fractional `prevalence` is always the number of
samples, `NA` or not (genefilter's `pOverA()` drops `NA`s from it;
documented).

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
- Attributes `n_kept`, `n_dropped` (integers) and `rule`, the filter in
  words (`">= 10% of the sample in >= 4 samples"`, `"> 0 in >= 10% of
  samples (3 of 30)"`, `"none (prevalence = 0)"`), which `print()` and
  `as.matrix()` leave out (`table_plain()`).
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

R (`R/filter_features.r`), with the rule in `R/feature_rule.r`
(`fr_detection()`, `fr_prevalence()`, `fr_need()`, `fr_cut()`,
`fr_text()`). One call to `C_feature_prevalence()` with one group counts
each feature's samples above a limit, threaded over features and
identical for any `cpus`, for dense and sparse tables and both margins;
with a fractional `detection` it divides each sample by its total
(`NORM_PERCENT`). The kernel is strict (`>`), so it is given the largest
double below `detection` (`ac_below()`, from `abundance_classes()`): a
value is above that exactly when it is at least `detection`, with no
tolerance; `detection = 0` is passed as 0. `NA`s are set to 0 in a copy
of the stored values before the call. The output is built from the stored
entries (dense: `[`; sparse: the triplets, rebuilt as `rollup_output()`
does; `"Other"` appended). No new C.


## Parity targets and fixtures

`data-raw/expected/filter_features.r` (run once; needs the references)
writes `tests/full/expected/filter_features.rds`: a synthetic table of 30
samples x 80 features (negative binomial counts, every sample at 2,500
reads, so that 25 reads is exactly 1% and 250 exactly 10%), with features
planted at the thresholds (exactly 1% in exactly 3 = 10% of samples;
exactly 10% in exactly 4 samples, and in 3 plus 9.96% in a fourth; 9.96%
in 10 samples; exactly 10% in one sample; present in exactly 3 samples;
5 reads in exactly 9 = 30%; 2 reads in exactly 5; exactly 5% in exactly 2;
a feature absent everywhere); the same table with two samples emptied;
and with six values `NA`. Each case is one or two `filter_features()`
calls and the reference's kept features (and phyloseq's pruned table):

| Reference | Translation | Cases |
|:----------|:------------|:------|
| microViz `tax_filter(min_prevalence, prev_detection_threshold, min_sample_abundance, undetected = 0)` on counts | the same numbers (both inclusive; a value below 1 a fraction) | default, `detection = 1`, `prevalence = 0.1` and `3`, (25, 4), `detection = 26`, (5, 0.3), (2, 5), `detection = 6.5` |
| microViz `tax_filter(..., use_counts = FALSE)` on relative abundances | the same numbers | (0.1, 1), (0.1, 4), (0.01, 0.1), (0.001, 0.05), (0.05, 2) |
| the same with two samples of zeros (relative abundance 0) | the same numbers | (0.01, 0.1), (0.1, 2), and `prevalence = 0.1` on counts |
| phyloseq `filter_taxa()` + genefilter `kOverA(k, A)`, `pOverA(p, A)` (strict `> A`) | `detection = A + 1`, `prevalence = k` or `p` | kOverA (1, 25), (3, 0), (5, 10), (30, 0), (4, 1); pOverA (0.1, 0), (0.25, 4), (0.5, 0); pruned tables compared value for value |
| `filterfun(kOverA(1, 25), kOverA(3, 0))`, the owner's first example | two calls, `detection = 26` then `prevalence = 3` | counts; and on proportions `kOverA(1, 0.0104 - 1e-9)`, as `detection = 0.0104` (26 of 2,500 reads) first |
| genefilter `genefilter(t(x), filterfun(kOverA(k, A, na.rm = TRUE)))` on the table with `NA`s | `detection = A + 1`, `prevalence = k` | (3, 4), (5, 0), (9, 4) |
| microbiome `core_members(detection, prevalence)` (strict on both) | `detection = d + 1`, `prevalence = floor(p * n) + 1` | (0, 0.1), (5, 0.25) |
| microbiome `core_members(..., include.lowest = TRUE)` (inclusive) | the same numbers | (5, 0.3) on counts; (0.01, 0.1), (0.1, 0.1) on `transform(ps, "compositional")` |

**Result (2026-12-16, after the decision):** all 35 cases keep exactly
the reference's features, including every planted tie (exactly 10% in
exactly 4 samples kept, 9.96% not; exactly 1% in exactly 10% of samples;
`0.1 * 30` samples; zero-sum samples counted in `n`; NA not detected), and
the 9 pruned phyloseq tables are identical. The tests run every case on
the base matrix, its transpose with `margin = 2`, `dgCMatrix` (both
margins) and slam, and the fractional cases on the table of relative
abundances too.


## Tests (`tests/full/{build,validation}/test-filter_features.r`)

- Every fixture case, on every class and margin above: the kept features
  identical to the reference's, the pruned tables equal, the attributes.
- The owner's three examples and the help page's, against base R; "more
  than x" as `x + 1`; the case studies' base-R filters.
- Thresholds: 0, 1 (a count), non-whole counts, fractions, exact ties
  (26/51, 1/3), `prevalence = 0`, the rounding of `p * n` (0.1 of 30 and
  31; 0.7 of 10), a tiny fraction asking for one sample.
- Classes: base, `dgCMatrix`, `dgTMatrix`, `dgeMatrix`, slam, data frame,
  each with both margins and a stored `NA`: class kept, sparse kept
  sparse, dimnames kept, values identical to `x[, keep]`, `"Other"`.
- Edge cases: nothing kept (warning; the hint for a count on proportions),
  everything kept, zero-sum samples, `NA` values, a single sample,
  unnamed features, `other = TRUE`, `value = 'logical'` and `'names'`, the
  `tree` attribute, the record and history, `methods_text()`, the `rule`
  in each form.
- Invalid arguments and their messages.
- `identical()` results for `cpus` 1, 2, 3 and 4.
- CRAN smoke test: one call, class and shape.


## Registration and docs

`NAMESPACE`; `R/schema_specs.r` (`value` in `PARAM_SPECS`; `FN_PARAMS`
for `detection` and `prevalence`, whose ranges differ from
`core_features()`'s; the input class; `FN_RETURNS`); `R/topics.r` (Data
preparation, beside `count_rollup()`), README and `pkgdown/_pkgdown.yml`
regenerated (`data-raw/topics.r`); `tests/full/schema_probes.r`;
`methods_text()`'s sentence; `RESULT_TITLES` ("Filtered Counts"); NEWS;
glossary rows (`value`; `detection` and `prevalence` with both rules;
`other` gaining `filter_features`); [guides.md](guides.md) ("Gaps the case
studies found": a closed row). roxygen docs with a "Thresholds" section
(the rule, six worked examples, "more than x", two calls), "Compared with
other packages", "Same names in other packages" (none masks a function of
the references: `filter_taxa`, `core`, `tax_filter`).


## Case studies

Each keeps its live checks and results:

- `aquatic_saline_lakes`: the indicator OTUs' table,
  `colSums(counts > 25) >= 1 & colSums(counts > 0) >= 3`, is
  `filter_features(filter_features(counts, detection = 26), prevalence =
  3)` (two thresholds, two calls; exact for whole counts), checked against
  that base-R expression; the OTUs that rarefaction emptied,
  `colSums(counts) > 0`, `filter_features(counts)`.
- `human_macs_hiv`: ANCOM-BC's `prv_cut = 0.10`,
  `colMeans(x > 0) >= 0.1`, is `filter_features(x, prevalence = 0.1)`
  (twice). The `lib_cut` sample filter stays base R.
- `animal_elephants`: the subsets' `x[, colSums(x) > 0]` are
  `filter_features(x)`. The per-ASV models' and TITAN's tables
  (proportions summing to more than 0.05, in at least five samples) went
  back to their base-R lines: a total is not a condition of
  `filter_features()`.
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
- Open extensions, all outside the owner's two-argument design: filtering
  samples by depth (`filter_samples()`); a total, mean or median
  condition; OR between conditions; filtering within groups; filtering an
  object in place (phyloseq, SummarizedExperiment).


## `core_features()`: one rule (decided 2026-12-16)

The first version of this plan left an open question: `core_features()`
read the same names by another rule (a strict `detection` in the units of
its `norm`; `prevalence` always a fraction, so `prevalence = 1` was every
sample there and one sample here, and `prevalence = 0` at least one sample
there and no condition here). The owner decided: "give detection and
prevalence the same meaning and defaults in both core_features and
filter_features. Use filter_features as the reference behavior", then
"have core_features() keep 0.5 as its own default". So `core_features()`
and `core_abundance()` now read both by this rule, through the same code
(`R/feature_rule.r`), and differ only in `prevalence`'s default (0.5: a
core needs a majority; 1 here: a filter keeps anything observed). See
[core_features.md](core_features.md), "Decision (2026-12-16)". The
features `filter_features()` keeps are those `core_features()` calls core
with the same arguments (tested on every microbiome pair of its
fixtures), unless a sample's values are all 0: `core_features()` leaves
such samples out of `n`, `filter_features()` keeps them.


## One API with `core_features()` and `shared_features()` (2026-12-17)

The owner asked to make the three functions' parameters as consistent as
possible and to weigh `total` and `groups` again: see
[feature_selection_api.md](feature_selection_api.md) (item 136). In short:
`shared_features()` moves to this rule (default `prevalence = 1`, which
keeps its default results); `filter_features()` gains `total` (a count, or
a share of the table's total, as microViz's `min_total_abundance`), which
makes the elephants' filters one call; `groups` stays out of the filter,
with its idioms on the help page; `core_abundance()` loses its inert
`norm`. That answers the first open question below; the second remains.

## Open questions for the owner

- ~~`shared_features()` (item 67) still reads `detection` and
  `prevalence` by `core_features()`' old rule. Move it to this rule
  too?~~ Yes, in item 136.
- 100% of the samples is not a fraction any more: `prevalence = n` per
  call, and with `groups` in `core_features()` "every sample of each
  group" needs groups of one size (or one call per group, or a fraction
  just below 1, such as 0.9999).
