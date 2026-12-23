# One API for `filter_features()`, `core_features()`, `core_abundance()` and `shared_features()`

**Priority:** 136 (the owner's request, 2026-12-17; done: 990c526). **Tier:** mieco's
own code on the shared rule `R/feature_rule.r` and kernel
`C_feature_prevalence()`; nothing new is ported. References are
output-only, as in [filter_features.md](filter_features.md) (phyloseq
AGPL-3, microViz GPL >= 3; genefilter Artistic-2.0 and microbiome BSD-2
run, not read). Read [filter_features.md](filter_features.md) ("Decision
(2026-12-16)" and "`core_features()`: one rule") and
[core_features.md](core_features.md) ("Decision (2026-12-16)") first.

The owner asked (verbatim): "Make the parameters for shared_features(),
filter_features(), and core_features() as consistent as possible. Add back
in any parameters needed to support the elephant reanalysis (total
parameter?) and other common use cases for these functions (group
parameter?). Look into whether `total` and `group` are worth the added
complexity."

Fixed by the owner's earlier decisions and not reopened here: `detection`
and `prevalence` are each a fraction when above 0 and below 1 (a share of
the sample's total; a share of the samples) and a count when 1 or more
(table units; samples), inclusive (`>=`); `detection = 0` is non-zero;
exactly 1 is a count; `filter_features()` defaults to `prevalence = 1` and
`core_features()` keeps `0.5`. The owner's complaint about the first
`filter_features()` was a signature too complicated: every argument added
here must earn its place.


## 1. Inventory (main at bacb60f)

| Argument | `filter_features()` | `core_features()` | `core_abundance()` | `shared_features()` |
|:---------|:--------------------|:------------------|:-------------------|:--------------------|
| `counts` | 1st; NA allowed (not detected); any class; zero-sum samples count in `n` | 1st; NA an error; zero-sum samples left out of `n`, with a warning | as `core_features()` | as `core_features()` |
| `groups` | none (dropped 2026-12-16) | 2nd, optional: one core per group | 2nd, optional | 2nd, **required** (at least 2 groups with samples) |
| `data` | none | 3rd | 3rd | 3rd |
| `detection` | 2nd, default 0; the shared rule | 4th, default 0; the shared rule | 4th, default 0; the shared rule | 4th, default 0; **old rule**: strict (`>`), in the units of `norm` (a relative abundance below 1 with `norm = 'percent'`, an error at 1 or more) |
| `prevalence` | 3rd, default **1** (one sample); the shared rule | 5th, default **0.5**; the shared rule | 5th, default 0.5 | 5th, default **0**; **old rule**: a fraction from 0 to 1 only, `0` = at least one sample, `1` = every sample |
| `total` | none (dropped 2026-12-16) | none | none | none |
| `norm` | none | 6th, `'percent'`: units of `mean_abundance`, `median_abundance`, `quantiles` only | 6th: **no effect** since 2026-12-16 (the core abundance is always a share) | 6th: units of `detection` **and** of `mean_abundance` |
| `detections`, `prevalences` | none | 7th, 8th: the plots' grid | none | none |
| `other`, `value` | 4th, 5th | none | none | none |
| `margin`, `cpus` | last two | last two | last two | last two |
| **Returns** | the table, same class (or `'logical'`, `'names'`); attributes `n_kept`, `n_dropped`, `rule` (words) | data frame, one row per (group,) present feature: `n_present`, `prevalence` (share), `mean_abundance`, `median_abundance`, `core`; attributes `detection`, `prevalence`, `norm`, `n_samples`, `n_absent`, `n_left_out`, grids | a vector of core shares per sample (kind `alpha`) | data frame of exclusive intersections; attributes `detection`, `prevalence`, `norm`, `n_samples`, `set_sizes`, `presence`, `members`, `n_absent`, `n_left_out` |
| **Nothing passes** | a warning (with a hint for a count on proportions) | no condition (an empty core is a finding) | 0 per sample | a **message** |

Where the same name means different things, or the same thing differs:

1. `shared_features(detection, prevalence)` still has the rule that
   `core_features()` had until 2026-12-16: `detection = 0.01` means "above
   1%" there and "at least 1%" in the other three; `detection = 5` is an
   error there (with the default `norm`) and five reads elsewhere;
   `prevalence = 1` is every sample there and one sample elsewhere;
   `prevalence = 0` is "at least one sample" there and "no condition"
   elsewhere.
2. `norm` has three meanings: none in `filter_features()`, the summaries'
   units in `core_features()`, nothing at all in `core_abundance()` (a
   leftover), and the units of `detection` too in `shared_features()`.
3. Empty results: a warning in `filter_features()`, a message in
   `shared_features()`.
4. Printing: `filter_features()` and `core_features()` word the rule with
   `fr_text()` (`"> 0 in >= 50% of samples"`); `shared_features()` with
   its own `shared_rule()` (`"above 1% in at least 50% of the group's
   samples"`).
5. Samples whose values are all 0 count in `n` in `filter_features()` and
   are left out (with a warning) by the other three; NA values are "not
   detected" in `filter_features()` and an error in the other three.
6. Argument order: the shared arguments come in one relative order already
   (`counts`, [`groups`, `data`,] `detection`, `prevalence`, ..., `margin`,
   `cpus`).


## 2. `total`

### The elephants' rule

The authors' code (`reference_lmm.r` lines 182-184, `reference_titan.r`
lines 50-52, which follow their R Markdown chunks "African lmer rel abund",
"Asian lmer rel abund" and "Titan African block"):

```r
p <- transform_sample_counts(p, function (otu) otu / sum(otu))
p <- filter_taxa(p, function (x) sum(x) > 0.05, TRUE)
p <- filter_taxa(p, function (x) sum(x > 0) >= 5, prune = TRUE)
```

on the elephants of zoos with two or more elephants (61 African, and the
Asian subset): each sample turned into proportions, then the ASVs whose
**proportions summed over the samples are above 0.05** (strict) and that
are **non-zero in at least five samples** (inclusive). The article repeats
this in base R twice (`asv_props()`, and the TITAN table, 257 African
ASVs). The depths are unequal (13,966 to 67,234 reads), so the rule is on
proportions, not on counts.

A sum of shares over `n` samples runs from 0 to `n`, so under the owner's
convention (a value below 1 a fraction, 1 or more a count) no argument can
take "0.05 summed over the samples" as it is written: 0.05 would be read
as a fraction, and a sum of 2 as two reads. The same rule is a fraction of
the proportion table's total, which is `n` (each sample sums to 1): a sum
above 0.05 is a share of the table above `0.05 / n`. So with `total`
(below), the elephants' filter is

```r
p <- x / rowSums(x)
filter_features(p, total = 0.05 / nrow(p), prevalence = 5)
```

exact but for ties (`>=` against the authors' `>`, which differ only when
an ASV's summed share is exactly 0.05; checked live in the article that
none is).

### How common total filters are

Europe PMC REST search, 2026-12-17, each phrase `AND (16S OR microbiome OR
microbiota OR amplicon OR metagenom*)` (full text where Europe PMC has it;
phrase queries drop stop words, so counts are upper bounds):

| Kind | Phrase | Hits |
|:-----|:-------|-----:|
| total, count | "singletons were removed" / "discarded" / "excluded" | 1,006 / 220 / 190 |
| total, count | "fewer than 10 reads" / "less than 10 reads" | 345 / 408 |
| total, count | "fewer than 5 reads" / "less than 5 reads" / "fewer than 2 reads" | 64 / 108 / 33 |
| total, count | "total abundance of less than" / "below" / "less than" | 55 / 26 / 21 |
| total, fraction of all reads | "0.005% of the total" / "0.005% of total" | 542 / 412 |
| mean relative abundance | "mean relative abundance below" / "less than" / "of less than" / "lower than"; "average relative abundance of less than" | 76 / 41 / 51 / 16; 64 |
| total, tools | "min-frequency" (QIIME 2) / "min_count_fraction" (QIIME 1) / "taxa_sums" | 137 / 22 / 7 |
| prevalence, for scale | "in at least 10% of samples" / "of the samples" / "in at least 20% of samples" | 510 / 544 / 262 |
| prevalence, for scale | "present in at least" | 8,049 |

Sampled sentences (open-access full texts, the first that Europe PMC
served): of 7 "singletons were removed", 4 are sequence-level
(dereplication before clustering, not a table filter) and 3 table-level;
"0.005% of the total" is Bokulich et al.'s (2013) table filter ("ASVs had
to contain at least 0.005% of the total reads to remain in the dataset as
well as to be present in at least 1% of the samples"; "OTUs were filtered
out with a threshold of 0.005% of the total sequences"), with a prevalence
condition beside it. So a total condition is about as common in methods
sections as a fractional prevalence, and is often combined with one.

Reference tools (their documentation):

| Tool | Total condition | Count or fraction |
|:-----|:----------------|:------------------|
| microViz `tax_filter(min_total_abundance)` | "minimum total readcount of a taxon, summed across all samples (can be proportion of all counts)"; with `min_prevalence` and `prev_detection_threshold`, all AND | **the owner's convention**: 1 or more a count, below 1 "proportion of all samples/reads" |
| QIIME 2 `feature-table filter-features --p-min-frequency` | the feature's total frequency, with `--p-min-samples` | count |
| QIIME 1 `filter_otus_from_otu_table.py --min_count_fraction` | the OTU's share of the table's total count (Bokulich et al. 2013's 0.00005) | fraction |
| edgeR `filterByExpr(min.total.count = 15)` | total count, with the CPM-in-n-samples condition (mieco's `edger(filter = TRUE)`) | count |
| phyloseq's tutorials | `taxa_sums(x) > n`; on proportions, `filter_taxa(x, function (x) mean(x) > 1e-5)` | count; mean share |
| metagMisc `phyloseq_filter_prevalence(abund.type = 'total')` | total (or mean, median), AND or OR with prevalence | count |
| LinDA `mean.abund.filter`, MaAsLin `min_abundance`, ANCOM-BC `prv_cut` / `lib_cut`, decontam | no total of a feature (a mean share; a per-sample abundance; prevalence; a sample's depth; decontam filters nothing by abundance) | |

### The semantics, if added

The fractional reading follows microViz (the source of the owner's
convention), QIIME 1 and the "0.005% of the total reads" papers: **a
feature's total as a share of the table's total**. So `total`:

- `0` (default): no condition;
- above 0, below 1: the feature's sum over the samples is at least `total`
  times the sum of the whole table (every feature, every sample, before any
  is dropped; `NA` adds nothing);
- 1 or more: the feature's sum over the samples, in the table's units, is
  at least `total` (`total = 2` drops singletons; need not be whole).

Inclusive, as `detection` and `prevalence`, and combined with them by AND
(every tool above combines them so). On a table of relative abundances
the table's total is the number of samples, so a fractional `total` is a
mean relative abundance there (the phyloseq tutorial's `mean(x) > 1e-5`).
On counts of unequal depths it is the pooled share, which weights deep
samples more than a mean of shares would; that is what microViz, QIIME 1
and the "0.005%" papers compute. The comparison is `sum / table total >=
total`, so ties are exact for whole counts (both sides are correctly
rounded quotients).

The alternative reading, a mean relative abundance (each sample's share
averaged), would keep `detection`'s property that counts and proportions
give the same result, but no total-filter tool computes it under the name
`total`, microViz reads its fraction the other way, and the mean has its
own name in papers and in mieco (`abundance_classes(rule = 'mean')`,
`assoc_cohesion(min_abundance)`, LinDA's `mean.abund.filter`). Not chosen.

### Against base R

`x[, colSums(x) >= 10]` is one line, but only for a base matrix with
samples in rows; for `margin = 2`, a `dgCMatrix` without Matrix attached,
slam, a data frame or a phyloseq object each needs its own spelling, and
the fraction is `x[, colSums(x) / sum(x) >= 5e-5]`. It also drops what
`filter_features()` gives: the class kept, `other`, `value`, the `rule`
and the history for `methods_text()`. The two-call idiom
(`filter_features(x[, colSums(x) >= 10], prevalence = 3)`) has the same
limits.

### Recommendation: add `total`

One argument, one more row in the rule's table, the convention already
used for the other two. It states the second most common kind of published
filter (Bokulich's 0.005% of the total reads with a prevalence; singletons;
"fewer than 10 reads in total") in one call, matches microViz's
`min_total_abundance` (same switch, inclusive) and QIIME 2's
`--p-min-frequency`, and the elephants' filter becomes one call. Only
`filter_features()` takes it: a core and a Venn set are defined by
occupancy, and no core or shared-feature reference (microbiome, q2
`core-features`, MicEco, ampvis2) has a total condition.


## 3. `groups`

### Use cases

1. A **group-aware filter**: keep a feature that reaches `prevalence` in
   the samples of at least one group ("present in >= 20% of samples in at
   least one group").
2. The **core per group**: `core_features(groups =)` already.
3. **Shared and unique features** between groups: `shared_features()`'s
   purpose; its `presence` attribute is use 1 for each group.

### Evidence

- Europe PMC (as above): "in at least one group" 1,123; "in at least one
  of the groups" 181; "within at least one group" 26; "of the samples in
  at least one group" 99. Of 12 papers sampled for "in at least one
  group", 4 had a group-wise prevalence filter ("present in >= 20% of
  samples in at least one group"; "detected in more than 50% of samples
  within at least one group"; ">= 30% prevalence in at least one group"),
  5 a group-mean abundance cut-off, mostly for figures ("relative
  abundance >= 1% in at least one group": a group mean, not a prevalence,
  which a `groups` argument of this rule would not express) and 3 other
  uses. So perhaps 350-400 papers, against more than 1,000 for a plain
  fractional prevalence ("in at least 10% of samples" and the like) and
  8,049 "present in at least".
- Reference filters: none of microViz `tax_filter()`, phyloseq /
  genefilter, microbiome `core_members()`, QIIME 2 `filter-features` /
  `filter-features-conditionally`, ANCOM-BC `prv_cut`, MaAsLin, LinDA,
  decontam filters within groups. edgeR's `filterByExpr(group =)` and the
  DESeq2 vignette's `rowSums(counts >= 10) >= smallestGroupSize` use the
  groups only for the **size of the smallest group**, a number of samples
  over the whole table: `prevalence = min(table(groups))` here, which the
  count reading of `prevalence` already says in one call.

### Design questions, had it been added

- ANY or ALL groups: the papers above and edgeR's motivation (a feature
  expressed in one condition only must survive) are ANY.
- A count within groups of unequal size means that many samples in one
  group; a fraction, that share of the group's samples.
- `NA` groups (`?mieco_missing`): left out of the counts, but a filter
  returns every sample, so they would be kept in the table and count for
  nothing: a new case of the rule.
- `total` with groups: per group or overall? The references have no answer.

### Recommendation: leave `groups` out of `filter_features()`

The evidence is mixed (a real use, perhaps a third as common as a plain
fractional prevalence, but no reference filter has it, the tools' own
group-aware rule is already one call, and NA groups and `total` would each
need a new rule) and the owner removed
`groups` from the filter once already. The help page shows the two
idioms:

```r
# The size of the smallest group (edgeR's filterByExpr(), DESeq2's vignette):
filter_features(counts, detection = 10, prevalence = min(table(groups)))

# Non-zero in at least 20% of the samples of at least one group:
present <- attr(shared_features(counts, groups, prevalence = 0.2), 'presence')
counts[, rowSums(present) > 0]
```

which works because `shared_features()` now reads `prevalence` by the same
rule (§4); `core_features(groups =)` and `shared_features()` keep their
`groups`.


## 4. `shared_features()` on the shared rule

Move it to `R/feature_rule.r` (`core_input()` loses its `legacy` branch).
**Default `prevalence = 1`** (one sample of the group), which keeps the
default results: the old `prevalence = 0` asked for `max(1, ceiling(0 *
n))` = 1 sample, and the old `detection = 0` with `norm = 'percent'` was
"above 0", the new `detection = 0`. MicEco's `ps_venn()` default
(`fraction = 0`, "present in any sample") is then the default here too.
`norm` becomes the units of `mean_abundance` only, as in
`core_features()`.

What changes for callers:

- `detection = d` (a share below 1): "at least d" instead of "above d"
  (the same but at exact ties). `detection` of 1 or more: a count (was an
  error with `norm = 'percent'`). With `norm = 'none'`, a `detection` below
  1 is now a share, not table units, and `detection = 5` means at least 5
  reads instead of above 5 (`6` for the old rule on whole counts).
- `prevalence = 1`: one sample (was every sample); `prevalence = 0`: every
  feature in every group, including features absent from the table (was
  "at least one sample"; ampvis2's `cut_f = 0` does the same); a fraction:
  unchanged; a whole number above 1: a number of samples of each group
  (was an error).
- Every sample of each group of unequal sizes is no longer one value (as in
  `core_features(groups =)`): a fraction just below 1 asks for every sample
  of any group smaller than `1 / (1 - p)` (`0.9999`: up to 10,000), which
  the docs give. MicEco's `fraction = 1` and ampvis2's `cut_f = 100` are
  translated so in the tests.
- No feature in any group: a warning, as `filter_features()`, not a
  message.
- The printed rule uses `fr_text()`'s words: `"Present in a group: > 0 in
  >= 1 sample"`.

Strict references translate as before: ampvis2's `cut_a` (strict `>`) is
`detection` = the next double above `cut_a / 100`; the fixture rules
written strictly become the next double above (shares) or the next whole
number (counts).


## 5. Other inconsistencies

| Item | Decision |
|:-----|:---------|
| `core_abundance(norm)`, which does nothing since 2026-12-16 | **Remove** (breaking: `norm =` is an unused-argument error) |
| `norm` in `core_features()` and `shared_features()` | **Keep**, one meaning: the units of the abundances reported, never of `detection`. **Superseded 2026-12-17: removed** (see "Decision (2026-12-17)" below) |
| Argument order | **Keep**: `counts`, [`groups`, `data`,] `detection`, `prevalence`, [`total`,] function-specific, `margin`, `cpus`. `filter_features()` has no `groups`, so its `detection` stays second (positional calls keep working) |
| Result columns and attributes (`n_present`, `prevalence`, `detection`, `prevalence`, `norm`, `n_samples`, `n_absent`, `n_left_out`) | **Keep**: the same names already mean the same things in `core_features()` and `shared_features()`. The table from `filter_features()` keeps its three attributes (`n_kept`, `n_dropped`, `rule`); no `rule` attribute is added to the data frames, whose numbers are their record |
| The rule in words | **Change**: one function, `fr_text()`, for all four (print headers, plot captions, the `rule` attribute); `shared_rule()` goes |
| Empty result | **Change** `shared_features()`'s message to a warning, with `filter_features()`' hint (one helper, `fr_empty_hint()`); `core_features()` stays silent (an empty core is a finding, and every feature still has its row) |
| Zero-sum samples: counted by the filter, left out by the others | **Keep**: a filter returns every sample, so its "share of the samples" counts every sample (as microViz, tested on fixtures); the core and the Venn sets report relative abundances, undefined for an empty sample. Documented on each page, and the agreement tests use tables without empty samples, plus one test of the difference |
| NA: not detected in the filter, an error in the others | **Keep**: the others report means, medians and quantiles |
| `margin`, `cpus` | Already the same |

## 6. Target signatures

As implemented in item 136 (`norm` was removed from the two data frames'
functions the same day: see "Decision (2026-12-17)" below for the final
signatures):

```r
filter_features(counts,                            detection = 0, prevalence = 1,   total = 0, other = FALSE, value = 'table', margin = 1L, cpus = n_cpus())
core_features  (counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5, norm = 'percent', detections = NULL, prevalences = NULL, margin = 1L, cpus = n_cpus())
core_abundance (counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5, margin = 1L, cpus = n_cpus())
shared_features(counts, groups,        data = NULL, detection = 0, prevalence = 1,   norm = 'percent', margin = 1L, cpus = n_cpus())
```

Differences, each for the function's purpose:

- `prevalence`: 1 in the filter (keep anything observed) and in
  `shared_features()` (a group has what it was seen in: the Venn
  convention, and the old results); 0.5 in the core (a core needs a
  majority).
- `total`: the filter only (a filter condition; cores and Venn sets are
  occupancy).
- `groups`: required in `shared_features()` (its purpose), optional in the
  core, absent from the filter (§3).
- `norm`: only where abundances are reported (`core_features()`,
  `shared_features()`); removed 2026-12-17 (below).
- `detections`, `prevalences`: the core's plots only. `other`, `value`:
  the filter's output only.


## Implementation (item 136)

- `R/feature_rule.r`: `fr_total()` (parse), `fr_total_keep()` (the one
  comparison), `fr_text(..., total)`, `fr_empty_hint()`; `core_input()`
  without `legacy`; `shared_compute()` on `fr_cut()` / `fr_need()`, with a
  second kernel pass when the limits' units differ from `norm`'s (as
  `core_compute()`).
- `filter_features(total)`: sums from `C_feature_prevalence()` in the
  table's units (a second pass only with a fractional `detection`).
- Fixtures (`data-raw/expected/filter_features.r`): seven features
  appended to the table (F81-F87, after the random draws, so the earlier
  cases' design is unchanged): totals of exactly 10, 9, 30 (exactly 0.04%
  of the 75,000 reads), 29, 1, 2 and 15 (exactly 0.02%). microViz
  `tax_filter(min_total_abundance)` as a count (2, 10) and a fraction
  (0.0004, 0.0002, 0.00005), with `min_prevalence` and
  `prev_detection_threshold` (AND), and on the table with two empty
  samples (70,000 reads); genefilter `filterfun(kOverA(3, 1), function (x)
  sum(x) > 9)` through phyloseq's `filter_taxa()` (AND, strict: `total =
  10`), with its pruned table; phyloseq's tutorial's `filter_taxa(x,
  function (x) mean(x) > m)` on proportions (`m` = 1e-5 and 5e-4, no
  feature at either) as `total = m`. microViz's `min_total_abundance` is
  not used on proportions: its help asks for counts, and with `use_counts
  = FALSE` it keeps neither the features whose share of the table's total
  nor those whose sum reaches the fraction (checked; dropped). All 46 cases
  (35 earlier, 11 new) keep exactly the reference's features, ties
  included, and the pruned tables are identical. `shared_features`'
  fixtures are unchanged: the tests translate their strict rules (the next
  double above a share, the next whole number above a count; `fraction =
  1` and `cut_f = 100` as 0.9999), and every MicEco, ampvis2, UpSetR,
  ComplexHeatmap, VennDiagram, ggVennDiagram and UpSetPlot case still
  matches.
- Tests: the total cases on every class and margin; `rule` texts;
  invalid `total`; a cross-function test file
  (`tests/full/{build,validation}/test-feature_rule.r`): for a grid of (`detection`,
  `prevalence`) pairs, the features `filter_features()` keeps equal those
  `core_features()` calls core and those `shared_features()` puts in a
  group, with and without groups (per group: the filter of the group's
  samples), and one test of the zero-sum difference.
- Articles: the elephants' two total filters become `filter_features(p,
  total = 0.05 / nrow(p), prevalence = 5)`, checked against the base-R
  expression; the guides' `shared_features()` notes follow the new
  `prevalence`.
- Registration: `R/schema_specs.r` (`total`; `shared_features`'
  `detection` and `prevalence` as `FR_*`; `core_abundance` loses its
  `norm` choices), `methods_text()`, glossary rows (`total` second meaning
  beside `lefse()`'s), NEWS (the unreleased `filter_features()` entry
  rewritten; "Breaking" for `shared_features()` and `core_abundance()`),
  man pages.


## Open questions for the owner

- 100% of the samples of each group of unequal sizes is a fraction just
  below 1 (`0.9999`) under the fixed rule. Acceptable, or should a special
  value (such as `prevalence = Inf`, "every sample") be added? **Owner,
  2026-12-17: `prevalence = Inf` means every sample (of each group), in all
  four functions; the docs and tests use it in place of `0.9999`.**
- `total`'s fraction is a share of the table's total (pooled, as microViz
  and QIIME 1); a mean relative abundance was the alternative.
- `groups` in `filter_features()`: left out on the evidence above;
  revisit if the group-wise filter turns out to be wanted in a case study.


## Decision (2026-12-17): no `norm` in `core_features()` and `shared_features()`

The owner: since `detection` switches by itself between a share (above 0,
below 1) and table units (1 or more), `norm` no longer affects which
features are selected; it only chose the units of the abundances reported
(`mean_abundance`, `median_abundance` and `quantiles` in
`core_features()`; `mean_abundance` in `shared_features()`), so it goes,
as `core_abundance()`'s did. Those are now always relative abundances
(each sample divided by its total), what the old default `norm =
'percent'` gave, so default results are byte-identical. No deprecation
shim: `norm = ...` is an unused-argument error. The `norm` result
attribute is gone; `.mieco$norm` still records `"percent"` (as
`abundance_classes()`'s). `core_input()` lost its `norm` handling; the
second kernel pass remains only for limits in table units. In the tests,
q2-feature-table's seven-number summaries are now compared on relative
frequencies (a regenerated fixture: `_get_core_features()` on the counts
made relative as q2's `relative_frequency()` makes them), and MicEco's
`ps_venn(weight = TRUE)` values only with `relative = TRUE` (its `relative
= FALSE` means of counts have no counterpart; their regions are still
compared). `norm` keeps its meaning (a normalization) everywhere else.

Final signatures:

```r
filter_features(counts,                            detection = 0, prevalence = 1,   total = 0, other = FALSE, value = 'table', margin = 1L, cpus = n_cpus())
core_features  (counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5, detections = NULL, prevalences = NULL, margin = 1L, cpus = n_cpus())
core_abundance (counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5, margin = 1L, cpus = n_cpus())
shared_features(counts, groups,        data = NULL, detection = 0, prevalence = 1,   margin = 1L, cpus = n_cpus())
```
