# `core_occupancy()`: abundance-occupancy core prioritization (Shade & Stopnisek 2019)

**Priority:** 113. **Tier:** port (ShadeLab `PAPER_Shade_CurrOpinMicro`,
`script/Core_prioritizing_script.R`, **MIT**: "Copyright (c) 2019
ShadeLab", `LICENSE`, checked 2026-11-28 and 2026-12-03) + mieco's own
`neutral_model()` in place of the script's `sncm.fit.R` (Burns et al.'s
unlicensed code: not ported). Read [README.md](README.md) and
[core_features.md](core_features.md) first: its "Later" section planned
this method; this brief schedules it.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Unequal depths: warn as `neutral_model()` does and use relative abundances (supervisor's choice, as the plan proposes).


## What it is

Shade & Stopnisek (2019) rank taxa for **core membership** by occupancy
(and, with time series or sites, by how consistently they occur), then
ask how many of the top-ranked taxa it takes to account for the
community's Bray-Curtis dissimilarity:

1. Occupancy and mean relative abundance of each taxon (the
   abundance-occupancy plot).
2. Rank taxa: by occupancy alone, or, with a grouping (time points,
   sites, genotypes), by the index \eqn{(\sum_g F_g + \sum_g G_g) / n_g},
   \eqn{F_g} the taxon's occupancy within group \eqn{g} and \eqn{G_g = 1}
   when that occupancy is 1 (the script's `sumF`, `sumG`, `Index`).
3. For the top k taxa, k = 1, 2, ..., the mean over sample pairs of
   Bray-Curtis computed on those taxa only, with the full samples'
   depth as denominator (the script: `sum(abs(x_i - x_j)) / (2 *
   nReads)` on a rarefied table), as a proportion of the full table's
   value.
4. The core is the top k at the **last increase of at least 2%**
   (\eqn{BC_{k+1} / BC_k \ge 1.02}), or at the **elbow** (the maximum
   first-order difference); both are reported.
5. The core's taxa are then shown against Sloan's neutral model
   (`neutral_model()`), to separate those selected by the environment
   (above the prediction) from those that are common by dispersal.

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Shade &
Stopnisek (2019, W2987837450): **229** (32, 43, 44, 39, 71 a year).
Europe PMC microbiome full-text mentions 2022-26 (queries end `AND
(microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`):
`("abundance-occupancy")` **99**; core_features.md recorded 129 for
`("abundance-occupancy" OR "occupancy-abundance")` on 2026-11-28. The
workflow review found it in 3 of 20 sampled environmental pipelines (built
environment, rhizosphere). **Demand 2.** **Effort 2.** **D - E = 0.**


## Names

`core_occupancy()` (core_features.md's name for it, rule 2: the `core_`
family). Arguments: `counts`, `groups` / `data` (the grouping of step 2;
the glossary's `groups`), `max_rank` (new: how many ranked taxa step 3
evaluates; the script's 500, "can be set to the entire length"), `rule`
(new: `'last_increase'` or `'elbow'`, which one sets the `core` column),
`increase` (new: 1.02), `margin`, `cpus`.


## Design

### Signature

```r
core_occupancy(counts, groups = NULL, data = NULL, max_rank = 500L,
               rule = 'last_increase', increase = 1.02, margin = 1L,
               cpus = n_cpus())
```

- `counts`: rarefied counts (the script rarefies first and divides by
  its one depth, `nReads`). When depths differ, warn as `neutral_model()`
  does and use relative abundances, \eqn{\sum |p_i - p_j| / 2}, which
  equals the script's value at equal depth (**ask the user**; document).
- Ties in the ranking: the script's `arrange(desc(rank))` keeps the input
  order among ties (dplyr's stable sort); mieco keeps the table's column
  order among ties, then by mean abundance? ✱ Follow the script exactly
  (stable, input order) so fixtures match; document.

### Algorithm

Step 3 is the cost: k from 1 to `max_rank`, each a pass over all
\eqn{n(n-1)/2} pairs. Incrementally, \eqn{BC_k(i,j) = BC_{k-1}(i,j) +
|x_{ik} - x_{jk}| / (2N)}, so the whole curve is one pass over the
top-`max_rank` columns per pair: \eqn{O(n^2 \cdot \text{max\_rank})},
threaded over blocks of pairs, summed in a fixed order. The script's R
loop recomputes every prefix (\eqn{O(n^2 k^2)}) and warns it "might take
some time if more than 5000 OTUs are included".

### Result

A data frame of kind `c('core_occupancy', 'features')`: one row per
feature, `feature`, `occupancy`, `mean_abundance`, `index` (with groups),
`rank`, `core` (logical, by `rule`). Attributes: `curve` (a data frame
`rank`, `mean_bc`, `proportion_bc`, `increase`, `fo_diff`), `last_increase`
and `elbow` (the two cut-offs), `rule`. `plot()`: type `'scatter'`
(abundance-occupancy, log10 abundance, core highlighted, as
`core_features()`'s scatter) and type `'curve'` (proportion of
Bray-Curtis explained against rank, the two cut-offs marked). Plot types follow `MIECO_PLOTS` in `R/plot_types.r`, which now names
plots generically (`'bar'`, `'scatter'`, `'curve'`, `'null'`, ...): reuse a
generic type wherever one fits, and add a new `plot_<type>()` only when
none does (README, "Result attributes and plots"). The docs' example then runs
`neutral_model()` and colours the core by its partition.


## Reference implementations

- The ShadeLab script (MIT; the port source), run as-is on its own
  example data (switchgrass, in `data/`) and on `ex_counts`:
  occupancy, index, the BC curve, `elbow` and `lastCall` at 1e-12.
  `data-raw/expected/core_occupancy.r` (needs dplyr/tidyr/reshape2 only
  in the generator, never in tests).


## Tests

- Fixtures; no groups; groups with one sample each; ties in occupancy;
  `max_rank` larger than the number of taxa (all taxa; the last step
  equals the full Bray-Curtis); no 2% increase after rank 1; unequal
  depths (warning).
- `identical()` for cpus 1, 2, 4; smoke line.
- Add an `inst/COPYRIGHTS` stanza for the ShadeLab script.


## Effort

Low-to-medium: a short port, one incremental threaded kernel, two plots.


## References

- Shade, A., & Stopnisek, N. (2019). Abundance-occupancy distributions to
  prioritize plant core microbiome membership. *Current Opinion in
  Microbiology*, 49, 50-58.
- Stopnisek, N., & Shade, A. (2021). Persistent microbiome members in the
  common bean rhizosphere: an integrated analysis of space, time, and
  plant genotype. *ISME Journal*, 15, 2708-2722.
- Burns, A. R., Stephens, W. Z., Stagaman, K., et al. (2016).
  Contribution of neutral processes to the assembly of gut microbial
  communities in the zebrafish over host development. *ISME Journal*, 10,
  655-664.
