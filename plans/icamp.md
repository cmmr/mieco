# `icamp()`: community assembly by phylogenetic bin (iCAMP; Ning et al. 2020)

**Priority:** 117. **Tier:** **clean room**. iCAMP 1.9.1 (CRAN, `License:
GPL-2`, checked 2026-12-03) is output-only; work from Ning et al. (2020,
*Nature Communications*, open access, with its Supplementary Methods),
iCAMP's Rd pages and vignette, and outputs. Read [README.md](README.md),
then [assembly_processes.md](assembly_processes.md), whose "Later phase:
iCAMP" section this brief expands and schedules, and
[phylo_signal.md](phylo_signal.md) (item 111), which provides the
within-bin signal check.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- New argument names accepted: `max_distance`, `min_bin_size`, `index` (supervisor's choice). Add them to parameter_names.md.
- After `phylo_signal()` (item 111).


## What it is

iCAMP refines the whole-community Stegen framework (`assembly_processes()`,
iCAMP's QPEN) by applying it **within phylogenetic bins**: groups of
closely related taxa within which phylogenetic signal holds, so that
selection is inferred where the method's assumption is met. For each pair
of samples it reports the **relative importance** of homogeneous and
heterogeneous selection, dispersal limitation, homogenizing dispersal and
drift as fractions summing to 1 (not one label per pair), and which bins
(lineages) drive each process. Ning et al. (2020) show higher accuracy on
simulated communities (0.93-0.99) than the whole-community approach.

Steps (✱ each to be pinned down from the paper's Methods, the Rd pages and
outputs before coding):

1. **Bin the taxa by the tree** (`taxa.binphy.big()`): split the tree so
   that taxa in a bin are within a phylogenetic distance limit (`ds`, ✱
   default 0.2) and bins have at least `bin.size.limit` taxa (✱ default
   24 in `icamp.big()`; small bins merge into their nearest relative).
2. **Phylogenetic signal within bins** (`ps.bin()`): a Mantel correlogram
   of niche differences against phylogenetic distance in each bin (item
   111's computation, per bin); reported, not used to filter.
3. **Per bin and sample pair:** βNRI (from βMPD, null: taxa shuffled
   across the bin's tips) and RC (from Bray-Curtis on the bin's taxa,
   null: the abundance-weighted draws `raup_crick_null()` makes,
   restricted to the bin). Classify by thresholds (|βNRI| > 1.96, then
   |RC| > 0.95), or by iCAMP's default "Confidence" index (✱ iCAMP's
   `sig.index`: `'Confidence'` with cut-off 0.975 is believed to be the
   default; `'SES.RC'` the Stegen-style one; offer both).
4. **Per pair:** each bin's process weighted by the bin's relative
   abundance in the two samples; the sum per process is its importance
   for the pair. Then means over the pairs within each group
   (`icamp.bins()`), and bootstrap comparisons between groups
   (`icamp.boot()`, phase 2).

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Ning et
al. (2020, W3087185550): **1,462**, rising fast (124, 209, 304, 385, 440 a
year). Europe PMC microbiome full-text mentions 2022-26 (`iCAMP AND
(microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`): **320**. The
review's 20-paper environmental sample: 7 used iCAMP (versus 9 betaNTI /
RC_bray). **Demand 3.** **Effort 5** (clean room, the binning rule, per-bin
nulls on every pair, the weighting, the bootstrap). **D - E = -2.**

**Why mieco helps.** iCAMP's `icamp.big()` runs bins x pairs x 1,000
null draws through R parallel clusters with big-memory files on disk and
takes hours for a few hundred samples; results depend on the number of
workers. mieco's threaded, per-sample-stream null draws (item 73) already
do the whole-community version reproducibly in seconds to minutes; the
bins are masks over the same kernels.


## Names

- `icamp()`: the method's own name (rule 1; users know `icamp.big()`).
  Companions if needed: `icamp_bins()` for step 1 alone (users inspect
  the bins). Same names elsewhere: iCAMP's `icamp.big()`, `icamp.bins()`.
- Arguments from the glossary and `assembly_processes()`: `counts`,
  `tree` / `taxa_dm`, `groups`, `data`, `n_draws`, `nti_threshold` (as
  βNRI's), `rc_threshold`, `seed`, `cpus`; new: `max_distance` (iCAMP's
  `ds`), `min_bin_size` (`bin.size.limit`), `index` (`sig.index`:
  `'confidence'` or `'ses_rc'`). **Ask the user** about each new name.


## Design

### Signature

```r
icamp(counts, tree = NULL, taxa_dm = NULL, groups = NULL, data = NULL,
      max_distance = 0.2, min_bin_size = 24L, index = 'confidence',
      nti_threshold = 1.96, rc_threshold = 0.95, n_draws = 1000L,
      margin = 1L, seed = 0L, cpus = n_cpus())
```

### Algorithm

- Binning in R over the tree structure of `phylo_structure` (item 72),
  deterministic (✱ iCAMP's tie rules: which clade a boundary taxon joins).
- βMPD and Bray-Curtis restricted to a bin are the existing kernels with
  a taxon mask; the nulls are the existing draws restricted to the bin's
  taxa (per-sample streams, one null community per sample and draw, as
  item 73 settled from iCAMP's own outputs). Thread over (bin, draw)
  blocks; sums in fixed order.
- Memory: bins x pairs results, not bins x pairs x draws (accumulate
  counts and moments per draw as `beta_nti()` does).

### Result

A list of kind `icamp` (its own kind: several tables):

- `pairs`: a data frame, one row per sample pair, the five process
  importances (`homogeneous_selection`, `heterogeneous_selection`,
  `dispersal_limitation`, `homogenizing_dispersal`, `drift`);
- `groups`: the means per group (and overall), as `assembly_processes()`
  reports proportions;
- `bins`: one row per bin, its taxa count, relative abundance, the
  dominant process and its contribution to each process (iCAMP's "bin
  contribution" tables);
- attributes `index`, thresholds, `n_draws`, `max_distance`,
  `min_bin_size`, and the taxon-to-bin assignment.

`plot()`: stacked bars of process importance per group (the iCAMP figure
papers reproduce), and a type showing each bin's contribution (heatmap of
bins x processes). Phase 2: `icamp_boot()` (or `compare = TRUE`) for the
bootstrap comparison of groups, with `p_adjust = 'holm'`.


## Reference implementations

- iCAMP 1.9.1 (output-only): `taxa.binphy.big()` (the bins: exact),
  `bNRIn.p()` / `RC.pc()` per bin and `icamp.big()` on a small rarefied
  table (40 samples, 300 taxa) with a random tree; deterministic parts
  (observed βMPD, Bray-Curtis per bin, the binning, the weighting given
  the per-bin classes) at 1e-10; null-based statistics within Monte Carlo
  error (at home with 9,999 draws). `data-raw/expected/icamp.r`.


## Tests

- The bins on crafted trees (boundary taxa, a bin below the size limit
  merged); a tree that is one bin (equals `assembly_processes()` with the
  βNRI rule, up to βNRI versus βNTI); importances sum to 1 per pair;
  groups; `taxa_dm`.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

High: a binning algorithm to reverse-engineer from documentation and
outputs, a second significance index, per-bin nulls, weighting, and the
bootstrap phase. Everything else reuses item 73.


## References

- Ning, D., Yuan, M., Wu, L., et al. (2020). A quantitative framework
  reveals ecological drivers of grassland microbial community assembly in
  response to warming. *Nature Communications*, 11, 4717.
- Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015).
  Estimating and mapping ecological processes influencing microbial
  community assembly. *Frontiers in Microbiology*, 6, 370.
- Webb, C. O., Ackerly, D. D., McPeek, M. A., & Donoghue, M. J. (2002).
  Phylogenies and community ecology. *Annual Review of Ecology and
  Systematics*, 33, 475-505.


## Decisions made while implementing (2026-12-21)

Black-box findings (iCAMP 1.9.1, outputs and Rd pages only; none of its
source read; recorded in `data-raw/expected/icamp.r`):

- **Bins** (`taxa.binphy.big()`, default `d.cut.method = "maxpd"`): the
  tree is cut at d = (largest patristic distance − `ds`) / 2 below the
  root; a node at depth ≥ d whose parent is above the cut roots a strict
  bin (a tip above the cut is one). Small bins merge **bottom-up**: at each
  node above the cut, if no child holds a large bin, the children's small
  groups unite (labelled by the node; closed once large enough); otherwise
  each small group joins the large bin whose *label node* is nearest its
  own label node (patristic distance between the nodes, so the closed
  label of least depth: not the nearest taxon, and not single or average
  linkage, which the outputs refuted). A small group left at the root is a
  bin. Final bins are numbered by their label's node number. This
  reproduced iCAMP's partitions **and** its `bin.id.united` labels on all
  140 valid cases of 24 random trees (4 Grafen-length trees with tied
  depths included); in the 4 other cases no strict bin was small and iCAMP
  returned NA (its bug). Ties of label depth go to the smaller node number
  (not seen to matter). The equality at the cut is `>=`.
- **Per-bin statistics** (`icamp.big()`): beta MPD per bin is
  Σ_{s,t∈b} p_sk p_tl d_st with p relative to the sample's **whole** total
  (iCAMP's `unit.sum = rowSums(comm)`), **not** renormalized within the bin
  (0 when a sample lacks the bin); Bray-Curtis per bin is ½ Σ_{t∈b}
  |p_tk − p_tl| (the Rd's "manhattan index divided by 2"); bin weight
  (f_bk + f_bl) / 2. All three match to 1e-16.
- **Confidence index**: n_< / n when n_< ≥ n_>, else −n_> / n (ties of
  n_< = n_> are positive: seen at 0.5). SES: (obs − mean) / sd, 0 when sd
  is 0; RC: 2 (n_< + n_= / 2) / n − 1. **Strict** inequalities for both
  indices (cases exactly at 0.975 and at 0.95 occurred in the outputs and
  were not significant).
- **Aggregation**: `icamp.bins()`'s Pt (mean of the pairs' importances),
  Ptk (Σ w W / Σ w over the group's pairs), BPtk (Σ w W / m) and Binwt
  (mean bin share) are the paper's eqs. 11–14 exactly.
- The taxonomic null model (`taxa.rand.scale = "across.all"`) is the
  whole-table null community of `RC.pc()`: mieco's bin Bray-Curtis null
  means agree within Monte Carlo error with the same per-sample
  communities as `raup_crick_bray()` (one bin with equal totals gives
  exactly `raup_crick_bray()`'s RC for the same seed: a test).
- `correct.special = TRUE` (iCAMP's default) re-classes some bins of pairs
  where one sample lacks the bin to selection (codes −99 / ±1.1) by a
  within-sample test of the other sample's MPD; the sign depended on the
  samples' order (clustered taxa gave +1.1 in one order and −1.1 in the
  other). **Not reproduced**, as `beta_nti()` does not offer it either;
  documented. mieco matches `correct.special = FALSE`.
- `change.sigindex(sig.index = "SES.RC")` labels z-scores of Bray-Curtis as
  RC (an iCAMP bug); the fixtures use `icamp.big(sig.index = "SES.RC")`.
- Bins of six taxa or fewer: iCAMP prints "Set of permutations < 'minperm'.
  Generating entire set." (permute); mieco draws its shuffles at random
  from all permutations. Documented.

My own calls:

- **`conf_threshold = 0.975`**, a fourth new argument name (iCAMP's
  `conf.cut`), after `nti_threshold` and `rc_threshold`; `index` accepts
  iCAMP's spellings ("Confidence", "SES.RC"). Default `n_draws = 1000` as
  iCAMP (`beta_nti()` uses 999), at least 2.
- **`taxa_dm`**: the bins come from the average-linkage (UPGMA) tree of the
  dissimilarities among the taxa present (a node at half its merge height,
  so patristic distance = merge height; for an ultrametric tree's
  patristic distances this is the tree itself: a test), numbered by first
  taxon; beta MPD uses `taxa_dm` itself.
- **Taxa absent from every sample** are left out (bin `NA`; iCAMP's
  `ignore.zero`), and the tree is pruned to the others (root at their
  MRCA, as `ape::keep.tip()`; a fixture case) before the cut. An unrooted
  tree warns (`warn_unrooted()`); iCAMP roots it itself.
- **`groups`** restricts to within-group pairs, as `assembly_processes()`;
  summaries for "all" and each group. Between-group summaries
  (`icamp.bins(between.group = TRUE)`) and the bootstrap (`icamp.boot()`,
  phase 2) are not built. Nor `phylo.metric = "bMNTD"`, within-bin
  taxonomic nulls, other dissimilarities, `omit.option`, or an
  `icamp_bins()` companion (the bins are the `taxa` part).
- **Per-bin phylogenetic signal** (`ps.bin()`) is not built into
  `icamp()`: it needs environmental variables and a permutation count that
  `icamp()` doesn't take; the docs point to `phylo_signal()` on a bin's
  taxa (the `taxa` part). A later item could add it.
- **Result**: a list of kind `icamp` (no parent kind: several tables),
  parts `pairs` (default), `groups`, `bins` (Ptk, the dominant process,
  `abundance` = Binwt), `contributions` (BPtk; BRPtk = BPtk / Pt is left to
  the user) and `taxa`; attributes `index`, the three thresholds,
  `n_draws`, `max_distance`, `min_bin_size`, `cut`. The fifth process is
  `drift` (iCAMP's "Drift and Others"; `assembly_processes()` says
  "undominated"); columns in `assembly_processes()`'s order. Plots:
  `plot_bar()` (stacked bars per group, `assembly_processes()`'s colours)
  and `plot_heatmap()` (bins × processes, shaded by Ptk, the dominant
  process outlined; `group`, `n_bins`, `col`).
- **C** (`src/icamp.c`: the binning, O(nodes); `src/assembly.c`:
  `C_icamp()`, beside the kernels it shares): draws run in order; per
  draw, the null communities (streams r·n + k, exactly
  `raup_crick_bray()`'s) and one shuffle per bin (PCG stream r·K + b of the
  seed XOR a constant, so as not to coincide with the communities'
  streams) in parallel, then the pairs in parallel over their first
  sample. Beta MPD with a tree: each bin's subtree (virtual tree of its
  tips) is built once; per first sample and draw two passes give every
  node's weighted distance sum, so a partner costs one lookup per taxon
  (a virtual tree per pair and bin was 10× slower). Bray-Curtis is compared
  exactly as the integer Σ |x_k N_l − x_l N_k|. Per (pair, bin) slot,
  Welford mean/M2 and the tallies (about 50 bytes); pairs in chunks of
  ≤ 512 MB of slots, draws repeated per chunk. An internal `detail = TRUE`
  of `icamp_core()` returns every slot (tests and fixtures).
