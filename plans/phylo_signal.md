# `phylo_signal()`: phylogenetic signal in taxa's niche preferences (the check behind betaNTI)

**Priority:** 111. **Tier:** derived (abundance-weighted niche optima, a
`dist` among taxa, and `mantel_correlogram()` over phylogenetic distance
classes). Stegen's scripts (unlicensed) and iCAMP's `ps.bin()` (GPL-2)
are output-only; work from Stegen et al. (2012, 2013) and the iCAMP paper.
Read [README.md](README.md), [mantel_correlogram.md](mantel_correlogram.md)
and [assembly_processes.md](assembly_processes.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Name: `phylo_signal()` (supervisor's choice, the plan's first name).
- Default distance classes: pin down what Stegen et al. (2013) and later papers use; if they agree on fixed-width classes over short distances, that is the default, otherwise `mantel_correlogram()`'s. The implementing session decides from what it finds and documents it (supervisor's choice).



## Decisions made while implementing (2026-12-21)

- **Signature:** `phylo_signal(counts, data = NULL, formula = NULL, tree =
  NULL, taxa_dm = NULL, scale = TRUE, margin = 1L, breaks = NULL, n_classes
  = 50L, method = 'pearson', permutations = 999L, p_adjust = 'holm',
  progressive = TRUE, seed = 0L, cpus = n_cpus())`. `data` defaults to
  `NULL` so that a phyloseq / rbiom / SummarizedExperiment `counts` gives
  its own sample metadata; otherwise it is required. `formula` also takes
  column names (`'pH'`, `c('pH', 'Body Site')`), as the README's naming rule
  asks. `cutoff` and `alternative` are not offered: vegan's `cutoff = TRUE`
  and the sign-directed test, as the papers ran them.
- **Default classes: `n_classes = 50`.** Stegen et al. (2012) binned at
  0.01 units of a maximum of 3.64 (no correlogram); Stegen et al. (2013)
  and Dini-Andreote et al. (2015) give the settings only in their
  supplements; the papers that state them use 50 phylogenetic distance
  classes with vegan's `mantel.correlog()` and a progressive correction
  (for resolution at short phylogenetic distances, by their account), or
  classes 0.02 wide on distances standardized to 0-1
  (e.g. Sci. Rep. 7:17492, 2017), which is the same 50 classes. Equal
  widths from the smallest to the largest distance, as vegan's `n.class`.
  `"auto"` / `NULL` still give Sturges' rule. The p-value adjustment stays
  vegan's default, Holm's, progressive (the papers' "progressive
  Bonferroni").
- **Weights: relative abundances per sample.** iCAMP 1.9.1's
  `dniche(method = 'niche.value')` (checked on its outputs) weights by the
  counts themselves; Stegen et al. used rarefied tables, where the two
  agree. Relative abundances keep a deep sample from dominating an
  unrarefied table; the docs say so, and the tests check equality with
  iCAMP on a table of equal totals.
- **`scale = TRUE` standardizes the variables over the samples** (divides
  by their standard deviation, `n - 1`), not the optima: iCAMP's
  `overalldist = TRUE` "ALL" niche difference is exactly this Euclidean
  distance (checked to 1e-16). The `optima` attribute stays in the
  variables' own units. iCAMP's per-variable differences are
  `|o_i - o_j| / max`, which no correlation sees.
- **Taxa absent from every sample** are left out with a message (they have
  no optimum) and listed in attribute `dropped`; `tree` (or a labelled
  `taxa_dm`) need only cover the taxa used. At least 3 taxa must remain.
- **Kind `c('phylo_signal', 'mantel_correlogram')`**, not plain
  `mantel_correlogram`: so that `as.data.frame(x, part = 'optima')` works
  (parts `classes`, `optima`) and the plot's x axis says "Phylogenetic
  distance"; printing and plotting otherwise fall through to
  `mantel_correlogram`'s. Title "Phylogenetic Signal in Niche Preferences"
  (RESULT_TITLES), not "of <input>".
- **Shared code.** `mantel_correlogram()`'s body after its input checks is
  now `correlogram_core()` (no change in its results; its messages take a
  `unit`, "samples" or "taxa"). `perm_matrix()` takes a `unit` for its
  message, `bioenv_vars()` a `why`. New C: `src/phylo_signal.c`
  (`C_ps_optima`, sparse, one pass; `C_patristic`, the packed triangle of
  patristic distances in O(1) per pair from `ptree_init()`'s LCA table,
  threaded by pair ranges) and `ptree_dist()` in `src/phylo_structure.c`.
- **For icamp() (item 117):** `ps_niche_dist(optima, sds)`,
  `ps_phylo_dist(tree, taxa_dm, features, D, keep, cpus)`, `tri_subset()`,
  `correlogram_core()` and `C_ps_optima` / `C_patristic` work on any subset
  of taxa (a bin). iCAMP's `ps.bin()` is one Mantel test per bin and
  variable (its Rd), not a correlogram: `mantel()`'s internals
  (`mantel_std()`, `C_mantel`) on these two triangles give that.
- **Not done:** Blomberg's K and Pagel's lambda (as planned); `ps.bin()`
  parity, which belongs to item 117.
- **Speed:** each permutation is one pass over the p(p - 1)/2 pairs
  (`C_mantel_classes`): about 1 s for 500 taxa and 15 s for 2,000 taxa with
  999 permutations on this (loaded, 4-core) machine; the docs recommend a
  prevalence filter.

## What it is

The phylogenetic null-model framework (`beta_nti()`, `assembly_processes()`,
and iCAMP, item 117) assumes **phylogenetic niche conservatism**: closely
related taxa prefer similar environments, so phylogenetic turnover tracks
selection. Papers check it first (Stegen et al. 2012, 2013; Dini-Andreote
et al. 2015; Ning et al. 2020's `ps.bin()`):

1. For each taxon and environmental variable, the **niche optimum**: the
   abundance-weighted mean of the variable over the samples (Stegen et al.
   2012).
2. Between every pair of taxa, the **niche difference** (Euclidean
   distance between their optima, on standardized variables when there
   are several) and the **phylogenetic distance** (patristic).
3. A **Mantel correlogram** of niche difference against phylogenetic
   distance classes: significant positive correlations at short
   phylogenetic distances mean signal "over short phylogenetic distances",
   which is what justifies βNTI.

The workflow review found this step in 4 of 20 sampled environmental
pipelines ("phylogenetic signal of niche preferences (Mantel correlogram,
Pagel lambda, Blomberg K)") with no mieco helper; `mantel_correlogram()`
does step 3, but users must build both taxon-by-taxon distances
themselves, and mieco exports no patristic distance function.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("phylogenetic signal")` 602 (inflated by
host phylogeny and phylosymbiosis work); `("phylogenetic signal" AND
("niche" OR "betaNTI" OR "βNTI" OR "habitat preference"))` **294**;
`("phylogenetic signal" AND "Mantel correlogram")` 22; `("Blomberg's K"
OR "Blomberg K")` 14; `("Pagel's lambda" OR "Pagel's λ")` 29. OpenAlex
citations 2022-26: Stegen et al. (2012, W2075536793) 1,410 (cited mostly
for βNTI). **Demand 2.** **Effort 2.** **D - E = 0.**

Blomberg's K and Pagel's λ are **not** planned: they test one trait at a
time over a phylogeny with a dense covariance matrix (\eqn{O(p^3)}), are
rare in microbiome papers (14 and 29 mentions), and phytools / picante
serve comparative biology. Say so in the docs.


## Names

- `phylo_signal()`: the step's name in papers (rule 5, snake_case;
  no `phylo_` family exists yet). Alternative: `niche_signal()`.
  **Ask the user.**
- Arguments: `counts`, `data` and `formula` (the variables, as
  `bioenv()` takes them: a one-sided formula over `data`'s columns, or
  every numeric column of `data`; `envfit()` likewise takes `data`),
  `tree` / `taxa_dm` (glossary), `scale`, and `mantel_correlogram()`'s
  `breaks`, `n_classes`, `method`, `permutations`, `p_adjust`,
  `progressive`, `seed`, `cpus`.


## Design

### Signature

```r
phylo_signal(counts, data, formula = NULL, tree = NULL, taxa_dm = NULL,
             scale = TRUE, margin = 1L, breaks = NULL, n_classes = NULL,
             method = 'pearson', permutations = 999L, p_adjust = 'holm',
             progressive = TRUE, seed = 0L, cpus = n_cpus())
```

- `data`: a data frame (or numeric matrix) with one row per sample,
  matched by name as elsewhere; `formula` picks numeric columns
  (`~ ph + temperature`); without it, every numeric column is used.
- Relative abundances per sample (rarefied or not; the docs recommend
  the same table as `beta_nti()`'s), then optimum
  \eqn{o_{tk} = \sum_i a_{it} v_{ik} / \sum_i a_{it}} for taxon \eqn{t},
  variable \eqn{k}. `scale = TRUE` standardizes the variables first (✱
  over samples, as Stegen; or the optima: confirm and document).
- Niche difference: Euclidean over the variables (with one variable, the
  absolute difference).
- Phylogenetic distance: patristic, from `tree` with the tree preparation
  of `phylo_structure` (item 72; prune to the table's taxa), or
  `taxa_dm`. Computed in C as a packed triangle over taxa, threaded by
  rows, from the existing LCA structure (no dense cophenetic matrix in R).
- Then `mantel_correlogram(niche_dm, phylo_dm, ...)`: the taxa play the
  role of samples. With p taxa that is \eqn{p(p-1)/2} pairs per
  permutation: 50 million for 10,000 taxa. The docs recommend running it
  on the taxa above a prevalence (as papers do, e.g. those in at least
  10% of samples; filtering stays in rbiom) and say what it costs.
- Default distance classes: ✱ Stegen et al. (2013) used classes of fixed
  phylogenetic width (0.02?) over the short distances; mieco's
  `mantel_correlogram()` defaults (Sturges' rule) otherwise. Pin down what
  papers use and choose the default with the user.

### Result

The `mantel_correlogram()` result (kind `mantel_correlogram`), with title
"Phylogenetic Signal in Niche Preferences" and two extra attributes:
`optima` (the taxa x variables matrix) and `variables` (their names). `plot()` is the
correlogram plot; the docs show how to read "signal over short
phylogenetic distances".


## Reference implementations

- Base R + vegan `mantel.correlog()` (output-only) on the same two `dist`s
  built in R (`ape::cophenetic.phylo()` and the optima by hand) with a
  supplied permutation matrix: match exactly, as `mantel_correlogram()`'s
  own tests do. `data-raw/expected/phylo_signal.r` on `ex_counts` /
  `ex_tree` with a simulated variable that tracks a clade.
- iCAMP 1.9.1 `ps.bin()` (output-only) for the whole-community case, if
  its niche-difference definition matches (✱ check its Rd).


## Tests

- Optima by hand; one and several variables; `scale`; a taxon absent
  from every sample (dropped with a message); `taxa_dm` instead of `tree`;
  a tree with extra tips; ties in distances.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Low-to-medium: an optimum pass, the patristic triangle in C on existing
tree code, and a call to `mantel_correlogram()`.


## References

- Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
  Stochastic and deterministic assembly processes in subsurface microbial
  communities. *ISME Journal*, 6, 1653-1664.
- Stegen, J. C., Lin, X., Fredrickson, J. K., et al. (2013). Quantifying
  community assembly processes and identifying features that impose them.
  *ISME Journal*, 7, 2069-2079.
- Dini-Andreote, F., Stegen, J. C., van Elsas, J. D., & Salles, J. F.
  (2015). Disentangling mechanisms that mediate the balance between
  stochastic and deterministic processes in microbial succession. *PNAS*,
  112, E1326-E1332.
- Ning, D., Yuan, M., Wu, L., et al. (2020). A quantitative framework
  reveals ecological drivers of grassland microbial community assembly in
  response to warming. *Nature Communications*, 11, 4717.
