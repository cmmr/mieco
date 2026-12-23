# `assoc_spearman()`, `assoc_pearson()`: plain correlation networks with p-values

**Priority:** 86. **Tier:** port (SciPy's `spearmanr()` / `pearsonr()`
p-values, BSD-3, already ported in `src/cross_assoc.c`) + formula.
Hmisc `rcorr()` (GPL >= 2), psych `corr.test()` (GPL >= 2) and WGCNA
`corAndPvalue()` (GPL >= 2) are output-only. Read [README.md](README.md)
first, then [cross_assoc.md](cross_assoc.md), whose kernels this item
reuses, and [assoc_network.md](assoc_network.md).


## What it is

The most common way environmental and host-associated papers build a
co-occurrence network is still the plainest: Spearman (or Pearson)
correlations of every pair of taxa in one table, a p-value for each,
adjusted for testing every pair (BH), and an edge wherever |r| is above a
cutoff (often 0.6) **and** the adjusted p-value is below a level (often
0.01 or 0.05). Papers do it with `Hmisc::rcorr()`, `psych::corr.test()`
or WGCNA's `corAndPvalue()`, then igraph or Gephi.

mieco can't do this step today:

- `feature_assoc()` has no plain correlation: its similarities are
  `rho_p()`, `sparcc()`, the `spiec_easi_*()` pair and the `secom_*()`
  trio.
- `assoc_network()` accepts a plain `stats::cor()` matrix, but then has no
  p-values, so `alpha` is an error ("Run sparcc() with `permutations`").
- `cross_assoc(x, x)` computes the numbers, but as a p x p two-table result
  with the diagonal and both triangles, not a `dist` that the network
  functions read.

The workflow review found this the highest-value environmental gap:
Hmisc-style Spearman networks are mentioned in more papers than SparCC or
SPIEC-EASI.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (every query ends `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("co-occurrence network" AND Spearman)`
**2,211**; `("co-occurrence network" AND (Hmisc OR rcorr))` 379;
`("co-occurrence network" AND SparCC)` 647 (for comparison);
`("co-occurrence network")` 6,234. Baseline `"Bray-Curtis"` 29,033. In
the review's environmental corpus (12,777 papers 2019-26, Methods
section), Hmisc is named in 5.5% and SparCC in 2.9%. **Demand 4.**
**Effort 1** (two registry rows on an existing threaded kernel).
**D - E = 3.**

**Why mieco helps.** `rcorr()` forms the dense p x p matrices of r, n
and P in R (three 8-byte p x p matrices: 2.4 GB for 10,000 features) and
is single-threaded; the threaded packed-triangle kernel, with the p-values
alongside, feeds `assoc_network()`, `assoc_pairs()`,
`assoc_network_robustness()` and `assoc_cohesion()` without a conversion
step. The docs can also say plainly what the compositional methods fix
(spurious correlations of relative abundances; Friedman & Alm 2012) and
when the plain correlation is defensible (Roettjers & Faust 2018 found
Spearman did no worse than several compositional methods in simulation).


## Names

- `assoc_spearman()`, `assoc_pearson()`: README's rule for "a general
  procedure applied to one kind is `<kind>_<procedure>`", as
  `da_wilcoxon()` and `alpha_kruskal()` are. `assoc_` is the networks'
  family prefix (`assoc_network()`, `assoc_pairs()`, `assoc_cohesion()`).
  Bare `spearman()` would read as a generic statistic.
- `FEATURE_ASSOCS` rows: ids `assoc_spearman` (alt_ids `spearman rcorr
  hmisc`) and `assoc_pearson` (alt_ids `pearson`). Check the aliases
  against every registry with README's snippet: `mantel(method =
  'spearman')` is an argument value, not a registry id, so there is no
  clash, but `'spearman'` must not prefix-match anything in `METRICS`.
- `assoc_kendall()` is **not** planned: Kendall networks are rare in
  microbiome papers, and the kernel would allow it later if asked.
- Same names elsewhere: none.


## Design

### Signature

```r
assoc_spearman(counts, margin = 1L, norm = 'percent', pseudocount = NULL,
               min_samples = 3L, permutations = 0L, strata = NULL,
               seed = 0L, cpus = n_cpus())
assoc_pearson(counts, margin = 1L, norm = 'clr', pseudocount = NULL,
              min_samples = 3L, permutations = 0L, strata = NULL,
              seed = 0L, cpus = n_cpus())
```

- `norm` as `cross_assoc()`'s: any of `normalize()`'s norms. Spearman's
  default `'percent'` is what Hmisc networks use (ranks make the choice
  between counts and proportions matter only through the depths);
  Pearson's default `'clr'` because Pearson on proportions is the textbook
  spurious-correlation case. **Ask the user** about both defaults.
- No `alpha` or `p_adjust` here: they are `assoc_network()`'s and
  `assoc_pairs()`'s arguments (the adjustment is over all pairs, done there,
  as for `sparcc()`). No `method` argument (the `feature_assoc()` rule).
- `min_samples`, `permutations`, `strata`, `seed`: `cross_assoc()`'s
  meanings. `permutations = 0` gives SciPy's closed-form p-values (the
  t approximation, which is also `rcorr()`'s); a count gives two-sided
  permutation p-values, `(b + 1) / (permutations + 1)`, with permutations
  within `strata`.
- NA handling: pairwise complete, as `rcorr()` and `cross_assoc()`; `n`
  per pair kept only when it varies.

### Algorithm

The within-table case of `C_cross_assoc()`: rank each feature once
(Spearman), then every pair i < j in the packed lower triangle (the `dist`
order), one task per block of rows, sums in a fixed order. halla.md (item
119) plans the same "kernel with `y = x`, packed triangle, ranks once";
whichever lands first writes it. A constant feature gives `NA` r and p
(documented; Hmisc gives `NA` too).

### Result

A `dist` over the features, kind `dist` (a `FEATURE_ASSOCS` similarity:
`kind = 'similarity'`, range -1..1, `fisher_z = TRUE` for Pearson; for
Spearman ✱ check whether NetCoMi's `diffnet()` offers its Fisher test for
Spearman and follow it), with attributes `method` (the id), `p_value` (in
`dist` order, unadjusted, exactly as `sparcc()` stores it, so
`assoc_pairs()` and `assoc_network(alpha =)` work unchanged),
`n_samples`, `norm`, and `n_pairs_used` only when NAs made it vary. Title
"Spearman Correlation" / "Pearson Correlation" (with " of " the input's
title when it has one).

`assoc_network(assoc_spearman(counts), threshold = 0.6, alpha = 0.01)`
is then the whole Hmisc recipe; the example in the docs shows it.


## Reference implementations

- SciPy 1.18 `spearmanr()` / `pearsonr()` (BSD-3): already ported for
  `cross_assoc()`; the within-table values must equal
  `cross_assoc(x, x)`'s lower triangle exactly (a test).
- Output-only fixtures (GPL): `Hmisc::rcorr(x, type = 'spearman')` (r and
  P to 1e-10 where P > 1e-300; rcorr prints P = 0 for tiny values),
  `psych::corr.test(x, method = 'spearman', adjust = 'none')`, and
  `WGCNA::corAndPvalue()` for Pearson. `data-raw/expected/assoc_correlation.r`
  on `ex_counts` (percent) and a table with NAs and a constant feature.


## Tests

- r and p against the fixtures; the equality with `cross_assoc(x, x)`;
  `assoc_network(alpha =)` and `assoc_pairs()` on the result give the same
  edges as filtering the fixture's BH-adjusted p-values.
- Edge cases: 3 samples, ties, a constant feature, NAs (pairwise
  complete), `min_samples` excluding pairs, two features.
- `identical()` for cpus 1, 2, 4, with and without permutations.
- `feature_assoc(counts, 'spearman')` routes here; `tests/full/build/test-wrapper_args.r`
  passes for the new rows; smoke lines.


## Docs

Rd page shared by the two functions in the Associations and networks
family; a "When is a plain correlation enough?" paragraph citing Friedman
& Alm (2012), Weiss et al. (2016) and Roettjers & Faust (2018), pointing to
`sparcc()`, `spiec_easi_mb()` and `secom_spearman()`. Add both to README's
function table, `METHOD_ADDED`, NEWS and `pkgdown/_pkgdown.yml`.


## Effort

Low: two registry rows, an R front end shared with `cross_assoc()`, and
the packed-triangle path of its C kernel (about 150 lines with tests).


## References

- Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from
  genomic survey data. *PLoS Computational Biology*, 8(9), e1002687.
- Weiss, S., Van Treuren, W., Lozupone, C., et al. (2016). Correlation
  detection strategies in microbial data sets vary widely in sensitivity
  and precision. *ISME Journal*, 10, 1669-1681.
- Roettjers, L., & Faust, K. (2018). From hairballs to hypotheses:
  biological insights from microbial networks. *FEMS Microbiology
  Reviews*, 42(6), 761-780.
- Harrell, F. E. Hmisc: Harrell Miscellaneous (`rcorr()`), CRAN.
