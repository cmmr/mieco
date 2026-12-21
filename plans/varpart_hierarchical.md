# `varpart_hierarchical()`: hierarchical partitioning of R² in RDA, CCA and db-RDA (rdacca.hp)

**Priority:** 104. **Tier:** derived (on `varpart()`'s adjusted R² of
every union of sets, which is on `rda()` / `cca()` / `dbrda()`'s core,
plus the published averaging formula). rdacca.hp 1.1-4 (CRAN, `License:
GPL`) and hier.part (GPL) are output-only. Read [README.md](README.md),
then [varpart_forward_select.md](varpart_forward_select.md).


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Name: `varpart_hierarchical()` (supervisor's choice, the plan's first name).
- The permutation test's count is `test_permutations`, apart from `permutations` (supervisor's choice: no rename of `varpart()`'s argument).


## What it is

`varpart()` splits the explained variation among two to four sets of
variables into unique and shared fractions (the Venn diagram). With more
sets, or when the question is "how important is each variable?", the
shared fractions multiply (\eqn{2^k - 1}) and can be negative, and papers
now report **hierarchical partitioning** instead (Chevan & Sutherland
1991, generalized to canonical analyses by Lai et al. 2022): each set's
**individual** importance is its unique fraction plus an equal share of
every common fraction it is part of,

\eqn{I_j = U_j + \sum_{S \ni j, |S| \ge 2} C_S / |S|},

where \eqn{C_S} are the commonalities from a commonality analysis of the
adjusted \eqn{R^2} of all \eqn{2^k - 1} subset models. The individual
importances sum to the full model's adjusted \eqn{R^2}, so they can be
shown as percentages. rdacca.hp's `permu.hp()` adds a permutation test of
each individual importance.

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Lai et
al. (2022, *Methods in Ecology and Evolution*, W4205237613): **1,370**,
rising fast (101, 244, 292, 369, 364 a year). Europe PMC microbiome
full-text mentions 2022-26 (queries end `AND (microbiome OR microbiota)
AND PUB_YEAR:[2022 TO 2026]`): `("rdacca.hp" OR "hierarchical
partitioning")` 126; `"rdacca.hp"` 77. In the review's environmental
corpus, 1.5% of papers' Methods. **Demand 3** (by citations). **Effort 2.**
**D - E = 1.**


## Names

- `varpart_hierarchical()`: rule 2 (a companion of the base method
  `varpart`, so the two sort together); spelled out rather than `_hp`
  (rule 4). Alternatives: `hier_part()` (hier.part's name), `rdacca_hp()`.
  **Ask the user.** The docs name rdacca.hp and hier.part in "Same names in
  other packages".
- Arguments as `varpart()`'s, so that switching between the two is a
  rename.


## Design

### Signature

```r
varpart_hierarchical(x, ..., data = NULL, norm = 'none',
                     pseudocount = NULL, margin = 1L, chisquare = FALSE,
                     adjusted = TRUE, test_permutations = 0L,
                     permutations = 1000L, seed = 0L, cpus = n_cpus())
```

- `x`, `...`, `data`, `norm`, `pseudocount`, `margin`, `chisquare`,
  `permutations`, `seed`: `varpart()`'s meanings, but `...` takes **two or
  more** sets (no upper bound but a check: \eqn{2^k - 1} fits, so stop
  above k = 20 and warn above 13). A single data frame or a one-sided
  formula with several terms, given alone, is split into one set per
  column / term (rdacca.hp's `iv` as a data frame); several arguments are
  sets (rdacca.hp's `iv` as a list, its "groups of variables" mode).
- `adjusted`: partition the adjusted \eqn{R^2} (rdacca.hp's `type =
  'adjR2'`, default) or the raw \eqn{R^2}.
- `test_permutations`: 0 for no test; otherwise rdacca.hp's `permu.hp()`
  test (✱ pin down from its Rd and outputs what it permutes: believed to
  permute the rows of each set in turn, recomputing the individual
  importance, with p = (b + 1)/(n + 1)). Named apart from `permutations`,
  which is already the CCA adjusted-R² permutation count in `varpart()`;
  **ask the user** (alternatives: reuse `permutations` and rename the CCA
  one).

### Algorithm

1. For every non-empty subset \eqn{S} of the k sets, the (adjusted)
   \eqn{R^2} of the constrained model on the union of \eqn{S}'s columns:
   `varpart()` already computes every union for k <= 4 (`varpart_regions()`,
   the `unions` attribute); generalize the enumeration. Fits are
   independent: thread over subsets (each a QR of the union's columns
   against the response's centred matrix or the Gower matrix; reuse
   `design_basis()` and `dbrda_r_squared()`), fixed order of results.
2. Commonalities by the inclusion-exclusion formula of commonality
   analysis (Seibold & McPhee 1979; Nimon et al. 2008): with
   \eqn{\bar S} the sets not in \eqn{S} and \eqn{R^2(\emptyset) = 0},
   \eqn{C_S = -\sum_{T \subseteq S} (-1)^{|T|} R^2(\bar S \cup T)} (for
   k = 2: \eqn{C_{1} = R^2_{12} - R^2_{2}}, \eqn{C_{12} = R^2_1 + R^2_2 -
   R^2_{12}}). Implement as a Möbius inversion over the subset lattice,
   \eqn{O(k 2^k)} with the fast transform. ✱ Check on Lai et al.'s worked
   example.
3. \eqn{U_j = C_{\{j\}}}; average shares and \eqn{I_j} as above;
   `I_perc` = \eqn{100 I_j / \sum I}.
4. Optional permutation test (threaded over permutations, PCG per
   permutation, results independent of cpus).

### Result

A data frame of kind `c('varpart_hierarchical', 'varpart')` (✱ or its own
kind if the varpart plots don't fit): one row per set, `set`, `unique`,
`average_share`, `individual`, `individual_percent`, and with a test
`p_value`. Attributes: `total` (the full model's adjusted \eqn{R^2}),
`commonalities` (a data frame of all \eqn{2^k - 1} \eqn{C_S}, rdacca.hp's
`var.part = TRUE` table), `adjusted`, `method` (`'rda'`, `'cca'` or
`'dbrda'`). `plot()`: a horizontal bar chart of `individual` (with the
unique part shaded), the common figure in rdacca.hp papers; for k <= 4,
`plot(type = 'venn')` reuses `varpart()`'s Venn layout. The bar chart is
the generic `'bar'` type (as `random_forest()`'s importances use). Plot types follow `MIECO_PLOTS` in `R/plot_types.r`, which now names
plots generically (`'bar'`, `'scatter'`, `'curve'`, `'null'`, ...): reuse a
generic type wherever one fits, and add a new `plot_<type>()` only when
none does (README, "Result attributes and plots").


## Reference implementations

- rdacca.hp 1.1-4 (output-only): `rdacca.hp(dv, iv, method = 'RDA' /
  'CCA' / 'dbRDA', type = 'adjR2', var.part = TRUE)` and `permu.hp()` on
  varechem-like data (`ex_counts` with simulated variables) and on Lai et
  al.'s examples; deterministic parts at 1e-10 (CCA adjusted R² with a
  supplied permutation matrix, as `varpart()`'s tests do).
- For k <= 4, the commonalities must equal `varpart()`'s fractions exactly
  (a test that needs no fixture).


## Tests

- Fixtures above; k = 2 to 6; sets with one and several columns; a
  factor set; collinear sets (rank-deficient unions); a set that explains
  nothing; `adjusted = FALSE`; `chisquare = TRUE`; `dist` input.
- Sum of `individual` equals the total.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Low-to-medium: the fits exist; the subset enumeration, the Möbius
inversion and the permutation test are new (about 250 lines of R, no new C
unless the permutation test needs it).


## References

- Lai, J., Zou, Y., Zhang, J., & Peres-Neto, P. R. (2022). Generalizing
  hierarchical and variation partitioning in multiple regression and
  canonical analyses using the rdacca.hp R package. *Methods in Ecology and
  Evolution*, 13, 782-788.
- Chevan, A., & Sutherland, M. (1991). Hierarchical partitioning. *The
  American Statistician*, 45, 90-96.
- Seibold, D. R., & McPhee, R. D. (1979). Commonality analysis: a method
  for decomposing explained variance in multiple regression analyses.
  *Human Communication Research*, 5, 355-365.
- Peres-Neto, P. R., Legendre, P., Dray, S., & Borcard, D. (2006).
  Variation partitioning of species data matrices: estimation and
  comparison of fractions. *Ecology*, 87, 2614-2625.
