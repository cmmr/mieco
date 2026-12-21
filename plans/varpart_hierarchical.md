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


## Decisions made while implementing (2026-12-21)

1. **Signature:** `varpart_hierarchical(x, ..., data = NULL, sets = NULL,
   norm = 'none', pseudocount = 'auto', margin = 1L, chisquare = FALSE,
   adjusted = TRUE, test_permutations = 0L, permutations = 1000L, seed =
   0L, cpus = n_cpus())`: `varpart()`'s arguments (with its `sets`, for a
   program, and its `pseudocount` default), plus `adjusted` and
   `test_permutations`. The setup of the response and the sets is shared
   with `varpart()` (`varpart_setup()` in `R/varpart.r`).
2. **One set alone is split:** a one-sided formula with two or more terms
   (one set per term label, named by it; `.` read with `data`), a data
   frame or a matrix with two or more columns (one per column), given alone
   in `...` or as the only set of `sets`. A factor is one set. Fewer than
   two sets is an error; more than 20 an error; more than 13 a warning
   (2^k - 1 unions).
3. **The test is permu.hp()'s, found from its Rd and outputs** (replaying
   R's RNG after `set.seed()` reproduces its p-values exactly, by its own
   rule): with a data frame `iv`, each permutation shuffles **each column
   on its own** (`sample(n)` per column, in order); with a list of tables,
   it shuffles **the rows of all the tables together** (one `sample(n)`),
   and reruns `rdacca.hp()`; p = (b + 1) / (N + 1). mieco follows that:
   sets split from one formula, data frame or matrix are permuted each on
   its own, sets given separately together (attribute `permuted`). The
   history keeps the sets as given (a split set as one set), so a rerun
   permutes the same way. Differences: rdacca.hp compares its values
   rounded to four decimals and counts permutations strictly greater; mieco
   keeps full precision and counts those at least as large (`perm_p()`).
   Permutations come from PCG (`C_perm_indices()`; set j of permutation i
   in the independent case is column (i - 1) k + j); a matrix of
   permutations is accepted for sets permuted together only. The test is
   for RDA and db-RDA (with CCA it would nest the adjusted R-squared's
   permutations in the test's) and for at most 13 sets.
4. **CCA's adjusted R-squared is `cca()`'s, not `varpart()`'s** (found from
   outputs): rdacca.hp's CCA values agree with permuting the design's rows
   (`cca()`'s scheme for an unconditioned model; 7e-4 on the full model,
   with 1,000 against rdacca.hp's 5,000 permutations), not with vegan
   `varpart()`'s scheme that `varpart()` follows (0.033 off).
   `varpart_cca()` gained `fixed` (FALSE here) and `adjusted` (FALSE: no
   permutations, adjusted R-squared NA). The same permutations serve every
   union.
5. **Result:** its own kind, `varpart_hierarchical` (the varpart plots
   don't fit a table of sets). Columns `set`, `df` (the set's rank),
   `unique`, `average_share`, `individual`, `individual_percent`, and
   `p_value` with a test. The full model's (adjusted) R-squared is
   attribute **`explained`**, not `total`, which keeps `varpart()`'s
   meaning (the total inertia). Attributes `commonalities` (`sets` "a & b",
   `n_sets`, `fraction`, `percent` of `explained`), `unions` (`sets` "a+b",
   `df`, `r_squared`, `adj_r_squared`), `adjusted`, `method`, `norm`,
   `total`, `n`, `set_labels`, `n_perm` (CCA), and with a test
   `n_perm_test`, `permuted`, `individual_perm`. Both tables are ordered
   by size, then as `combn()` gives the sets (rdacca.hp orders each size
   differently). `as.data.frame()` parts `sets`, `commonalities`,
   `unions`. A print method.
6. **Plots:** `plot_bar()` (default): bars of `individual`, largest at the
   top, the unique fraction as a narrower darker bar inside, p-values in
   the labels; `percent = TRUE` for `individual_percent` (rdacca.hp's
   `plot.perc`). `plot_venn()` for two to four sets: `varpart()`'s Venn
   diagram of the commonalities (`plot_venn_fractions()`, now shared with
   `plot_mieco_varpart()`).
7. **Computation (RDA and db-RDA):** `varpart()`'s one pass
   (`response_cross()`), then for each union a QR decomposition of its
   columns of an m-row factor M of the centred design (`hp_reduce()`:
   xc = Q M, so the rank decisions and R factors are those of xc's columns,
   at the cost of an m-row matrix) and the inertia as a weighted sum of the
   cross products (`hp_unions()`); commonalities by a Möbius inversion over
   the subset lattice (`hp_commonality()`, O(k 2^k)); individual
   importances as sums of shares (`hp_individual()`). All in R; no new C
   function, but **`C_cord_cross()` gained `block`**: many permuted designs
   side by side get their block-diagonal cross products from one pass over
   the data (in chunks of about 2^22 values). With the sets permuted
   together the unions' QR decompositions are made once; permuted
   separately, once per permutation.
8. **Collinear sets** warn as in `varpart()`.
9. **History** (the supervisor's note for atima): `varpart()` and
   `varpart_hierarchical()` record their sets as `sets` (new
   `mieco_step_record()`): `sets` as given (formulas as text), or the sets
   of `...` when they are all one-sided formulas, each as its column names
   when it is a sum of columns of `data`, else as text; tables and vectors
   leave `sets` among the omitted arguments. The named sets of `...` are no
   longer recorded one by one. `mieco_schema()`'s `column_sets` accepts a
   formula as text for a set, and a `min_n` (1 here); `methods_value()`
   writes a list. `methods_permutations()` names the test's permutations,
   and no longer says that `varpart()` without `chisquare` used
   permutations (a bug).
10. **Not done:** hier.part fixtures (hier.part is no longer on CRAN);
    rdacca.hp's `scale`, `add`, `sqrt.dist` and `dbrdatype = 'capscale'`
    (as `varpart()` has none of them).

Reference results:

- **rdacca.hp 1.1-4**, 11 cases (mite with each variable of `mite.env`,
  factors whole, as RDA of the Hellinger table, db-RDA of Bray-Curtis and
  CCA with R-squared and adjusted R-squared; mite with sets env, xy and
  PCNM, RDA and db-RDA, adjusted and not; four sets with one of noise;
  varespec with five and six variables): every unique fraction, individual
  importance and commonality within rdacca.hp's rounding to four decimals
  (largest 5.0e-5; average shares 8.6e-5, as rdacca.hp's are differences
  of rounded values), totals within its rounding to three; CCA's adjusted
  values within 0.01 (other permutations). Its percentages are of rounded
  values (within 0.09).
- **vegan 2.7.8** `rda()` / `dbrda()` R-squared of every union, 7 cases
  (up to 63 unions): R-squared and adjusted R-squared within 7.2e-15, and
  the individual importances equal Chevan & Sutherland's definition (the
  average over all orders of entry, computed from vegan's values) within
  4.4e-15, adjusted or not.
- **permu.hp()**, 3 cases (each column on its own, RDA and db-RDA; three
  tables together), its permutations replayed from R's RNG: mieco's
  importances of the same permutations give permu.hp()'s p-values exactly,
  by its rule and by mieco's.
- **mieco:** commonalities equal `varpart()`'s fractions for two to four
  sets (1e-12); CCA's full model equals `cca()`'s R-squared and adjusted
  R-squared with the same permutations; results identical for 1 to 4
  `cpus`, tests included.
- **Speed** (1,000 samples, 2,000 taxa, 4 threads, Hellinger table): five
  variables 0.04 s; with 999 permutations, 2.6 s (each set permuted on its
  own); three sets with 999 permutations, 1.2 s (Bray-Curtis distances:
  4.5 s); 13 variables (8,191 unions) 0.5 s. Batching the permutations'
  passes over the data cut the three-set test from 12.4 s.
