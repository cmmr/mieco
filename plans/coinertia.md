# `coinertia()`: co-inertia analysis, with the RV coefficient and its test

**Priority:** 115. **Tier:** clean room for the weighted analysis; port the
RV coefficient from hoggorm (BSD-2). ade4 (GPL) is output-only. Read
[README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- No open questions. Built as planned.


## What it is

Co-inertia analysis (Dolédec & Chessel 1994; Dray, Chessel & Thioulouse
2003) finds paired axes in two tables of the same samples: e.g. taxa and
metabolites, or community and environment. The axes maximise the
covariance between the two sides' scores. The RV coefficient (Robert &
Escoufier 1976) measures overall co-structure, and the RV test permutes
rows to test it. It's used for multi-omics integration.

**Workflow review evidence (2026-12-03).** The specialized-designs review
(`plans/research_notes/Microbiome analysis workflows and
datasets/specialized_workflows.md`, multi-omics section) lists co-inertia
among the multi-omics steps mieco lacks. Europe PMC microbiome full-text
mentions 2022-26: `("co-inertia" OR "coinertia")` 123 (demand 1-2; its
place is unchanged).


## Design

- **Signature:** `coinertia(x, y, x_method = 'pca', y_method = 'pca', n_axes = 3L, permutations = 999L, seed = 0L, cpus = n_cpus())`.
  - `x` and `y` are two tables with the same samples (matched by name),
    or mieco ordination results.
  - `*_method` is the analysis applied to each side: `'pca'` (centred),
    `'pca_scaled'`, `'ca'` (once `ca()` exists), or `'pcoa'` (for a
    `dist`).
  - Each method brings its own row and column weights (ade4's "dudi"
    weights).
- **Result:** a list of class `mieco_coinertia`, with
  - `x_scores` and `y_scores` (`mieco_ord` matrices, columns `CoIA1..`);
  - `eig`, `prop`;
  - `rv` (the RV coefficient);
  - `test`, an `mieco_test` with `statistic = c(RV = ...)`, `p_value`,
    `z`, `n_perm` and attribute `rv_perm`;
  - the `x_loadings` and `y_loadings`.

  It's a plain function, since it takes two inputs.
- **Masking:** `ade4::coinertia`.


## Reference implementations

- **RV coefficient, port from:** hoggorm `RVcoeff` and `RV2coeff`, BSD-2
  ([LICENSE](https://raw.githubusercontent.com/olivertomic/hoggorm/master/LICENSE),
  © 2016 Oliver Tomic). RV = tr(XXᵀYYᵀ) / √(tr((XXᵀ)²) tr((YYᵀ)²)).
- **Uniform weights:** co-inertia of two centred PCAs is the SVD of XᵀY,
  i.e. Tucker's inter-battery analysis. That's scikit-learn's `PLSSVD`
  (BSD-3) or linfa's `PlsSvd`, so port that case from scikit-learn.
- **Weighted (dudi) cases:** clean room, from Dray et al. (2003). Take the
  weighted SVD of D_x^{1/2} Xᵀ D_r Y D_y^{1/2}, with row weights D_r and
  column weights D_x and D_y from each analysis.
- **Output-only fixtures (GPL):**
  - ade4 1.7-24 `coinertia(dudi.pca(X), dudi.pca(Y))`, with `$eig`,
    `$RV`, `$li`, `$co`, `$l1`, `$c1`;
  - `RV.rtest()` with a supplied permutation scheme if possible
    (otherwise compare statistically);
  - FactoMineR `coeffRV()` as an RV cross-check.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- `x_scores` and `y_scores` get their titles from `ord_result()`
  automatically: "Co-inertia Analysis", plus " of " and that side's
  title when it has one (pass `from =` that title: `dv$title` for a
  `dist`, `display$title` for an ordination result; tables have none).
- The whole result's `display$title` names both inputs when both have
  titles: `title_of()` on the two titles joined with "and", e.g.
  "Co-inertia Analysis of Bray-Curtis Dissimilarity and Euclidean
  Distance". Otherwise it is "Co-inertia Analysis".
- The subtitle shows `rv`, the RV coefficient (a result).
- Test: `display$title` for one call with two titled inputs.

## Tests

- RV matches hoggorm (a Python fixture) and ade4 at 1e-12.
- Co-inertia eigenvalues and scores match ade4 at 1e-10 (sign-matched),
  for PCA–PCA, PCA–CA (once `ca()` exists) and PCoA–PCA.
- The uniform-weight case equals scikit-learn's `PLSSVD`.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

An Rd page in a "Comparing ordinations" group with `procrustes()`, and
NEWS.


## References

- Dolédec, S., & Chessel, D. (1994). Co-inertia analysis: an alternative
  method for studying species–environment relationships. *Freshwater
  Biology*, 31, 277–294.
- Dray, S., Chessel, D., & Thioulouse, J. (2003). Co-inertia analysis and
  the linking of ecological data tables. *Ecology*, 84, 3078–3089.
- Robert, P., & Escoufier, Y. (1976). A unifying tool for linear
  multivariate statistical methods: the RV-coefficient. *Applied
  Statistics*, 25, 257–265.


## Decisions made while implementing (2026-12-21)

Sources: Dolédec & Chessel (1994), Dray et al. (2003), Robert & Escoufier
(1976), ade4 1.7-24's help pages (`coinertia`, `dudi.pca`, `dudi.coa`,
`dudi.pco`, `RV.rtest`) and its outputs. ade4's R code was not read.
hoggorm's `RVcoeff()` and scikit-learn's `PLSSVD` were run as references;
the RV formula is the textbook one, so no code was copied from either.

- **Signature:** `coinertia(x, y, x_method = NULL, y_method = NULL,
  n_axes = 3L, permutations = 999L, seed = 0L, cpus = n_cpus())`. The
  methods default to `NULL`, which picks `'pcoa'` for a `dist` object and
  `'pca'` otherwise, so that `coinertia(bray(counts), env)` works without
  saying `'pcoa'`; `'pca'` explicitly on a `dist` is an error that says
  so. No `margin` (samples are rows, as every non-count table is; phyloseq,
  rbiom and SummarizedExperiment objects are turned round as everywhere),
  no `norm` (transform first, e.g. `normalize(counts, 'clr')`), no
  `strata` (not in the plan; `permutations` takes a matrix).
- **Inputs:** any table type mieco reads, a data frame of numeric columns,
  a numeric vector (one column), a `dist` (PCoA), or a mieco ordination,
  whose coordinates are a table (`'pca'` or `'pca_scaled'` only). Samples
  are matched by name when both have names, as `procrustes()` does, with
  its messages.
- **Weights:** with a CA on one side its row weights (the samples' shares)
  are used for both tables: the other side's PCA is centred and scaled
  with them, and a PCoA is Gower-centred with them, as ade4's
  `dudi.pca(row.w = coa$lw)` / `dudi.pco(row.w =)`. Both sides `'ca'` is
  an error (each CA has its own weights). `'pca_scaled'` divides by the
  weighted standard deviation (denominator the weights' sum, ade4's), and
  leaves constant columns at zero (ade4 does the same). A CA drops
  features with no observations and refuses empty samples and negative
  values (ca()'s message style).
- **Computation:** each side is reduced to a factor F (n x rank) with
  F F' = D^1/2 X Q X' D^1/2, by an SVD of the weighted table (or an
  eigendecomposition of the weighted Gower matrix for a PCoA, keeping
  eigenvalues above sqrt(eps) of the first, as dudi.pco keeps positive
  ones); the co-inertia axes are the SVD of Fy' Fx (rank x rank), mapped
  back to each table's columns. Scores X Q c1 = D^-1/2 F R need no second
  pass over the table. Axes with eigenvalues below sqrt(eps) of the first
  are dropped silently; `n_axes` above the rank gives fewer axes, as
  `pca()` does. Two tables with no co-inertia at all are an error.
- **Signs:** each axis is flipped so that the sample with the largest
  absolute score from `x` scores positive (ord_flip()'s rule); PCoA axes
  get the same rule. ade4's are arbitrary, so the tests match signs.
- **The test** (kind `c('rv_test', 'test')`, statistic `c(RV = )`, title
  "RV Test", with " of " both inputs' titles when both have one):
  permutes the rows of `y`'s weighted table, D^1/2 Y Q^1/2, as
  `RV.rtest()` does for two PCAs (it equals RV.rtest's statistic, and its
  null distribution within Monte Carlo error). With a CA's weights this is
  a matrix-permutation test of the two weighted cross-product matrices;
  ade4's `randtest.coinertia()` (which re-runs the analyses) is not
  reproduced. In C: the factors' ra x rb cross-product per permutation
  (O(n ra rb)) when ra rb <= n / 2, else the lower triangle of the two
  n x n matrices (O(n^2 / 2)); one thread per permutation, identical for
  any `cpus`. `permutations = 0` gives `test = NULL`.
- **Result:** a list of kind `coinertia` (not a class): `x_scores`,
  `y_scores` (kind `ord`, method `coinertia`, attributes `eig`, `prop`,
  `loadings`, `rv`, `analysis`, and `weights` with a CA), `x_loadings`,
  `y_loadings` (ade4's `c1`, `l1`), `axes` (summary.coinertia()'s
  eigenvalue decomposition and inertia ratios, renamed `eigenvalue`,
  `proportion`, `covariance`, `sd_x`, `sd_y`, `correlation`,
  `x_inertia_ratio`, `y_inertia_ratio`), `eig` and `prop` (every non-zero
  eigenvalue), `rv`, `test`, `x_method`, `y_method`, `n`. Parts `axes`
  (default), `x_scores`, `y_scores`, `x_loadings`, `y_loadings`, `test`.
- **Plots:** `plot_scatter()` (default): both tables' scores at unit
  weighted variance (ade4's `mX`, `mY`), an arrow from each sample's x
  place to its y place (the ordination `target` arrows of procrustes()),
  subtitle "RV = ..., p = ...", caption saying what the arrows are; all of
  an ordination plot's arguments (groups, ellipses, ...) work.
  `plot_null()`: the RV test. No separate loadings plot: `x_scores` and
  `y_scores` are biplots with their loadings (and `plot_rank()`), whose
  subtitle gives the RV.
- **ade4's precision:** for the unscaled PCA of varechem (columns of very
  different variances) ade4's eigenvalues lose precision (sum 82085.8023
  against 82085.8082), so its RV is 1.6e-8 (relative) from mieco's, which
  matches hoggorm and FactoMineR to 1e-12; that one comparison is at 1e-7.
  Everything else matches ade4 to 1e-10 or better (in practice 1e-14).
- **Fixtures:** vegan's varespec and varechem (as procrustes()'s fixtures
  use) and a simulated pair with more columns than samples; inputs
  written as CSV under `data-raw/expected/coinertia/` for the Python
  references.
- **Schema:** `x` and `y` are `counts` with forms table, dist and
  ordination (so `count_values` is observed: `abundances`); `'pcoa'` is
  skipped in the schema probe (its tables are not distances).
- **Elsewhere:** `plot_scatter()` of `procrustes_test()` gave its title to
  a wrapper function, so the margins had no room for it and it was cut
  off; it now gives it to `plot_route()` directly, as coinertia's does.
- **Tests:** `tests/full/build/test-coinertia.r` (the result contract,
  every input error, supplied permutations against the RV in R, cpus 1 vs
  2) and `tests/full/validation/test-coinertia.r` (ade4, hoggorm,
  FactoMineR, PLSSVD, RV.rtest parity; cpus 1/2/4; n = 600), split from
  the old single file at its validation line; the names sweep's call is in
  `tests/full/validation/test-nonsyntactic_names.r`.
- **Run time** (999 permutations, cpus = 2, R's reference BLAS, a shared
  machine): 0.1 s at 50 samples, 0.5 s at 200, about 10 s at 1,000
  samples x 1,000 features, most of it the SVD of the 1,000 x 1,000
  table. An eigendecomposition of the cross-product would halve that but
  squares the condition number (ade4's loss of precision above), so the
  SVD stays.
