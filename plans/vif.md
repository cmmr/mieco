# `vif()`: variance inflation factors of a constrained ordination's constraints

**Priority:** 107. **Tier:** derived (a textbook formula on the
constraints' design; vegan's `vif.cca()`, GPL-2, is output-only: its
documentation and outputs only, never its source). Read
[README.md](README.md), then [rda.md](rda.md) and
[cca_ca.md](cca_ca.md).

**Revised 2026-12-15** against the code and vegan 2.7.8's documented
behaviour and outputs, before implementation: the argument is `ord`, not
`x` (glossary); conditions are **included**, not partialled out; aliased
columns are `NA`; the fits store the VIFs themselves (attribute `vif`)
rather than their design; the formula form is left out (open question).


## What it is

Before reporting an RDA, CCA or db-RDA, environmental papers screen the
explanatory variables for collinearity with **variance inflation
factors**, dropping variables with VIF above 10 (or 20) one at a time, the
largest first (vegan's `vif.cca()`; Borcard, Gillet & Legendre 2018). The
workflow review lists "VIF screening before constrained ordination" as a
step whose mieco equivalent it could not find; there is none (no `vif`
anywhere in `R/`), and `forward_select()` is the alternative route that
only a minority of papers take (about 13% of RDA papers report forward
selection). The case study `aquatic_saline_lakes` (plans/guides.md) works
around it with `diag(solve(cor(x)))`.

For model column \eqn{j}, \eqn{\mathrm{VIF}_j = 1 / (1 - R_j^2)}, where
\eqn{R_j^2} is from regressing that column on the other columns:
equivalently, the diagonal of the inverse of the columns' correlation
matrix. vegan's version (from its documentation, `?vif.cca`, and its
outputs, checked 2026-12-15 on `dune`):

- **Every model column, conditions included.** "In partial ordination,
  conditioning variables are analysed together with constraints": the
  result has one value per column of the conditions' and the constraints'
  model matrices, conditions first, and each VIF is from the regression on
  all the other columns of both. (The first draft of this plan said the
  conditions were partialled out first; vegan's output says otherwise.)
  `vif.cca(rda(dune ~ A1 + Management + Condition(Moisture), dune.env))`
  equals `diag(solve(cor(X)))` for `X` the model matrix of
  `~ Moisture + A1 + Management` to 4e-16.
- **Weighted for CCA** by the row weights (the samples' totals): the
  diagonal of the inverse of the *weighted* correlation matrix (equal to
  2e-16 on `dune`). Unweighted for `rda()`, `dbrda()` and `capscale()`.
- **Factors enter as their dummy (or polynomial, for ordered factors)
  columns**, named as `model.matrix()` names them, so each level gets a
  VIF; interactions likewise (`A1:ManagementHF`).
- **Aliased columns** (exact linear combinations of the columns before
  them, which the ordination drops) get `NA`; the others are computed
  without them.
- **No constraints** (an unconstrained ordination, or only `Condition()`
  terms) is an error: "can be used only with constrained ordination".
- The response does not enter: the same design gives the same VIFs from
  `rda()`, `dbrda()` and `capscale()`.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `(("variance inflation factor" OR "vif.cca")
AND ("redundancy analysis" OR "canonical correspondence analysis" OR
"db-RDA"))` **263**; with `RDA OR CCA OR "constrained ordination"` 262.
**Demand 2.** **Effort 1.** **D - E = 1.**


## Names

- `vif()`: the statistic's standard acronym (rule 1), as vegan
  (`vif.cca()`) and car (`car::vif()`) call it; a name shared with car and
  usdm is fine, not with base R (checked: no `vif` in base, stats, utils,
  methods, graphics, grDevices, tools, parallel, splines, stats4, tcltk,
  compiler, grid, datasets). "Same names in other packages" names
  `car::vif()` (for `lm` fits; different input), `usdm::vif()` (a data
  frame of predictors) and `vegan::vif.cca()`.
- Argument `ord`: the glossary's name for an ordination result given as
  the first argument (`envfit(ord)`, `pcoa_biplot(ord)`); not `x`.
- One function for every constrained ordination: `rda()`, `cca()`,
  `dbrda()`, `capscale()`, and so also `count_ord()` / `dist_ord()` with
  those methods. Not `principal_response_curves()`: its constraints are
  treatment x time dummies by construction (half of them aliased), so
  VIFs say nothing; its `$rda` component carries them all the same.


## Design

### Signature

```r
vif(ord)
```

- `ord`: a result of `rda()`, `cca()`, `dbrda()` or `capscale()` with
  constraints.

### Where the numbers come from

`constrained_ord()` (`dbrda()`, `capscale()`), `rda()` and `cca()` all
end in `cord_result()` (`R/dbrda.r`), which has the design
(`cord_design()`: constraints `x`, conditions `z`, both centred), the
columns the C solver kept (`res$kept`, R's `qr()` rank rule) and, for
CCA, the square roots of the row weights (`sqrt_w`). The design itself is
then dropped. The plan's options were to keep the design (an attribute
`constraints`: n x (p + q) numbers) or the conditions' QR; **smaller
still is to compute the VIFs there and keep them**, p + q numbers, as an
attribute `vif` on every constrained result (after `centroids`, before
the method's own extras `loadings` and `weights`), absent when there are
no constraints. Computing them costs one QR of an n x (p + q) matrix,
negligible beside the fit. `vif()` then reads the attribute and wraps it
as a result. Recomputing from `.mieco$history` is not possible (it
records argument names, never data) and against the README rule that
computations never read the plot-only extras.

The attribute name is the statistic's (as `r_squared`); it is what
`attr(ord, 'vif')` gives to callers that want the plain vector, and the
tests that list each result's attributes gain it.

### Algorithm

On the kept columns of `cbind(z, x)` (conditions first, as vegan reports
them), with row weights \eqn{w} summing to 1 (uniform except CCA, whose
\eqn{w = r} = `sqrt_w^2`):

1. Weighted centring: \eqn{X_c = W^{1/2}(X - 1 \bar{x}_w^T)}.
2. QR of \eqn{X_c = QR} (R's `qr()`, pivoting only if rank deficient,
   which the kept columns are not).
3. \eqn{[(X_c^T X_c)^{-1}]_{jj} = \sum_k [R^{-1}]_{jk}^2}, with
   \eqn{R^{-1}} from `backsolve()`, not an explicit inverse of the cross
   product; \eqn{\mathrm{VIF}_j} is that times \eqn{\|X_{c,j}\|^2}.
4. Aliased (not kept) columns, and any the QR finds rank deficient, get
   `NA`. With fewer than 2 samples every value is `NA`.

Pure R; O(n (p + q)^2); deterministic for any `cpus` (no threads).

### Result

A named numeric vector (one value per model column, conditions first,
named as `model.matrix()` names them), class `mieco`, kind `vif` (a new
kind with no parent: a diagnostic vector, like `forward_select`'s data
frame it is not one of the kinds in `?mieco_kinds`, so that table gains
no row). Title "Variance Inflation Factors of <the model's title>".
`print` shows the title, the values in model order (sorted by nothing),
and a footnote naming the values above 10 and any `NA` (aliased).
Arithmetic gives plain values. No plot.

The docs' example shows the usual screening loop (drop the largest above
10, refit) and points to `forward_select()` as the alternative, and to
`attr(ord, 'vif')`.


## Reference implementations

- vegan 2.7.8 `vif.cca()` (output-only) on `rda()`, `cca()`, `dbrda()`,
  `capscale()` fits with numeric and factor (unordered and ordered)
  constraints, interactions, `Condition()`, aliased columns, one
  constraint; on `dune`/`dune.env`, `varespec`/`varechem` and a simulated
  table with near-collinear columns: match at 1e-10.
  `data-raw/expected/vif.r` writes `tests/full/expected/vif.rds`.
- `car::vif()` is not needed as a second reference: for numeric
  constraints it is the same formula as base R's `diag(solve(cor(X)))`,
  which the tests use directly as a cross-check (base R only).
- The case study `aquatic_saline_lakes` compares with vegan's values in
  its `reference_output.txt` (14 variables, two of them VIF > 2e5).


## Tests (`tests/full/{build,validation}/test-vif.r`)

- Fixtures for every case above, for all four methods where vegan has
  them (`dbrda()` / `capscale()` on Euclidean and Bray-Curtis distances).
- `diag(solve(cor(X)))` (and the weighted form for CCA) on numeric
  designs.
- One constraint: VIF 1. Two exactly collinear constraints: `NA` for the
  second, with the ordination's message. Factor constraints; ordered
  factors; interactions; conditions (reported first); CCA weights.
- The same VIFs from `rda()`, `dbrda()` and `capscale()` of the same
  design, and from `count_ord()` / `dist_ord()`.
- Errors: an unconstrained result, conditions only, a non-ordination,
  an ordination of another method (`pcoa()`), a PRC result.
- Result format: class, kind, title, names; print with and without
  values above 10 and `NA`; `identical()` for `cpus` 1, 2, 4.
- Attribute lists in `test-rda.r`, `test-cca.r`, `test-dbrda.r`,
  `test-capscale.r` gain `vif`.
- Smoke line in `tests/cran/test-smoke.r`; schema probe; `FN_RETURNS`.


## Docs and registration

- `R/vif.r`: roxygen with "Method", "Matching vegan", "Same names in other
  packages", examples (screening loop); `@return` of `rda()`, `cca()`,
  `dbrda()`, `capscale()` gains the `vif` attribute.
- NAMESPACE export; `R/topics.r` (Ordination, "Model building", after
  `forward_select`) and the generated README/pkgdown index; `FN_RETURNS`,
  `PARAM_SPECS`/`FN_PARAMS` if `ord` needs a narrower spec;
  `RESULT_TITLES`; `methods_text()` entry; NEWS.
- The case study `aquatic_saline_lakes` uses `vif()` in place of
  `diag(solve(cor(x)))`; plans/guides.md's gap row and prerequisite row.


## Open questions (for the user)

- **A formula form**, `vif(formula, data)` or a data frame of
  predictors (as `usdm::vif()`), to screen before fitting. Left out, as
  recommended: vegan has only the result form, and screening is "fit,
  look, refit". Adding it later is additive (a data frame as `ord`).
- A row for `vif` in `?mieco_kinds`: not added (as for
  `forward_select`).


## Effort

Low: one attribute on four results and about 40 lines.


## References

- Borcard, D., Gillet, F., & Legendre, P. (2018). *Numerical Ecology with
  R* (2nd ed.). Springer.
- Fox, J., & Monette, G. (1992). Generalized collinearity diagnostics.
  *Journal of the American Statistical Association*, 87, 178-183.
- Gross, J. (2003). Variance inflation factors. *R News*, 3(1), 13-15.
- Oksanen, J., et al. vegan: Community Ecology Package (`vif.cca()`),
  CRAN.
