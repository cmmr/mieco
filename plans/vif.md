# `vif()`: variance inflation factors of a constrained ordination's constraints

**Priority:** 107. **Tier:** derived (a textbook formula on the
constraints' design; vegan's `vif.cca()`, GPL-2, is output-only). Read
[README.md](README.md), then [rda.md](rda.md) and
[cca_ca.md](cca_ca.md).


## What it is

Before reporting an RDA, CCA or db-RDA, environmental papers screen the
explanatory variables for collinearity with **variance inflation
factors**, dropping variables with VIF above 10 (or 20) one at a time, the
largest first (vegan's `vif.cca()`; Borcard, Gillet & Legendre 2018). The
workflow review lists "VIF screening before constrained ordination" as a
step whose mieco equivalent it could not find; there is none (no `vif`
anywhere in `R/`), and `forward_select()` is the alternative route that
only a minority of papers take (about 13% of RDA papers report forward
selection).

For constraint \eqn{j}, \eqn{\mathrm{VIF}_j = 1 / (1 - R_j^2)}, where
\eqn{R_j^2} is from regressing that column on the other constraints:
equivalently, the diagonal of the inverse of the constraints' correlation
matrix. In vegan's version the regression is **weighted** by the row
weights for CCA (the sample totals) and is computed **after** partialling
out the conditions (`Condition()` terms) for partial models; factors enter
as their dummy columns, so each level gets a VIF. An aliased column (exact
collinearity) gets `NA` / `Inf` as vegan reports it (✱ check which).

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `(("variance inflation factor" OR "vif.cca")
AND ("redundancy analysis" OR "canonical correspondence analysis" OR
"db-RDA"))` **263**; with `RDA OR CCA OR "constrained ordination"` 262.
**Demand 2.** **Effort 1.** **D - E = 1.**


## Names

- `vif()`: the statistic's standard acronym (rule 1), as vegan
  (`vif.cca()`) and car (`car::vif()`) call it; a name shared with car and
  usdm is fine, not with base R (checked). "Same names in other packages"
  names `car::vif()` (for `lm` fits; different input) and
  `vegan::vif.cca()`.
- One function for every constrained ordination: `rda()`, `cca()`,
  `dbrda()`, `capscale()`, and `principal_response_curves()` if its
  design makes sense (✱ probably not: PRC's constraints are treatment x
  time dummies by construction).


## Design

### Signature

```r
vif(x)
```

- `x`: a result of `rda()`, `cca()`, `dbrda()` or `capscale()`. The
  constrained functions must keep what `vif()` needs: the constraints'
  numeric design after dummy coding, the conditions, and (CCA) the row
  weights. Today `constrained_ord()` builds them (`ord_model()` and `cord_design()` in
  `R/dbrda.r`) and drops them. Add one attribute to those results,
  `constraints` (a list: `x`, `z`, `weights`), or store the QR of the
  conditions; ✱ choose the smaller. Recomputing from `.mieco$history`
  is not possible (it records argument names, never data) and against the
  README rule that computations never read the plot-only extras.
- Alternatively (or as well), `vif(formula, data, weights = NULL)` for a
  design not yet fitted, so users can screen before fitting. **Ask the
  user** whether both forms are wanted (recommended: the result form
  only, as vegan; screening is "fit, look, refit").

### Algorithm

Weighted centring of `x` and `z` with the row weights (uniform except
CCA); `x` residualized on `z` (partial models); then
\eqn{\mathrm{diag}((X^T W X)^{-1})} scaled to correlations
(\eqn{\mathrm{VIF}_j = [R^{-1}]_{jj}} with \eqn{R} the weighted correlation
matrix), from the existing QR (`design_basis()` / `condition_basis()`),
not an explicit inverse.

### Result

A named numeric vector (one value per constraint column, dummy columns
named as `model.matrix()` names them), class `mieco`, kind `vif` (a new
kind; a plain vector is enough, so the kinds table only gains a row in
`?mieco_kinds` if the user wants one). Title "Variance Inflation
Factors of <the model's title>". `print` sorts nothing and flags values
above 10 in a footnote. No plot.

The docs' example shows the usual screening loop (drop the largest above
10, refit) and points to `forward_select()` as the alternative.


## Reference implementations

- vegan 2.7-8 `vif.cca()` (output-only) on `rda()`, `cca()`, `dbrda()`,
  `capscale()` fits with numeric and factor constraints, with and without
  `Condition()`: match at 1e-10. `data-raw/expected/vif.r`.
- `car::vif()` on the equivalent `lm()` for the RDA case with numeric
  constraints (same numbers; a cross-check, output-only).


## Tests

- Fixtures; one constraint (VIF 1); exactly collinear constraints;
  factor constraints; conditions; CCA weights; a result with no
  constraints (error).
- Smoke line.


## Effort

Low: one attribute on four results and about 40 lines.


## References

- Borcard, D., Gillet, F., & Legendre, P. (2018). *Numerical Ecology with
  R* (2nd ed.). Springer.
- Fox, J., & Monette, G. (1992). Generalized collinearity diagnostics.
  *Journal of the American Statistical Association*, 87, 178-183.
- Oksanen, J., et al. vegan: Community Ecology Package (`vif.cca()`),
  CRAN.
