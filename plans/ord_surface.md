# `ord_surface()`: smooth surfaces of variables over an ordination (vegan's `ordisurf()`)

**Priority:** 133 (added 2026-12-16 out of score order: the owner's
request, "Add an ordisurf() equivalent using mgcv"). **Tier:** derived:
mieco fits the surface by calling `mgcv::gam()` itself, through mgcv's
exported functions, under the dependency rule of 2026-12-16 (R's
recommended packages may be in Suggests). vegan's `ordisurf()` (GPL-2)
is **output-only**: its documentation (`?ordisurf`) and outputs, never
its source. mgcv (GPL-2) is called, not read or ported. Read
[README.md](README.md) and [envfit](../R/envfit.r) first.

This reverses the 2026-11-18 decision to drop `ordisurf()` ("it would
need a GAM written in C"): with mgcv allowed in Suggests, no GAM is
written.


## What it is

`vegan::ordisurf()` fits one environmental variable as a smooth function
of two ordination axes and draws its contours over the ordination: by
default (vegan 2.7.8, checked from `?ordisurf` and outputs)

```r
mgcv::gam(y ~ s(x1, x2, k = 10, bs = 'tp', fx = FALSE),
          family = gaussian, weights = w, method = 'REML', select = TRUE, gamma = 1)
```

then predicts the fitted surface (`type = 'response'`) on a 31 x 31 grid
spanning the samples' range on each axis, with grid points outside the
samples' convex hull set to `NA`. It is the nonlinear companion of
`envfit()`'s straight arrows: a variable that peaks in the middle of an
ordination gets curved contours where `envfit()` gives a short arrow.

**Demand.** Europe PMC full-text mentions of `ordisurf` 2022-26: 66, of
which 39 also mention microbiome or microbiota (retrieved 2026-12-16).
**Demand 1, effort 2.** The case study `aquatic_saline_lakes` (Szabo et
al. 2025, Fig. 2A) draws salinity contours with `ordisurf()` and lists it
as not reproduced; the authors' script (MIT, commit d53b466,
`scripts/MoS_Fig1-3.qmd`) calls `ordisurf(otu_mds_rot ~ Salinity)` with
vegan's defaults (`method = "REML"`).


## vegan's behaviour, from its documentation and outputs (2026-12-16)

Checked on `varespec`/`varechem` and constructed point sets with vegan
2.7.8 and mgcv 1.9.1:

- **Formula.** `isotropic = TRUE`: `y ~ s(x1, x2, k = knots, bs = bs, fx
  = fx)`. `isotropic = FALSE`: `y ~ te(x1, x2, k = c(k1, k2), bs = c(bs,
  bs), fx = c(fx1, fx2))` (`knots` and `fx` may have length 2), except
  `bs = "ad"`, which gives `s(x1, bs = "ad") + s(x2, bs = "ad")`.
  `knots = 0` gives `y ~ x1 + x2`, `knots = 1` `y ~ poly(x1, 1) + poly(x2,
  1)` (the same plane), and `knots = 2` `y ~ poly(x1, 2) + poly(x2, 2) +
  poly(x1, 1):poly(x2, 1)` (a quadratic trend surface). `bs` "cr", "cs",
  "ps" with `isotropic = TRUE` is an error; a length-2 `knots` with
  `isotropic = TRUE` silently uses the first.
- **Defaults:** `method = "REML"`, `select = TRUE` (the owner's brief
  wrote the default call without `select`; vegan's default has it, and
  mieco follows vegan), `family = "gaussian"`, `gamma = 1`, `npoints =
  31`, weights `w = weights(x)` (the row weights of `cca` and `decorana`
  results; `NULL`, so equal, for a matrix of scores).
- **Grid:** `x = seq(min, max, length.out = npoints)` over the samples
  fitted on each axis (the samples with a value: a sample whose `y` is
  `NA` is out of the range, the hull and the fit); `z` is
  `predict.gam(type = "response")` at `expand.grid(x, y)`, `NA` outside
  the fitted samples' hull, which is **not** the convex hull itself
  (as the documentation says) but a widened one: found by testing
  candidate rules against vegan's `NA` patterns on 30 point sets (the
  `varespec` PCoA at 9, 31 and 50 grid points, triangles, a diamond and
  a square with grid points on their edges, 20 random affine clouds at
  7 to 40 grid points), the rule that matches every one exactly is: each
  vertex of `chull()` is moved one grid step (`diff(range) / (npoints -
  1)` on that axis) outward on each axis, by the sign of its difference
  from the vertices' mean on that axis, and a grid point is kept when it
  is inside that polygon by the crossing-number (even-odd ray) test. The
  exact convex hull with points on edges inside, the first rule tried,
  left out up to 96 of vegan's 649 kept points. (In fairness to the
  clean-room rule: this candidate may reflect my prior familiarity with
  vegan's code; nothing of its source was read in this session, and the
  rule rests on the 30 exact matches.)
- **Missing values in `y`:** the samples are dropped (mgcv's `na.omit`),
  silently; `fitted()` has the remaining samples only.
- **Result:** the `gam` object with an extra `grid` element (`x`, `y`,
  `z`); `summary()` is `summary.gam()`.
- `fx` with `select = TRUE` is an error whenever `fx` is **given**, even
  `fx = FALSE`; `fx` given without `knots` warns and uses `fx = FALSE`
  (outputs; the documentation describes both an error and a warning).


## Names (decided)

- **`ord_surface()`**, not `ordisurf()`. README's name rules: a general
  procedure applied to one kind of result is `<kind>_<procedure>`, as
  `ord_biplot()`; "ordisurf" is vegan's function name, not a published
  method's (`envfit` predates the rule and keeps vegan's name). A
  distinct name also leaves `vegan::ordisurf()` unmasked when both are
  attached. Not exported by base R (checked: no `ord_surface` in base,
  stats, utils, graphics, grDevices, methods, tools, parallel, splines,
  stats4, tcltk, compiler, grid, datasets). The docs name `ordisurf()`
  in the title line and in "Same names in other packages" so that
  searches find it.
- Its plot: **`plot_contour()`**, a new `plot_<type>()` (a contour plot
  is a kind of figure that no existing plot draws), type `'contour'`.


## Design

### Signature

```r
ord_surface(
  ord, y, data = NULL, axes = c(1, 2), n_knots = 10L,
  family = 'gaussian', method = c('REML', 'ML', 'GCV.Cp', 'GACV.Cp', 'P-REML', 'P-ML'),
  select = TRUE, isotropic = TRUE, bs = 'tp', fx = FALSE,
  weights = NULL, n_grid = 31L, hull = TRUE, keep_gam = TRUE )
```

Like `envfit()` and `ord_biplot()`, it takes a finished ordination and
data about its samples:

| Argument | Meaning | vegan's |
|:---------|:--------|:--------|
| `ord` | an ordination (any mieco ordination, or a numeric matrix or data frame of coordinates, one row per sample), as `envfit()` | `x` |
| `y`, `data` | the variable(s) to fit (glossary: "outcomes to predict are `y, data`"): column name(s) of `data` (each numeric, each fitted separately), or one numeric vector with a value per sample (matched by name when named, else in order) | `y` (one variable; the formula method's `x ~ y, data`) |
| `axes` | the **two** axes of `ord` fitted (numbers or names); default `c(1, 2)` | `choices` |
| `n_knots` | the basis dimension `k` of the smooth (an upper limit on its effective degrees of freedom + 1); 0 or 1 for a plane, 2 for a quadratic trend surface; length 2 with `isotropic = FALSE`. `n_<unit>` rule; vegan calls it `knots` | `knots` |
| `family` | the error distribution: a name (`"gaussian"`, `"poisson"`, `"binomial"`, `"quasipoisson"`, `"quasibinomial"`, `"Gamma"`, `"inverse.gaussian"`, mgcv's `"nb"`, `"betar"`) or a family object (`poisson(link = "sqrt")`, `mgcv::nb()`; mgcv's `tw()` fails unless mgcv is attached, even in a bare `mgcv::gam()` call: "could not find function ldTweedie", so it is not offered by name); glossary's `family` (an outcome distribution) | `family` |
| `method` | the smoothing-parameter criterion, mgcv's names (matched ignoring case, unique prefixes) | `method` |
| `select` | mgcv's double penalty, which can shrink the whole surface to zero (Marra & Wood 2011); vegan's default `TRUE`. A second meaning beside `coda_lasso(select)` (which lambda to report), recorded in the glossary: both packages users read call it so | `select` |
| `isotropic` | `TRUE`: `s(x1, x2)`, one smoothness in every direction (rotation invariant); `FALSE`: a tensor product `te(x1, x2)` | `isotropic` (and the deprecated `thinplate`) |
| `bs` | the basis: `"tp"` (default), `"ts"`, `"ds"`, and with `isotropic = FALSE` also `"cr"`, `"cs"`, `"ps"`. `"ad"` (adaptive, two separate smooths) is refused: it gives two smooth terms, which a one-row summary cannot hold, and needs hundreds of samples | `bs` |
| `fx` | `TRUE`: fixed degrees of freedom (an unpenalised regression spline); length 2 with `isotropic = FALSE`. With `select = TRUE` an error | `fx` |
| `weights` | prior weights, one per sample (a column name of `data` or values); `NULL`: the ordination's own sample weights when it has them (`cca()`, `ca()`: their `weights` attribute, as vegan's `weights(x)`), else equal. Glossary: a new sense beside `mrpp()`'s group weights; `cca()`'s attribute already uses the word for sample weights | `w` |
| `n_grid` | grid points along each axis | `npoints` |
| `hull` | `TRUE`: grid points outside the convex hull of the fitted samples are `NA` (vegan's only behaviour); `FALSE` keeps the whole rectangle (extrapolated) | none |
| `keep_gam` | keep each fitted `gam` object (attribute `gam`), as `random_forest(keep_forest)` | the result *is* the gam |

vegan's `gamma` (GCV inflation), `display` (scores' kind), and its
plotting arguments (`col`, `nlevels`, `levels`, `labcex`, `bubble`,
`lwd.cl`, `main`) are not arguments of the fit; the plotting ones are
the plot's (below). `gamma` is left out: rarely changed, and its name is
taken (`species_accumulation(gamma)`); "Differences" says so.

### Several variables

`y = c('pH', 'Salinity')` fits one surface per variable, each its own
GAM, as `envfit()` fits each column. Samples with `NA` in **any** of the
variables used (or in the axes, or `weights`) are left out of every
fit, with one `mieco_na_dropped` warning, by mieco's rule for missing
metadata (`?mieco_missing`); vegan fits one variable per call, so for a
variable's own samples, fit it in its own call. A variable must be
numeric with at least two distinct values among the samples kept.

### Fitting

1. `requireNamespace('mgcv', quietly = TRUE)`, else an error of a new
   class `mieco_dependency_error` (before `mieco_error`; not an input
   error, since the arguments did not cause it; documented on
   `?mieco_conditions`) with a field `package = 'mgcv'` and the message
   "ord_surface() needs the 'mgcv' package, one of R's recommended
   packages, which is not installed. Install it with
   install.packages('mgcv')." A helper `need_package(pkg, fn)` in
   `R/conditions.r` makes it, for the next function that uses a
   recommended package. The check comes first, before anything else.
2. Coordinates from `envfit_ord(ord, axes)` (exactly two axes), named
   `x1`, `x2` in the model frame, as vegan's; samples matched to `data`
   by `match_rows()` / `per_sample()`.
3. The formula is built exactly as vegan's (table above), `poly()` terms
   included: raw powers give the same surface but not the same REML
   score, which depends on the fixed effects' parametrisation (3e-2
   relative in a first draft).
4. **Finding `s()` and `te()` without attaching mgcv.** mgcv's formula
   parser evaluates the smooth terms in the formula's environment. The
   formula's environment is a new environment holding `s = mgcv::s`, `te
   = mgcv::te` and `poly = stats::poly`, whose parent is mgcv's
   namespace: the smooths are found whether or not mgcv is attached,
   nothing from the caller's workspace leaks in, and families that look
   up mgcv's internals from there find them. Tested in a fresh R
   session that never attaches mgcv (`Rscript -e`, `library(mieco)`
   only).
5. `mgcv::gam(formula, data = frame, family, weights, method, select)`
   per variable. mgcv's own warnings (convergence, "basis dimension
   increased") pass through unchanged.
6. Grid: `seq(min, max, length.out = n_grid)` of the fitted samples on
   each axis; `mgcv::predict.gam(type = 'response')` on the grid points
   kept; the hull test is mieco's own (below).

### The hull

vegan's region (above): the convex hull's vertices moved one grid step
outward on each axis, then the crossing-number test. Written from that
description: `chull()`, the shifted vertices, and a vectorised even-odd
test over the grid points. O(n_grid^2 h) for h hull vertices.

### Determinism (the owner's decision, 2026-12-16)

"If mgcv doesn't save and restore R's random number generator's state,
then mieco's function should do so instead." mgcv's thin plate bases
(`"tp"`, `"ts"`, `"ds"`) subsample 2000 knots when there are more than
2000 distinct positions; its documentation says "the sampling is always
done with the same random seed to ensure repeatability (does not reset
R RNG)". Experiments (mgcv 1.9.1, `gam(y ~ s(x1, x2, k = 10))`, 1500 and
2500 distinct points, separate R processes):

| Points | `.Random.seed` before | after | `RNGkind()` | Fit |
|:--|:--|:--|:--|:--|
| 1500 | absent | absent | unchanged | the same in every run |
| 1500 | set | identical | unchanged | the same |
| 2500 | absent | **created** | unchanged | the same in every run |
| 2500 | set | identical | unchanged | the same, whatever the seed |
| 2500 | Wichmann-Hill / Box-Muller / Rounding | identical | unchanged | **different** |

Varying one setting at a time: the generator (`kind`: Wichmann-Hill,
L'Ecuyer, Knuth-TAOCP-2002) and `normal.kind` don't change the fit, but
`sample.kind = "Rounding"` (R before 3.6.0) does: mgcv fixes its seed and
generator but draws with the current `sample.kind`. So mgcv restores an
existing seed, creates one when there was none, and its subsample is
reproducible run to run under R's default `sample.kind`.

`ord_surface()` therefore saves `.Random.seed` (or its absence) and
`RNGkind()`, sets `sample.kind = "Rejection"` while fitting when it is
not already, and restores everything with `on.exit()`: the kinds, then
the seed (assigned back only if it changed, removed if it was absent).
Results above 2000 positions are then the same everywhere, and the
generator's state is bit-identical after the call. Tests cover a seed
present, absent, and a non-default `RNGkind()`, below and above 2000
positions. No refusal or warning above 2000 positions.

### Speed (the owner's question, 2026-12-16)

Is mgcv fast enough, given that it gives up mieco's threaded C? Median
seconds (this machine: 4 cores, R 4.3.3, mgcv 1.9.1, reference BLAS),
defaults (`s(x1, x2, k = 10)`, REML, `select = TRUE`, 31 x 31 grid),
random positions:

| n | basis setup (`gam(fit = FALSE)`) | `mgcv::gam()` | grid prediction | gam + grid | `ord_surface()` |
|--:|--:|--:|--:|--:|--:|
| 50 | 0.005 | 0.023 | 0.003 | 0.026 | 0.028 |
| 500 | 0.011 | 0.052 | 0.008 | 0.060 | 0.064 |
| 2000 | 0.123 | 0.275 | 0.036 | 0.311 | 0.392 |
| 5000 | 0.286 | 0.698 | 0.041 | 0.739 | 0.824 |
| 20000 | 0.730 | 2.745 | 0.027 | 2.772 | 2.890 |

20 variables at n = 500: 1.53 s (0.07 s each). The time is mgcv's fit
(its smoothing-parameter iterations, about two thirds) and basis
construction (a third, growing with the 2000-knot eigen-decomposition);
the grid prediction and mieco's own work (matching, hull, summaries)
are small. `gam.control(nthreads = )` ("some parts of some smoothing
parameter selection methods (e.g. REML) can use some parallelization in
the C code", mgcv's documentation) took 3.26, 2.78 and 27.3 s at n =
20000 with 1, 2 and 4 threads: little gain, and a large loss when
oversubscribed. Fitting several variables in parallel (`parallel`, in
Suggests) would save at most a second or two at typical sizes, forks
only on Unix, and adds a `cpus` argument whose determinism rests on
mgcv; **not implemented**: ordination surfaces are for a handful of
variables on hundreds of samples, where a call takes well under a
second. Revisit if many variables on tens of thousands of samples
become a use.

### Result

A data frame with one row per variable, class `mieco`, kind
`ord_surface` (a new kind with no parent, like `envfit`), titled "Surface
of <variable> on <ord's title>" for one variable ("Surfaces on ..." for
several). Columns (mgcv's `summary.gam()` names in snake case):

| Column | What | mgcv |
|:-------|:-----|:-----|
| `variable` | the variable's name | |
| `n` | samples fitted | `summary()$n` |
| `edf` | the surface's effective degrees of freedom | `s.table[, "edf"]` |
| `ref_df` | the reference degrees of freedom of its test | `s.table[, "Ref.df"]` |
| `F` | the test statistic for a family with an estimated scale (gaussian, quasi, Gamma, ...); `NA` otherwise | `s.table[, "F"]` |
| `chisq` | the statistic for a known scale (poisson, binomial); `NA` otherwise | `s.table[, "Chi.sq"]` |
| `p_value` | the approximate p-value of the surface (Wood 2013) | `s.table[, "p-value"]` |
| `adj_r_squared` | adjusted R² | `summary()$r.sq` |
| `dev_explained` | the proportion of the null deviance explained | `summary()$dev.expl` |
| `score` | the criterion `method` minimised (REML, ML, GCV or UBRE score) | `gam$gcv.ubre` |
| `scale` | the scale (variance) estimate, or the known scale | `gam$scale` |

`F` beside `forward_select()`'s `F`, `adj_r_squared` beside its
`adj_r_squared`, `chisq` by the glossary's chi-square column name.

For the linear and quadratic surfaces (`n_knots` 0 to 2), which have no
smooth term, the row tests all the surface's coefficients at once with
mgcv's covariance matrix (a Wald test: `chisq = b' V^-1 b` on `edf`
(= `ref_df`) = 2 or 5 degrees of freedom; `F = chisq / edf` against
F(edf, residual df) for an estimated scale), which for a Gaussian plane
is `summary(lm())`'s overall F. vegan reports only mgcv's per-coefficient
table there; the docs say the row is mieco's.

Attributes:

- `grid`: a list with one element per variable, each `list(x, y, z)` as
  vegan's `grid` (`z` an `n_grid x n_grid` matrix, rows along `x`),
  ready for `contour()`.
- `fitted`: a matrix, samples x variables, of fitted values on the
  response scale, `NA` for samples left out (all of `ord`'s samples, in
  its order, named by them).
- `coords`: the fitted samples' coordinates on the two axes (for the
  stand-alone plot); `axes`: the two axes' names.
- `gam`: with `keep_gam = TRUE`, the list of `gam` objects, named by
  variable (`predict()` on them needs mgcv, as `newdata = data.frame(x1,
  x2)`).
- `family`, `method`, `n_knots`, `bs`, `isotropic`, `select`, `formula`
  (the formula fitted, as text), `n_grid`, `hull`: what was fitted, for
  the plot's caption and `methods_text()`.

`print()` is `print_table_result()`. `as.data.frame()` gives the table.

### Plot (`plot_contour()`, `?ord_surface_plots`)

`plot_mieco_ord_surface(x, type = 'contour', variable = 1, add = FALSE,
levels = NULL, n_levels = 10, labels = TRUE, col = <one colour>, ...)`:
`graphics::contour()` of the variable's grid, labelled contours
(`labels = FALSE` for none; contour's `drawlabels`), `n_levels` its
`nlevels` (vegan's `nlevels`, `n_<unit>`), `levels` contour's own
`levels`. With `add = TRUE` the contours go on the current plot, such
as `plot(ord, 'type', meta)`, as `plot(envfit_result, add = TRUE)` adds
arrows; with `add = FALSE` a new plot of the fitted samples (open grey
circles, `asp = 1`) with the contours over them, through `plot_do()`
(title: the result's title; subtitle: "edf 5.66, F = 4.26, p = 0.0005,
deviance explained 71.7%"; caption: the model, "GAM (REML), thin plate
spline, k = 10; grid 31 x 31 within the samples' convex hull"). Base
graphics only. A `surface =` argument of `plot_scatter()` was
considered and left out: the `add = TRUE` layer is the established way
(envfit), and it keeps the shared ordination plot code unchanged.


## Parity targets and fixtures

`data-raw/expected/ord_surface.r` (vegan 2.7.8 and mieco, R 4.3.3, mgcv
1.9.1) writes `tests/full/expected/ord_surface.rds`: for each case, the
inputs (coordinates or how to make them with mieco, `y`, weights), the
arguments, and vegan's `grid$x`, `grid$y`, `grid$z`, `fitted()`, edf,
Ref.df, F or Chi.sq, p-value, `r.sq`, `dev.expl`, `gcv.ubre`, `scale`,
`n`. vegan is given the **same scores** (the mieco ordination's matrix),
so any difference is mieco's. Cases (on `varespec` / `varechem`, as
`vif.r` does, and on `iris`):

1. default (REML, select, tp, k 10) on a `pcoa()` of Bray-Curtis, axes 1:2;
2. `method = 'GCV.Cp'`, `select = FALSE` (vegan's old behaviour);
3. `select = FALSE` with REML, and `method = 'ML'`;
4. `isotropic = FALSE` (te, tp marginals, k 4) and `bs = 'cr'`, `n_knots
   = c(3, 4)`;
5. `bs = 'ts'`; `fx = TRUE, select = FALSE, n_knots = 4`;
6. non-Gaussian: `quasipoisson` (vegan's example, `Cladarbu`), `poisson`
   on a count, `binomial` on presence (`chisq` column);
7. weights (`w = rowSums(varespec)`);
8. `NA` in the variable (the fitted range, hull and n shrink);
9. axes `c(1, 3)`; an `nmds()` ordination; `n_grid = 15`;
10. `n_knots = 0` and `2` (plane and quadratic: grid and fitted only, as
    vegan reports no overall test);
11. a point set with grid points on the hull's edges (the boundary rule).

Parity: grid values, fitted values, edf, statistics, p-values, R²,
deviance explained, score and scale to 1e-8 relative in the tests (the
tolerance leaves room for other mgcv versions' optimiser), the `NA`
pattern of the grid exactly. The script prints the largest differences
it finds: **0 in all 22 cases** (bit for bit) with mgcv 1.9.1.


## Tests (`tests/full/{build,validation}/test-ord_surface.r`)

The whole file is skipped (`exit_file()`) without mgcv; it never calls
vegan.

- Every fixture case.
- The linear surface's F, p and R² against `summary(lm(y ~ x1 + x2))`.
- `y` as a vector, a named vector in another order, several columns
  (one row each, `NA` handling across them), `data` rows matched by
  name; `weights` from a column and from a `cca()` result's attribute
  (equal to giving them explicitly).
- Errors: one axis, three axes, non-numeric or constant `y`, unknown
  family, `fx = TRUE` with `select = TRUE`, `bs = 'cr'` with
  `isotropic = TRUE`, `bs = 'ad'`, `n_knots` of length 2 with
  `isotropic = TRUE`, too few samples; the message when mgcv is
  missing (with `requireNamespace` mocked inside the namespace, and a
  real run in a library path without mgcv where that can be arranged).
- In a fresh `Rscript` session with mieco loaded and mgcv **not**
  attached: the fit works and mgcv stays unattached (`search()`).
- Determinism: 2500 distinct positions (mgcv's subsampling): identical
  results twice, under two seeds and two `RNGkind()`s; `.Random.seed`
  unchanged when it exists and still absent when it did not.
- `keep_gam = FALSE` drops the attribute only; result format (class,
  kind, title, columns, attributes, print); `plot()` standalone and
  `add = TRUE` on `plot(ord)` (to a null device), `variable` by name and
  number, `labels = FALSE`, `levels`.
- Smoke line in `tests/cran/test-smoke.r` (inside `if
  (requireNamespace('mgcv', quietly = TRUE))`), schema probe (guarded the
  same way), `FN_RETURNS`.


## Docs and registration

- `R/ord_surface.r`: roxygen with "Method", "Matching vegan's
  ordisurf()" and "Differences from vegan's ordisurf()", "Reproducibility"
  (the seed handling), "Same names in other packages", examples wrapped
  in `if (requireNamespace('mgcv', quietly = TRUE))`; references Wood
  (2003, thin plate regression splines), Wood (2011, REML), Wood (2017,
  the book), Marra & Wood (2011, `select`), Wood (2013, the p-values)
  and vegan via `R/references.r`.
- `?ord_surface_plots` page; `plot_contour()` in `R/plot_fns.r`,
  `PLOT_NAMES`, the `?mieco_plots` table, `MIECO_PLOTS`.
- `DESCRIPTION`: `mgcv` in Suggests (no `library(mgcv)` anywhere; every
  call `mgcv::`); NAMESPACE exports `ord_surface`, `plot_contour`.
- `?mieco_conditions` gains `mieco_dependency_error`.
- `R/topics.r` (Ordination, "Biplots", after `envfit`; the plots page
  under plotting) and the generated README/pkgdown index;
  `schema_specs.r` (`FN_RETURNS`, `PARAM_SPECS` for the new names,
  `FN_PARAMS` where a name's shared spec doesn't fit); `RESULT_TITLES`;
  `methods_text()`; `print_mieco_ord_surface`; NEWS; the glossary rows
  (`n_knots`, `isotropic`, `bs`, `fx`, `select` (GAM), `weights`
  (prior), `n_grid`, `hull`, `keep_gam`, `n_levels`, `variable`).
- The pkgdown workflow (`.github/workflows/pkgdown.yaml`) installs with
  `r-lib/actions/setup-r-dependencies@v2`, whose default `dependencies`
  include Suggests, and mgcv ships with R anyway; the R CMD check,
  coverage and Alpine workflows install Suggests too
  (`setup-r-dependencies`, `pak::local_install_dev_deps()`).
- The case study `aquatic_saline_lakes`: Fig. 2A's salinity contours
  with `ord_surface()`, on the NMDS (a thin plate surface is rotation
  invariant, so `MDSrotate()` changes nothing), with a deterministic
  check against `ordisurf()` on the PCoA of the same distances in
  `reference.r` / `reference_output.txt`; plans/guides.md's "not
  reproduced" note.


## Open questions (for the owner)

- `predict()` on the result for new coordinates (vegan's
  `calibrate()`): left out; the kept `gam` objects predict with
  `newdata = data.frame(x1 =, x2 =)`. Additive later (kind `model`).
- `gamma` and `"ad"` bases: left out (above); additive later.
- A `surface =` layer in `plot_scatter()`: left out in favour of `add =
  TRUE`.


## Effort

Low to medium: an R wrapper around `mgcv::gam()`, a hull test, a plot,
and the registrations; no C.
