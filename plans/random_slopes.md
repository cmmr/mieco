# Random slopes in `alpha_lm()` and `da_lm()`: `(day | subject)` (D6)

**Status:** agreed by the user (2026-12-02), with lme4's long layout for `random_effects`; implemented (see "As built" at the end).
**Tier:** new C, written from the papers below; lme4, lmerTest, emmeans
and pbkrtest output-only (GPL: run, code not read). Read
[alpha_test.md](alpha_test.md) (D2, D3, D5 sections) and
[da_test.md](da_test.md) first.


## What it is

Today a mixed model lets each subject shift the whole curve up or down
(a random intercept, `(1 | subject)`). Subjects often also differ in how
fast they change: one subject's diversity rises over the 28 days while
another's falls. A *random slope*, `(day | subject)`, gives each subject
a line of its own tilt around the group's curve. Leaving it out when it
is there makes the tests too confident: in D3's simulation, the
whole-curve test (`by = 'joint'`) reported a false difference about 9% of
the time instead of 5%, and in D5's, the pairs on day 21 about 7%.

lme4 writes it `(day | subject)`: per subject, an intercept and a slope
along `day`, each with its own standard deviation, and their
correlation. `(day || subject)` is the same without the correlation.


## Reference implementations (surveyed, not mirrored)

| Package | Model and parameters | Optimizer | Degrees of freedom |
|:--|:--|:--|:--|
| lme4 2.1.0 (Bates et al. 2015) | profiled REML deviance in the relative covariance factor Λ(θ), lower triangular; θ's diagonal bounded at 0 | derivative-free BOBYQA (nloptr) | none (lmerTest adds them) |
| lmerTest 3.2.1 (Kuznetsova et al. 2017) | lme4's fit | lme4's | Satterthwaite from numerical derivatives (numDeriv) of the deviance and of Var(b) in (θ, σ); Kenward-Roger through pbkrtest |
| MixedModels.jl (Bates) | lme4's | BOBYQA / NLopt | none |
| nlme `lme()` (Pinheiro & Bates 2000) | log-Cholesky of the random effects' covariance (always positive definite, so never on the boundary) | EM iterations, then Newton | "inner-outer" containment df (not Satterthwaite) |
| statsmodels `MixedLM` | profiled REML in the Cholesky factor of the covariance | BFGS / L-BFGS with analytic gradient | none |
| SAS PROC MIXED (`TYPE=UN`) | covariance parameters directly | Newton-Raphson with Fisher scoring | Satterthwaite or Kenward-Roger, analytic |
| glmmTMB | log SDs and correlations | Newton with automatic differentiation (TMB) | none built in |

What they agree on: REML, with the fixed effects and the residual
variance profiled out, over the random effects' covariance; the two
packages that give degrees of freedom offer Satterthwaite's and
Kenward-Roger's. Where they differ: the parametrization (lme4's θ can
reach the boundary, a variance of exactly zero or a correlation of ±1,
and does often with few subjects; nlme's can't, so it gets close but not
equal) and the optimizer.


## Design (proposed)

### The model and its fit (new `src/lmm_slopes.c`)

    y = X b + Z u + e,  u_j ~ N(0, σ² Λ Λ'),  e ~ N(0, σ² I)

for subject j with rows Z_j = [1, day] (q = 2), Λ = [θ1 0; θ2 θ3] (lme4's
θ; `||`: θ2 = 0). Per subject, with S_j = I + Λ' Z_j'Z_j Λ (2 x 2),
Woodbury gives H_j⁻¹ = I − Z_j Λ S_j⁻¹ Λ' Z_j', so everything is sums of
per-subject 2 x 2, 2 x p and p x p pieces formed once per design and
metric:

    M(θ)   = X'X − Σ_j X_j'Z_j Λ S_j⁻¹ Λ' Z_j'X_j
    r²(θ)  = y'y − Σ_j y_j'Z_j Λ S_j⁻¹ Λ' Z_j'y_j − b' X'H⁻¹y
    d(θ)   = Σ_j log|S_j| + log|M| + (n − p)(1 + log(2π r² / (n − p)))

the same profiled REML criterion as lme4's (`REMLcrit()`), so the
fixtures compare it directly. Cost per evaluation O(J p² + p³), no
n x n matrix.

- **Optimizer:** a small bounded quasi-Newton (projected BFGS on θ, the
  diagonal θ1, θ3 ≥ 0) with the analytic gradient of d(θ), started from
  the random-intercept fit (which exists already, exactly) and from
  lme4's start θ = (1, 0, 1); the lower deviance wins. Then, when θ is
  inside the bounds, Newton steps on the analytic gradient to the last
  digits (as the random intercept's root polishing). Deterministic, the
  same for any number of threads. R's own `lbfgsb()` isn't used: it keeps
  state in static variables, so it isn't safe across threads.
- **The random-intercept path stays as it is** (`feature_lmm.c`: one θ,
  closed form, exact). `(1 | subject)` results don't change.

### Degrees of freedom and F-tests

**Kenward-Roger's for models with random slopes** (decided) (see
"Evidence": Satterthwaite's leave the whole-curve test at 8% to 9%),
Satterthwaite's for `(1 | subject)` as now. Kenward & Roger (1997) widen
Var(b) for the uncertainty in the estimated variances and scale each F
statistic and its denominator degrees of freedom; they need, per variance
parameter τ_k of Σ = Var(y) (lme4's θ mapped to the intercept and slope
variances, their covariance and σ², in which Σ is linear, so KR's
second-derivative term vanishes), P_k = X'Σ⁻¹(∂Σ/∂τ_k)Σ⁻¹X and Q_kl =
X'Σ⁻¹(∂Σ/∂τ_k)Σ⁻¹(∂Σ/∂τ_l)Σ⁻¹X, and the expected information of τ, all
sums of per-subject pieces through Woodbury as above. Checked against
pbkrtest 0.5.5 (`contest(ddf = 'Kenward-Roger')` in lmerTest, and emmeans'
default for `lmer()`).

Satterthwaite's (if the user prefers them, or alongside), with K = 3 (or
2) variance parameters plus σ: Var(b) = σ² M⁻¹ and its derivatives in each
θ_k analytic (−σ² M⁻¹ (∂M/∂θ_k) M⁻¹); the Hessian of the REML deviance in
(θ, σ) by Richardson's extrapolation of the analytic gradient (about
1e-10; lmerTest's is numerical too). The kernels return `dvdt` as m x p x
p x K and `amat` as m x (K + 1) x (K + 1); `lm_contrast()` and
`lmm_ftest()` (D5) take any K, so `by = 'margin'`, `'joint'`, `'onedf'`,
`pairwise`, `at`, `trend` and `mu` all work with random slopes.

### Boundary (singular) fits (flagged, no warning: decided)

With 6 to 12 subjects, lme4's fits often end on the boundary: a slope
variance of zero, or a correlation of ±1 (in a quick check, 16% to 70%
of studies; see "Evidence"). lme4 keeps that estimate and prints
"boundary (singular) fit". Proposed: the same estimate; parameters on the
boundary are held fixed in Satterthwaite's computation (they can't vary
inward symmetrically); checked against lmerTest's output on such fits,
and the difference documented if they differ.

### The formula and output

Superseded by "The user's decisions" below: any `rhs` of one numeric
column, and one data frame, `random_effects`. `formula` keeps the random
term as written.

### Checks

- Fixtures (`data-raw/expected/alpha_slopes.r`, lme4 2.1.0, lmerTest
  3.2.1, emmeans 2.0.4): the alpha_curves data with subject slopes added;
  `~ group * ns(day, 3) + (day | subject)` and `(day || subject)`, and `~
  group * day + (day | subject)`: θ, σ, `REMLcrit()`, `fixef()`, `vcov()`,
  `summary()` (Satterthwaite df), `drop1()`, `contest(joint = TRUE)`,
  emmeans' pairs at days and `emtrends()`; at least one boundary fit.
  Tolerances as D2-D5: 1e-6 (lme4 stops at about 1e-7), df 1e-5.
- `da_lm()` with `(day | subject)` against `alpha_lm()` of its
  transformed table (1e-11), as D1.
- Threads 1, 2, 4 identical; errors for the forms not accepted.

### Simulation

D3's and D5's studies (6 and 12 subjects, 10,000 per row) with
`(day | subject)` in the model, both scenarios (intercepts only; subject
slopes): `by = 'joint'`, pairs on days 7 and 21, slopes on day 7; with
the random-intercept model alongside, and lmerTest on the first 1,000 as
a check.


## Evidence so far (lmerTest itself, before any code)

Studies as D3's (6 days; two groups sharing one curve, so every
difference is a false positive; each subject an intercept and a slope of
its own, SD 0.6 and 0.6 over 28 days), the model `~ group * ns(day, 3)`,
lme4 2.1.0 / lmerTest 3.2.1 / pbkrtest 0.5.5, 1,000 studies per column
(Monte Carlo SE near 5%: 0.7%; `scratchpad/sing2.r`):

| | 6 subjects | 12 subjects |
|:--|--:|--:|
| whole-curve F, `(1 \| subject)`, Satterthwaite | 8.1% | 9.9% |
| whole-curve F, `(day \| subject)`, Satterthwaite | 8.9% | 7.8% |
| whole-curve F, `(day \| subject)`, Kenward-Roger | 3.7% | 5.8% |
| difference on day 7, `(day \| subject)`, Satterthwaite | 3.6% | 4.8% |
| difference on day 7, `(day \| subject)`, Kenward-Roger | 3.6% | 4.8% |
| boundary (singular) fits of `(day \| subject)` | 36% | 11% |

So the random slope alone doesn't bring the whole-curve test to 5%:
Satterthwaite's degrees of freedom for an F-test of several coefficients
(Fai & Cornelius' approximation, as lmerTest) stay too generous.
Kenward-Roger's do. Tests of one contrast (a day's difference) are right
with either. With intercepts only, the two agree (D3: 5.4% / 5.5% for
Kenward-Roger, 4.8% / 5.5% for Satterthwaite on lmerTest; equal in D5's
balanced design). A first run of 200 studies per row gave 16% to 70%
boundary fits, also when subjects had no slopes at all.


## The user's decisions (2026-12-02)

1. **Kenward-Roger's degrees of freedom for models with random slopes**
   (or curves); `(1 | subject)` keeps Satterthwaite's, so released
   results don't change. No new argument.
2. **Boundary fits: lme4's estimate, flagged** in a `singular` column,
   no warning.
3. **Also curves per subject**: `(splines::ns(day, 2) | subject)` as well
   as `(day | subject)`. So the C is written for q random columns per
   subject (q = 2 for a slope, 1 + df for a spline), Λ a q x q lower
   triangle with q (q + 1) / 2 parameters (`||`: q, a diagonal Λ). The
   2 x 2 formulas above become q x q; the optimizer, the Kenward-Roger
   pieces and Satterthwaite's take any number K of parameters.
4. **One data frame** reports the random effects (layout below, for the
   user's confirmation).

### Following from 3: the forms accepted

`(rhs | id)` and `(rhs || id)`, one per formula, where `rhs` is
`1 + x`, `x`, or an expression of one numeric column, such as
`splines::ns(day, 2)` or `poly(day, 2)` (its columns, with an intercept
added; `0 +` is not accepted). Its knots are placed on the samples, as
the fixed part's. Factors in `rhs` are an error. A cap of q ≤ 4 (10
parameters for `|`): more is an error suggesting `||` or fewer degrees of
freedom.

### Following from 4: the data frame (confirmed: lme4's long layout)

`random_effects`, with lme4's layout (`as.data.frame(VarCorr(fit))`): a
row per metric and per standard deviation or correlation:

| metric | var1 | var2 | sd_cor | singular |
|:--|:--|:--|--:|:--|
| shannon | (Intercept) | NA | 0.61 | FALSE |
| shannon | day | NA | 0.021 | FALSE |
| shannon | (Intercept) | day | -0.35 | FALSE |
| observed | ... | | | |

`sd_cor` is a standard deviation when `var2` is `NA`, else the
correlation of `var1` and `var2` (no rows for `||`). `random` stays the
subject variable's name and `resid_sd` the residuals' standard deviation.
`(1 | subject)` models keep `random_sd` as now and get no
`random_effects`, so released results don't change.

## Questions for the user (answered above)

1. **Degrees of freedom with random slopes**: Kenward-Roger's for
   random-slope models, Satterthwaite's for `(1 | subject)` as now
   (recommended); or an argument choosing (default Satterthwaite, as
   lmerTest); or Satterthwaite's only (the whole-curve test stays near
   8%).
2. **Boundary fits**: the estimate as lme4's, flagged in a `singular`
   attribute without a warning (recommended: a third of studies with 6
   subjects, and thousands of warnings for `da_lm()`); or a warning
   naming the metrics.
3. **Forms**: `(day | id)`, `(1 + day | id)` and `(day || id)` with one
   numeric variable (recommended); or also curves per subject, such as
   `(ns(day, 2) | id)` (more parameters than 6 subjects can estimate).
4. **`random_sd`**: a matrix (intercept and slope columns) plus
   `random_cor` (recommended); or one data frame per metric.


## As built (2026-12-02)

What changed from the proposal above, and why.

- **No bounds in the optimizer.** The deviance depends on Λ Λ' only, and
  flipping the sign of a column of Λ leaves that unchanged: lme4's bounds
  (diagonal ≥ 0) only choose a sign. So Λ is fitted without bounds (BFGS
  with backtracking and the analytic gradient, then up to 3 Newton steps
  from a finite-difference Hessian of the gradient), and lme4's θ is the
  Cholesky factor of Λ Λ' afterwards (zero columns where singular). The
  fit is flagged singular when a diagonal θ is below 1e-4, as
  `isSingular()`.
- **Z is centred and scaled** before fitting (columns after the
  intercept; scaled only for `||`): Z T with T upper triangular, which
  leaves the model unchanged (Ψ = T Ψ~ T') and the fit better conditioned.
  Starts: lme4's (Λ = I on the original scale) and the random intercept
  alone (fitted by the same BFGS on one entry) with small slopes; the
  lower deviance wins.
- **Everything from q x q and q x p pieces**, never n_j x n_j:
  H_j⁻¹Z_j = Z_j F_j with F_j = I − Λ S_j⁻¹ Λ' Z_j'Z_j, so G_j = Z_j'Z_j
  F_j, B_j = F_j' Z_j'X_j, Z_j'H_j⁻²X_j = F_j' B_j, Z_j'H_j⁻²Z_j = F_j'
  G_j, tr(H_j⁻²) = n_j − q + tr(S_j⁻²); X'H⁻²X and X'H⁻³X from H⁻¹X by
  rows. r² in the penalized form (sums of squares only).
- **Kenward-Roger**: the C returns Φ, Φ_A, Φ P_k Φ (m x p x p x K) and W
  (m x K x K), in the variance components of the centred Z (KR is
  unchanged by a linear change of those parameters). Θ uses Φ, not Φ_A
  (settled against pbkrtest: Φ matches to 1e-15, Φ_A does not). For one
  contrast KR reduces to F = t² with df 2 (l'Φl)² / (g'Wg), g_k = l'Φ
  P_k Φ l, and λ = 1: `lmm_kr_df()` (coefficients, `lm_contrast()`'s
  means, slopes and pairs); `lmm_ftest_kr()` for several. Satterthwaite's
  for random slopes was not built (not needed after decision 1).
- **Checks** (`data-raw/expected/alpha_slopes.r`, `test-alpha_slopes.r`,
  853 tests): at lme4's θ, deviance, σ, b, vcov, vcovAdj, each
  coefficient's KR df and every KR F-test to 1e-8 or better (observed
  about 1e-13); alpha_lm()'s tables against lmerTest and emmeans
  (`lmer.df = 'kenward-roger'`) to 1e-5. lme4's own fits proved the
  limit: even with a tight optimizer it stopped short on the boundary (by
  6e-8 in the deviance and 1e-4 in θ), so the fixtures polish lme4's θ
  with base R's `nlminb()` on lme4's own deviance function (from lme4's
  estimates and its usual start) and evaluate lme4 there (`optimizer =
  NULL`). da_lm() against alpha_lm() of the transformed table at 1e-6
  (not 1e-11 as for the random intercept: inputs that differ in the last
  bit can take the optimizer a different way to the same optimum).
- **Missing values**: as any variable of the formula: alpha_lm() and
  da_lm() leave out samples with `NA` in the slopes' variable, with a
  warning.
- **Speed**: about 0.5 ms per fit with `(day | subject)` and 1.5 ms with
  `(ns(day, 2) | subject)` (61 samples, one thread; lme4 alone takes
  about 50 ms).

### Simulation (`data-raw/simulations/alpha_slopes.r`, `.txt`)

10,000 studies per row (Monte Carlo SE near 5%: 0.2%), model `~ group *
ns(day, 3)` with the random part shown; false positive rates at 5%:

| Subjects' own slopes? | Subjects | Random part | whole curve | day 7 | day 21 | slope day 7 | boundary fits |
|:--|--:|:--|--:|--:|--:|--:|--:|
| no | 6 | `(1 \| subject)` | 5.6% | 5.8% | 5.9% | 4.9% | |
| no | 6 | `(day \| subject)` | 2.5% | 5.7% | 5.4% | 4.7% | 72% |
| no | 6 | `(day \|\| subject)` | 4.0% | 6.2% | 4.9% | 4.8% | 59% |
| no | 12 | `(1 \| subject)` | 5.1% | 5.6% | 5.6% | 5.2% | |
| no | 12 | `(day \| subject)` | 3.7% | 5.4% | 5.4% | 5.2% | 64% |
| no | 12 | `(day \|\| subject)` | 4.2% | 5.8% | 5.3% | 5.2% | 55% |
| yes | 6 | `(1 \| subject)` | 8.1% | 4.2% | 7.2% | 5.5% | |
| yes | 6 | `(day \| subject)` | 3.9% | 5.2% | 5.2% | 4.8% | 38% |
| yes | 6 | `(day \|\| subject)` | 4.7% | 5.5% | 4.5% | 4.8% | 20% |
| yes | 12 | `(1 \| subject)` | 9.1% | 3.8% | 7.6% | 5.7% | |
| yes | 12 | `(day \| subject)` | 5.3% | 5.3% | 5.4% | 5.4% | 11% |
| yes | 12 | `(day \|\| subject)` | 5.2% | 5.3% | 5.1% | 5.4% | 4% |

Cross-check on the first 200 studies of each `(day | subject)` row:
lme4's REML deviance was above alpha_lm()'s by more than 1e-6 in 33 to 62
of them (lme4 stopping short on the boundary); in the others, alpha_lm()'s
whole-curve p-value was lmerTest's (`contest(ddf = 'Kenward-Roger')`) to
1.2e-4 at most. In a study where they differed by 0.11, lme4's deviance
was 0.78 above alpha_lm()'s, and at lme4's θ the two F-tests agreed to
4e-13.


## References

Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear
mixed-effects models using lme4. *Journal of Statistical Software*,
67(1), 1-48. \doi{10.18637/jss.v067.i01}

Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed
effects from restricted maximum likelihood. *Biometrics*, 53, 983-997.

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest
package: tests in linear mixed effects models. *Journal of Statistical
Software*, 82(13), 1-26. \doi{10.18637/jss.v082.i13}

Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer.
