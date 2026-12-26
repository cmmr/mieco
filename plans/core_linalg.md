# Linear algebra, model fits and searches in the core

**Status:** built (2026-12-25): `src/core/linalg.h` and the files beside it,
tested against R, and used wherever the R package decomposes a matrix or fits
a model. What is left, and the open decisions, are at the end. Part 4 of "What the core still takes
from R" in [core_library.md](core_library.md) asked for it.

**The question:** can the core give what R's `qr()`, `lm.fit()`, `glm.fit()`,
`chol()`, `solve()`, `eigen()`, `svd()`, `uniroot()` and `optimize()` give, so
that R, Python and the command line fit the same models to the same bits?

**The answer:** yes, to the bit, for all but eigenvectors and `svd()`, which
agree to about 1e-14 and have a sign rule of the core's own.


## What there is

| File | Functions | Written from |
|:--|:--|:--|
| `linalg_qr.c` | `la_qr()` (`qr`, `qraux`, `pivot`, `rank`), `la_qr_coef/qty/qy/resid/q/r()`, `la_lm_fit()` | LINPACK's `dqrdc`, `dqrsl` (public domain), ported; R's rule for moving columns from `?qr` and from results |
| `linalg_solve.c` | `la_matmul/crossprod/tcrossprod()`, `la_backsolve()`, `la_chol()`, `la_chol2inv()`, `la_solve()`, `la_inverse()`, `la_eigenvalues()` | LAPACK 3.12.0 and its reference BLAS (BSD-3), ported |
| `linalg_loops.h` | the loops of the BLAS; `dnrm2` | `dnrm2.f90` of LAPACK 3.12.0 (BSD-3), ported |
| `linalg_eigen.c` | `la_eigen()`, `la_svd()`, `la_sign()` | mieco's own, on `lz_sym_eigen()` (JAMA, public domain) and `lda_jacobi_svd()` |
| `linalg_glm.c` | `la_glm_fit()` for `binomial()` and `Gamma(link = "identity")`; `la_sum()` | clean room: McCullagh and Nelder (1989), `?glm`, `?glm.control`, results |
| `root_min.c` | `la_uniroot()`, `la_optimize()` | written anew from Brent (1973) and Forsythe, Malcolm and Moler (1977) |

R reaches them through one entry point, `C_core_linalg()`
(`src/core_linalg.c`), and `R/linalg.r`'s `la_*()` wrappers.

**Conventions:** no state; a status (`LA_SINGULAR`, `LA_NOT_POSDEF`, ...),
never an error, so that the caller words it; scratch from the caller, so that
threads may call them, but for the three marked (main thread). `glm.fit()`'s
warnings are flags (`converged`, `boundary`, `non_integer`, `fitted_01`),
which `la_logistic_fit()` turns into R's words.

**`uniroot()` and `optimize()`:** the brief took netlib's `c/brent.shar` and
`fmm/*.f` for public domain. The files don't say so (nor anything of their
terms), so they were read for the variant and not ported.


## The arithmetic is the definition

Every sum is in index order, in doubles, with no fused multiply-add: the
reference BLAS's arithmetic. The bits of R's own results depend on the BLAS
it runs on: with OpenBLAS, MKL or Accelerate, the last digits of `qr()` and
the rest differ between machines and even with the number of threads, and the
rank does too for a column right at the tolerance. **So the core's own is the
definition**, and R's agrees with it bit for bit on Debian's and Ubuntu's
default (reference BLAS and LAPACK 3.10 or later, x86-64). Before LAPACK 3.10
`dnrm2` was another algorithm, so an R that uses such a BLAS also differs in
the last bits.

An optimised BLAS would be faster on large matrices and is not worth it here:
designs have tens of columns. `la_qr()` of 200 x 8 takes 27 microseconds
(R: 52), and a logistic fit 0.2 ms (`glm.fit()`: 1 ms).

**The deviance** in `glm.fit()`, which decides when it stops, is the one
place where R adds in long doubles (`sum()`). Here it is a compensated sum of
doubles (`sum.h`): the same on every platform, and within 1e-14 of R's. In the
sweep's 20,000 models every fit stopped at the same iteration as R's, so all
else has R's bits still.


## How qr()'s rule was found

`dqrdc2` is R's, under the GPL, and was not read. `?qr` says that it "differs
by using the tolerance `tol` for a pivoting strategy which moves columns with
near-zero 2-norm to the right-hand edge of the x matrix". The rest is from
results; `data-raw/qr_rule.r` repeats the experiments:

- `qr(X, tol)$rank` falls at one value of `tol`, found by bisection to the
  last bit. It is the column's norm, as `qr()` has it when its turn comes,
  over the original one.
- For a column that keeps a share t of its squared norm after a reflection,
  that value is `dqrdc`'s downdated norm (norm x sqrt(t)) to the bit for t
  above 1e-6, and the norm computed anew to the bit below. The switch was
  narrowed to t between 0.9999e-6 and 1.0001e-6.
- t is that of each step, not of all together.
- A column is kept at equality; a zero column counts as if its norm had been
  1, so that `tol = 0` moves nothing.
- Moved columns go to the last place, in the order they were moved, and are
  still reduced, untested. Column n and later ones keep their norms in
  `qraux`.

20,000 random designs, and 20,000 columns within 1e-2 to 2e-16 of the
tolerance on both sides, agree in every component.

**Two results of R's that the core doesn't repeat:**

- For a column with nothing left to reduce, R leaves a norm in `qraux`, which
  `qr.qy()` takes for a reflection. With `tol = 0`, `qr.Q()` is then not
  orthogonal (seen for 0/1 matrices). The core has 0 there. No use in mieco
  reads it.
- `qr.fitted()` of a matrix of rank 0 is y; the core, as `lm.fit()`, gives 0.


## Vectors: why eigen() and svd() are not LAPACK's

- **What it would take:** `dsyevr` with vectors is the MRRR algorithm
  (`dstemr`, `dlarrv`, `dlarre`, `dlasq2` and about 15 more), and `dgesdd`
  divide and conquer over a dozen paths by shape: some 6,000 lines, for a
  tarball that is 0.3 MB from CRAN's limit.
- **What it would give:** the signs and last bits of reference LAPACK only. A
  vector's sign there is whatever the arithmetic leaves, others with another
  BLAS, so R has no sign to agree with.
- **Who would notice in `R/`:** nobody reads a sign. `procrustes()` and
  `phate()` use V U'; `mirkat()`, `alpha_lm()`'s F-tests and `ancombc()` use
  quadratic forms; `corncob()` a null space; `coinertia()` flips by
  `ord_flip()`, whose rule `la_sign()` is.

So the contract is accuracy (values, orthogonality and the rebuilt matrix
within 1e-13 n of the largest value; tested) and the sign rule. Eigenvalues
alone (`only.values = TRUE`) are a short port, and are R's bits.


## How close to R

Largest difference from R 4.3.3 over the validation tier's sweeps. R 3.6.3
and 4.5.2 gave the same bits as 4.3.3 on 2,000 random inputs to each
function.

| Function | Difference | Inputs |
|:--|:--|:--|
| `qr()` and all that follows, `lm.fit()` | none | 20,000 designs to 60 x 14, and 40 to 700 x 250 |
| `chol()`, `chol2inv()`, `backsolve()`, products | none | 4,000, to 200 x 200, blocks included |
| `solve()`, its two errors, `rcond()` | none | 4,000, to 200 x 200, scales 1e-280 to 1e280; within 4e-16 above 1e290 |
| `eigen(only.values = TRUE)` | none | 1,500, to 250 x 250 |
| `eigen()`, `svd()` | under 1e-13 n | 1,500 each |
| `glm.fit()`: coefficients, fitted values, residuals, weights, deviance, `iter`, warnings | none | 20,000 logistic, 5,000 Gamma, with weights, offsets, starts, separation, aliasing |
| `uniroot()`, `optimize()` | none, at the same points | 15,000 |
| `sum()` | none | 50,000 |

`src/core/tests/test_core.c` asks for R's bits too (1e-12 for what uses
`exp()` and `log()`). It passes on x86-64 (gcc; clang and gcc also with FMA
instructions allowed; the address and undefined-behaviour sanitizers), on
aarch64 under QEMU and as a MinGW-w64 program under Wine. macOS was not
tried: GitHub's run will say.


## Where R's functions are used, and what was switched

Switched, with the core's result compared with R's on each of the 7,766 calls
that 25 of the build tier's files make: identical, warnings included.

| R file | Was | Reaches |
|:--|:--|:--|
| `design.r` | `qr()`, `qr.Q()` | `permanova()`, `dbrda()`, `rda()`, `cca()`, ... (every design) |
| `varpart.r`, `varpart_hierarchical.r` | `qr()`, `qr.R()`, `backsolve()` | `varpart_hierarchical()`, forward selection |
| `mirkat.r` | `qr()`, `qr.Q()`, `glm.fit()` | `mirkat()`'s null model |
| `batch_conqur.r` | `glm.fit()` per taxon | `conqur()` |
| `coda_lasso.r` | `qr()`, `lm.fit()`, `glm.fit()` with `offset` | `coda_lasso()`, `coda_lasso_pairwise()` |
| `deseq2.r` | `qr.coef()`, `uniroot()` | the dispersion trend, `deseq2()`'s shrinkage |
| `fastancom.r` | `qr()`, `chol2inv()`, `solve()` | `fastancom()` |
| `plot_overlays.r` | `solve()`, `chol()`, `eigen()`'s values | ellipses |

**Can be switched the same way, with no result changed** (`la_qr()`,
`la_rank()`, `la_qr_xtxi()`, `la_lm_fit()`, `la_inverse()`): the rank checks
`qr(X)$rank` in `alpha_clme`, `alpha_tests`, `batch_combat_seq`,
`batch_correct`, `corncob`, `da_design`, `deseq2`, `dirmult_lm`, `linda` and
`maaslin2`; `qr()` and what follows in `cross_assoc`, `dbrda` (VIF), `edger`,
`envfit`, `limma`, `linda`, `mantel_regression`, `ord_biplot`; `solve()` in
`alpha_tests`, `diablo`, `splsda`; `chol()` in `limma`.

**Not switched at first, because results would move** (they are now: "The
rest, switched"). Measured on 300 random inputs:

| R file | Because of | Largest relative change |
|:--|:--|:--|
| `ancombc.r` | `svd()` (pseudoinverse; row sums) | 1e-14 |
| `procrustes.r`, `phate.r` | `svd()` (rotation) | 7e-15 |
| `mirkat.r` (the kernel) | `eigen()` with vectors (r'Kr) | 7e-15 |
| `coinertia.r` | `eigen()`, `svd()` (scores) | 8e-14 |
| `alpha_tests.r` | `eigen()` with vectors (F) | 4e-14 |
| `corncob.r` | `svd()` (null space) | none in the decision; not measured |
| `neutral_model.r` | `pbeta()` is the core's (1e-15), and so the minimum | m by 8e-13 |
| `deseq2.r` (the prior by maximum likelihood) | `dnorm()`, `dchisq()`, `approx()` around `optimize()` | not measured |
| `power.r` | noncentral `pt()` and `pf()`, which the core lacked | done: core_stats.md, "Leftovers, done" |


## The rest, switched (2026-12-25)

The owner's decision: the core's arithmetic is the definition, and results may
move in the last digits. So both tables above are done, and `feature_lm.c`
has no QR of its own. (The statistics and distributions, and how results were
compared: [core_stats.md](core_stats.md), "The rest, switched".)

**One QR.** `flm_decompose()`, `flm_fit()` and `flm_resid()` are `la_qr()`,
`la_qr_coef()` and `la_qr_resid()`; R^-1 is `la_backsolve()`. Coefficients,
residuals and rank are `lm()`'s to the bit (3,000 random designs, a third
without full rank, rows missing). The residual sum of squares stays
compensated. A fit needs no scratch now, so threads share a decomposition,
and eight kernels lost their per-thread copy of one. A design with a missing or
infinite value has rank 0. Plain sums in place of compensated ones cost
accuracy by a factor of 2 at most: 400 regressions of 60 samples against exact
fractions, estimates within 6e-12 (3e-12 before), R^2 and F within 3e-9 both
times (y's mean is 100 of its standard deviations there).

| R file | Was | Now |
|:--|:--|:--|
| `alpha_clme`, `batch_combat_seq`, `corncob`, `linda`, `maaslin2` | `qr(X)$rank` | `la_rank()` |
| `dbrda` (VIF), `envfit`, `ord_biplot`, `mantel_regression`, `linda`, `limma`, `edger` (a contrast's complement), `deseq2` (releveling), `corncob` (non-negative least squares) | `qr()`, `qr.Q()`, `qr.R()`, `qr.coef()`, `backsolve()`, `chol2inv()`, `chol()` | `la_qr*()`, `la_chol()` |
| `linda` (the zero handling's test) | `lm.fit()` | `la_lm_fit()` |
| `alpha_tests` (Kenward-Roger, Wald), `ord_surface` | `solve(a, b)` | `la_solve()` |
| `diablo`, `splsda` | `solve(a)` | `la_inverse()` |
| `alpha_tests` (Fai-Cornelius F), `mirkat`, `coinertia` | `eigen()` | `la_eigen()`, `la_eigenvalues()` |
| `ancombc`, `procrustes`, `phate`, `coinertia`, `corncob` (null space) | `svd()` | `la_svd()` |
| `deseq2` (the prior), `neutral_model` | `optimize()`, `uniroot()` | `la_optimize()`, `la_uniroot()` |

Left then: `cross_assoc.r`'s `qr()` and `power.r`'s `uniroot()`, both done
since ("Leftovers, done"), and mgcv's fits (`alpha_gam()`, `ord_surface()`).

**Found: `la_svd()` could fail.** `lda_jacobi_svd()` asked that columns be
orthogonal to eps of their lengths, which is below their product's rounding:
28 of a million designs without full rank ran through all 100 sweeps, and
`la_svd()` returned `LA_NO_CONV`. The test is sqrt(rows) eps now, and none of
the million fails; vectors are as orthogonal as before (6e-15). `lda()` and
`lefse()` moved in the last bit.

**Found: `ancombc()` and `ancombc2()` are right to 1e-6 only.** Their biases
moved by up to 6e-8 and p-values by 4e-6 (relative), from a pseudoinverse
that differs by 1e-15. The cause is ANCOM-BC's EM, whose M-step finds two
variances with SciPy's Nelder-Mead, stopping within 1e-8: where it stops
depends on the last bit, and up to 100 iterations add it up. Shown by an
experiment: with Newton steps after Nelder-Mead, to the minimum itself, the
same change of the pseudoinverse moves biases by 4e-15 and p-values by 2e-12
(12 simulated tables). Against scikit-bio's fixtures the switched code is no
further off than before (largest 1.0e-8, was 2.1e-8); with the Newton steps it
is up to 4e-8 off, all of it scikit-bio's own stopping. Built in since: see the
next section.


## ANCOM-BC's Newton steps, as built (2026-12-25)

The owner's decision: `ancombc()`'s result is the maximum, not where
Nelder-Mead stopped (finding above). There is one place that uses Nelder-Mead:
the M-step of `bias_em()` (`src/core/ancombc.c`), for the variances kappa1 and
kappa2 of the two non-null components. Each minimises
f(x) = 0.5 sum(resp (sq / (var + x) + log(var + x))) over x >= 0.

**What was built.** `ancombc_kappa()` is `nm_minimize()` (SciPy's, unchanged)
and then `nm_polish()`, mieco's own, from f's first two derivatives:

- A Newton step; where f'' isn't positive, a Fisher scoring step (its
  expectation, 0.5 sum(resp / v^2)), which is always downhill.
- A step past 0 ends at 0, and stays there only if f' > 0.
- A step is taken only if f doesn't rise, by `nm_change()`, the sum of each
  term's change (`log1p()`): f's own values can't tell steps below 1e-8 apart.
  A step that fails is halved.
- The last step is the first below 1e-10 of the smallest var + x. That is
  usually two steps. The cap is 1,000: with 50, 1 random M-step in 300,000
  ended early, on a nearly flat stretch.

**Found: SciPy's Nelder-Mead also gets stuck at 0.** With bounds it clips each
point; once the reflected and the contracted points are both clipped to 0, the
one-dimensional simplex is {0, 0}, and the search ends there, wherever the
minimum is. In scikit-bio's own runs of the 25 reference cases that is 34
of 11,486 M-steps; f is up to 0.24 lower at the minimum, up to 3.4 away. In a
further 3,544 it stops short: f is up to 7e-9 lower. The steps above leave 0
when f falls there, so **mieco is further from scikit-bio than the 4e-8
foreseen**: that is the figure for Newton steps that leave a 0 alone.

| `delta_em` against scikit-bio 0.7.4, 25 cases | Largest difference |
|:--|:--|
| Before (Nelder-Mead alone) | 1.0e-8 |
| Newton steps, a 0 left alone | 3.8e-8 |
| As built | 7e-6; 5.0e-5 (`sim_bc2`) and 6.3e-5 (`levels_bc2_ia`), whose EMs stop at `max_iters` |
| As built, against scikit-bio with its M-steps finished | 4e-13; 3.5e-11 (`levels`, an ill-conditioned design) |

No decision (`reject`) differs in any of them. The reference cases understate
it: over 200 simulated tables (800 covariates; 649 reach `max_iters`), biases
moved from the old code's by a median of 5e-10, by over 1e-6 for 115
covariates and over 1e-4 for 18; at most 3.8e-4 where the EM converged and
4.8e-3 where it didn't. None of 145,896 decisions changed. Leaving a 0 alone would keep the
instability: with the starts moved by 1e-6 (absolute), Nelder-Mead alone moves
a bias by 5.7e-3 and a p-value by 25%.

**Stability.** How far results move, over the 22 cases of `ancombc.rds` and
40 simulated tables (20 to 80 samples, 30 to 400 features):

| Perturbed | Biases, before | after | p-values (relative), before | after |
|:--|--:|--:|--:|--:|
| Order of the features (of summation) | 2.0e-8 | 7.4e-15 | 3.8e-6 | 8.9e-13 |
| `exp()`'s last bit | 3.8e-8 | 1.2e-14 | 5.5e-6 | 2.6e-12 |
| Starts, times 1 + 1e-6 | 5.8e-8 | 1.3e-14 | 5.7e-6 | 2.7e-12 |
| Starts, plus 1e-6 | 5.7e-3 | 1.2e-14 | 0.25 | 2.4e-12 |
| Threads | 0 | 0 | 0 | 0 |

**The reference.** `data-raw/expected/ancombc_exact.py` finishes scikit-bio's
M-steps by another method (downhill to a change of sign of f', summed exactly,
then Brent's root), and `ancombc.py exact` and `ancombc_bias.py exact` write the
same fixtures of it (`ancombc_exact.rds`, `ancombc_bias_exact.rds`). The tests
compare with those, ten to a thousand times more tightly than before, and with
scikit-bio as it is at 1e-5 (two cases 1e-4). Run by itself, the script checks
each M-step in 40 digits: f is lower at the finished answer in every one that
differs.

That is a statement about each M-step, not about the whole EM. The mixture's
log likelihood where the EM stops is higher than scikit-bio's for 26 of 102
covariates and lower for 23 (by 3e-4 at most, `levels_bc2_ia`), as an EM that
stops at `tol` or `max_iters` isn't at its maximum on either path. Run on to
4,000 iterations the two agree or mieco's way is higher, but for the intercept of
two cases (`sim_bc`, `sim_bc_it`), where they reach different local maxima
and scikit-bio's is the higher, by 0.23 and 0.17.

**Speed**, 200 samples by 2,000 features, 4 covariates, one thread, CPU time on a
busy machine: `ancombc()` 0.22 s before and after, `ancombc2()` 0.37 to 0.39 s
before and 0.37 s after.

**Stored values.** `regression.rds` (the `ancombc` entries alone: `ancombc2()`'s
probe moved by 2.6e-5, `ancombc()`'s EM takes 42 iterations, not 43) and
`log_ratio_plots.rds` (two rankings shifted by a constant; Qurro 0.9.0, run
again on them, gives the same output to the byte) were made again.

**Tests.** `test-core_ancombc.r` (both tiers): the conditions for a minimum over
20,000 random M-steps, and results that don't depend on the features' order.
`test_core.c`: the M-step, and a whole fit against scikit-bio's to 1e-13.


## Leftovers, done (2026-12-25)

**`maaslin3()`'s logistic regressions are `la_glm_fit()`'s.** maaslin3 gives
each sample two companions of a small weight, a success and a failure.
`la_glm_fit()` now takes that weight (`both`) and folds them into the
sample's row, as `m3_glm()` did. Results moved by 9e-15 of a column's largest
value (7e-11 of a coefficient of 2e-5); `test_core.c` compares with the
samples written out.

**`metagenomeseq()` keeps an IRLS of its own** (`mgs_glm()`, the old code for
no companions). The limit set was 1e-10, and one result passes it: with
`shrink_zero = TRUE`, `tau` moved by 1.7e-8, a log fold change by 4e-10 and
p-values by 7e-11 (without it, everything by under 4e-14). The cause is the
features that a group separates: their coefficients run off to about 20, where
weights are 1e-9, and hang on the last bits. **The core's are the right
ones:** on 12 simulated tables `tau` from `la_glm_fit()` is R's `glm.fit()`'s
to 2e-16, and `mgs_glm()`'s is off by up to 1e-10.

**`ancombc.c` has one SVD and no static state.** `lda_jacobi_svd()`, with the
convergence test that can always be met, takes the place of its copy. State
is per call: `run_parallel_ctx()` (`parallel.c`) hands a pointer to the workers,
which any kernel can use to lose its file-level variables. Biases moved by
1e-14 of the largest, p-values by 8e-15 (40 simulated tables with zeros as
missing values, ill-conditioned ones among them).

**Faster, with the same bits:** `la_axpy()` and the Jacobi rotations read four
numbers before they write any, so that compilers use vector registers, and
`la_qr()` and `la_qr_qy_cols()` sum four columns' products at once. `la_svd()`
of 200 x 2,000 takes 0.12 s for 0.26.


## Decided and built (2026-12-25)

The owner's answers to the open decisions 1 and 2 below, and the quantiles.

**`ancombc()` and `ancombc2()` warn when the EM stops at `max_iters`.**
*(Taken out on 2026-12-26, by the owner's decision, in R and the core: the default
stays 100 and nothing is said, as in the references. `n_iters` and `max_iters` of
the result show it, and the help says so. The kernel's output `converged`, and the
class, are gone.)* The defaults stay. One warning a call, class `mieco_not_converged` (new; fields
`covariates`, `max_iters`, `tol`), made by R from the kernel's new output
`converged`: an EM that converges in its last iteration is not named. The fits
of the sensitivity analysis give none of their own; their covariates are in
the call's one. With `split`, one per level at most, as every warning. In 60
simulated tables (20 to 80 samples, 30 to 400 features, 3 covariates) 93% of
calls warn at the default 100, 45% at 1,000 and 3% at 10,000, in 10 times the
time (0.17 s a call). **So most calls now warn**; if that is too much, the
answer is a larger default, which then is not the references'.

**`metagenomeseq()` is on `la_glm_fit()`.** Its zero part is `glm.fit()`'s to
the bit for every feature of 60 simulated tables, separated ones too (before,
39% of the coefficients were, and the furthest was 5e-6 off), and metagenomeSeq's to the bit
on the reference cases. Largest relative movement of each output:

| Output | Reference cases | 60 simulated tables | `shrink_zero = TRUE`, both |
|:--|--:|--:|--:|
| `log_fc`, `adj_factor` | 3e-15 | 1e-14 | 3e-11 |
| `se`, `z` | 3e-16 | 2e-15 | 8e-12 |
| p-values, adjusted | 7e-15 | 7e-15 | 3e-11 |
| zero coefficients (separated features) | 2e-8 | 1e-7 | |
| `tau` | | | 4e-9 |

No `reject` and no `flag` changed. Against the reference nothing is further
off: the zero fits go from 5e-13 to 0, `adj_factor` from 3e-13 to 0, `tau` from
4e-9 to 2e-16; `log_fc`, `se` and p-values stay at 2e-12, 4e-13 and 3e-12. No
tolerance was touched.

**One type 7 quantile, `stats.h`'s.** Two kernels have the sorted values with
their zeros left out: `mi_quantile_place()` and `mi_quantile_between()` are the
rule in two steps, for them. Compared on 300 tables (3,000 for the two that
take plain vectors): `metagenomeseq.c`, `species_accumulation.c`,
`feature_prevalence.c`, `size_factors.c` (TMM) and `deseq2.c` give the same
bits; `longitudinal.c` (`volatility()`'s intervals) moves by up to 4e-14 of a
value, `edger.c`'s average dispersion by up to 2e-13 and with it p-values by
1e-12.

**Found, not changed:** with `shrink_zero = TRUE` the penalized regression of a
feature that the *scaling factor* separates has no maximum (that column is not
penalized, in metagenomeSeq either); Newton runs off to coefficients of 1e50.
The feature ends as a `fallback`, so no result shows it.


## What is left, and open decisions

1. **`ancombc()`'s EM still stops early** (its M-steps no longer do): at
   `tol = 1e-5`, or at `max_iters = 100`, which 30 of the 102 reference
   covariates reach. Biases are then up to 6e-5 from the EM's limit at
   `tol`, and up to 0.7 at `max_iters` (`sim_bc2_pc`; the intercept or a
   slope of a small table). Both are the references' defaults and
   arguments of the function. Recommended: keep them, and warn when
   `max_iters` is reached, which nothing does now. *(Done: "Decided and
   built".)*
2. **`metagenomeseq()` on `la_glm_fit()`** (`maaslin3()` is: "Leftovers,
   done"). It would be `glm.fit()` to the bit, which the kernel's own
   `mgs_glm()` isn't, but the prior of `shrink_zero = TRUE` would move by up
   to 2e-8. Recommended: take it, with a line in NEWS. *(Done.)*
3. **Matrix products in `R/`** (`%*%`, `crossprod()`) are still R's BLAS,
   so with OpenBLAS or Accelerate their last digits differ between
   machines. The same holds for `sum()`, `mean()`, `colSums()` and the
   machine's long doubles. They go as functions move into the core.
4. **`fmm/zeroin.f` and `brent.shar`** have no licence statement. Nothing was
   copied, but if the owner wants more distance, a version from Brent's book
   by someone who hasn't seen them is an hour's work: the tests are there.
5. **Not built, for want of a use:** `chol(pivot = TRUE)`, `det()`, `solve()`
   of a non-square system, complex matrices, `glm.fit()`'s `aic` and
   `null.deviance`, other families and links (a `la_family_t` each).
6. A matrix with a missing or infinite value is an error in every
   decomposition, as in R. Products with missing values are R's but for the
   other elements' last bits: R then adds in 80 bits.
