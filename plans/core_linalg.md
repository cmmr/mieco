# Linear algebra, model fits and searches in the core

**Status:** built (2026-12-25): `src/core/linalg.h` and the files beside it,
tested against R, and used by nine of the R package's files. What is left,
and the open decisions, are at the end. Part 4 of "What the core still takes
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

**`sum()`** is the one place where R adds in 80 bits (the deviance in
`glm.fit()`, which decides when it stops). `la_sum()` does that with two
doubles, rounding as x86's registers do, on every platform: no `long double`.
R itself has none on Apple's and Windows' Arm machines, where its own
deviance may differ in the last bit.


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

**Not switched: results would move.** Measured on 300 random inputs:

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
| `power.r` | noncentral `pt()` and `pf()`, which the core lacks | |


## What is left, and open decisions

1. **Let results move by 1e-14 for the second table?** Recommended, together,
   in one commit with a NEWS line, when those functions become native: they
   already differ by as much between two BLASes.
2. **One QR in the core.** `feature_lm.c`'s `flm_decompose()` (`da_lm()`,
   `alpha_lm()`, `m3_glm()`) has the same reflections, but adds in `long
   double` and computes every norm anew. So its bits differ on Arm, and a
   column within 1e-8 (relative) of the tolerance may be aliased by one and
   not the other. Recommended: `flm_*` on top of `la_qr()`, and `m3_glm()`
   on `la_glm_fit()`; `da_lm()`'s results move in the last digits.
3. **`fmm/zeroin.f` and `brent.shar`** have no licence statement. Nothing was
   copied, but if the owner wants more distance, a version from Brent's book
   by someone who hasn't seen them is an hour's work: the tests are there.
4. **Not built, for want of a use:** `chol(pivot = TRUE)`, `det()`, `solve()`
   of a non-square system, complex matrices, `glm.fit()`'s `aic` and
   `null.deviance`, other families and links (a `la_family_t` each).
5. A matrix with a missing or infinite value is an error in every
   decomposition, as in R. Products with missing values are R's but for the
   other elements' last bits: R then adds in 80 bits.
