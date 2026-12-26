# Doubles only, and compensated sums

The owner's decision of 2026-12-25: **the core computes in doubles only, so
that the same arithmetic runs on every platform, and its long sums are
compensated**; results may differ slightly from R's. Built the same day.
Before, some 540 lines in 43 files used `long double`, which is 80 bits on
x86, 128 (in software) on Arm Linux, and a plain double on Apple silicon and
Windows on Arm; and `ext80.h` emulated x86's in integers for `stats_sum.c`.


## What was built

- **`src/core/sum.h`** (included by `mieco_core.h`): `mi_sum_t`, with
  `mi_sum_add()`, `mi_sum_get()`, `mi_sum_div()`; `mi_alloc_sums()`,
  `mi_dot()`. Written from Neumaier (1974) and Knuth (TAOCP 2, 4.2.2, theorem
  B: the rounding error of an addition without a branch, the same number as
  Neumaier's comparison gives); no code ported.
  - One dependent addition per value: as fast as a plain sum in order. The
    functions timed (16, on 100 samples x 400 features) take the time they
    took, `deseq2()` less.
  - `mi_sum_div(s, n)` is the exact quotient rounded once (20,000 random
    sets against exact fractions: all). **It matters for decisions:** the sum
    rounded and then divided is not always the value of n equal ones (49
    times 1/49), and a constant feature would then have a variance of 1e-34,
    not 0. `mean()` therefore needs no second pass.
  - Products are rounded before they are added (`mi_sum_add(&s, x * y)`), as
    in the BLAS and in every reference implementation written in R, C or
    numpy. Exact products (Dekker's) would cost four times as much, and
    nothing measured needs them.
  - A sum that passes 1.8e308 on its way is infinite, as in any sum of
    doubles; and squares of values beyond 1e154, or below 1e-154, are
    infinite or 0. R on x86 has room there. No abundance does.
- **`test_core.c`, `test_sums()`** fails if a compiler removes the
  compensation: checked by building with `-ffast-math`, where 126 checks
  fail, these among them. `stats_values.h` has compensated sums' bits, made
  by `data-raw/expected/core_stats.r` with an implementation of its own in R.
- **The check**: `core.yaml`'s first job, and
  `tests/full/build/test-core_doubles.r`, fail on `long double`, `LDBL_`, a
  function of long doubles (`fabsl()`, `sqrtl()`, ...) or a constant of theirs
  (`1e-14L`) anywhere in the C under `src/`. Comments may use the words.


## Every use, classified

(a) a long sum: a compensated one now. (b) a short expression or a sum over
a design's coefficients, random effects or groups' two or three values: a
plain double. (c) something turned on it: see below. The rule for (a) against
(b): what runs over samples, features or permutations is (a); what runs over
coefficients is (b). 300 accumulators became (a), 140 variables (b), and some
30 arrays of accumulators (a).

| File (`src/core/`) | (a) | (b) |
|:--|:--|:--|
| `alpha_tests` | residual sums; `mean()`, `cor()` now `stats.h`'s | medians of two values; (X'X)^-1 |
| `anosim` | | the two mean ranks |
| `batch_combat`, `batch_mmuphin` | batch and overall means, sums of squares, totals, the non-parametric weights; `mean()`, `var()` now `stats.h`'s | |
| `batch_combat_seq` | means, likelihoods, weights | the mean over batches; the offset |
| `batch_conqur` | the logistic lasso's sums, standardising, Gram-Schmidt | sums over folds and quantiles |
| `corncob` | likelihood, normal equations, summaries | the recurrence in `cc_sigma()` |
| `cqr_simplex` | the slopes' total | sums within a tie, over K |
| `da_tests` | the exact Wilcoxon tails, the fold change; `mean()`, `var()` now `stats.h`'s | medians |
| `decontam`, `fastancom`, `frame_inputs`, `norm_css` | all | |
| `deseq2` | deviances, posteriors, moments | |
| `dirmult_lm` | | all: over coefficients |
| `ebayes` | means, moments, the lowess windows, likelihood | the triangular solve, a fitted value |
| `edger`, `edger_disp` | all | |
| `edger_glm` | scores, information, deviances, the moments' sums over counts | Cholesky, linear predictors, leverages |
| `feature_lm` | norms, reflections, residual sums | back-substitution, R^-1, leverages |
| `feature_lmm` | cross-products, r^2, group means, the derivatives over groups | Cholesky, traces |
| `lefse`, `limma`, `linda`, `maaslin2` | all but | sqrt(diag((X'X)^-1)), fitted values, medians |
| `lmm_slopes` | cross-products, M, r^2, gradient, Kenward-Roger's sums over subjects | all q x q and p x p algebra |
| `linalg_glm` | the deviance (`la_sum()` is gone) | |
| `maaslin3` | totals, deviances, sums over samples and blocks | the rest |
| `metagenomeseq` | all sums over samples | unscaled variances; the delta method's 3 terms |
| `p_adjust` | BY's 1 + 1/2 + ... | |
| `phylo_structure` | the pairs' sums | the moments' formulas |
| `secom` | sums over samples; Pearson's r now `mi_cor()` | the distance correlation's formulas |
| `size_factors` | totals, TMM's weighted mean, geometric means | the median |
| `stats_sum` | all | |
| `titan`, `wilcox_dist` | all | |

`ext80.h`, `stats_acc.h`, `alloc_ldouble()`, `mi_sums_native()`,
`mi_sums_try()` and `la_sum()` are gone. R's glue had no long double. No file
is left out: nothing vendored has any.

**(c) What turned on the last bit:**

- **Constant features** (sd = 0, a permutation null without spread, LEfSe's
  "nearly constant"): kept by `mi_sum_div()`, as above.
- **A maximum found by whether a step gains** (`deseq2`'s dispersions, its
  shrunken fold changes and its Newton fallback; `lmm_slopes`' last Newton
  steps). Near the maximum the gain is below the rounding of the likelihood,
  so a step was accepted, halved or refused by chance, and the answer was
  right to 1e-7 or 1e-8 only. The last bit of the start then moved
  `deseq2()`'s dispersions by up to 7e-7. Now the whole Newton step is taken there,
  if the loss is no more than rounding's, until steps stop shrinking. With
  that, the old arithmetic and the new agree to 4e-12 (`deseq2()`) and 1e-13
  (random slopes), from 7e-7 and 1e-7. **This is a change of its own**, in
  NEWS.
- **MPD's exact moments** (`phylo_structure`): the variance of the distances
  was a difference of two nearly equal sums, in 80 bits. It is now a sum of
  squares about the mean (on a tree, by merging each node's count, mean and
  sum of squares), and keeps its digits in doubles.
- **Correlation of two pairs** is -1 or 1 exactly, in `mi_cor()`.
- TMM's reference and ranks, `BE_TIE`, `eb_wlowess()`'s windows and
  `bsel_worst()` had tolerances (or `fx_log2()`) already; nothing changed.
- `edger()`'s common dispersion and `limma`'s prior come from Brent's search
  without derivatives, which stops at edgeR's tolerance (1e-5): 3e-10 of
  movement. Left: to match edgeR means to stop where it stops.


## The x87's control word

Kept, for another reason than before. The core's doubles are in SSE's
registers on x86-64, so nothing of its own depends on the x87's precision. But
**MinGW's `exp()`, `pow()`, `expm1()` and an uninlined `sqrt()`** for the older
runtime (msvcrt) compute on the x87. Measured under Wine with a MinGW-w64
program, 200,000 arguments each, at 53 bits against 64: `exp()` differs in 9%
of them, `expm1()` in 9%, `pow()` in 74%, `sqrt()` in 0.02%; none of 19 others.
python.exe starts at 53, R at 64, and the pool's threads at the system's. So
`standalone.c` sets 64 for a call, and `parallel.c` gives the pool the
caller's, or Python and R, or one thread and two, would differ. Their
comments say this now. (UCRT's functions were not tried: no such compiler
here.)

On 32-bit x86 (R 3.6 for Windows) doubles themselves are the x87's, rounded
twice; `sum.h` passes its sums through memory there, and `test_sums()` passes
on x86-64 too with `-mfpmath=387`. The rest of the core's tests don't (96
checks, 91 before: they ask for bits, or for 2e-14). Results are not bit for
bit those of x86-64, as before, and that build isn't checked
(`R-CMD-check.yaml` says so).


## What moved in the R package

All 372 results of the regression probes, and 181 calls on simulated tables
(24, 60 and 120 samples of 80 to 150 features, three seeds; every method whose
kernel changed), before and after. No category, count, status or missing value
changed; numbers that are 0 but for rounding (a fitted value of 1e-17) are
other such numbers. No stored fixture needed regenerating: every one is compared with a
tolerance, and passes; `make_data.r` writes the Python fixtures again byte for
byte.

| Function | Largest change, relative to the value | relative to the column's largest |
|:--|:--|:--|
| `deseq2()`, `deseq2_lrt()` | dispersion 7e-7, p-value 4e-6 (1e-5 with `norm = 'iterate'`): the better maximum. The sums alone: 4e-12 (4e-10 with `'iterate'`; a likelihood ratio of 1e-6, 5e-8) | 6e-7; 5e-13 (1e-10) |
| random slopes (`da_lm()`, `alpha_lm()`) | 1e-7 in an estimate near 0, p-value 3e-8: the better minimum. The sums alone: 5e-13. In singular fits, the correlation with an effect whose SD is 1e-11: 1e-5 | 6e-9; 1e-14 |
| `corncob()` | the standard error of a dispersion that runs off to infinity (1.5e5): 2e-5; the feature's estimate and p-value 4e-10 | 4e-10 |
| `edger()`, `edger_lrt()`, `edger_exact()` | 4e-10 in the prior and p-values (edgeR's stopping); 6e-6 in a statistic of 8e-8 | 6e-10 |
| `metagenomeseq(shrink_zero = TRUE)` | 6e-10 in the prior; 1e-11 in the results | 6e-10 |
| `combat_seq()` | 6e-10 in a batch effect near 0 | 1e-10 |
| `limma()`, `limma_voom()`, `linda()`, `mmuphin()`, `maaslin2()`, `titan()` | 1e-12 to 4e-12 in values near 0 | 3e-14 |
| `da_lm()`, `alpha_lm()` (also a random intercept), `maaslin3()`, `fastancom()`, `metagenomeseq()`, `metagenomeseq_zig()`, `dirmult_lm()`, `secom_*()`, `combat()` | 4e-13 | 5e-14 |
| `anosim()`, `mpd_ses()`, `alpha_wilcoxon()`, `alpha_cor()`, `nodf_test()`, `stochasticity_ratio()`, `beta_partition_multi()`, `mantel_partial()`'s z | the last bit | |
| normalizations (TMM, RLE, GMPR, CSS, CLR, rCLR), `da_wilcoxon()`, `da_ttest()`, `lefse()`, `decontam()`, `ancom()`, `conqur()` | none | |


## Left, and open

- `umap_scale()`, `tsne.c`'s `scale_start()` and `coord_dist()` add in plain
  doubles, as do many kernels that never used long doubles (diversity
  metrics, ordinations). They are the same on every platform already.
- `edger()`'s common dispersion could be found by the derivative too, as
  `deseq2()`'s are; it would then differ from edgeR's by edgeR's own
  tolerance (1e-5 of a parameter; 1e-9 in the results). **Recommended: leave.**
  (Done, 2026-12-26: it differed between platforms by 5e-5. plans/edger.md, "The
  maxima themselves".)
- `R/` still calls R's `sum()` and `mean()` in some 600 places, whose last
  bit depends on the platform. They go as functions move into the core;
  `core_mean()` and the rest stand ready.
