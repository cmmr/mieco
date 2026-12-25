# R's descriptive statistics and tests, in the core

Part 4 of "What the core still takes from R" ([core_library.md](core_library.md)):
what mieco's R code calls from R's `base` and `stats` beyond distributions
and linear algebra. Built 2026-12-25; `src/core/stats.h` is the interface.


## The survey (2026-12-25, at 991ebfc)

Calls in the code of `R/` (not in comments), and what is read of the result.

| R's function | Calls | Arguments and results used | Where | In the core |
|:--|:--|:--|:--|:--|
| `sum()` | 478, in 140 files | doubles, whole numbers, logicals | everywhere | `mi_sum()` |
| `mean()` | 90, in 46 | one vector; `trim = 0.2` and `0.001` in `deseq2.r`; `na.rm` in `alpha_clme.r` | everywhere | `mi_mean()`, `mi_mean_trim()` |
| `colSums()`, `rowSums()`, `colMeans()`, `rowMeans()` | 72, 87, 47, 20 | matrices; `na.rm` in `power.r` | everywhere | `mi_col_sums()`, `mi_row_sums()` |
| `stats::sd()` | 19, in 17 | one vector, and through `apply()` | network, permutation and bootstrap summaries | `mi_sd()` |
| `stats::var()` | 5, in 4 | one vector | `coda_dendrogram`, `maaslin3`, `permdisp`, `power` | `mi_var()` |
| `stats::median()` | 12, in 10 | one vector; `na.rm` in `edger.r` | `lm_grid`, `maaslin3`, `titan`, ... | `mi_median()` |
| `stats::quantile()` | 11, in 8 | **type 7 alone**, `names = FALSE`, no missing values | `stochasticity_ratio`, `titan`, `assoc_rmt`, `dysbiosis_score`, `deseq2`, `coda_dendrogram`, `assoc_network`, `plot_tests` | `mi_quantile()` |
| `stats::mad()` | 1 | the default constant | `deseq2` | `mi_mad()` |
| `stats::bw.nrd0()` | 2 | | `linda`, `assoc_rmt` | `mi_bw_nrd0()` |
| `stats::weighted.mean()` | 2 | `na.rm = TRUE` | `coda_lasso` | `mi_weighted_mean()` |
| `scale()` | 7 | centre and scale, centre alone, or given values | `bioenv`, `da_design`, `batch_conqur`, embeddings | `mi_scale()` |
| `stats::cor()` | 3 | **Pearson alone**: a matrix (`assoc_cohesion`), two vectors (`coda_lasso`), a matrix with `use = "pairwise.complete.obs"` (`cross_assoc`'s heat map) | | `mi_cor_matrix()`, `mi_cor()`, `mi_cor_pairwise()` |
| `stats::cov()` | 1 | a matrix | `plot_overlays` | `mi_cov_matrix()` |
| `rank()` | 11, in 8 | average ranks; `ties.method = "first"` twice; no missing values | `mantel`, `cross_assoc`, `coda_lasso`, ... | `mi_rank()` |
| `order()` | 142, in 75 | one to four keys, `decreasing`, `na.last = TRUE` (`NA` once), `method = "radix"`; numbers, and strings in the C locale | everywhere | `mi_order()` |
| `tabulate()` | 81, in 49 | codes and `nbins` | everywhere | `mi_tabulate()` |
| `rowsum()` | 22, in 14 | groups by code, `reorder = TRUE` | | `mi_group_sums()` |
| `cumsum()` | 56, in 39 | doubles and counts | | `mi_cumsum()` |
| `findInterval()` | 16, in 11 | all three of its options | | `mi_find_interval()` |
| `stats::dist()` | 4 | Euclidean, no missing values | `abundance_heatmap`, `moran_i`, `plot_overlays` | `coord_dist()` (`mantel.c`): there already, the same bits |
| `stats::t.test()` | **1** | one sample, `alternative = "greater"`, the p-value | `splsda` (`splsda_choose_axes()`) | `mi_t_test()` |
| `phyper()` 2, `pbinom()` 2, `pcauchy()` 1, `dchisq()` 1 | 6 | part 1's list had missed them | `decontam`, `assoc_network_compare`, `mirkat`, `deseq2` | `mi_phyper()`, ... (`dist.h`) |
| `stats::density()` | 1 | drawn, not returned | `beta_partition`'s plot | not written: a stage "Plots" matter |
| `stats::approx()`, `splinefun(method = "monoH.FC")`, `poly()` | 1 each | | `deseq2`, `assoc_rmt`, `alpha_gam` | not written |

**Not called at all**, though earlier counts named some of them:
`wilcox.test()`, `cor.test()`, `kruskal.test()`, `fisher.test()`,
`TukeyHSD()`, `ptukey()`, `cmdscale()`, `bw.nrd()`. mieco's own tests have
kernels for the statistics (`da_tests.c`, `alpha_tests.c`, `rank_tests.c`)
and turn them into p-values in R (`da_wilcox_p()`, `da_ttest_values()`,
`signrank_p()`, `paired_t_values()`). So the tests here come in two layers:
from the statistics (`mi_t_test1()`, `mi_t_test2()`, `mi_ranksum_p()`,
`mi_signrank_p()`), which is what those R functions need when they move,
and from the values (`mi_t_test()`, `mi_wilcox_test()`,
`mi_kruskal_test()`, `mi_cor_test()`, `mi_fisher_p()`).


## The rule for sums

**Sums are compensated, in doubles** (the owner's decision of 2026-12-25;
[core_doubles.md](core_doubles.md)). R's `sum()`, `mean()`, `var()`,
`cor()`, `scale()`, `cumsum()`, `colSums()` add in long doubles, which have 64
bits on x86-64, 113 on Arm Linux and 53 on Arm Macs, so R's own results
differ in the last bit between these. The core's have the same bits on every
platform, and are at least as accurate as x86's: `src/core/sum.h`.
(As first built, the core emulated x86's 80 bits in integers, to have R's bits
everywhere. That is gone, with `ext80.h` and `stats_acc.h`.)

`rowsum()` is the exception: R adds in plain doubles there, and so does the
core.


## What was written, and from what

No code was ported, so `inst/COPYRIGHTS` and `DESCRIPTION` don't change.
R's source was not read: its help pages, and results on random data.

| File | From |
|:--|:--|
| `sum.h` | Neumaier (1974); Knuth, TAOCP volume 2, 4.2.2, theorem B; Dekker (1971) |
| `stats_sum.c` | the definitions; help pages |
| `stats_order.c` | Hyndman & Fan (1996); Silverman (1986); help pages |
| `stats_tests.c` | Welch (1947), Hollander & Wolfe (1973), Kruskal & Wallis (1952), Kendall (1970), Pratt (1959); help pages |
| `dist_finite.c` | A&S 26.5.24; Andrews (1976), theorem 3.1; Kendall (1938) |


## Agreement with R 4.3.3

`tests/full/validation/test-core_stats.r`: about 6,000 random vectors of
seven kinds (huge, tiny, tied, skewed, far from 0, ...), 1,500 pairs of
samples for the tests, 20,000 arguments for the distributions.

| Function | Difference |
|:--|:--|
| `median`, `mad`, `quantile`, `rank`, `order`, `tabulate`, `rowsum`, `findInterval` | **none, in any bit** |
| sums, means, `cumsum`, `weighted.mean`, column and row sums and means | the last bit, in 1 of 1,000 vectors (R's rounding: the core's are the exact ones); 1e-15 where a sum cancels |
| `var`, `sd` | 4e-16, in 1 of 5 |
| `cov`, `cor` (all three forms, and Spearman's) | 3e-16 of the standard deviations' product, or of 1. Of two pairs, the core's r is -1 or 1 exactly; R's can be off by 1e-11 |
| `scale` | the rounding of the mean, over the standard deviation |
| the statistics W, V and Kendall's T | none, in any bit; Kendall's z, 4e-16 |
| the statistics t (all three), H, Spearman's S | 2e-15 (t from a correlation, 2e-14) |
| `bw.nrd0` | 1 unit in the last place for 10 of 20,000 sizes (n^-0.2 is rounded correctly here; C's `pow()` nearly always) |
| `mean(trim = )` | the last bit or two of the largest value, in 1 of 1,000: R adds in the order its partial sort leaves |
| Welch's degrees of freedom | the last bits |
| t, Wilcoxon's, Kruskal-Wallis, Pearson's, Spearman's p-values | 2e-14 |
| Kendall's p-value | 6e-14 |
| `fisher.test()`'s p-value | 2.7e-13, all of it R's: against exact fractions on 400 tables, the core is within 7e-16 |
| t intervals | 5e-12 where an end is near 0; else 1e-14 |
| `phyper`, `dhyper`, `pbinom` | 1.4e-12 (R's: `phyper(3168, 3186, 1, 3169, lower.tail = FALSE)` is 18/3187 = 0.00564794477565, which the core has to the last digit) |
| `dchisq`, `pwilcox`, `pcauchy` | 8e-13, 2e-14, 4e-16 |

Where the answers differ by design:

- **Kruskal-Wallis's ties.** `kruskal.test()` ranks values by exact equality
  but counts its ties among values equal to 15 digits, so 0.3 + 0.5 beside
  0.8 makes its H wrong by a fraction of a percent. The core counts what it
  ranks, as `alpha_kruskal()` does.
- **Spearman's exact p-value** from 10 to 1,290 pairs without ties is an
  Edgeworth series in R (algorithm AS 89, whose code is not on the list of
  licences). The core has the exact distribution below 10 pairs, as R, and
  from there the t approximation, R's `exact = FALSE`. No function of
  mieco's uses either.
- **Wilcoxon's exact p-value given ties** (R from 4.6 on, and mieco's tests):
  `exact = MI_EXACT_ANY`; `MI_EXACT_UNTIED` is what R before 4.6 did. The
  first agrees with `alpha_wilcoxon()` to 1e-12.
- **Not offered:** `wilcox.test()`'s interval and estimate (`alpha_tests.c`
  has them), `fisher.test()`'s odds ratio and interval, larger tables,
  quantile types other than 7. Nothing uses them.


## What uses it

`R/core_stats.r`: `core_mean()`, `core_sd()`, `core_median()`,
`core_quantile()`, `core_col_means()`, `core_col_sds()`, in place of R's in:

- `perm_z()`, the z-score of every permutation test (`mieco_test.r`);
- `nodf_summary()` (`nestedness.r`), `beta_partition_multi()`,
  `assoc_network_random()`;
- `dysbiosis_score()` and `stochasticity_ratio()`'s bootstrap table.

**Compared before and after** (the old R code and the new in one session):
identical, every bit, while the core's sums were x86's (6,265 comparisons).
With compensated sums they differ from R's in the last bit at most (2e-16
seen).

**What would move by a last digit,** and was left at first (it is switched
now: the next section): `splsda_choose_axes()`'s
t test (1e-14 in a p-value that is compared with `alpha`); the p-values of
`da_wilcox_p()`, `da_ttest_values()`, `signrank_p()`, `paired_t_values()`
(2e-14); `linda()` and the Gaussian unfolding of `assoc_rmt()` through
`bw.nrd0()` (none seen here); `deseq2()`'s trimmed means; `decontam()`'s and
`assoc_network_compare()`'s p-values (1e-12, where the core is right).


## The rest, switched (2026-12-25)

The owner's decision: the core's own arithmetic is the definition, so R's
code takes it everywhere the core has the function, and results move in the
last digits. `R/core_stats.r` has the stand-ins, with the shape of R's results
(names, dims, recycling) and no warnings: `core_pt()`, `core_qf()` and so on
for every distribution used, `core_p_adjust()`, `core_t_tests()` (many tests,
from their summaries), and the statistics. `R/linalg.r` has the linear algebra
([core_linalg.md](core_linalg.md), "The rest, switched").

| R's | Calls | Where | Now |
|:--|:--|:--|:--|
| `pt()`, `qt()`, `pf()`, `qf()`, `pchisq()`, `qchisq()`, `pnorm()`, `qnorm()` | 114 | 34 files: every p-value and interval made in R | `core_pt()`, ... |
| `plogis()`, `dnorm()`, `dchisq()`, `pbeta()`, `pbinom()`, `phyper()`, `pcauchy()`, `trigamma()` | 15 | `coda_lasso`, `elastic_net`, `deseq2`, `neutral_model`, `maaslin3`, `decontam`, `assoc_network_compare`, `mirkat` | the same |
| `p.adjust()` | 24 | 19 files | `core_p_adjust()`: the same bits |
| the t tests' formulas | 2 | `da_ttest_values()`, `paired_t_values()` | `core_t_tests()` (`mi_t_test1()`, `mi_t_test2()`) |
| `t.test()` | 1 | `splsda_choose_axes()` | `core_t_greater()` |
| `sd()`, `var()`, `mad()`, `median()`, `quantile()`, `bw.nrd0()`, `weighted.mean()`, `mean(trim = )`, `cor()`, `cov()` | 37 | 26 files | `core_sd()`, ... |
| `scale()` | 5 | `bioenv`, `da_design`, `largevis`, `pacmap`, `umap` | `core_scale()` |
| `dist()` | 1 | `moran_i` | `C_coord_dist()`, the same bits |
| `pchisq(ncp = 0)` | 1 | `mirkat`'s Liu method | the central one: the noncentral branch could not be reached |

**In C:** `da_tests.c` has no variance, median or quantile of its own.

**Not switched:**

- `cross_assoc.r`, `coda_dendrogram.r`, `icamp.r`, `abundance_heatmap.r`: another
  task had them. `cross_assoc.r` has `qr()`, `cor(use = "pairwise")`,
  `p.adjust()`, `pnorm()` and `pt()`, `coda_dendrogram.r` `var()` and
  `quantile()`: all have a stand-in here.
- The noncentral `pt()` and `pf()` of `power_analytic()`, which another task
  writes, and the `uniroot()` around them.
- `approx()` (`deseq2`'s prior), `splinefun()` (`assoc_rmt()`), `density()`
  and `dist()` in plots: not in the core, or drawn only. `scale()` with given
  centres in `conqur()`: a subtraction and a division.
- `sum()`, `mean()`, `colSums()`, `%*%` and the like (some 600 calls).

### What moved

All 372 results of the regression probes, and 1,140 calls on simulated tables
(24, 60 and 120 samples of 40 to 150 features): 80 functions differ, none in
a decision, a count, a missing value, a name or a type. The largest change,
relative to the largest value of its column:

| Function | Change | Why, above 1e-10 |
|:--|:--|:--|
| `ancombc()`, `ancombc2()` | 4e-8 (p-values, 4e-6 of the value) | the EM's Nelder-Mead stops at 1e-8 (core_linalg.md) |
| `ancombc_global()`, `_pairwise()`, `_dunnett()`, `_trend()` | 3e-9 | the same |
| `metagenomeseq(shrink_zero = TRUE)` | 3e-9 in the prior, 2e-11 in p-values | logistic coefficients of separated features (about 20, weights near 0) are determined to 1e-12 of themselves or worse: `glm.fit()` moves as much when its design's last bits do |
| `edger_lrt()` | 3e-10 | a likelihood ratio is a small difference of deviances; dispersions move by 5e-15 |
| `deseq2_lrt()` | 2e-11 | the same |
| `neutral_model()` | 6e-12 (the standard error of m) | a derivative by differences |
| `edger_exact()` | 5e-12 | |
| `alpha_lm()`, `backward_select()` | 3e-12 | R^2 of values whose mean is 100 of their standard deviations |
| `coinertia()`, `deseq2()`, `limma()`, `limma_voom()`, `maaslin2()`, `maaslin3()`, `metagenomeseq_zig()`, `mirkat()`, `alpha_ttest()` | 2e-13 | |
| `fastancom()`, `da_lm()`, `mmuphin()`, `linda()`, `combat()`, `dirmult_lm()`, `da_ttest()`, `da_test()`, `edger()`, `corncob()`, `rademu()`, `lefse()`, `alpha_power()`, `phate()`, `procrustes()`, `alpha_kruskal()`, `alpha_cor()`, `permdisp()`, `secom_*()`, `decontam()`, and the rest | 8e-15 | |

A value near 0 can move by more of itself: an F of 1.6e-6 by 4e-9, a
likelihood ratio of 2.6e-4 by 4e-8. (A Procrustes fit of a configuration to
itself has residuals of 1e-17, which are others.)

**Which is right?** Against 40-digit values of 4,000 random arguments, the
upper tails of chi-squared, t and F are within 5e-15, 2e-14 and 4e-15 in the
core, 1.2e-14, 5e-14 and 4e-14 in R.

**Speed**, 200 samples of 2,000 features, one thread, 54 calls: as before
(ratios 0.8 to 1.2) but for `neutral_model()` (0.06 s to 0.16 s: `pbeta()`),
`coinertia()` (0.26 to 0.43 s: `svd()` of 200 x 2,000), `da_lm()` (17 to 29
ms), `limma()` (16 to 25 ms), `decontam()` (11 to 15 ms) and `da_ttest()`
(13 to 17 ms), where 2,000 to 8,000 quantiles or tails of t are a good part of
the work. `da_lm()` with a random intercept and `maaslin2()` are at 1.23 (12
and 3 ms), `secom_pearson()` at 1.21 (0.63 to 0.77 s).


## Found on the way, not fixed

1. **The x87 in Python on Windows has 53 bits on the main thread and 64 in
   the pool's.** Fixed: a guarded call sets 64 (`standalone.c`;
   core_doubles.md says what still depends on it).
2. **`da_tests.c`'s `r_var()` was not `var()`'s bits.** It is `mi_var()` now.
3. **`da_tests.c`'s `quantile7()` had a tolerance R's type 7 has not**: at
   positions within rounding of a whole number it took the value there,
   and differed from `quantile()` by a last bit (2 in 100 of such). Fixed: it
   is `mi_quantile()` now.
4. **Five more kernels have a type 7 quantile of their own**: `linda.c`,
   `niche_breadth.c`, `norm_css.c` and `secom.c`, with `mi_quantile()`'s
   arithmetic, and `ebayes.c`, with a tolerance as in 3 (limma's trend knots).
   Not merged: no result of the first four would change.
5. **`splsda_choose_axes()` could stop** with `t.test()`'s "data are
   essentially constant", for repeats whose errors differ by the same amount
   but for rounding. Fixed with the switch.
6. **`deseq2()`'s independent filtering can stop** with "subscript out of
   bounds": in `deseq2_filter()`, `which(rej > thr)[[1]]` where no number of
   rejections passes the threshold (seen on 200 simulated samples of 2,000
   features, before and after the switch). Not fixed.


## Left, and open

- `stats::density()`, with the plots; `approx()`, `splinefun()`, `poly()`,
  one use each: with the functions that need them.
- The five quantiles above: whoever next has those files. **Recommended.**
- `cross_assoc.r` and `coda_dendrogram.r`, as above: an hour's work, when the
  clustering task has let go of them. **Recommended.**
