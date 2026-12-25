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


## The rule for sums (proposed, and built)

**The core adds as R does on x86, on every platform.** R's `sum()`,
`mean()`, `var()`, `cor()`, `scale()`, `cumsum()`, `colSums()` add in long
doubles. Those have a significand of 64 bits on x86-64 (Linux, Windows,
Intel Macs), 113 on Arm Linux, and 53, a plain double's, on Arm Macs and
Windows on Arm. R's own results therefore differ in the last bit between
these, and so would a core that used C's `long double`.

`src/core/ext80.h` does x86's arithmetic (add, subtract, multiply, divide,
square root: 64 bits, nearest, ties to even) in integers. `stats_sum.c` has
each loop once, compiled for the processor's own long doubles and for
these, and takes the first only where it finds, at each call, that they have
the 64 bits. So:

- on x86, R's bits and R's speed;
- elsewhere, the same results at 5 to 10 times the time (10 ns a value for
  a sum, 30 for a mean), which for vectors of permutations and samples is
  nothing;
- R on an Arm Mac: mieco's functions that have moved give x86's result,
  which may differ from that R's own `mean()` or `sd()` in the last bit.

The README's rule for the embeddings (plain doubles) stands beside it: they
add far more numbers, in loops of their own, and have no R result to match.
**Recommendation:** new code that must match R uses `stats.h`; code whose
result feeds an iteration that amplifies the last bit may use either, since
both are now the same everywhere; `long double` itself in new code is out.

`rowsum()` is the exception: R adds in plain doubles there, and so does the
core.


## What was written, and from what

No code was ported, so `inst/COPYRIGHTS` and `DESCRIPTION` don't change.
R's source was not read: its help pages, and results on random data. Where a
result is rounded (which means are kept in 64 bits, where a root is taken)
isn't documented; it was found by comparing a dozen possible orders with R's
bits. The build tier's file passes with R 3.6.3, 4.3.3 and 4.5.2 alike, so
none of this has changed between them.

| File | From |
|:--|:--|
| `ext80.h` | IEEE 754's definition of rounding. Checked against the x87 on 30 million random operands of each operation: the same bits |
| `stats_sum.c`, `stats_acc.h` | the definitions; help pages |
| `stats_order.c` | Hyndman & Fan (1996); Silverman (1986); help pages |
| `stats_tests.c` | Welch (1947), Hollander & Wolfe (1973), Kruskal & Wallis (1952), Kendall (1970), Pratt (1959); help pages |
| `dist_finite.c` | A&S 26.5.24; Andrews (1976), theorem 3.1; Kendall (1938) |


## Agreement with R 4.3.3

`tests/full/validation/test-core_stats.r`: about 6,000 random vectors of
seven kinds (huge, tiny, tied, skewed, far from 0, ...), 1,500 pairs of
samples for the tests, 20,000 arguments for the distributions.

| Function | Difference |
|:--|:--|
| sums, means, `var`, `sd`, `cov`, `cor` (all three forms, and Kendall's and Spearman's), `cumsum`, `weighted.mean`, `scale`, `median`, `mad`, `quantile`, `rank`, `order`, `tabulate`, `rowsum`, `findInterval`, `dist` | **none, in any bit** |
| the statistics t (all three), W, V, H, Spearman's S, Kendall's T | none, in any bit; Kendall's z, 4e-16 |
| `bw.nrd0` | 1 unit in the last place for 10 of 20,000 sizes (n^-0.2 is rounded correctly here; C's `pow()` nearly always) |
| `mean(trim = )` | the last bit or two of the largest value, in 1 of 1,000: R adds in the order its partial sort leaves |
| Welch's degrees of freedom | the last bit, in 1 of 500 (the same reason: fourth powers) |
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
3,000 random sets of permuted values each for `perm_z()` and
`nodf_summary()`, and 25 to 160 calls of each exported function on random
tables, 6,265 comparisons in all: identical, every bit. The build tier
passes unchanged.

**What else could move, unchanged:** every other call in the table to a
function whose difference is "none".

**What would move by a last digit,** and was left: `splsda_choose_axes()`'s
t test (1e-14 in a p-value that is compared with `alpha`); the p-values of
`da_wilcox_p()`, `da_ttest_values()`, `signrank_p()`, `paired_t_values()`
(2e-14); `linda()` and the Gaussian unfolding of `assoc_rmt()` through
`bw.nrd0()` (none seen here); `deseq2()`'s trimmed means; `decontam()`'s and
`assoc_network_compare()`'s p-values (1e-12, where the core is right).


## Found on the way, not fixed

1. **Long doubles in Python on Windows have 53 bits on the main thread and
   64 in the pool's.** Windows starts a program with the x87 at 53 bits, and
   only MinGW's own start-up code, or its `pthread_create()`, sets 64. A
   program built with Microsoft's compiler (python.exe) that loads the
   core's DLL has neither on its main thread. Seen under Wine, with a
   MinGW-w64 DLL in a program without MinGW's start-up: control word 0x27f,
   `1 + 2^-63 == 1` on the main thread and not in a pthread. The 36 kernels
   with `long double` can then give other last bits there than in R, and
   others again with `cpus = 1` than with more. `stats.h` is not affected
   (it asks). Remedy: set the control word (`_fpreset()`) where a guarded
   call begins (`mi_begin()`), or, better in the long run, `ext80.h`.
2. **`da_tests.c`'s `r_var()` is not `var()`'s bits**: it multiplies in
   doubles, where R does in long doubles, and differs in the last bit for
   one vector in four. Its header says "by R's own algorithms".
   `mi_var()` is the same bits. `da_ttest()` and `alpha_ttest()` would move
   by 1e-16.
3. **`da_tests.c`'s `quantile7()` has a tolerance R's type 7 has not**: at
   positions within rounding of a whole number it takes the value there,
   and differs from `quantile()` by a last bit (2 in 100 of such). Only
   the generalized fold change uses it.


## Left, and open

- `stats::density()`, with the plots; `approx()`, `splinefun()`, `poly()`,
  one use each: with the functions that need them.
- The two fixes above (2 and 3), and `da_tests.c`'s copies of `mean()`,
  `var()`, `median()` and `quantile()` giving way to `stats.h`: for whoever
  next has that file. **Recommended**, with NEWS.
- **Decision for the owner:** the rule for sums. The alternative is to let R's
  own arithmetic stand on each platform; then results from Python on an Arm
  Mac and on x86 differ in the last bit. Recommended: as built.
- Characters in `mi_order()` are in the C locale's order. `order()` and
  `sort()` without `method = "radix"` use the session's locale for strings,
  which the core won't know: those calls (few) should get
  `method = "radix"` before they move.
