# Results that their inputs do not determine

**Unfinished: paused by the owner on 2026-12-28.** Where it stopped, and the next steps, are the next section.

A survey, 2026-12-28, of every native function: which results hang on the last bit of
`exp()`, `log()` and the like, on the order in which a C library's `qsort()` leaves ties, or on
which of NA and NaN a machine's addition gives. **Nothing was mended**: the owner decides from
the list. The harness stays in the repository, and one command runs the survey again.
Three rounds of the same were found and mended one function at a time before
([maaslin3.md](maaslin3.md), "The random-effects fit"; [edger.md](edger.md), "The maxima
themselves"; [spiec_easi.md](spiec_easi.md)).

## Where this stopped

The survey under every perturbation but `clang` had run over all the calls below, and `collect.r` had made the
tables from it once. Every survey process was stopped; nothing was changed in any function. **Not done:**

1. `clang`, a variant added late, ran only over the families `embed`, `beta`, `taxa` and the study `missing` (all the same bits, but for NA
   against NaN in distances). The run over everything failed at once: the library's folder was reached by a link, which
   `perturb_load()` refuses. *This was the step in hand: the same run again, on the real folder.*
2. `run.sh`, the one command, was written and its list of work looked at, but **it was never run from start to end**: the pieces
   were run one by one, from copies of these scripts as they grew. `build.sh` has not been run whole since `clang` went into it. `where.r` was tidied after its last use
   with a study: try that form first.
3. Not classified: `hill_extrapolation()` (one call, 1.2e-9), and 44 calls of `philr()` whose warnings or messages differ. `predict_en()` is no fault: the
   first call says that it loads Matrix (mended in `perturb.r` since, not run again).
4. The kinds in `kinds.csv` are of three strengths. *Tried*: those of the table under "Tried". *Seen* in single
   calls with `where.r` or by printing both results: `diffusion_map()`, `neutral_model()`, `corncob()`, `deseq2()`, `metagenomeseq()`, `edger_exact()`, `phi_s()`, `dmm()`. *Read from the
   code or taken from the arguments only*: the others, among them `forward_select()`, `random_forest()`, `rpca_joint()`, `secom_dcor()`, `count_rollup()`, `rho_p()`. Not every call of a function was looked at.
5. `test_core` and the program's own cases ran perturbed (below); Python's fixtures did not. Neither Arm, Windows nor macOS was run.
6. Main is still to be merged into the branch (at the start they were the same).

**The owner's new direction** is to look at the results of `exp()`, `log()`, `pow()`, `lgamma()` and the like themselves, not at mieco's functions one by one. What is here for that: `perturb.syms`
is the list of the maths functions that mieco calls, `fixed_math.h` already has `exp`, `log`, `log2`, `powf`, `hypot`, `atan2` and the sine and cosine of a turn with the same bits everywhere, and the `ties`
and `fma` columns, with nothing in them but NA against NaN, say that `qsort()` and contraction are not a source beside them.

## In short, so far

- 291,196 calls of all 291 native functions and six `predict()` methods: **199 clean** (nothing above 1e-12), **8 steady** (nothing above 1e-9), **90 that move**. Of the 90, 37 (distances, and `count_rollup()`)
  only in which of NA and NaN they give, 15 only with a `pseudocount` of 3e9 or 1e12 or the like, and `predict_en()` not at all.
- **On ordinary data** (the example study and 30 random ones) five or so move, and three of them often: `conqur()` 18 of 31, `conqur_tune()` 20, `coda_lasso()` 18; `corncob()` 3, `edger()` 2, `coda_lasso_pairwise()` 2.
  The rest need ties, few features, groups of zeros, or designs whose columns say the same.
- **Few causes, many functions**: five small changes, tried in a scratch copy, ended most of the moves of 14 functions ("Tried", below).
- `fma` moves nothing but NA against NaN: `mieco_core.h`'s pragma holds. `ties` moves nothing.
- Mode 0 of the harness gives all 137,934 stored outcomes, so what moves is the perturbation.

## The harness (`data-raw/perturb/`)

| File | |
|:--|:--|
| `perturb.c`, `perturb.syms` | the maths library with its last bits moved, and the functions that it stands before |
| `build.sh <dir>` | builds the R package linked to it, and four other builds of the C code; changes nothing in the repository or in a normal build |
| `run.sh <dir>` | **the survey: builds, runs everything, writes the tables** (not yet run whole) |
| `stored.r`, `study.r`, `calls.py`, `predict.r`, `figures.r` | the calls (below) |
| `where.r` | of one call: the one `exp()` or `log()` whose last bit moves it, its argument, and the C functions that it was called from |
| `collect.r`, `kinds.csv` | the tables: `kinds.csv` (kinds, places and notes) is written by hand, `survey.csv` and `moved.rds` are the results; `collect.r` says what changed since the last run, and writes the table below |

    sh data-raw/perturb/run.sh /tmp/perturb                 # all of it, then: git diff data-raw/perturb/survey.csv
    Rscript data-raw/perturb/where.r /tmp/perturb hash1 1e-6 stored da_models 1808
    Rscript data-raw/perturb/where.r /tmp/perturb up 1e-6 study random22 conqur
    cmake -B build -DMIECO_PERTURB=ON && cmake --build build && MIECO_PERTURB=7 build/test_core

It needs x86-64 Linux with GNU's linker (`-Wl,--wrap`), and Clang for one of the builds. The R
library is made by R's own per-user Makevars (`R_MAKEVARS_USER`), so `src/Makevars` knows
nothing of it; CMake's option `MIECO_PERTURB` is off.

**The perturbations.** One R process runs every call plainly and then under each, and compares the
two results number by number.

| | |
|:--|:--|
| `hash1` to `hash4` | the last bit of each result up in a quarter of the calls, down in another, by a hash of function and argument |
| `up`, `down` | up, or down, in every call |
| `near` | the other neighbour of the true value, only where that is more than 0.375 units of the last place from the nearest double: what a good library may give. **What moves here is what real platforms will show** |
| `ties` | `qsort()` leaves ties in the opposite order |
| `fma` | GCC with `-march=haswell -ffp-contract=fast` |
| `clang` | the same C by Clang 18: other registers, other order of operands |
| `x87` | `-mfpmath=387` at the precision of a double: its additions give NA for NA + NaN and for NaN + NA, where SSE's (and Arm's) give the first. Only which of the two is missing counts: the x87 keeps `float` arithmetic in double |
| `again` | nothing: the same call twice |
| `contract` | GCC with fused multiply-add *and without* `mieco_core.h`'s pragma against it: other last bits of the arithmetic itself. No platform does this now; what moves here would move if two inputs differed by a last bit |

Moved are `exp exp2 expm1 log log2 log10 log1p sin cos tan asin atan atan2 sinh cosh asinh atanh
cbrt lgamma pow hypot` and `sincos`, all that the package calls of the maths library but what IEEE 754
rounds one way (`sqrt`, `floor`, `fmod`, ...); `build.sh` stops if a new one appears. What
every library gets right never moves: 0, Inf, and a true value within 1/16 of a unit of a double
(`exp(0)`, `log(1)`, `pow(x, 1)`, `log10(1000)`). `fixed_math.h`'s functions are mieco's own and
don't move, which is why `tsne()` and `umap()` are clean here.

**A move** is a difference over the largest number of its vector (over 1, if all are below 1e-9). A call *moves*
if a number does by over 1e-9, or if anything else differs: an error, warning or message; length, names or order;
an integer, a logical value or text; a number in place of a missing one; NA in place of NaN.

## The calls

- The stored outcomes of the thin functions, `tests/full/expected/native_*.rds`: 137,934 calls; and the same calls with their tables of counts, distances and values drawn again (`MIECO_REDRAW=1`).
- One call of every function (`data-raw/bindings/calls.py`) on 55 studies: the example, 30 random, and the rest with a fault each.
- `predict()`: 700 stored calls. Figures: the 1,899 stored in `plot_marks.rds`. Three move, all `plot_network()` of `assoc_network_diff()`: the legend's alignment is one number or two equal ones, as `cos()` of a right angle is or isn't the same twice. Nothing shows.
- `test_core` in every mode: one check fails, in modes 1 to 4 and 6: `metagenomeseq(shrink_zero = TRUE, norm = "tmm", split = )`, by 1e-8 in 19,000. The program's 7,160 checks, in modes 0, 1, 5 and 7: none fails.

**Added**, as the stored calls have few of them (`STUDIES` in `study.r`): features that are the same (`twins`) or in proportion
(`multiple`), features that never change, among them all-zero ones (`constant`), pairs of samples that are the same (`samples`) or in
proportion (`deeper`), a table that is one number (`flat`), counts of 0, 1 and 2 (`few`), presence only (`present`), counts of 1e-12 and
times 1000 (`small`, `large`), a table with NA and NaN and metadata with both (`missing`), empty samples and an empty feature (`empty`), features in one
group only (`separate`), covariates that are all the same variable (`aliased`), nearly so (`nearly`) or constant (`constvar`), a group of one (`single`), 6 samples (`tiny`),
covariates with ties (`tied`), `pseudocount` = 1e-290 and 1e12, `tol` = 1e-2 and 1e-15, `max_iters` = 3; and 30 random studies of 6 to 12 subjects and
10 to 30 genera, which say how often *ordinary* data move.

## The kinds, and what a mend would be

(a) an iteration or search that stops at a tolerance; (b) a tie, or a comparison of nearly equal numbers; (c) input with no
proper answer that is given numbers; (d) NA against NaN; (e) an objective with several optima; (f) ill-conditioning that is
inherent; (g) something else. No move was put down to (e) or (g) so far. (`tsne()`, `umap()` and `largevis()` end in another layout under `contract`, which no platform does.)

"Tried" below: the change was made in a scratch copy, which was thrown away, and the calls that moved were run again. They say
that the cause is the right one, not that the change is the right mend: none was held against references or the tests.

**Tried** (seven perturbations; the stored calls that had moved, and those that still did):

| Cause | The change tried | Moved before, still |
|:--|:--|:--|
| `lowess()`'s robustness weights where every residual is a rounding error (few features): `lowess.c:162` compares the median residual with the mean residual only | one line: stop also at 1e-12 of the largest y | `edger()` 178, 18 (those that still did and were looked at: aliased designs, dates); `limma_voom()` 2, 0; `limma()` 4, 0 (this or the next) |
| Ranks and "is it constant" of normalized values that are equal but for rounding | `normalize()` rounds its values to 43 bits: a few lines | `da_wilcoxon()` 58, 0; `cross_assoc()` 8, 0; `halla()` 8, 0; `assoc_pearson()` 1, 0 |
| `conqur()`: a level of `taus` equal to 1 - pi, or between two levels | 1e-10 of slack in three comparisons, `batch_conqur.c:324`, `:338`, `:340`, `:344` | `conqur()` 19, 4; `conqur_tune()` 23, 0; random studies 18 and 20, 0 and 0 |
| `coda_lasso()`: a cost that rises by rounding ends the fit, or a move that gains only rounding is taken | 1e-11 of slack in four comparisons, `coda_lasso.c:450`, `:610`, `:695`, `:725` (and the first lambda exact, `call_lasso.c:271`, which alone did nothing) | 166, 5; random studies 18, 5 |
| Ties of the same number computed two ways, in single places | slack in `pam.c:159`, `:266`; `lda.c:516`; the quantiles of `ancombc.c` | `enterotype()` 23, 0; `capda()` 1, 0; `ancombc()` 12, 1; `ancombc2()` 6, 1 |

Tried without success: `deseq2.c:260` with a tolerance a million times smaller, and Newton's method in its place. Neither is the mend.

**Not tried**, by kind:

- (c) `edger()` and `edger_lrt()` fit designs of less than full rank, which `corncob()`, `deseq2()`, `dirmult_lm()` and `rademu()` refuse in words: the same check in `call_edger.c`, a few lines. It changes what a user gets from such a call.
- (c) `corncob()`: a group without overdispersion has no finite coefficient for phi (-36.6 with a standard error of 4.6 million is reported): a flag and `NaN`, as for separated features and in `maaslin3()`. The size of that round.
- (c) A variance that is 0 but for rounding (`ebayes.c:190` asks `== 0`): a threshold relative to the feature's own size. One change for `limma()`, `metagenomeseq()`, `edger_exact()`, `edger_lrt()`.
- (c) `deseq2()`: a group whose counts are all 0 has an infinite fold change; what is reported is where the ridge and the floor on the means stop it.
- (c) `diffusion_map()` of a graph in several pieces, and features whose variance is 0 in `phi_s()`, `rho_p()`, `philr()`: a rule for each.
- (d) One rule for NA + NaN in the distances' sums, in `beta_div.c`: one place, some 36 functions.
- (f) A date as a covariate of `deseq2()` or `edger()`: centre the columns, as `lmm_condition()` does. A pseudocount of 1e12: nothing to mend.

## What else was seen

- `ancombc()` of a table whose counts are all equal gives W = -4e15 and p = 0 for the intercept: a standard error of 3e-16. On a table of presence only, the intercept's p went from 1.7e-27 to 0.99 with the last bit of one logarithm.
- `dmm()`'s warning that EM did not converge comes or not by the last bit.
- Rarefying takes time in proportion to a sample's depth: tables with 1e8 reads and more in a sample took minutes.

## Every function

`near`: the calls that move under what a good library may do. An asterisk: moves under `contract`, by the arithmetic's own last bits (a
distance that is a last bit off, given to `pcoa()`, does that too). The same table, with every column, is
`data-raw/perturb/survey.csv`; every call that moved, with the part of its result, `data-raw/perturb/moved.rds`.

<!-- BEGIN survey -->

| Function | Kind | Calls that move | Under `near` | Worst | Other than numbers (calls) | Where it is decided | What |
|:--|:--|--:|--:|--:|:--|:--|:--|
| `edger()` | bcf | 336 of 2990 | 150 | 1.8e+06 | choice 5, gone 17 | lowess.c:162: the robustness weights of residuals that are all rounding errors; designs of less than full rank are fitted (call_edger.c:62 doesn't ask) | up to some 7 features: average_ql from 4.5 to 1. Aliased columns: s2_prior by 1.8e6 of itself. A date as a covariate: 1e-8 |
| `halla()` | bc | 15 of 1620 | 14 | 2.4e+01 | shape 2, choice 4 | ranks after `norm`: values equal but for rounding are tied or not (stats_order.c:169, rank_tests.c:62) | and a feature that `norm` makes constant but for rounding; the tree, the blocks and q follow |
| `conqur_tune()` | bf | 71 of 956 | 62 | 1.4e+01 | said 2, choice 45 | as conqur(); then call_batch.c:625, :648 choose by R squared | the strategy or the reference batch chosen is another |
| `ancombc()` | bcf | 21 of 2855 | 2 | 6.6e+00 | choice 3 | ancombc.c:443 to :470 and :579, :580 (beta < quantile, where the quantile is one of the betas) | few features, or many alike: the bias jumps by 0.02 to 0.2. And: every count equal, W = -4e15; a covariate nearly another |
| `varpart()` | f | 2 of 1984 | 2 | 6.0e+00 |  | normalize.c:119 | only a pseudocount of 3e9 beside counts: shares of a variance that is 1e-16 |
| `varpart_hierarchical()` | f | 2 of 2622 | 2 | 6.0e+00 |  | normalize.c:119 | only a pseudocount of 3e9 beside counts: shares of a variance that is 1e-16 |
| `metagenomeseq()` | c | 14 of 2378 | 12 | 4.5e+00 | said 3, choice 4, gone 4 | ebayes.c:190 (a variance of 0 is told by == 0); linalg_glm.c, separated zeros | presence only, or counts all alike: variances of 1e-33. A feature that a group separates: 5e-8 of its standard error |
| `rpca_joint()` | bc | 4 of 579 | 4 | 3.9e+00 | choice 1, gone 1 | call_rpca.c:604: the test samples are taken by the order of the first axis | samples whose robust clr is the same tie; a table that is all one number has no axis |
| `diffusion_map()` | c | 32 of 916 | 26 | 2.3e+00 |  | diffusion_map.c:658: the c - 1 vectors of eigenvalue 1 | a graph in several pieces, or samples that are all the same: any rotation of the axes is right |
| `da_wilcoxon()` | b | 80 of 6134 | 36 | 2.2e+00 |  | ranks after `norm`: values equal but for rounding are tied or not (stats_order.c:169, rank_tests.c:62) | counts whose normalized values are the same number, computed two ways |
| `da_test()` | cbf | 41 of 3532 | 34 | 2.0e+00 | choice 6, gone 3 | the method's | test = edger, edger_lrt, deseq2, corncob, ancombc: see there |
| `edger_lrt()` | cf | 60 of 2672 | 46 | 2.0e+00 | choice 2, gone 3 | designs of less than full rank (call_edger.c:172 doesn't ask); ebayes.c:190 (a deviance of 0 but for rounding) | aliased columns: log fold changes of any size; a feature in proportion to the size factors: prior_df from Inf to 0.46; p where the likelihood ratio is 0 but for rounding: 4e-7 |
| `edger_exact()` | c | 5 of 2290 | 3 | 1.6e+00 | choice 1, gone 3 | edger_disp.c, the prior degrees of freedom; ebayes.c:190 | a feature in proportion to the size factors (norm = rle): deviance 0 or 1e-30, prior_df Inf or 0.46, and other features are rejected |
| `limma_voom()` | b | 6 of 3004 | 4 | 1.4e+00 | choice 4, gone 2 | lowess.c:162: the robustness weights of residuals that are all rounding errors | few features |
| `corncob()` | ca | 290 of 3179 | 192 | 1.3e+00 | choice 3, gone 3 | corncob.c:514 (stops at a predicted gain of `tol`) | a group without overdispersion: phi goes to 0, its coefficient to minus infinity, and what is reported (-36.6, standard error 4.6 million) is where the fit stopped. Ordinary data: 3 of 31 random studies, by 3e-5 |
| `assoc_pearson()` | c | 3 of 838 | 3 | 1.2e+00 |  | call_cross.c:339 (correlations of cross_assoc.c): constant is tested as exactly equal | a feature in proportion to the size factors (norm = rle): its correlations are of rounding errors, p from 0.27 to 0.83 |
| `cross_assoc()` | bc | 17 of 1912 | 14 | 1.2e+00 | choice 2 | ranks after `norm`: values equal but for rounding are tied or not (stats_order.c:169, rank_tests.c:62) | and a feature in proportion to the size factors: constant but for rounding, and correlated all the same |
| `coda_lasso()` | ab | 353 of 881 | 324 | 1.0e+00 | shape 1, choice 93 | coda_lasso.c:695, :725 (a cost that rises by rounding ends the fit), :450, :610; call_lasso.c:271 (the first lambda is exp(log(max))) | ordinary data: 18 of 31 random studies, a feature more or less at a lambda; with features that are the same, another selection |
| `enterotype()` | b | 31 of 276 | 0 | 1.0e+00 | shape 7, choice 31 | pam.c:266 and :159 | samples that are the same: which is the medoid, by which types are numbered; the partition stays |
| `conqur()` | bf | 64 of 1330 | 39 | 6.4e-01 |  | batch_conqur.c:338 (t <= 1 - pi), :324 (the nearest level), :340, :344 | a feature present in 1/2, 1/3, ... of a group's samples: 1 - pi is a level of `taus`. Ordinary data: 18 of 31 random studies |
| `phi_s()` | c | 11 of 704 | 5 | 5.0e-01 | said 1, gone 9 | proportionality.c:126 (den > 0) | the two features of `denominator` against each other: their sum's variance is 0 but for rounding |
| `maaslin3()` | cf | 9 of 4158 | 9 | 2.6e-01 | choice 3, gone 3 | maaslin3.c, m3_separated(): a rank by a tolerance; :233 | aliased or nearly aliased columns: flagged as separated or not. augment = FALSE and a separated feature: 9e-9 of a standard error |
| `ancombc2()` | bf | 13 of 3221 | 9 | 2.3e-01 | choice 2 | as ancombc() | the bias of a pseudocount of the sensitivity analysis; designs with aliased or nearly aliased columns |
| `capda()` | b | 1 of 1078 | 0 | 2.0e-01 | choice 1 | lda.c:516 (sk > top) | a left-out sample as near to one group as to the other: the class is a coin's |
| `secom_dcor()` | b | 1 of 866 | 0 | 2.0e-01 | shape 1, choice 1 | hclust.c, through `clust`: distances that tie but for rounding | the tree is hclust()'s, which goes by the last bit (open in plans/spiec_easi.md) |
| `coda_lasso_pairwise()` | cb | 14 of 881 | 7 | 1.4e-01 | shape 3, choice 2 | call_lasso.c:271, and the fits of coda_lasso_pairwise.c on folds in which log ratios are collinear | coefficients of 5e16 that cancel; the number of pairs selected |
| `secom_spearman()` | b | 3 of 886 | 3 | 1.3e-01 |  | call_assoc.c:592 (error[k] < error[at]); a correlation at a threshold of the grid, secom.c:564 | the cross-validated threshold: a flat stretch of the error |
| `elastic_net()` | cb | 19 of 925 | 9 | 1.1e-01 |  | call_lasso.c:271; coda_lasso.c:1081 (precision) | classes that the features separate: the last lambdas' cross-validated error; a feature more or less at the first lambda |
| `random_forest()` | b | 1 of 1170 | 0 | 1.0e-01 |  | random_forest.c:844 (current_proxy > best_proxy), criterion = "entropy" | two splits that are equally good: sums of p log p in another order |
| `neutral_model()` | cf | 10 of 686 | 4 | 3.4e-02 |  | neutral_model.c:148 (the minimum on a plateau), :204 (slopes by differences) | m at an end of its range, where the fit doesn't depend on it: m from 1.4e-12 to 4.4e-12, m_se by 2% |
| `spiec_easi_glasso()` | fc | 3 of 1213 | 3 | 2.5e-03 | said 2 | spiec_easi.c at lambda = 0 | lambda = 0 and collinear features: an error, or none |
| `spiec_easi_mb()` | f | 1 of 1221 | 1 | 1.3e-03 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `deseq2_lrt()` | cf | 65 of 3536 | 28 | 3.4e-04 |  | as deseq2() | as deseq2() |
| `deseq2()` | cf | 17 of 3628 | 10 | 3.0e-04 |  | deseq2.c:260 (beta_tol), :306 (no step gains) | all counts of a group 0: the fold change is where the fit stopped. A date as a covariate, not centred: normal equations of condition 1e17 |
| `limma()` | c | 9 of 3162 | 9 | 1.2e-04 | said 8 | ebayes.c:190 | a variance of 1e-33 in place of 0: only whether the warning is given |
| `da_ttest()` | f | 1 of 5168 | 1 | 1.1e-04 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `combat()` | f | 1 of 1027 | 1 | 8.7e-05 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `linda()` | f | 1 of 3024 | 1 | 8.1e-05 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `da_lm()` | f | 7 of 5830 | 7 | 5.8e-05 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `fastancom()` | f | 1 of 2728 | 1 | 5.6e-05 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `rho_p()` | c | 3 of 704 | 3 | 2.7e-05 | said 1, gone 1 | proportionality.c:122: 1 - 0 / 0 | features that never change: 0 / 0 is NaN, or 1e-32 / 1e-32 a number |
| `dmm()` | a | 9 of 215 | 5 | 7.3e-06 | said 4, choice 9 | dmm.c:664 (the likelihood's change against `tol`) | converged after 6 iterations or not after 50: the likelihood is flat to `tol` |
| `philr()` | cf | 46 of 1320 | 2 | 7.0e-06 | said 44 | philr.c:378 (the weights `anorm` of a feature that never changes: sqrt(1e-16)) | a coordinate of size 3e-5 that is right to 1e-5 of itself |
| `balance()` | f | 1 of 1278 | 1 | 4.1e-06 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `philr_distance()` | f | 1 of 902 | 1 | 2.0e-06 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `normalize()` | f | 1 of 1088 | 1 | 1.8e-06 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `aitchison()` | f | 7 of 150 | 3 | 1.5e-06 | said 6 | normalize.c:89 | a pseudocount of 1e12 beside counts; counts of 1e-290 (how many distances are warned of) |
| `alr()` | f | 1 of 658 | 1 | 1.3e-06 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `ilr()` | f | 1 of 754 | 1 | 1.0e-06 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `mmuphin()` | f | 1 of 817 | 1 | 2.1e-07 |  | normalize.c:89, :119: log(x + pseudocount) | only a pseudocount of 3e9 or 1e12 beside counts: the difference of two logarithms has 4 digits left |
| `forward_select()` | b | 2 of 838 | 0 | 1.2e-09 | choice 1 | call_varpart.c:1259: the next best variable, by adjusted R squared | two variables that say the same (x and 2 x): the first of two equals |
| `hill_extrapolation()` |  | 1 of 1420 | 1 | 1.2e-09 |  |  |  |
| `predict_en()` |  | 1 of 148 | 1 | 1.9e-14 | said 1 |  |  |
| `beta_div()` | d | 1 of 392 | 0 | 2.7e-15 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `soergel_gradient()` | d | 3 of 134 | 0 | 2.6e-15 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `robust_aitchison()` | d | 1 of 100 | 0 | 1.5e-15 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `cao()` | d | 3 of 100 | 0 | 8.2e-16 | said 3, missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two |
| `jensen()` | d | 3 of 102 | 0 | 7.3e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `minkowski()` | d | 3 of 158 | 0 | 7.2e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `jsd()` | d | 3 of 104 | 0 | 7.0e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `topsoe()` | d | 3 of 100 | 0 | 7.0e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `euclidean()` | d | 1 of 548 | 0 | 6.9e-16 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `generalized_unifrac()` | d | 1 of 168 | 0 | 6.9e-16 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `kulczynski()` | d | 3 of 186 | 0 | 6.7e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `lorentzian()` | d | 3 of 102 | 0 | 6.4e-16 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `bray()` | d | 1 of 396 | 0 | 5.0e-16 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `bhattacharyya()` | d | 1 of 104 | 0 | 2.2e-16 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `alt_gower()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `bray_gradient()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `canberra()` | d | 1 of 104 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `chisq_distance()` | d | 3 of 100 | - | 0.0e+00 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `chord()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `clark()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `count_rollup()` | d | 1 of 1498 | - | 0.0e+00 | missing 1 | the sums of a group's features | NA + NaN is the first of the two |
| `divergence()` | d | 1 of 218 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `gower()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `hellinger()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `horn()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `manhattan()` | d | 1 of 104 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `matusita()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `motyka()` | d | 3 of 102 | - | 0.0e+00 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `normalized_unifrac()` | d | 1 of 118 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `psym_chisq()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `soergel()` | d | 3 of 102 | - | 0.0e+00 | missing 3 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `squared_chisq()` | d | 1 of 106 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `squared_chord()` | d | 1 of 100 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `squared_euclidean()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `variance_adjusted_unifrac()` | d | 1 of 118 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `wave_hedges()` | d | 1 of 102 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |
| `weighted_unifrac()` | d | 1 of 136 | - | 0.0e+00 | missing 1 | beta_div.c, sums of a pair's terms | NA + NaN is the first of the two (of a table with both) |

**Steady** (8): some number moves by more than 1e-12 of its vector's size, none by more than 1e-9:

`combat_seq`, `alpha_lm`*, `metagenomeseq_zig`*, `pca`*, `backward_select`*, `alpha_clme`, `feast`, `hill_standardize`

**Clean** (199): no number moves by more than 1e-12, and nothing else differs:

`principal_response_curves`, `ctf`, `rpca_phylo`, `batch_correct`, `distance_decay`*, `rarefaction_curve`, `predict_coda`, `beta_div_rarefied`, `mirkat`*, `splsda`*, `maaslin2`*, `ord_biplot`, `secom_pearson`, `plsda`, `rpca`, `rda`, `diablo`*, `oplsda`, `alpha_div`, `hill`, `count_ord`, `dist_ord`*, `alpha_div_rarefied`, `variation_array`, `rademu`*, `alpha_ttest`, `mountford`, `envfit`, `cca`, `feature_assoc`, `capscale`*, `dbrda`*, `first_differences`, `alpha_test`, `species_pool_accumulation`, `assoc_network_diff`, `decontam`, `permanova`, `vlr`, `binomial_deviance`, `assoc_network_robustness`*, `heip`, `predict_pair`, `alpha_power`, `dirmult_lm`, `predict_splsda`, `alpha_cor`, `niche_breadth_test`, `lefse`*, `bray_balanced`, `assoc_rmt`*, `nmit`, `mantel_regression`*, `phylo_signal`*, `predict_diablo`, `pielou`, `alpha_kruskal`, `dist_test`, `mantel_correlogram`, `shannon`, `dirmult_ttest`, `size_factors`*, `hill_phylo`, `bwpd`, `simper`, `renyi`, `species_pool`, `shannon_phylo`, `niche_breadth`, `decontam_not`, `niche_breadth_community`, `ancombc_global`, `tsallis`, `alpha_wilcoxon`, `margalef`, `raup_crick`, `assoc_spearman`, `species_accumulation`, `assoc_network_compare`, `permdisp`, `ancombc_dunnett`, `ancombc_pairwise`, `log_ratio`, `replace_zeros`, `replace_zeros_gbm`, `replace_zeros_mult`, `assoc_network`, `abundance_classes`, `ace`, `ancom`, `ancombc_trend`, `anosim`, `assembly_processes`, `assoc_cohesion`*, `assoc_network_random`*, `assoc_network_vulnerability`, `assoc_pairs`, `berger`, `beta_mntd`, `beta_mpd`, `beta_nti`, `bioenv`, `brillouin`, `ca`, `chao1`, `chao_jaccard`, `chebyshev`, `coinertia`*, `core_abundance`, `core_features`, `core_occupancy`, `dca`, `diablo_tune`*, `dominance`, `dpcoa`, `dysbiosis_score`, `faith`, `feature_volatility`, `filter_features`, `first_distances`, `fisher`, `gini`, `goods_coverage`, `hamming`, `icamp`*, `indicator_species`*, `inv_simpson`, `isomap`, `jaccard`*, `jaccard_nestedness`, `jaccard_turnover`, `largevis`*, `lda`, `log_ratio_features`, `mahalanobis_distance`, `mantel`, `mantel_partial`, `mcintosh`, `mcintosh_evenness`, `mds`*, `menhinick`, `mntd`, `mntd_ses`, `morisita`, `mpd`, `mpd_ses`, `mrpp`, `nmds`*, `nodf`, `nodf_test`, `observed`, `ochiai`, `pacmap`*, `pairwise_letters`, `pcoa`*, `percentile_norm`, `permanova_power`, `phate`*, `predict_rf`, `procrustes`*, `procrustes_test`*, `prune_tree`, `qmp_rarefy`, `qmp_scale`, `rarefy`, `raup_crick_bray`, `raup_crick_null`, `read_tree`, `replace_zeros_bl`, `replace_zeros_czm`, `replace_zeros_sq`, `root_midpoint`, `shared_features`, `simpson`, `simpson_evenness`, `soergel_balanced`, `sorensen`, `sorensen_nestedness`, `sorensen_turnover`, `sourcetracker`, `sparcc`*, `splsda_tune`*, `squares`, `stochasticity_ratio`, `strong`, `structural_zeros`, `titan`*, `tsne`*, `umap`*, `unweighted_unifrac`, `valencia`, `vif`, `volatility`, `weighted_beta_mntd`, `weighted_beta_mpd`, `weighted_mntd`, `weighted_mpd`, `weighted_nodf`, `zero_pattern`

<!-- END survey -->
