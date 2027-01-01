# Results that their inputs do not determine

A survey (2026-12-28) of every native function: which results hang on the last bit of
`exp()`, `log()` and the like, on the order in which a C library's `qsort()` leaves ties, or on
which of NA and NaN a machine's addition gives; and what was mended after it (2026-12-29, next section).
What it is not: a way to the same bits everywhere, which the owner decided against
([core_math.md](core_math.md), "Not pursued"). What it is for: a result is the optimum, a determined
choice, or "no answer", and so the same on every platform to a stated tolerance.
Three rounds of the same had been mended one function at a time before
([maaslin3.md](maaslin3.md), "The random-effects fit"; [edger.md](edger.md), "The maxima
themselves"; [spiec_easi.md](spiec_easi.md)).

## Mended, 2026-12-29

**The rules**, each in one place for its family; the numbers are the slack within which two are one:

| What rounding decided | Now | Where |
|:--|:--|:--|
| Which of NA and NaN a sum of both gives | **An NA wins.** A metric of a sample with an `NA` is `NA`; with a `NaN` and no `NA`, `NaN`; a pair of samples has the worse of its two. After the kernel, from what the table had before `norm`, and so no metric gives a *number* for such a sample either. (`norm = "chisq"` takes the features' totals: every distance of a table with an `NA` depends on it) | `mi_missing()` and the two beside it (`ecomatrix.c`), called by `alpha_div()`, `beta_div()`, `beta_partition()`, `beta_multi()`, `unifrac()`; `mi_plus()` for `count_rollup()`; `or_missing()` (`stats_sum.c`) for sums and means |
| A tie of normalized values that are one number computed two ways; a feature that `norm` makes constant | Within 1e-13 of themselves (of the largest, for logs) they are one, the smallest | `mi_snap()` (`stats_order.c`): `da_wilcoxon()`, paired and stratified too, `cross_assoc()`, `assoc_*()`, `halla()`, `secom_*()`, the AUCs of the lassos, the average dispersions of `edger()`, the test samples of `rpca_joint()`, the size factors of `metagenomeseq()` |
| `conqur()`: a level of `taus` equal to 1 - pi, or between two levels; a quantile regression with several optima; a mean of 7.5 | The rule as written, 1e-10 of slack; each response moved by 1e-11 of the largest while the vertex is looked for, by a hash of its row, so that no vertex is degenerate (and none goes round for ever, which happened for exactly tied responses: the taxon was left as it was); half to even | `batch_conqur.c`, `rq_simplex.c` |
| Two strategies, lambdas, variables, thresholds, medoids, classes, splits as good as each other | The first (of lambdas, the largest), 1e-11 or 1e-12 of slack | `call_batch.c`, `call_lasso.c`, `call_varpart.c`, `call_assoc.c`, `pam.c`, `lda.c`, `random_forest.c` (entropy) |
| `coda_lasso()`: a cost that rises by rounding ended the fit; a feature at lambda itself; the path's ends | 1e-11 of slack; the ends are `lmax` and `lmax * ratio` themselves | `coda_lasso.c`, `lambda_path()` |
| The lassos: how features that say the same share a coefficient (a feature constant in a fold's training samples is such a one, so on sparse tables this was common) | Only the first of them is fitted, in each training set, where there is no ridge (with one, they share it equally, and that is unique) | `coda_twins()` (`coda_lasso.c`), for all three |
| `coda_lasso_pairwise()`: the log ratio of two features in proportion, whose variance is a rounding error: a coefficient of 1e16 | It has none | `pw_a()`, `pw_square()` |
| `corncob()`: where the fit stopped on its way to phi = 0 | **The limit itself.** The samples whose phi goes to 0 are binomial, the others keep what they determine of gamma, the rest of it is `NA` ("no over-dispersion"). Accepted where its likelihood is no lower. A gamma that has no estimate for another reason (a standard error over 1e3 on the logit's scale; they come out at 1e5) is "not converged" | `cc_fit()` (`corncob.c`) |
| A fit's variance, or deviance, of 0 but for rounding | 0: least squares within 1e-26 of the squares of y, with the effects that are as small; deviances within 1e-13 (or 1e-20, where they are computed without cancellation) of the counts | `flm_fit()`, `edger.c`, `edger_disp.c`, `metagenomeseq.c`, `proportionality.c`, `philr.c` |
| `lowess()` through every point: the robustness weights of rounding errors | No weights | `lowess.c` |
| A likelihood ratio near 0 as the difference of two deviances | Summed from the ratios of the two fits' means | `egl_dev_gain()`, `dg_dev_gain()` |
| A date as a covariate: nearly singular equations | Centred, where the design has an intercept | `mi_da_centred()` (`edger()`, `edger_lrt()`, `deseq2()`), `cc_centred()` |
| `ancombc()`: a coefficient that is itself one of the search's quantiles | 1e-11 of slack | `ancombc.c` |
| `diffusion_map()`: a graph that hangs together by links of 1e-12 | Links below 1e-8 of a sample's own don't join parts of the graph: it has its pieces, and the warning that says so | `diffusion_map.c` |
| `ancombc()`: a feature whose logs the design fits exactly: W = -4e15 | Residuals of 0: no variance, no test, no weight in the search for the bias; where that is every feature, the error that says so | `ancombc.c` |
| `maaslin3()`, random intercepts, aliased columns: whether "separated" | The fit is that of the columns left, as in the models beside it, and the aliased one's coefficient `NaN` | `maaslin3_fit()` |
| `edger()`, `edger_lrt()`: a common dispersion of 1e-8, where the likelihood is Poisson's to the last digit | The end of the search, as for data whose maximum is there | `egl_common_disp()` |
| `random_forest(criterion = "entropy")`: two splits as good. Scikit-learn's own choice, by its rounding, is a switch for the test that has its trees (`eb_as_reference()`, as `edger()`'s) | The first | `node_split_best()` |
| `dmm()`: of starts that end in the same optimum, one; and with counts of 1e11, whether the EM converged | The first start, 1e-12 of slack; it has converged where the change is below the rounding of sums of log(J!) | `dmm.c` |
| `secom_dcor()`: permutations of a correlation of 0 | Tied by the square, 1e-13 | `secom.c` |
| `neutral_model()`: m on a plateau | The plateau's first point; no standard error at an end of the range | `neutral_model.c` |

**No answer.** For designs whose columns say the same, this is the rule:

- *An input error that names the columns*, in every model fitted by its likelihood, or by a method of its own, all coefficients at once: `edger()`, `edger_lrt()`, `ancombc()`, `ancombc2()` (new), `deseq2()`,
  `deseq2_lrt()`, `corncob()`, `dirmult_lm()`, `fastancom()`, `rademu()` (they had it, without the names). One function, `mi_da_full_rank()` (`da_model.c`), so the same words everywhere:
  "The design of `formula` is rank deficient: 'twice' is a combination of its other columns, so it has no coefficient of its own. Remove the redundant terms." edgeR refuses such a design too. ANCOM-BC's
  generalized inverse gives each of the columns a part of the coefficient, with nothing said; mieco did the same with a warning.
- *`NaN` for the aliased coefficient, and a warning*, in the least squares models, as `lm()`, limma and MaAsLin have it (unchanged): `limma()`, `limma_voom()`, `linda()`, `maaslin2()`, `maaslin3()`, `metagenomeseq()`, `da_lm()`, `alpha_lm()`.

Also errors now: a `pseudocount` over 1,000 times the largest count (not a fixed limit in the schema: cell counts of 1e11 have
pseudocounts of 1e6 and more, so that only the table can say what is absurd); a table that is one number (`rpca_joint()`), and distances that are all 0 (`diffusion_map()`). A tiny pseudocount (1e-290) moves
nothing once the number that "auto" says is the same everywhere (`mi_fprec()` had `pow()`'s last bit beyond 1e22), so there is no lower limit. No limit was put on `tol`: a fit asked for more than doubles
hold ends where rounding begins, and says nothing false.

**Before and after**, over the same calls (`sh data-raw/perturb/run.sh`, now run whole, in 2 hours on a shared machine; the studies, `types`, `assoc` and part of `da_models` once more after the last three mends): 90 functions moved, 18 do; 16 are steady and 263 clean.

The 36 of NA and NaN (`alt_gower()`, `beta_div()`, `bhattacharyya()`, `bray()`, `bray_gradient()`, `canberra()`, `chisq_distance()`, `chord()`, `clark()`, `count_rollup()`, `divergence()`, `euclidean()`, `generalized_unifrac()`, `gower()`, `hellinger()`, `horn()`, `jensen()`, `jsd()`, `kulczynski()`, `lorentzian()`, `manhattan()`, `matusita()`, `minkowski()`, `motyka()`, `normalized_unifrac()`, `psym_chisq()`, `robust_aitchison()`, `soergel()`, `soergel_gradient()`, `squared_chisq()`, `squared_chord()`, `squared_euclidean()`, `topsoe()`, `variance_adjusted_unifrac()`, `wave_hedges()`, `weighted_unifrac()`): none moves. The others:

| Function | Calls that moved | Now | Worst | Now |
|:--|--:|--:|--:|--:|
| `coda_lasso()` | 353 of 881 | 1 | 1 | 2e-05 |
| `edger()` | 336 of 2990 | 0 | 2e+06 | 4e-10 |
| `corncob()` | 290 of 3179 | 5 | 1 | 4e-08 |
| `da_wilcoxon()` | 80 of 6134 | 0 | 2 | 1e-14 |
| `conqur_tune()` | 71 of 956 | 0 | 1e+01 | - |
| `deseq2_lrt()` | 65 of 3536 | 15 | 0.0003 | 1e-07 |
| `conqur()` | 64 of 1330 | 0 | 0.6 | - |
| `edger_lrt()` | 60 of 2672 | 2 | 2 | 2e-09 |
| `philr()` | 46 of 1320 | 0 | 7e-06 | 4e-15 |
| `da_test()` | 41 of 3532 | 16 | 2 | 1e-08 |
| `diffusion_map()` | 32 of 916 | 5 | 2 | 2e-08 |
| `enterotype()` | 31 of 276 | 0 | 1 | 2e-15 |
| `ancombc()` | 21 of 2855 | 0 | 7 | 1e-12 |
| `elastic_net()` | 19 of 925 | 15 | 0.1 | 3e-07 |
| `cross_assoc()` | 17 of 1912 | 0 | 1 | 6e-16 |
| `deseq2()` | 17 of 3628 | 0 | 0.0003 | 3e-10 |
| `halla()` | 15 of 1620 | 0 | 2e+01 | 5e-16 |
| `coda_lasso_pairwise()` | 14 of 881 | 1 | 0.1 | 2e-09 |
| `metagenomeseq()` | 14 of 2378 | 10 | 4 | 6e-08 |
| `ancombc2()` | 13 of 3221 | 1 | 0.2 | 3e-10 |
| `phi_s()` | 11 of 704 | 0 | 0.5 | 1e-13 |
| `neutral_model()` | 10 of 686 | 0 | 0.03 | 1e-10 |
| `dmm()` | 9 of 215 | 6 | 7e-06 | 1e-05 |
| `limma()` | 9 of 3162 | 0 | 0.0001 | 9e-13 |
| `maaslin3()` | 9 of 4158 | 7 | 0.3 | 0.1 |
| `aitchison()` | 7 of 150 | 0 | 2e-06 | 9e-14 |
| `da_lm()` | 7 of 5830 | 0 | 6e-05 | 2e-12 |
| `limma_voom()` | 6 of 3004 | 0 | 1 | 5e-11 |
| `edger_exact()` | 5 of 2290 | 1 | 2 | 1e-09 |
| `rpca_joint()` | 4 of 579 | 2 | 4 | 3e-08 |
| `assoc_pearson()` | 3 of 838 | 0 | 1 | 8e-13 |
| `cao()` | 3 of 100 | 0 | 8e-16 | 8e-16 |
| `rho_p()` | 3 of 704 | 0 | 3e-05 | 7e-15 |
| `secom_spearman()` | 3 of 886 | 0 | 0.1 | 3e-15 |
| `spiec_easi_glasso()` | 3 of 1213 | 2 | 0.003 | 2e-12 |
| `forward_select()` | 2 of 838 | 1 | 1e-09 | 1e-09 |
| `varpart()` | 2 of 1984 | 0 | 6 | 2e-14 |
| `varpart_hierarchical()` | 2 of 2622 | 0 | 6 | 4e-14 |
| `alr()` | 1 of 658 | 0 | 1e-06 | 1e-15 |
| `balance()` | 1 of 1278 | 0 | 4e-06 | 1e-14 |
| `capda()` | 1 of 1078 | 0 | 0.2 | - |
| `combat()` | 1 of 1027 | 0 | 9e-05 | 4e-14 |
| `da_ttest()` | 1 of 5168 | 0 | 0.0001 | 2e-14 |
| `fastancom()` | 1 of 2728 | 0 | 6e-05 | 1e-14 |
| `hill_extrapolation()` | 1 of 1420 | 1 | 1e-09 | 1e-09 |
| `ilr()` | 1 of 754 | 0 | 1e-06 | 3e-15 |
| `linda()` | 1 of 3024 | 0 | 8e-05 | 1e-11 |
| `mmuphin()` | 1 of 817 | 0 | 2e-07 | 1e-13 |
| `normalize()` | 1 of 1088 | 0 | 2e-06 | 2e-15 |
| `philr_distance()` | 1 of 902 | 0 | 2e-06 | 3e-15 |
| `predict_en()` | 1 of 148 | 0 | 2e-14 | 2e-14 |
| `random_forest()` | 1 of 1170 | 0 | 0.1 | 7e-16 |
| `secom_dcor()` | 1 of 866 | 1 | 0.2 | 0.2 |
| `spiec_easi_mb()` | 1 of 1221 | 0 | 0.001 | 1e-12 |

**What changed in results** (NEWS has it for users): of the 137,934 stored outcomes, 1,202 were stored again (0.9%): `corncob()` 266, `elastic_net()` 182 and `coda_lasso()` 181 (the path's first lambda has no feature), `edger()` 114, `diffusion_map()` 65, under 40 of any other. The others hold to 1e-9. Every comparison with a reference holds at the tolerance that it had, in the whole validation tier; one needed a new
test-only switch, scikit-learn's entropy trees (above). One test compares with `wilcox.test()` of values that it rounds to 13 digits now, since R's own ranks turn on the last bit.

**The test.** `native_stored_differ()` (`tests/full/helper.r`) fails on every platform again: errors, warnings, messages, names, order, integers, text and what is missing are identical, and the numbers are within 1e-9 of their
vector's size (on average: a digest holds their weighted sum), but in the functions of `STORED_TOL`:

| | Tolerance | Worst in the stored calls | Why |
|:--|--:|--:|:--|
| `dmm()` | 1e-4 | 1.4e-5 | counts of 1e11: the likelihood is what is left of numbers of 1e13. (Other tables: 2e-8) |
| `elastic_net()` | 1e-6 | 2.6e-7 | coordinate descent stops at `tol`; separated classes, whose coefficients still grow |
| `corncob()` | 1e-7 | 3.6e-8 | the p-value of a likelihood ratio near 0 |
| `metagenomeseq()`, `da_test()` | 1e-7 | 5.7e-8 | an EM that stops at `tol`, and samples all but separated in its zero part |
| `rpca_joint()` | 1e-7 | 2.6e-8 | the spread of errors that are all but the same |
| `diffusion_map()` | 1e-7 | 3.3e-9 | axes of eigenvalues that all but tie |
| `maaslin3()` | 1e-7 | 1.4e-8 | a mixed logistic model of samples all but separated |
| `deseq2_lrt()`, `edger_lrt()` | 1e-8 | 2.9e-9 | as `corncob()` |

Its stand-in for another platform is `data-raw/perturb/stored_test.r`, the test itself under every mode but `contract` and `x87`: of the 137,934 stored outcomes, in 11 modes, none was beyond its tolerance but one, an average linkage of three samples
(determined since 2026-12-30: [core_hclust.md](core_hclust.md), "Ties"). The last bits are asked of nowhere.

**Run**, 2026-12-30, at the last change of code: R's build tier and the whole validation tier (R 4.3.3, Linux on x86-64); `test_core` there, under the address and undefined sanitizers, with memory refused at every place (`core_exits`), as MinGW's program under Wine and as Arm's under QEMU; Python's tests, a few mends earlier. Not run: the R package on Windows, macOS, or another version of R.

**What only GitHub's Windows and macOS can confirm:**

- what isn't in the harness: `strtod()` and `snprintf()` of their C libraries (messages with numbers); another processor's order of operands, for which `clang` and `x87` stand in;
- a library worse than `near` allows (more than 0.625 units of the last place): the older msvcrt of R 3.6 has such functions. (`shannon()`, `rarefaction_curve()` and `beta_div_rarefied()` differed there on 2026-12-27: mended, see "Tied eigenvalues", below);
- the first run will tell. A function that fails there and passes here is a finding, not a reason to loosen the test.

**Left, and why** (all that still moves is in the last table):

- what the tolerances above are for;
- `secom_dcor()`, and whatever else gave a tree by average linkage of tied distances: mended 2026-12-30, below;
- `maaslin3()` with two columns that differ by 1e-9 of themselves (`nearly`): of full rank or not is a tolerance's to say, as for `lm()`;
- `spiec_easi_glasso()` at `lambda` = 0 of collinear features: an error, or a graph;
- `coda_lasso(tol = 1e-15)`: 2e-5 of a standard error. Not refused: `tol` is taken as 1e-13;
- `deseq2()` of a group whose counts are all 0: a fold change where the ridge stops it, as DESeq2 has it. It is determined, but no estimate;
- what moves under `contract`, which no platform does.

**Open, for the owner:**

1. *Presence and missing counts.* `observed()`, `jaccard()`, `unweighted_unifrac()` and the like counted a missing count as a presence, and `chebyshev()` and `berger()` left it out. By the rule they are missing now. *Recommended: keep it*; whoever wants the
   other says so by filling the table.
2. *`ancombc()` and `ancombc2()` with an aliased design* were a warning. *Recommended: keep the error*, which is what the other count models have.
3. *`deseq2()` centres a date* and so differs there from DESeq2, whose penalty on the intercept shrinks the covariate's standard error by up to 140 times, and which tells its users to centre. *Recommended: keep it.*

   **Decided by the owner, 2026-12-30:** 1, 2 and 3 stay as they are: `NA` for a presence metric with a missing count, an error for an aliased design in `ancombc()` and `ancombc2()`, and `deseq2()` keeps centring.
4. *Linkage clusterings near ties* (`clust = "average"`): **decided by the owner, 2026-12-30: a rule for ties**, not `hclust()`'s last bit. Built the same day ([core_hclust.md](core_hclust.md), "Ties"): within 1e-12 of the largest distance, clusters are merged in the input's order. Of 20,544 trees of tied distances under 12 perturbations none moved, where `hclust()`'s moved in 602 (`data-raw/perturb/trees.r`).

## Tied eigenvalues, 2026-12-30

The first run of the stored-outcome test on other machines (GitHub's 52657572363) found 14 of `dbmem()`'s cases
another on every one of them but Ubuntu 22.04, by 1e-7 to 4e-3: grids and mirrored transects, whose eigenvalues tie. `dbmem()` was newer
than the survey, and is the only eigensolver that calls the maths library (`hypot()`), so it was the only one to show it.
The harness had it at once (53 failures in 3 modes). **Every ordination had the same fault**: of 52 calls on symmetric
data (a table in which each sample is the last one moved on by a feature, a grid, equal distances) whose
input was moved by a last bit, 42 gave another result, by 0.2 to 3 of its size. (5 were left: `isomap()` twice, `tsne()`, `largevis()`, `pacmap()`. None is now: "Tied neighbours" and "t-SNE's distances", below.) On ordinary data nothing ties, which is why the survey called them clean.

**The rule**, in one place, `lz_tied_axes()` (`lanczos.c`). Eigenvalues within 1e-13 of the largest of each other are tied (sqrt(n / 100) times that for n over 100; rounding was seen to part them by 3e-15 for 50 samples and 3e-14 for 1,000). The m vectors of a tie are
one basis of a space, and only that space is the data's. *The first axis is the projection onto it of the first sample that has at least the mean share of one axis in it (1/n of its squared length);
the next that of the next such sample in what is left; and so on. Then the sign as ever* (`lz_sign_index()`). Why this one:

- it needs the space alone, and an axis has at most sqrt(n) times the error of the space. (The *first* sample with *any* part would often be one that is at 0 but for rounding);
- there always is such a sample: the n shares in one axis or more add up to 1 or more;
- the first k axes are the same however many are asked for;
- one sample's projection is what its own Krylov space gives, so that a tie of thousands needs no more than k of them.

**A tie that the last axis cuts.** Which two of three tied axes are the first two is a question for all three. `lanczos()` looks at the next Ritz value and, where that is within 1e-6, runs again for more until the tie ends (where there
was none, the first run's vectors are kept, bit for bit). In a tie of 64 or more it finds each axis for itself, from its sample (`directed_axes()`): `pcoa()` of 2,000 samples all as far from
each other takes 0.4 s, where finding all 1,999 axes took 53 s.

**Where it is applied:** in `lanczos()` (`pcoa()` and all that start from it, `pca()`, `rda()`, `cca()`, `dbrda()`, `capscale()`, `dpcoa()`, `diffusion_map()`, `umap()`, `rpca()`; `any_basis` for the four runs that only want a value), `la_eigen()` and `la_svd()` (`coinertia()`, `procrustes()`, `phate()`; both
sides turned alike), and after the solvers of `dbmem()`, `dbrda()`'s constrained axes, `diffusion_map()`, `lda()`, `plsda()`, `splsda()`, `diablo()`, `rpca_pca()`, `nmds()` and `mds()`. "Sample" is the row of what is decomposed: a sample in all of them but
`pca()` of fewer features than samples (a feature) and `lda()`, `plsda()`, `splsda()` and `diablo()` (a class). Not applied: `permdisp()`, `mirkat()`, `nmit()`, the pseudoinverses of `ancombc()` (what they give doesn't depend on the basis), `lefse()` (its jitter breaks ties), `ctf()` (starts of its own).

**Found with it, and mended:**

| | |
|:--|:--|
| `lanczos()`, blocks of more than 4 (more than 4 axes) | `orthonormalize_block()` lost the basis's orthogonality where most of a block is in the span of the rest, as with ties: `pcoa(n_axes = 8)` of 300 samples, 100 of them all as far from each other, had a first eigenvalue of 453,208 (and a warning) for 33.6. Such a column is projected once more |
| `dca()` | Its Krylov space went on for up to 9 steps after it had converged, made of rounding errors, and so mixed the start's own vector of a tie with another. It is asked at each of the first 40 steps |
| `splsda()`, `diablo()` | Which of tied features are kept: 1e-11 of slack |
| `principal_response_curves()` | Which of two coefficients as large has the sign: `lz_sign_index()`'s 1e-8. `nmds()`, `mds()` too |
| `fastancom()` | An effect of 2e-16, whose sign `da_sensitivity()` compared (case 573 of `sensitivity`, whose function is newer than the survey too): 0 |
| `dbrda()` and its kin | Axes of 1e-15 of the inertia, in a table of numbers of 1e80, where vegan's fixed limit of 1.5e-8 says nothing: 1e-13 of it |

**Windows with R 3.6** (28 cases of `curves`): `sqrt(NA)`. GCC 4.9 leaves the root of a NaN to the C library, whose answer is a NaN that is no `NA`; later compilers don't ask it. So `sd` was `NaN` beside a `value` of `NA`. The harness has a mode for it now, `nan` (every function of the maths library
gives a plain NaN for a missing argument; `lib` is built with `-fno-builtin-sqrt`), and it gives those 28 cases and no other in all the families. Said outright now (`sd_from()`, `mean_from()`, `call_curves.c`). MinGW 13 under Wine keeps the `NA`, so that it's the old compiler's library is inferred.
The difference in `shannon()` of 2026-12-27 went with the rule "an NA wins".

**A Mac** (four files of the validation tier, on arm64). R there has no long doubles, and those files asked for R's own sums, bit for bit or nearly. An R 4.5.2 built here with `--disable-long-double` fails the same checks (1, 2, 1, 1) with
the same figures as GitHub's Macs (run 52673139185), to the last digit printed: 3.53413654618474 units, 567 mismatches, 0.0084585099940568398 for the core's 0.0084585099939999964. So it is R that differs, not the core: the core's value is the same on all three
machines, the permutations are the same numbers, and there is no fused multiply-add in it (`mieco_core.h` forbids the contraction to both compilers).

| File | The check | Now |
|:--|:--|:--|
| `test-core_formula.r` | means against `colMeans()`, which is off by 3.5 units there | against `mean()`, whose second pass mends that |
| `test-core_occupancy.r` (2) | the index, and so the order, bit for bit as R's `rowSums()` of shares gives them | in whole numbers. **Which the core failed**: 277 of 3,000 features with a tied index were not in the table's order, as the page says they are. `mi_snap()` ties them |
| `test-core_random.r` | the share of sums `>= 9.5`, where 3 of the 252 are 9.5, and R's `sum()` there has 2 of them below | 1e-9 of slack, on both sides |
| `test-core_stats.r` | `kruskal.test()`'s p-value to 1e-12: R's statistic is a difference of two large sums | 1e-10 there |

**Left:**

- Nearest neighbours that tie but for rounding, and `tsne()`: mended since, "Tied neighbours" and "t-SNE's distances", below.
- On the study `turned`, by the maths library: `coda_lasso()`'s intercept by 4e-8, and nothing else over 1e-9. Under `contract`, which no platform has: 12 functions more, clusterings and networks of tied correlations, p-values of permutations that tie, and layouts.
- Eigenvalues that nearly tie, by 1e-13 to 1e-6 of the largest: their axes have the digits that the gap leaves, as in any solver.
- `dbmem()` still calls `hypot()`, not `fx_hypot()`: nothing hangs on it now, and the harness tests the rule by it.

**The test**: `tests/full/build/test-tied_axes.r` (against the rule by hand, from the projection alone; k axes against more; last bits of the input moved, for 27 functions; 55 of its 63 checks fail on the code before), `test_tied()` in `test_core.c`, and a study for the survey, `turned`.

**Run**, 2026-12-30: the stored-outcome test of all 40 families in the harness's 12 modes (`data-raw/perturb/stored_test.r`): none beyond its tolerance; R's build tier; 38 files of the validation tier (every ordination, and those above); `ctest` with
`MIECO_SAME_BITS=1`; `test_core` under the address and undefined sanitizers, as MinGW's program under Wine and as Arm's under QEMU; Python's tests. 36 stored outcomes were stored again (25 of `dbmem()`; see `native_stored_again.r`). Not run: the
whole survey (`run.sh`: the tables below are the last one's), the rest of the validation tier, a Mac, real Windows.

## Tied neighbours, 2026-12-30

`isomap()`, `largevis()`, `pacmap()`, `umap()`, `diffusion_map()` and `tsne()` (Barnes-Hut) start from each sample's nearest others. Of several that are equally near, the
first was taken only where their distances had the same bits; else rounding chose. On a grid, a ring, or a table with few different counts, that is another graph, and another figure.

**The rule.** Two distances within 1e-13 of themselves (`MI_TIE`, `mieco_core.h`) are a tie, and of a tie the first sample is taken. In one place for all of them, `knn_from_dist()` (`knn.c`): the k-th nearest's distance is found as before,
and with it the smallest one that was left out. Only where these two tie are the row's distances read again, for the first samples of the tie. Each distance is reported as it is, so that nothing is moved. Where a function chooses for itself:

| | |
|:--|:--|
| `isomap()` | A distance that ties with `radius` is within it. Parts of the graph are joined at the first of the closest pairs that tie (a second scan, where there are parts) |
| `pacmap()` | The scaled distances (d^2 over two bandwidths: 4e-13), to the closer neighbour. Of the 6 random candidates for a mid-near pair the second closest, of ties the one drawn first (as before for equal bits: the draws are the same everywhere) |
| `tsne()`, `largevis()` | Affinities. Where more samples than the perplexity are as near as the nearest, no width of the Gaussian reaches it, and the search ends at one of 1e300, which told 1 from 1 + 2e-16. They have the same share now (`beyond()`, `tsne.c`) |
| `phate()` | Nothing: it takes the k-th distance, not the sample (`KNN_NUMBERS`), and is bit for bit as it was |

**Before and after.** The last bits of the distances moved, twice over, in the stored calls of the family `embed` that have a value (calls that move by more than 1e-9, and the worst):

| | Before | Now |
|:--|:--|:--|
| `isomap()` | 57 of 106, 1.8 | 0, 4e-13 |
| `pacmap()` | 98 of 126, 2.1 | 0, 1e-10 |
| `largevis()` | 3 of 148, 2.1 | 1, 4e-5 |
| `umap()` | 18 of 169, 2.0 | 3, 2e-3 |
| `diffusion_map()` | 8 of 119, 1.7 | 3, 2e-9 |
| `phate()` | 20 of 111, 1.1 | 20, 1.1 |
| `tsne()` | 106 of 133, 3.3 | 104, 3.3 |

`data-raw/perturb/ties.r` has nine layouts that tie (and, since, three that don't) under every perturbation of the library, distances and all, and with the last bits of the distances moved eight times over; it fails when one of `isomap()` (by neighbours and by radius), `largevis()`, `pacmap()` and, since, `tsne()` moves. None does (the largest move is 2e-13).

**What changed in results.** Of 7,172 stored calls that run one of the seven (3,586, and again with tables redrawn), 7,010 are the same bits. Each of the 162 others has distances that differ by less than 1e-13 of themselves, and not by nothing, within a row.
98 were stored again: `isomap()` 42, `pacmap()` 38, `largevis()` 8, `umap()` 5, `tsne()` 3, `diffusion_map()` 2.

**What it costs**: nothing that can be measured (2,000 samples, one thread, the best of several, before and after): the neighbours and `umap()`'s graph 0.079 and 0.068 s (on a 50 x 40 grid, where every row ties, 0.113 and 0.116); `isomap()` 0.75 and 0.72, of 20 clusters that are joined 0.49 and 0.49;
`pacmap()` 0.48 and 0.49; `largevis()` of 50 epochs 0.30 and 0.30; `tsne()` of 50 iterations 0.42 and 0.41.

**Left:**

- `tsne()`, which amplifies a last bit of any distance, tied or not: mended after this, "t-SNE's distances", below.
- `umap()` of a grid, by up to 2 of its size, and `phate()` of symmetric data: mended after this, "UMAP's start and PHATE's saddles", below.
- `largevis()`, one stored call, by 4e-5; `diffusion_map()`, three, by 2e-9 (axes of close eigenvalues: `STORED_TOL` has 1e-7).
- Distances that tie but whose rounding errors are larger than 1e-13 of themselves: such as those between samples that are all but the same, when a metric takes them as the root of a difference.

**Found with it:** `ell_cross()` (`euler.c`) did take the root of a number below 0, for two ellipses that are circles but for rounding, and touch: their crossings were NaN, and both areas were left out. (67,559 of 200,000 random pairs made to touch; now 0, but for one whose sizes differ by 3e-5, where the crossing itself is
only known to 1e-5.) That could only mislead the search for a figure of ellipses: circles have no such number. GCC's warning there ("'e' may be used uninitialized") was about no sets at all, which never happens; it is said in the code now, and the warning is gone.

**The test**: `tests/full/build/test-tied_neighbours.r` (189 of its 530 checks fail on the code before), `test_tied_neighbours()` in `test_core.c`, and `data-raw/perturb/ties.r`.

**Run**, 2026-12-30: `ctest` with `MIECO_SAME_BITS=1`; `test_core` under the address and undefined sanitizers; R's build tier; the validation tier's files of these seven functions, of `plot_venn()`, `ord_biplot()` and split ordinations; the stored outcomes of `embed` in ten of the harness's modes (none beyond its tolerance); Python's tests; the generators' `--check`.
Not run: the rest of the validation tier, the whole survey (`run.sh`: the tables below are the last one's), Windows, Arm, a Mac.

## t-SNE's distances, 2026-12-30

The first iterations of t-SNE amplify a last bit of any distance into another layout, with ties or without. The same distances gave the same layout on every platform (`fixed_math.h`), but distances made of logarithms (`jsd()`, `aitchison()`), or summed in another order, are not the same bits everywhere.

**The rule** (decided by the owner, 2026-12-30): `tsne()` rounds its distances to single precision, 24 bits, before anything else: the neighbours, the PCoA start and the affinities are all made of these (`to_single()`, `call_embed.c`). scikit-learn is the precedent, which rounds their squares. It is `tsne()`'s alone: `largevis()`, which has the same affinities, and all
others see the distances as they are. The size of the distances is no matter (the exponent is kept). What is halfway between two single numbers, or below that by up to 1,024 last bits (1e-13 of itself), goes up, so that numbers that are halfway by nature (every other whole number beyond 2^24) aren't on the edge.

**Before and after**: the last bits of the distances moved, 8 times over. Before, every one gave another layout, by 0.03 to 10 of its size; now every one gives the same bits, KL divergence too.

| Table | KL divergence, exact: before (as given; the 8) | Now | Barnes-Hut: before | Now |
|:--|:--|--:|:--|--:|
| ring of 12 | 0.1487; 0.1487 to 0.1489 | 0.1489 | 0.1487; 0.1487 to 0.3388 | 0.1488 |
| grid of 4 x 4 | 0.2872; 0.2306 to 0.3711 | 0.2873 | 0.2862; 0.2302 to 0.3287 | 0.3636 |
| 9, all as far | 0.2260; 0.2200 to 0.5062 | 0.2260 | 0.2260; 0.2171 to 0.5442 | 0.2260 |
| grid of 10 x 10 | 0.1485; 0.1485 to 0.2865 | 0.3344 | 0.2910; 0.1413 to 0.3253 | 0.1425 |
| ring of 40 | 0.0410; 0.0398 to 0.1642 | 0.2092 | 0.0390; 0.0372 to 0.1026 | 0.0377 |
| ring of 150 | 0.2424; 0.2067 to 0.3130 | 0.1944 | 0.2216; 0.3150 to 0.4192 | 0.2310 |
| ring of 40, `jsd()` | 0.0315; 0.0302 to 0.1419 | 0.0317 | 0.0282; 0.0288 to 0.1102 | 0.0285 |
| ring of 40, `aitchison()` | 0.0280; 0.0271 to 0.4268 | 0.0275 | 0.0244; 0.0234 to 0.0966 | 0.0256 |
| cube of 5 x 5 x 5 | 0.5323; 0.4922 to 0.5315 | 0.5169 | 0.4893; 0.4872 to 0.5245 | 0.5024 |
| 60, few features, `jaccard()` | 0.5295; 0.5384 to 0.6058 | 0.5955 | 0.5359; 0.5432 to 0.5800 | 0.5652 |
| 20 of counts, `bray()` | 0.5573; 0.2915 to 0.4012 | 0.3510 | 0.3602; 0.2879 to 0.4708 | 0.3256 |
| 60, normal | 0.4599; 0.4106 to 0.4731 | 0.4559 | 0.4605; 0.4219 to 0.4735 | 0.4432 |
| three groups of 50 | 0.0997; 0.0952 to 0.1110 | 0.0945 | 0.0972; 0.0961 to 0.1096 | 0.0948 |
| 600, normal | 0.8247; 0.8247 to 0.8250 | 0.8248 | 0.8247; 0.8247 to 0.8250 | 0.8248 |

One layout is one draw of many: three of the new ones are above all nine of the old (the two grids, once each, and the ring of 40). Over 40 draws of each table but the last (its distances times 40 numbers from 1 to 1.9), the medians are the same: 0.1488 and 0.1488, 0.2872 and 0.2872, 0.2259 and 0.2259, 0.1485 and 0.1485, 0.0953 and 0.1026, 0.2498 and 0.2443,
0.0329 and 0.0330, 0.0284 and 0.0285, 0.4959 and 0.4960, 0.5545 and 0.5500, 0.3325 and 0.3238, 0.4598 and 0.4535, 0.0980 and 0.0965, in the table's order. The perplexity search needed no change.

**What changed in results**: every layout of `tsne()`, once. Of its 135 stored calls that have a value, 122 are other bits (the others have two samples at most, or distances that are all 0), and 115 differ by more than 1e-9 and were stored again; so were 5 of `dist_ord(method = "tsne")` and its other names. Also `test_core.c` (2), the program's `cases.json` (1) and Python's `tsne.moxi` and `tsne-hut.moxi`, and `tsne()`'s entry of `regression.rds`.

**Left:** any rounding has an edge. A distance whose last bits differ rounds to the other number in some 4 of 1e9 cases for each last bit (measured on 2e8 numbers: 0 for one last bit, 8 for ten, 54 for a hundred), and one such distance is another layout. For 2,000 samples, 2 million distances, that is about 1 table in 100 if each is a last bit off, and 1 in 10 at ten of them.

**The test**: `test-tied_neighbours.r` (11 tables, four of them without ties to speak of, by both gradients and both starts: the same bits), and `ties.r`, in which `tsne()` is one of those that must not move now, with three tables more that have no ties.

**Run**, 2026-12-30: `ctest` with `MIECO_SAME_BITS=1`; R's build tier; the validation tier's files of `tsne()`, `largevis()`, `plot()`, "auto", split ordinations and `ord_biplot()`; `ties.r` in 12 modes; the stored outcomes of `embed` in ten; `test_core` under the address and undefined sanitizers; Python's tests; the generators' `--check`. Not run: Windows, Arm, a Mac.

## UMAP's start and PHATE's saddles, 2026-12-31

The two that still moved when the last bits of their distances did. Not between runs, not between numbers of threads, and not under any
perturbation of the maths library: given the same distances, both gave the same bits before this too. What moved them is a last bit of the *input*, which
another platform, package or order of summation gives.

**`umap()`: the start.** The layout is computed in single precision and amplifies its last bit into another layout, by up to 2 of its size. The start's
coordinates are cast to it, and one whose error reaches across the edge between two single numbers is one or the other. A grid does that in most
tries (axes with an error of 1e-10, as two eigenvalues are 2e-6 apart, and coordinates that are 0 but for the noise of 1e-4, whose last bit
is 7e-12). **It wasn't grids alone**: of 10 tries each on tables of normal numbers without a tie, 2 moved for one of three tables of 600 samples
(spectral), and 3 for one of three of 1,500 (`init = "pcoa"`). So no rule for ties would do.

*The rule*: the spectral start (whose largest coordinate is 10) and the PCoA start (in standard deviations) are taken in steps of 2^-12, before the
noise is added (`in_steps()`, `call_embed.c`). What is halfway between two, or below that by up to 1e-6 of a step, goes up. The errors seen are 3e-11 of
the start's size at most, so that an edge between two steps is some 1e5 to 1e7 times rarer to be met than one between two single numbers. The steps are the
size of the noise that uwot adds. A random start, or a matrix, is used as it is.

**`phate()`: the scaling.** The potential distances are good to 5e-15 of the largest; what they start is not. The PCoA of symmetric data is symmetric,
which is a saddle of the stress: SMACOF leaves it (or not, if `tol` is met first) along what rounding has put beside it, each time to another of
several layouts: a cube by up to 1.0, a 12 x 7 grid by 0.86 (stress 0.034 to 0.063), samples all as far from each other by 1.9. A 10 x 10 grid
or a ring stays on it, and didn't move.

*The rule*: the potential distances are taken in steps of 2^-30 of a power of 2 that is up to twice the largest (`steps_of()`, `call_embed.c`), in the PCoA and in SMACOF. All that
follows is IEEE 754's basic arithmetic, so the same steps are the same bits. The precedent is `tsne()`, which keeps 24 bits; 30 are enough here, and
change less:

| Bits kept | 19 tables without ties, or with few: the layout by at most | iris (duplicates) | Tries in which a distance crossed an edge, of 680 on five tables of 84 to 600 samples |
|:--|--:|--:|--:|
| 24 | 9e-8 | 1e-5 | 0 |
| 27 | 8e-9 | 1e-6 | 0 |
| 30 | 2e-9 | 4e-7 | 0 |
| 33 | | | 40, all of one table's |

*And* a distance that ties with a bandwidth (`MI_TIE`) is that bandwidth (`decay()`, `phate.c`): it is taken to the power `decay`, which has no upper limit, and
(1 + 2e-16)^3e9 was already another kernel.

**Before and after.** The last bits of the distances moved 8 times over, in the stored calls of the family `embed` that have a value (calls that move by more than 1e-9, and the worst):

| | Before | Now |
|:--|:--|:--|
| `umap()` | 3 of 163, 7e-3 | 0, same bits |
| `phate()` | 21 of 105, 0.17, and another number of iterations or components | 0 |

`ties.r` (14 layouts now, of which four without ties; `umap()` from both starts and `phate()` with `decay = 1e300` too) has both among those that must not move.

**What changed in results.** `umap()` gives another layout, once, from a spectral or a PCoA start. Over 20 seeds of 8 tables, the share of the 15 nearest neighbours kept is the
same to 0.006 and the rank correlation of the distances to 0.022, both less than the spread of the seeds. `phate()` changes by 2e-9 at most without ties; of its 113
stored calls that have a value, 86 changed by more than 1e-9: their tables have many ties, on which SMACOF amplifies any change by 1e5 or so. 73 of them by less than 1e-3. Stored again: 183 of `embed` (`umap()` 128, `phate()` 55, those whose digest moved by more than 1e-9) and 4 of `dist_ord()` by `umap()`'s names; 2 of `test_core.c` (`umap()`), 2 of `cases.json`, both functions' entries of
`regression.rds`, and Python's `umap.moxi`, `umap-pcoa.moxi` and `phate*.moxi`. The R transcription that `phate()` is tested against takes the same steps, at its tolerances of before. The 12 x 7 grid ends in one
of the worse of its layouts (stress 0.056): which one is an accident of the rounding, as before, but the same one everywhere.

**Left:**

- `largevis()`, which has `umap()`'s optimizer and the same fault: mended after this, "LargeVis's start", below.
- Any rounding has an edge: a value that lies on it within its own error.
- `phate()` amplifies a change of 1e-9 on tables with many ties to 1e-4; one distance that crosses an edge there does that too. Nothing shows.

**The test**: `test-tied_neighbours.r`, `test_determined_layouts()` in `test_core.c`, `ties.r`.

**Run**, 2026-12-31: R's build tier; 15 files of the validation tier (the embeddings, `mds()`, `nmds()`, `procrustes()`, `plot()`, `ord_biplot()`, "auto", split ordinations); `ties.r` in 12 modes, and the stored outcomes of `embed` and `wrappers` in the same;
`ctest` (`test_core`, `core_exits`, the program); `test_core` under the address, undefined and thread sanitizers; Python's tests; the generators' `--check`. Not run: the rest of the validation tier, the whole survey, Windows, Arm, a Mac.
(GCC's thread sanitizer with `-O1` crashes in its own runtime in `test_charts()`, on the code before this too; with the flags of `core.yaml` it passes.)

## LargeVis's start, 2026-12-31

Decided by the owner, 2026-12-31: `largevis()` rounds its PCoA start as `umap()` does (`stepped_start()`, `call_embed.c`: steps of 2^-12 of a standard deviation, then times 1e-4). A random start, or a matrix, is used as it is; it has no spectral one.

**Before and after.** Each of 108 tries (12 on each of 9 tables: grids, a cube, a ring, normal numbers for 600 samples) had a start of other bits, and now none has. The layout showed it rarely: the first step of the optimizer is some 1e4 times the size of the start, and swallows
its last bits but for a few. Of four tables of 1,500 samples without a tie, 12 tries each, one try moved the layout, by 2.0; now none does.

**The weights** are cast to single precision as well. They are good to 1e-14, and on one of five tables of 1,500 samples 2 of 310,000 edges were another number in half of the tries. No layout moved for it, in 50 tries from a matrix and 50 from the
PCoA, of some 2,000 epochs each: a weight says only in which epochs its edge is sampled. Left as it is.

**What changed in results.** Every layout from the PCoA start, once: by 0.6 to 1.8 of its size in the median of 20 seeds, as from another `seed`. On the 8 tables of above the share of neighbours kept is the same to 0.007 and the
rank correlation to 0.011, less than the spread of the seeds. Stored again: 103 cases of `embed`, 3 of `wrappers` (`dist_ord()`), 1 of `test_core.c`, 1 of `cases.json`, its entry of `regression.rds`, and Python's `largevis.moxi`.

**The other embeddings**, before this change, on 12 layouts (tables of 200, 600 and 1,500 samples without ties, five grids and cubes, 30 samples all as far from each other), the last bits moved 4 to 8 times each. (mieco has no TriMap.)

| | Calls that move by more than 1e-9 | |
|:--|:--|:--|
| `pacmap()` | none, 9e-11 | in double precision, from a PCoA start that isn't rounded; its error grows with the samples: 3e-14, 3e-11 and 9e-11 for 200, 600 and 1,500 |
| `tsne()` | none, same bits | its distances are rounded |
| `isomap()`, `diffusion_map()` | none, 3e-11 and 6e-10 | (up to 600 samples) |
| `mds()` | **the cube 8 of 8, 2.0; all as far 3 of 8, 1.9** | `phate()`'s saddle: the same SMACOF, from the same kind of start (up to 600 samples) |
| `nmds()` | **the cube 8 of 8, 2.0; all as far 8 of 8, 1.9** | the same |

**Left**: `mds()` and `nmds()` of such data: mended after this, "MDS of symmetric data", below.

**The test**: `test-tied_neighbours.r` (the start's bits on every layout, and the layout that moved), `test-largevis.r` (the steps, by hand), `test_determined_layouts()`, `ties.r` (`largevis_200`, on a table of 1,500).

**Run**, 2026-12-31: as for `umap()` above, all of it again, but the thread sanitizer.

## The cost of rounding, and a solver that stalled, 2027-01-01

Measured after the three sections above (200, 1,500 and 5,000 samples, one thread and four): no function takes longer, by more than runs differ, but for what follows;
and `phate()` and `tsne()` held another copy of the distances (95 MB for 5,000 samples).

**The stall.** 56 of 429 calls of `phate()` with a given `t` (20 to 500, tables of 84 to 200 samples) took 3 to 10 s for 0.02 s. After a long walk the potential distances are
of low rank but for what the steps of 2^-30 leave, some 1e-9. And there the block Lanczos solver (`lanczos.c`) never converged. Where projecting a new direction onto the basis left less than 1e-8 of it,
`lz_orthonormalize()` took it to be in the span, and a random vector in its place. But with noise of 1e-9 that rest *is* the residual, and only that direction makes it smaller. So it stayed at 1e-9,
over the 1e-10 at which a residual that no longer falls is accepted (`LZ_TOL_STALL`), for all 10,000 steps. It wasn't rounding's doing alone: `pcoa()` of points in a plane, whose distances were written with 9 or 10 digits, had it always.

*The mend*: a rest between 1e-12 and 1e-8 (`LZ_ROUNDING`, `LZ_SMALL`) is projected once more, and is a direction of its own if that leaves more than half of it (`own_direction()`): rounding has parts in the basis again.
For blocks of up to 4 and of more alike. Everything else is as it was, bit for bit.

| 170 points, distances with 9 digits | Before: steps, residual | Now |
|:--|:--|:--|
| on a line | 20,000, 5e-10, not converged | 22, 1e-15 |
| in a plane | 10,000, 1e-9, not converged | 3, 6e-16 |
| in 3 dimensions | 10,000, 7e-10, not converged | 3, 2e-16 |
| in 5 | 10,000, 4e-10, not converged | 4, 2e-16 |

`phate()`: 0 of the 429 calls over 1 s, the slowest 0.2 s.

**What moved.** `pcoa()`: nothing where no rest was between the two limits (every table of full rank tried). Where it had converged by standing still at a residual of 1e-11 to 1e-10, up to 1e-8; where it had not converged, up to 1e-7, and the new ones are the right ones.
`phate()`: 238 of the 429 layouts are the same bits, 375 the same to 1e-9, and the rest, on tables whose scaling amplifies the last digits of its start, to 5e-4.

**Memory.** `phate()` rounds its potential distances where they are. `tsne()` does where it was given a matrix, whose triangle is a copy already (`mi_distances_t`'s `own`); the numbers of a `dist` object are the caller's, and can't be written to. To do without
the copy there, its three readers (`gower.c`, `knn.c`, `tsne.c`) would have to round each distance each time they read it, in the loops in which `pcoa()` and all neighbours spend their time: not done.

**Not done: a start from the distances before they are rounded.** It was the first idea for `phate()`: the PCoA of the distances as they are, and its coordinates in steps, as `umap()` has it. It is as quick, but where two eigenvalues all but tie (a 10 x 10 grid
stretched by 1e-12 to 1e-6, a ring, likewise) the last bits turn the axes: 315 of 630 layouts moved, by up to 2, and of those from the rounded distances none. `umap(init = "pcoa")` and `largevis()` have that, in steps that are 2^-12 and not 2^-26, only for a grid stretched by 1e-12 and 1e-11
(10 and 7 of 10 tries, by 2): left. `umap()` from its spectral start and `tsne()` don't.

**The test**: `test_low_rank()` in `test_core.c` (the solver's steps; those of a whole `phate()` by the times that it asks for an interrupt), `test-pcoa.r`, `test-tied_neighbours.r`.

## MDS of symmetric data, 2027-01-01

What moved `mds()` and `nmds()` when the last bits of the distances did, in 78 tables and 9 or 10 sets of options, measured on 2026-12-31: of tables without ties, none. Of symmetric ones, as `phate()`: the PCoA is a saddle, and with random starts too (4, or 20)
the best of several layouts that are all but as good was another. And `nmds()` of any table with ties (Jaccard, sparse counts), in nearly every try, once the noise was 8 last bits: its ties were those within 1e-15 of the largest distance, which that splits. (That much is more than most distances have: of 12 metrics on 16 studies,
only `jsd()` of presence and absence had ties wider than 1e-15, in 5.)

**The rules** (decided by the owner, 2027-01-01: both, and not to round every table, which would have moved the others by 1e-7 to 5e-3, and stored outcomes):

1. `nmds()`: ties within `MI_TIE`, 1e-13 of the largest distance (`NMDS_TIE_TOL`). scikit-learn has 1e-15, absolute.
2. Both: where two samples that are apart have the same sum of squared distances, within 1e-12, the distances are taken in steps of 2^-24 of a power of 2 that is up to twice the largest (`symmetric()`, `mi_in_steps()`, `call_ord.c`). A symmetry that puts one sample in another's place gives both the same sum; without one, sums of 5,000 samples
are as near in 1 table of 10,000. Duplicates of a sample have the same sum too, but aren't apart. It takes one pass over the distances, and a copy of them only where it finds a symmetry.

The start is the PCoA of the *rounded* distances, as `phate()`'s. That of the distances as they are, rounded after, was tried beside it, on the symmetric tables, the same with one or two axes stretched by 1e-12 to 1e-6, and the studies:

| | Start of the rounded distances | Of the others, rounded after |
|:--|:--|:--|
| symmetric tables, tries that moved | 0 of 1,224 | 109 |
| stretched ones | 0 of 1,296 | 882 |
| stress above that of before, at worst | 0.0002 (a study: 0.009; stretched: 0.05) | 0.54 |

**Before and after**, the last bits moved by 1 and by 8, 2 to 6 times each (tries that move by more than 1e-9):

| | `mds()`, 1 and 8 | `nmds()`, 1 and 8 | Now, all options |
|:--|:--|:--|:--|
| symmetric (12 tables) | 18 and 27 of 92 | 36 and 64 of 92 | 0 of 1,224 |
| no ties (20 to 21; now to 600 samples) | 0 and 0 of 110 | 0 and 0 of 108 | 0 of 2,016, all the same bits as before |
| some ties (10; now 13) | 0 and 0 of 80 | 0 and 80 of 80 | 0 of 1,404, all the same bits as before |
| studies (24; now 36) | 8 and 8 of 192 | 16 and 112 of 192 | 3 of 3,888 |

(Before: the defaults alone, 8 times each, 2 to 4 of the larger ones.)

What still moves: `mds(n_axes = 1)` of one study (`random9`, Jaccard), in 3 of 6 tries at 8 last bits, by 0.07, as before. It is no symmetry: on a line, two samples 0.11 apart come to lie on the same point in the second step, and the last bits say which of them goes left.

**Stress where the rule acts**, against that of the same distances before:

| 15 tables, 9 calls each | |
|:--|:--|
| the same, to 1e-6 | 113 |
| lower, by up to 0.002 | 13 |
| higher, by up to 0.0002 | 6 |
| higher by more: one study (`random4`, Jaccard), `nmds()` | 0.0007 to 0.0017; 0.0007 to 0.0098 from the PCoA alone; 0.082 to 0.087 on one axis |

The last is a table that two axes all but fit: there the noise chose among solutions of 0.0006 to 0.07.

The stretched tables are the same as the symmetric ones to 10 digits, and have their layout now: on one axis up to 0.05 more stress than the one that the stretching chose.

**What changed in results.** Every table without a symmetry has the same bits. No stored outcome was beyond its tolerance, and none was stored again.

**The test**: `test-tied_neighbours.r` (11 symmetric tables and 5 others, by 1 and 8 last bits; a table taken for the other kind would move by 1e-7), `test-nmds.r` (the tolerance), `ties.r` (both functions, 7 ways).

**Time and memory**: 1,500 and 5,000 samples without a symmetry, as before, within what runs differ, and no more memory. A grid of 5,000: 95 MB more, the copy; 100 iterations of `mds()` in 2.8 s for 2.2 (ranges that overlap).

**Run**, 2027-01-01, for this and the section before it: R's build tier; the validation tier's files of the ordinations; `ties.r` and the stored outcomes of `embed`, `wrappers` and `ord` in 12 modes; `ctest`; `test_core` under the address, undefined and thread sanitizers; Python's tests; the
generators' `--check`. Not run: the rest of the validation tier, the whole survey, Windows, Arm, a Mac.

## In short, as the survey found it (2026-12-28)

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
| `run.sh <dir>` | **the survey: builds, runs everything, writes the tables** (some two hours on four cores) |
| `stored.r`, `study.r`, `calls.py`, `predict.r`, `figures.r` | the calls (below) |
| `ties.r` | the ordinations that start from nearest neighbours, on eleven layouts whose distances tie and five more; fails when one of those that are determined moves |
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
| `nan` | no last bit moved, but a function of the maths library, `sqrt()` too, gives a plain NaN for a missing argument, as R 3.6 on Windows has it |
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

**Added**, as the stored calls have few of them (`STUDIES` in `studies.r`): features that are the same (`twins`) or in proportion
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

**Not tried then**, by kind (what became of each is in "Mended"):

- (c) `edger()` and `edger_lrt()` fit designs of less than full rank, which `corncob()`, `deseq2()`, `dirmult_lm()` and `rademu()` refuse in words: the same check in `call_edger.c`, a few lines. It changes what a user gets from such a call.
- (c) `corncob()`: a group without overdispersion has no finite coefficient for phi (-36.6 with a standard error of 4.6 million is reported): a flag and `NaN`, as for separated features and in `maaslin3()`. The size of that round.
- (c) A variance that is 0 but for rounding (`ebayes.c:190` asks `== 0`): a threshold relative to the feature's own size. One change for `limma()`, `metagenomeseq()`, `edger_exact()`, `edger_lrt()`.
- (c) `deseq2()`: a group whose counts are all 0 has an infinite fold change; what is reported is where the ridge and the floor on the means stop it.
- (c) `diffusion_map()` of a graph in several pieces, and features whose variance is 0 in `phi_s()`, `rho_p()`, `philr()`: a rule for each.
- (d) One rule for NA + NaN in the distances' sums, in `beta_div.c`: one place, some 36 functions.
- (f) A date as a covariate of `deseq2()` or `edger()`: centre the columns, as `lmm_condition()` does. A pseudocount of 1e12: nothing to mend.

## What else was seen

- `ancombc()` of a table whose counts are all equal gave W = -4e15 and p = 0 for the intercept, from a standard error of 3e-16: no variance now, and so no test.
- `dmm()`'s warning that EM did not converge comes or not by the last bit.
- Rarefying takes time in proportion to a sample's depth: tables with 1e8 reads and more in a sample took minutes.

## Every function

`near`: the calls that move under what a good library may do. An asterisk: moves under `contract`, by the arithmetic's own last bits (a
distance that is a last bit off, given to `pcoa()`, does that too). The same table, with every column, is
`data-raw/perturb/survey.csv`; every call that moved, with the part of its result, `data-raw/perturb/moved.rds`.

<!-- BEGIN survey -->

| Function | Kind | Calls that move | Under `near` | Worst | Other than numbers (calls) | Where it is decided | What |
|:--|:--|--:|--:|--:|:--|:--|:--|
| `secom_dcor()` | b | 1 of 868 | 0 | 2.0e-01 | shape 1, choice 1 | hclust.c, through `clust`: distances that tie but for rounding | 3 samples: the tree is hclust()'s, which goes by the last bit (open in plans/spiec_easi.md); the correlations and p are the same, in another order |
| `maaslin3()` | fa | 7 of 4160 | 7 | 1.0e-01 | choice 1, gone 1 | maaslin3.c, m3_separated(): a rank by a tolerance; the fit of a mixed logistic model | two columns that differ by 1e-9 of themselves (`nearly`): separated or not. augment = FALSE and samples all but separated: 1e-8 of a standard error, on a flat maximum |
| `coda_lasso()` | a | 1 of 883 | 1 | 2.0e-05 |  | coda_lasso.c: `tol` = 1e-15 is 1e-13 | asked for more digits than doubles have: the error of cross-validation by 2e-5 |
| `dmm()` | f | 6 of 217 | 2 | 1.4e-05 | choice 4 | dmm.c: the likelihood as the difference of sums of log(J!) | counts of 1e11 (J! of 1e13): 1e-3 of the likelihood is rounding. And the top feature of a type, of two that are the same |
| `elastic_net()` | a | 15 of 927 | 14 | 2.6e-07 |  | coda_lasso.c (`tol`) | classes that the features separate: coefficients that still grow at the last lambdas |
| `deseq2_lrt()` | f | 15 of 3538 | 2 | 9.5e-08 |  | the p-value of a likelihood ratio near 0 | a ratio of 1e-10 is the difference of two likelihoods of 1e2 and more, and p is 1 less its root |
| `metagenomeseq()` | a | 10 of 2380 | 10 | 5.7e-08 |  | the EM (`tol`); linalg_glm.c, separated zeros | a feature that a group separates: 6e-8 of its standard error |
| `corncob()` | f | 5 of 3181 | 5 | 3.6e-08 |  | the p-value of a likelihood ratio near 0 | as deseq2_lrt() |
| `rpca_joint()` | f | 2 of 581 | 2 | 2.6e-08 |  | the spread of errors that are all but the same | the errors differ by 1e-8 of themselves, and so do the digits left of their standard deviation |
| `diffusion_map()` | f | 5 of 918 | 1 | 2.2e-08 |  | diffusion_map.c, diffmap_eigen() | eigenvalues that all but tie, or are 1e-9 of the first: their axes have the digits that the gap leaves |
| `da_test()` | a | 16 of 3534 | 16 | 1.3e-08 |  | metagenomeseq()'s | test = metagenomeseq: see there |
| `coda_lasso_pairwise()` | a | 1 of 883 | 1 | 1.9e-09 |  | coda_lasso_pairwise.c (`tol`) | features in proportion |
| `edger_lrt()` | f | 2 of 2674 | 1 | 1.7e-09 |  | the p-value of a likelihood ratio near 0 | as deseq2_lrt() |
| `forward_select()` | f | 1 of 840 | 0 | 1.2e-09 |  | call_varpart.c | a design that all but explains everything: an adjusted R squared by 1.2e-9 |
| `hill_extrapolation()` | f | 1 of 1422 | 1 | 1.2e-09 |  | call_curves.c | counts of 1e8: a bound by 1.2e-9 |
| `edger_exact()` | a | 1 of 2292 | 0 | 1.1e-09 |  | edger_disp.c | counts of 1e8: 1e-9 of a dispersion |
| `ancombc2()` | b | 1 of 3223 | 0 | 3.4e-10 | said 1 | call_ancombc.c, whether anything varies | counts that vary by their totals alone: the error that says so, or numbers |
| `spiec_easi_glasso()` | f | 2 of 1215 | 2 | 1.5e-12 | said 2 | spiec_easi.c at lambda = 0 | lambda = 0 and collinear features: an error, or none |

**Steady** (16): some number moves by more than 1e-12 of its vector's size, none by more than 1e-9:

`combat_seq`, `edger`*, `deseq2`, `neutral_model`, `limma_voom`*, `alpha_lm`*, `metagenomeseq_zig`, `pca`*, `backward_select`, `linda`, `alpha_clme`, `da_lm`, `spiec_easi_mb`, `ancombc`*, `feast`, `hill_standardize`

**Clean** (263): no number moves by more than 1e-12, and nothing else differs:

`limma`, `assoc_pearson`, `principal_response_curves`, `ctf`, `rpca_phylo`, `batch_correct`, `distance_decay`*, `mmuphin`, `phi_s`, `rarefaction_curve`, `aitchison`, `predict_coda`, `beta_div_rarefied`, `mirkat`*, `splsda`*, `maaslin2`*, `ord_biplot`, `secom_pearson`, `plsda`, `rpca`, `varpart_hierarchical`, `combat`, `rda`, `diablo`*, `oplsda`, `da_ttest`, `varpart`, `predict_en`, `alpha_div`, `hill`, `count_ord`, `balance`, `dist_ord`*, `fastancom`, `alpha_div_rarefied`, `rademu`*, `alpha_ttest`, `da_wilcoxon`, `mountford`, `envfit`, `cca`, `feature_assoc`, `rho_p`, `capscale`*, `assoc_network_diff`, `dbrda`*, `first_differences`, `alpha_test`, `philr`, `variation_array`, `species_pool_accumulation`, `decontam`, `permanova`, `secom_spearman`, `vlr`, `beta_div`, `binomial_deviance`, `ilr`, `philr_distance`, `soergel_gradient`, `assoc_network_robustness`*, `heip`, `enterotype`, `predict_pair`, `alpha_power`, `normalize`, `dirmult_lm`, `predict_splsda`, `alpha_cor`, `niche_breadth_test`, `lefse`*, `bray_balanced`, `robust_aitchison`, `assoc_rmt`*, `nmit`, `mantel_regression`*, `phylo_signal`*, `predict_diablo`, `alr`, `pielou`, `alpha_kruskal`, `dist_test`, `cao`, `mantel_correlogram`, `shannon`, `random_forest`*, `jensen`, `dirmult_ttest`, `minkowski`, `size_factors`*, `hill_phylo`, `jsd`, `topsoe`, `bwpd`, `euclidean`, `generalized_unifrac`, `kulczynski`, `simper`, `lorentzian`, `renyi`, `cross_assoc`, `species_pool`, `shannon_phylo`, `bray`, `halla`*, `niche_breadth`, `decontam_not`, `niche_breadth_community`, `ancombc_global`, `tsallis`, `alpha_wilcoxon`, `margalef`, `raup_crick`, `assoc_spearman`, `species_accumulation`, `assoc_network_compare`, `permdisp`, `ancombc_dunnett`, `ancombc_pairwise`, `bhattacharyya`, `log_ratio`, `replace_zeros`, `replace_zeros_gbm`, `replace_zeros_mult`, `assoc_network`, `abundance_classes`, `ace`, `alt_gower`, `ancom`, `ancombc_trend`, `anosim`, `assembly_processes`, `assoc_cohesion`*, `assoc_network_random`*, `assoc_network_vulnerability`, `assoc_pairs`, `berger`, `beta_mntd`, `beta_mpd`, `beta_nti`, `bioenv`, `bray_gradient`, `brillouin`, `ca`, `canberra`, `capda`*, `chao1`, `chao_jaccard`, `chebyshev`, `chisq_distance`, `chord`, `clark`, `coinertia`*, `conqur`, `conqur_tune`, `core_abundance`, `core_features`, `core_occupancy`, `count_rollup`, `dca`, `diablo_tune`*, `divergence`, `dominance`, `dpcoa`, `dysbiosis_score`, `faith`, `feature_volatility`, `filter_features`, `first_distances`, `fisher`, `gini`, `goods_coverage`, `gower`, `hamming`, `hellinger`, `horn`, `icamp`*, `indicator_species`*, `inv_simpson`, `isomap`, `jaccard`*, `jaccard_nestedness`, `jaccard_turnover`, `largevis`*, `lda`, `log_ratio_features`, `mahalanobis_distance`, `manhattan`, `mantel`, `mantel_partial`, `matusita`, `mcintosh`, `mcintosh_evenness`, `mds`*, `menhinick`, `mntd`, `mntd_ses`, `morisita`, `motyka`, `mpd`, `mpd_ses`, `mrpp`, `nmds`*, `nodf`, `nodf_test`, `normalized_unifrac`, `observed`, `ochiai`, `pacmap`*, `pairwise_letters`, `pcoa`*, `percentile_norm`, `permanova_power`, `phate`*, `predict_rf`, `procrustes`*, `procrustes_test`*, `prune_tree`, `psym_chisq`, `qmp_rarefy`, `qmp_scale`, `rarefy`, `raup_crick_bray`, `raup_crick_null`, `read_tree`, `replace_zeros_bl`, `replace_zeros_czm`, `replace_zeros_sq`, `root_midpoint`, `shared_features`, `simpson`, `simpson_evenness`, `soergel`, `soergel_balanced`, `sorensen`, `sorensen_nestedness`, `sorensen_turnover`, `sourcetracker`, `sparcc`*, `splsda_tune`*, `squared_chisq`, `squared_chord`, `squared_euclidean`, `squares`, `stochasticity_ratio`, `strong`, `structural_zeros`, `titan`*, `tsne`*, `umap`*, `unweighted_unifrac`, `valencia`, `variance_adjusted_unifrac`, `vif`, `volatility`, `wave_hedges`, `weighted_beta_mntd`, `weighted_beta_mpd`, `weighted_mntd`, `weighted_mpd`, `weighted_nodf`, `weighted_unifrac`, `zero_pattern`

<!-- END survey -->
