# The validation tier on GitHub, and memory that an error left behind

2026-12-29. Two things: why the first weekly run of the validation tier failed on every platform, and an audit of `src/core` for memory of its own that a kernel loses when
a later call fails. (And the accuracy that `fixed_math.h` claims.)

## A. The run of 2026-12-28 (52374487991, commit 2e18ee50)

Ten jobs failed (five Linux, five Windows). **The four macOS jobs never ran**: GitHub had no machine for them within 15 minutes, and gave up. So nothing is known of the validation tier on a Mac.

All of Linux's failures were had again here, to the last digit, with OpenBLAS in the place of the reference BLAS (`LD_PRELOAD` of Ubuntu's `libopenblas0-pthread`, unpacked in a scratch folder, no installation) under R 4.6.2 and 3.6.3: that is what differs between GitHub's Linux and this machine. Windows'
could only be reasoned out, with MinGW-w64 11 under Wine for the C library.

| Test | Where | Cause | What was done | Sure? |
|:--|:--|:--|:--|:--|
| `test-feast.r` 208: `sourcetracker()` 0.594 off (also 0.583, 0.575, 0.025) | all Linux, 3 of 5 Windows | **The test.** It simulated the mixture that it has a stored answer for. `rmultinom()` skips a draw when the last probability left is 1, and makes one when it is 1 but for rounding; that hangs on the last bit of a matrix product (BLAS) and of a sum. One draw more moves the stream, and all that is drawn after it, the true proportions too, is another mixture. | The mixture is stored (`expected/feast_mixture.rds`). | Confirmed: moving the probabilities by a unit in the last place gave the same four figures here, to 13 digits; `sourcetracker()` itself gives the same bits for 1 to 4 threads, and calls no BLAS. |
| `test-core_charts.r` 11: two figures' hulls "moved" | Linux but for 22.04 | **mieco**, slightly. `ov_hull()` began at the leftmost point and dropped points along a side, by exact comparisons: with samples whose parts are in the same ratios, points are level or on a line but for rounding, and rounding chose the first vertex, and which of the points on a side was one. The same polygon, listed otherwise (`ternary_plot()`'s attribute `hulls` too). | The hull is its corners alone, from the leftmost, lowest one, to 1e-12 of its size. Two stored figures drawn again. `test_core.c`: `test_hull()`. | Confirmed here with both BLAS |
| `test-core_linalg.r` 115: eigenvalues without vectors | all Linux, Windows with R 3.6 | The test: where R isn't on the reference BLAS it allowed 1e-9 absolute, for a matrix whose largest value is 1e8 and smallest 1e-8. The other checks there are relative to the largest. | The same rule as theirs: 1e-13 n of the largest. | Confirmed |
| `test-ord_surface.r` 153: the grid inside the hull, with `hull = FALSE` | Linux, R-devel and 3.6 | The test asked for the same bits of mgcv's predictions at more and at fewer points; OpenBLAS adds a product up in an order that depends on its size. | 1e-12 | Confirmed |
| `test-largevis.r` 58-65: stored fingerprints | all Windows | The test: a fingerprint of whole numbers has a sum of `cos()`, whose last bit is the C library's. (Count, sum and sum of squares were stored too.) | Those three exactly; the fourth to 1e-6, where one changed number makes about 1. | Inferred: the printed difference doesn't say which of the four |
| `test-alpha_gam.r` 280: a new session prints nothing | all Windows | The test: `system2(env =)` on Windows puts the variables before the program's arguments, which only R and make understand; `Rscript` takes them for a file. | A script file, and `Sys.setenv()`. | Inferred |
| `test-core_text.r` 24: numbers of 16 digits | Windows but for R 3.6 | MinGW's `strtod()`, which the core calls, takes the 16 digits of the double just below a power of 2 for that power: one unit up. 44 of 122,642 numbers under Wine, and none with 4, 10, 18 or more digits, which is the pattern of the failure. R reads with another function. | Windows: within one unit. (A reader of our own isn't worth it: `mi_number_text()` writes numbers that read back.) | The C library's fault confirmed under Wine; that it is Rtools' too, inferred |
| `test-core_text.r` 23: numbers written and read back | Windows, R 3.6 | Its old C library doesn't get every number back from 17 digits. | There: within one unit. | Inferred, the size not seen |
| `test-formula.r` 100: `sqrt()` | Windows, R 3.6 and 4.5 | R's own: MinGW's `sqrt()` rounds twice (459 of 2 million, under Wine). 2^-45 is one unit of a root of 128 to 256; the test allowed 1e-14 absolute. | Relative to the value | The library's fault confirmed under Wine |
| `test-core_math.r`: `qnbinom()`; `test-core_stats.r`: `phyper()` | R 3.6 | R 3.6's own errors: its search stops at 29 where its `pnbinom(0)` is above the probability already; `phyper(log.p = TRUE)` is NaN for a certainty. | Not asked of R 3.6. | Confirmed here with R 3.6.3 |
| `test-core_charts.r` 31: a figure "without marks" | R 3.6 | The test's reader of PDFs knew a page of drawing by lines ending in `m` or `re`; R 3.6 ends the path on the same line, and a figure of bars alone has no other line. | The reader | Confirmed |

**No test was loosened whose difference isn't explained.** With R 3.6 on the reference BLAS (only here), `chol()`'s message has another word: the helper knows it.

**To run, by hand** (the coordinator or the owner): "R CMD check" with `tiers` = validation, once this is on main. It is the first look at a Mac, and confirms or refutes Windows' "inferred".

## B. Memory of a kernel's own, across what can fail

Every `malloc()`, `calloc()` and `realloc()` of `src/core` (about 100 places in 24 files) was read for what can leave before its `free()`: `mi_alloc()`, `safe_malloc()`, `mi_error()` and its kin, a check for an interrupt, a warning (which R can turn into an error), and `run_parallel()`, which raises for a worker
that had no memory. Workers are not at risk: nothing they call raises.

What was lost, by file:

| File | What, and when | Mended by |
|:--|:--|:--|
| `halla.c` | The list of blocks found, when the copy that the caller gets was refused | The list is the call's own memory (`mi_alloc()`), and is what the caller gets |
| `random_forest.c` | `rf_permutation()`: a pair of arrays per tree and the rows (12 blocks for 5 trees), when a count per feature was refused: `random_forest()`, `feature_volatility()` | That one is asked for first |
| `ancombc.c` | The pseudoinverses of ill-conditioned columns, made by workers: at any of some 20 exits after them | The workers say which features need one; the memory for all is then `safe_malloc()`'s, in one piece, and a second pass over those features fills it. The same bits. |
| `dataset.c` | A dataset being made (itself, its nodes, its file), at any later exit of its call | `mi_call_reset()` frees the one being made; `mi_dataset_made()` ends that |
| `moxi_read.c` | What moxi's library held for files that are to outlive their call (up to 142 blocks): asked of `malloc()` directly | In the same list as the others until the call can't fail any more (`mi_moxi_outlive()`) |
| `moxi_read.c` | An array of a held dataset, half read by another call: the file counts who has it, and the count never came back to 0 | `open_array()`, `close_array()`: those open are in sight, and dropped at the call's end |

So six, beside the two mended before (`call_forest.c`'s `kept_trees`, `coda_lasso_pairwise.c`'s pairs), which hold until the next call of the same function frees them. **Nothing found** in the other files with raw allocations: `assoc_network.c`, `coda_lasso.c`, `cpus.c`, `dirmult_lm.c`, `dmm.c`, `hill_extrapolation.c`,
`pacmap.c`, `permdisp.c`, `spiec_easi.c` (freed in the worker or before anything that raises), `parallel.c` (the pool's threads, kept on purpose), `memory.c`, `standalone.c`, `value.c` (the pools themselves). `safe_malloc()`'s memory is freed when the call ends or by the next `init_n_ptrs()`.

Found by the way: memory refused while a BIOM table was written, or a file read into a dataset, was reported as an *input error* of `counts` or `file`; now as what it is.

**The test** (`src/core/tests/test_core.c`). The allocations of the core are counted (`--wrap` of `malloc()`, `calloc()`, `realloc()`, `free()` and `realpath()`: Linux and MinGW, not a Mac), so that a leak is seen without a sanitizer: what a call leaves is counted when it is left again each time.
With `MIECO_STARVE_ALL=<seconds>` each of the 1,277 calls by name in the file (internal ones too) is made again without its first allocation, then its second, to the last, and ended at its every check for an interrupt and its every warning, for up to so many seconds each, in an order that is spread evenly wherever it stops. `ctest` runs that as
`core_exits` with 0.05 s (some 240,000 exits, 2.5 minutes here, 24 with the address sanitizer on a busy machine; about 390 of the calls at some of their places only, and those above 2 s at none). Once, by hand, with 6 s: 655,000 exits, all but 39 calls walked whole, and nothing left behind. Run on the
code before, it finds each of the six; and it passes with Clang's thread sanitizer and on Windows' MinGW under Wine (0.02 s), where moxi's library says that a file can't be opened when it had no memory for its name.

What it doesn't reach: kernels that only R's glue calls (read, not run); a level of `split` that ends by an input error; which allocation is the k-th varies between runs when several threads ask.

## C. `fixed_math.h`

The comments now have the figures of [core_math.md](core_math.md). No code changed. **Can a caller pass what `fx_atan2()` and `fx_hypot()` mishandle?**

- `fx_atan2()`, in `euler.c` alone. *Two infinities:* only from an ellipse whose parameters are infinite, which the fit's rule (a finite sum that is smaller) never keeps. *-0:* yes, as `q` of an ellipse with `p` below 0, and as a crossing's coefficient: the angle is then pi, not -pi. Half of it is an
  ellipse's (the same axis), and a crossing's is taken modulo a turn, so the figure is the same but for the sign of a half turn's quarter in the `angle` of an ellipse. *(0, -0):* no: both can only be 0 where the two ellipses are the same, which is asked before.
- `fx_hypot()`, in `lanczos.c` and `dbrda.c` (the QL steps). One infinity beside a finite number is right. Two need a matrix that has an infinity already, or squares beyond 1e308 (distances above 1e154): then the eigenvalues are NaN in any case. The sign of 0 doesn't matter to it.

## Seen, not changed

- `euler.c`, `ell_cross()`, two circles that all but touch: `sqrt((r1 - f0) (r1 + f0))` is NaN when `|f0|` is between `r1` and `r1 + r2`, with `r2` below 1e-13 of `r1`; `fmax(0, ...)` would do. Never seen to happen.
- Nothing was run on a Mac, on real Windows or on Arm.
- `coda_lasso()` without memory for a slot goes on by its direct moves, and gives a result that is the same but for rounding. The test allows it 1e-7 there, and asks everyone else for the same result. (`coda_lasso.c` is another branch's.)
