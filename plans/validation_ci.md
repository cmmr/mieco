# The validation tier on GitHub, and memory that an error left behind

2026-12-29. Two things: why the first weekly run of the validation tier failed on every platform, and an audit of `src/core` for memory of its own that a kernel loses when
a later call fails. (And the accuracy that `fixed_math.h` claims.)

## A. The run of 2026-12-28 (52374487991, commit 2e18ee50)

Ten jobs failed (five Linux, five Windows). **The four macOS jobs never ran**: GitHub had no machine for them within 15 minutes, and gave up. So nothing is known of the validation tier on a Mac.

All of Linux's failures were had again here, to the last digit, with OpenBLAS in the place of the reference BLAS (`LD_PRELOAD` of Ubuntu's `libopenblas0-pthread`, unpacked in a scratch folder, no installation) under R 4.6.2 and 3.6.3: that is what differs between GitHub's Linux and this machine. Windows'
could only be reasoned out, with MinGW-w64 11 under Wine for the C library.

| Test | Where | Cause | What was done | Sure? |
|:--|:--|:--|:--|:--|
| `test-feast.r` 208: `sourcetracker()` 0.594 off (also 0.583, 0.575, 0.025) | all Linux, 3 of 5 Windows | **The test.** It simulated the mixture that it has a stored answer for. `rmultinom()` skips a draw when the last probability left is 1, and makes one when it is 1 but for rounding; that hangs on the last bit of a matrix product (BLAS) and of a sum. One draw more moves the stream, and all that is drawn after it, the true proportions too, is another mixture. | The mixture is stored (`expected/feast_mixture.rds`). | Confirmed: moving the probabilities by a unit in the last place gave the same four figures here, to 13 digits; `sourcetracker()` itself gives the same bits for 1 to 4 threads, and a whole number of draws for any BLAS (it calls none). |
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
