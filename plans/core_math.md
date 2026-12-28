# The elementary mathematics of the core

An inventory of what `src/core` calls of the C library's mathematics, and a check of the functions that it has of its own
(`src/core/fixed_math.h`), 2026-12-28. Nothing in the core was changed. It began as the first two steps of making every function give the
same bits on every platform; the owner ended that ("Not pursued", below).

## In short

- `src/core` calls **22 functions whose last bit the C standard leaves open**, from 891 places. `log()` (284 places, 74 files) and `exp()` (183, 48) are over half of them; `pow()` 96, `log1p()` 65,
  `log10()` 52 (mostly plots), `cos()` 51 and `sin()` 49 (plots and geodesics), `log2()` 27, `expm1()` 26, `atan2()` 22. The other twelve are called from 36 places.
- Everything else that computes is exact, or rounded one way by IEEE 754: 19 functions, 2,269 places. **MinGW's `fma()` is not**, and the core calls it in two files.
- `fixed_math.h` gave the same bits in all nine builds tried. Four of its functions are as good as glibc's or better (`fx_exp()`, `fx_qlog()`, `fx_log2()`, `fx_powf()`). The other four are right to 1 to 4 units of the last place, **worse than its header says** for
  `fx_atan2()`, `fx_hypot()` and `fx_sincos_turn()`.

## The inventory

`python3 data-raw/core_math/inventory.py` prints it, with the files. It counts the text (without comments and strings), so a call within a loop is one place; it says nothing of how often a place is reached. It includes the vendored geodesics and moxi.

**Not exactly specified** (the C library's to round):

| Function | Places | Files | Where most |
|:--|--:|--:|:--|
| `log` | 284 | 74 | `edger_glm.c` 15, `alpha_div.c` 12, `deseq2.c` 11, `dmm.c` 10, `beta_div.c` 9, `normalize.c` 9 |
| `exp` | 183 | 48 | `edger_glm.c` 17, `corncob.c` 12, `deseq2.c` 11, `dist_noncentral.c` 10, `metagenomeseq.c` 10 |
| `pow` | 96 | 39 | `coda_lasso.c` 12, `alpha_div.c` 8, `figure.c` 7, `plot_scatter.c` 6, `edger_disp.c` 5 |
| `log1p` | 65 | 28 | `edger_glm.c` 8, `corncob.c` 6, `dist_normal.c` 5, `nb_glm.c` 5 |
| `log10` | 52 | 18 | `plot_scatter.c` 16, `figure.c` 6, `plot_bar.c` 4 |
| `cos`, `sin` | 51, 49 | 11, 11 | `geographiclib/geodesic.c` 14, 13; `plot_sets.c` 11, 11 |
| `log2` | 27 | 19 | `limma.c` 4, `random_forest.c` 3 |
| `expm1` | 26 | 7 | `dist_beta.c` 10, `beta_div.c` 6 |
| `atan2` | 22 | 6 | `geographiclib/geodesic.c` 17 |
| `hypot` | 8 | 2 | `geographiclib/geodesic.c` 6, `dbmem.c` 2 |
| `atanh` 5, `tanh` 4, `atan` 4, `lgamma` 4, `asin` 2, `tan` 2, `sinh` 2, `cosh` 2, `asinh` 1, `cbrt` 1, `exp2` 1 | 28 | | `stats_tests.c`, `mirkat.c` (Davies' method), `feast.c` (`lgamma`), `limma.c` (`exp2`) |

The heavy users are the count models (`edger_glm.c`, `deseq2.c`, `corncob.c`, `dmm.c`, `metagenomeseq.c`), the distributions (`dist_*.c`), diversity (`alpha_div.c`, `beta_div.c`) and `normalize.c`, through which every log ratio goes. The core's own log-gamma
(`special_gamma.c`) is made of `log()`, so that only `feast.c` calls the library's.

**Exact, or rounded once by IEEE 754**: `sqrt` (721), `sqrtf`, `fma`, `fabs` (909), `floor`, `ceil`, `trunc`, `round`, `rint`, `nearbyint`, `fmod`, `remainder`, `remquo`, `ldexp`, `frexp`, `nextafter`, `copysign`, `fmin`, `fmax`. Two of them hold only if the library keeps to the
standard. Measured with MinGW-w64 11.0.1 (Ubuntu's, its static library, under Wine), on 5 million random arguments near 1:

- `fma()` was not the correctly rounded value in 28 in 100, and as the rest of a product, `fma(x, y, -x * y)`, in 11 in 100. The core calls it at `coda_lasso.c:200` (a sum of a likelihood: a last bit) and at
  **`plot_heat.c:91`, which asks whether that rest is 0**, to round halfway values to the even one "on every platform": there a wrong answer can choose the other number. Whether Rtools' library does the same was not tried.
- `sqrt()` as a library call was wrong in 2 in 10,000. GCC compiles the core's calls to the processor's instruction (at `-O2`, seen for a positive argument), which is right; at `-O0` it would call the library.

**Text and sorting**: `strtod` (21 places) and `atof` (1), `snprintf` (56) and `mi_vsnprintf` (16), `qsort` (135 places, 82 files). C says neither how `strtod` rounds the last digit nor in which order `qsort()` leaves ties. In the survey
([perturbation.md](perturbation.md)), ties left in the opposite order changed no result. Reading and writing numbers was not measured.

## `fixed_math.h`

Held to MPFR (4.2.2, through gmpy2): 400,000 random arguments (half with exponents spread over all that the function takes, subnormal numbers too, half over its ordinary range), every half from -150 to 1,500 (functions of one argument), the edges (0, -0, infinities, NaN, the largest and smallest
numbers, the limits of overflow), and the hard cases, near a rounding boundary, that CORE-MATH lists for the same function (up to 300,000). *Units* are units in the last place: 0.5 is the best there is.

| Function | From | Worst, units | Not the nearest double, of 1,000 random arguments | glibc 2.39's | Its header says |
|:--|:--|--:|--:|:--|:--|
| `fx_exp` | Arm's Optimized Routines v24.01 (MIT) | 0.506 | 0.7 | 0.506; 0.5 | below 0.52 |
| `fx_qlog` | the same | 0.504 | 0.05 | 0.504; 0.05 | below 0.53 |
| `fx_powf` (single precision) | the same | 0.502 | 0.5 | the same | below 0.82 |
| `fx_log2` | mieco's own: a series, in pairs of doubles | 0.500000 | none of 400,000 | 0.507; 0.1 | correctly rounded |
| `fx_log` | mieco's own: a series | 0.74 | 18 | 0.504; 0.05 | about 1 at most |
| `fx_sincos_turn` | mieco's own: Taylor's series | 1.77, 1.79 | 204, 203 | (has none) | about 1 at most |
| `fx_hypot` | mieco's own | 1.87 | 88 | 0.79; 2.7 | about 1 at most |
| `fx_atan2` | mieco's own: Taylor's series after halving the angle twice | **4.08** | 286 | 0.52; 0.6 | 3 |

- **`fx_log2()` is not correctly rounded in every case**, as its comment has it: of 36,589 other arguments, nearly all of them CORE-MATH's hard cases, 6,650 come out as the neighbour of the nearest double (by less than a millionth of a unit too much). In random arguments it doesn't happen.
- `fx_hypot()`'s worst cases are where it scales (above 1e150, below 1e-140); it gives NaN for two infinities, or an infinity and a NaN, where C says infinity.
- `fx_atan2()` gives NaN for two infinities, pi for (-0, negative), where C says -pi, and 0 for (0, -0), where C says pi. (The table's figures are without these.) Else 32,503 of 431,053 values are off by more than one unit. It is called by `euler.c` only, and `fx_hypot()` by `lanczos.c` and `dbrda.c`. Whether any of them
  can hand it such arguments was not looked into.
- They are used by: the random draws (`fx_exp`, `fx_qlog`), `size_factors.c` (`fx_log2`), `tsne.c`, `umap.c`, `phate.c`, `euler.c`, `rademu.c`, `lanczos.c`, `dbrda.c`, `stats_order.c`.

**The same bits**: every value of all eight, in nine builds: GCC 13 on x86-64 at `-O0`, `-O2` and `-O3 -march=native`, and with `-march=haswell -ffp-contract=fast`; Clang 18 with and without `-march=haswell`; GCC for Arm (aarch64, under QEMU); MinGW with and without `-march=haswell` (under Wine). **Not run:** macOS, real Windows, real Arm.
Beside them, on the same arguments, the libraries' own functions: all 27 looked at differ between glibc and MinGW's; between glibc on x86-64 and on Arm, `cbrt`, `hypot`, `lgamma`, `erf`, `exp2`, `erfc`, `tgamma` and (6 values) `acosh`; and glibc by itself between a processor with a fused multiply-add and one
without, for all but `exp2`, `cbrt` and `hypot` of the 27 (its choice was switched by `GLIBC_TUNABLES`).

To run it again (gmpy2 and numpy in a virtualenv; `-` in place of the clone leaves out the hard cases):

    python data-raw/core_math/inputs.py <a clone of CORE-MATH, or -> <dir>
    sh data-raw/core_math/build.sh - <dir> <that python>

**Worth a small mend, for the owner to say** (none was made): the header's figures for `fx_atan2`, `fx_hypot`, `fx_sincos_turn` and `fx_log2`; and `plot_heat.c`'s `fma()`.

## Not pursued: the same bits everywhere

The owner's decision of 2026-12-28 ([core_library.md](core_library.md), Progress):

- No comparable software promises it.
- Differences of 1e-14 change no conclusion.
- Who needs exact reproduction pins an environment (a container).
- The survey of every native function under moved last bits shows that results are already determined for nearly all: 199 clean, 8 steady to 1e-9, 37 that differ only in NA against NaN, 15 only with a pseudocount of 3e9 or 1e12 beside counts or the like.
  Of the 38 left, one is no fault (`predict_en()`), three move often on ordinary data (`conqur()`, `conqur_tune()`, `coda_lasso()`: 18 to 20 of 31 studies), and four seldom (`corncob()` 3; `edger()`, `edger_lrt()`, `coda_lasso_pairwise()` 2). The others need ties, few features, groups of zeros or
  designs whose columns say the same.

**What mieco promises instead:** the same result from R, Python and the command line on one machine, and agreement across platforms to a stated tolerance.

*A condition of the first promise:* the three must use the same C library. A program linked statically (`MIECO_CLI_STATIC`, the default on Windows) carries its own `exp()` and `log()`, which can be others than those R uses on the same machine. Not measured.

### What had been started, and is left as it is

Stopped by that decision. The files are in `data-raw/core_math/` (`port.sh`, `core_math.h`, `fma_test.c`, `wire.sh`); nothing uses them.

- **CORE-MATH** (gitlab.inria.fr/core-math, at 441f0ee, 2026-12-22). Its `LICENSE` is MIT, and each double-precision file used has the same text and its authors' copyright. It has correctly rounded versions of all 22 functions of the inventory, and of `acos`, `acosh`, `erf`, `erfc` and `tgamma`.
- `port.sh` makes its 22 portable C (no errno, exception flags or `<fenv.h>`; a fused multiply-add of its own, by Boldo and Melquiond's method, with musl's `fma()`, MIT, for extreme arguments; that one agreed with the processor's on 200 million triples).
  **All values were the nearest double, and the same bits in nine builds** (12.6 million values in each). With MinGW's `fma()` its own files were not: that is how the fault above was seen.
- Speed, in ns a call, on one machine, throughput: with the processor's fused multiply-add `exp` 6.0 (glibc 4.2), `log` 5.2 (3.2), `pow` 16.5 (11.8), `lgamma` 18.5 (14.6), `log1p` 7.6 (11.0), `expm1` 7.4 (12.9), `log10` 6.4 (6.8). Without one, much slower: `exp` 17, `log` 91, `pow` 253. So each would be there twice on x86-64,
  chosen by the processor: 0.84 MB more of machine code.
- A scratch copy of the core with them was built once (with a fault in `cpus.c`, from the order of headers) and **never run**: how mieco's results would change, and what whole calls would cost, is not known.
- **NA against NaN** is a fault apart from all this (37 functions; `data-raw/perturb/survey.csv`, kind d). Where an NA and a NaN meet in a sum, the processor gives the first of the two operands, and the compiler chooses which that is. The rule would be that NA wins; it belongs where a pair's terms are summed in
  `beta_div.c`, and where `count_rollup()` sums a group's features. The size of the change was not worked out.
