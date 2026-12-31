# Testing: three tiers

Set 2026-12-21, at the owner's request: "See if mieco's test suites can be
streamlined a bit to have them finish faster. Tests that were added to
confirm correctness of our implementation during development doesn't need
to be rerun on every build. I would like to get to 100% code coverage
either with tests or the #nocov flags for lines that are hard to reach."

The rule every method follows is in [README.md](README.md), "Tests". This
file says why, how the existing tests were moved, and what was measured.

## The rule

1. **cran** (`tests/cran/`, in the tarball, everywhere): every export runs on
   a tiny input with at most 2 threads and returns the right class and
   shape. No stored values.
2. **build** (`tests/full/build/`, every push and PR, every platform, a
   few minutes): would a failure mean *this change broke something*? Stored
   regression values for every export, argument checks and their messages,
   the result contract, edge cases, the schema's static consistency, one
   `cpus` 1 vs 2 check per threaded method. With cran: 100% of `R/` and
   `src/`.
3. **validation** (`tests/full/validation/`, weekly, by hand, before a
   release, on R-hub): would a failure mean *the method may be wrong here*?
   Parity with the references across datasets and options, sweeps, large
   inputs, thread-count matrices, long permutation and bootstrap runs, the
   schema checked against every function's behaviour.
4. A block that takes more than 0.25 s or makes more than 40 checks is
   validation, unless the build tier needs it for coverage.
5. A method has a file of the same name in each tier it needs; both read
   the shared fixtures in `tests/full/expected/`.

## How it works

- `tests/tinytest.r` runs `tests/cran/` always, then `tests/full/build/`
  when `tests/full/` exists (a source checkout, or a CI build that deleted
  `^tests/full$` from `.Rbuildignore`), then `tests/full/validation/` when
  `MIECO_TESTS=validation`. `MIECO_TESTS=cran` stops after the first.
- The build tier runs with `at_home = FALSE`, the validation tier with
  `at_home = TRUE`, so the older files' `if (at_home())` blocks (more
  threads, more cases) run only in validation.
- `MIECO_TEST_SHARD=i/n` takes every n-th file of the tiers that run
  (build first, then validation); R-hub's valgrind job uses it.
- A test file left directly in `tests/full/` stops the run with a message
  naming it.
- `tests/full/` keeps what both tiers share: `helper.r` (the runner
  sources it), `expected/` (fixtures), `schema_probes.r`,
  `schema_needs.r`, `regression.r`, `alpha_gam_mgcv.r` and
  `schema/` (what the entries of `mieco_schema()` are made of). Tests read them through `../`.
- Why directories, not an environment variable read inside each file
  (lme4's way) or tinytest's `at_home()` alone: the tier of a test is
  where its file is, visible in a listing and in a diff; R CMD check, covr
  and the shards need nothing new; a file moves between tiers with
  `git mv`. The variable only chooses how far the runner goes.
- In prose, `tests/full/{build,validation}/test-<name>.r` means the file of
  that name in each tier.

- The runner attaches a copy of mieco's namespace, so that tests can call
  internal functions, and removes the copy's `.__NAMESPACE__.` (2026-12-23).
  With it, R took the copy for a namespace among the global environments, and
  its byte compiler stopped with an error at every function a test defines,
  each time one was called; and each failure ran full garbage collections,
  whose time grows with what is in memory. `test-nonsyntactic_names.r` took
  60 s alone, 50 of them in collections, and 10 minutes after
  `test-mieco_schema.r` (which leaves 400 MB of results and cached schema) in
  the same process; now 12 s and 10 s. `test-mieco_schema.r` went from 303 s
  to 124 s. A script that attaches the namespace to run a test file should do
  the same.


## Moving a file into the tiers

Branches cut before this change add `tests/full/test-<name>.r` (most with
a line `# ---- validation ----`: the fast tests above it, the validation
tests below). After merging such a branch:

1. **New files.** Split each one:

   ```sh
   R CMD INSTALL --preclean --library=<scratch lib> .     # the merged code, -O2
   R_LIBS=<scratch lib> Rscript data-raw/split_tests.r tests/full/test-<name>.r ...
   ```

   With the separator line, the tests above it go to
   `tests/full/build/`, those below to `tests/full/validation/`. Without
   it, the script times each top-level expression and applies the rule
   (more than 0.25 s, more than 40 checks, `at_home()`, or thread counts
   above 2: validation; the cheapest thread comparison stays in build).
   Either way each part keeps the setup it reads (fixtures, inputs,
   helper functions, the random-number stream, the graphics device), the
   paths become `../expected/` and `../schema_*.r`, and the original is
   deleted. The script runs the file once first and stops if it fails.
   A fixture added in `tests/full/expected/` stays where it is; a smoke
   line in `tests/cran/test-smoke.r` needs nothing.
2. **Edited files.** An edit to a file that existed before the tiers lands
   on one of its tier files: git follows the rename to one of them. If git
   reports a conflict there, or an edited line is in the other tier's
   file, apply the hunk by hand to the tier file that has its context
   (`grep` for it; a line of setup can be in both).
3. **New probes.** A new export's probe in `schema_probes.r` needs stored
   values: `Rscript data-raw/expected/regression.r` (with the merged code
   installed), then commit `tests/full/expected/regression.rds`.
4. Run both tiers (`MIECO_TESTS=validation`). A split file that fails
   because its tests share state the script doesn't follow (options,
   environment variables, a `trace()`): `git checkout` the original back
   and split again with `--stream` (every test that draws needs the one
   before it) or `--whole=build` / `--whole=validation`.
5. Check that cran + build still reach the method's lines (`covr`, see
   "Coverage" below); move or add build tests for what only validation
   reaches.

Tried on a scratch merge of main at 47e2bb0 (items 101, 104, 105,
106): git applied main's edits to `test-auto.r`, `test-coda_lasso.r`,
`test-nonsyntactic_names.r` and `test-random_forest.r` to the right tier
files and stopped on one conflict (`test-result_contract.r`: the edited
line is in the build file, git chose the validation one); the four new
files split at their separators and passed in both tiers; the new probes
needed `regression.r` re-run.

New tests are written straight into the tier they belong to.

## What the practice is elsewhere

Read in December 2026, briefly; what mieco takes from each is in italics.

- **R Packages (2e), "Designing your test suite"**
  ([r-pkgs.org/testing-design.html](https://r-pkgs.org/testing-design.html)).
  Test the external interface, test each behaviour in one place, put the
  effort where code is tricky or fragile, and write a test for every bug.
  On coverage: "Going from 90% or 99% coverage to 100% is not always the
  best use of your development time", and coverage is most useful as a
  guide to what is untested. *A line counted as covered should be checked,
  not merely run; the last few percent are better marked `nocov` with a
  reason than reached with contrived tests.*
- **rOpenSci Dev Guide, "Packaging guide"**
  ([devguide.ropensci.org/pkg_building.html](https://devguide.ropensci.org/pkg_building.html)).
  "Avoid long running tests and examples"; skip them on CRAN but keep
  running them elsewhere, on CI. *Long tests are not deleted; they move
  to a tier that still runs.*
- **CRAN Repository Policy**
  ([cran.r-project.org/web/packages/policies.html](https://cran.r-project.org/web/packages/policies.html)).
  Checking should take "as little CPU time as possible"; long-running
  tests may be optional, but what runs should still "exercise all the
  features of the package"; never more than two threads. *The CRAN tier
  stays a smoke test of every export, at most two threads.*
- **tinytest's vignette** (`vignette("using_tinytest")`, section "Skipping
  tests on CRAN"). tinytest can't tell CRAN from elsewhere; a package
  passes `at_home` to its runner from something it controls, such as an
  environment variable ("HONEYIMHOME"). *MIECO_TESTS is that variable;
  the build tier runs with `at_home = FALSE` and the validation tier with
  `at_home = TRUE`, so the existing `if (at_home())` blocks keep their
  meaning.*
- **lme4**, `lme4_testlevel()`
  ([reference](https://lme4.github.io/lme4/reference/lme4_testlevel.html)).
  One environment variable, `LME4_TEST_LEVEL`, defaults to 1 ("light")
  and larger values run more; files and blocks are gated on it. *A level
  read in one place, so that a test's tier is visible in its file.*
- **data.table**, `test.data.table()`
  ([reference](https://search.r-project.org/CRAN/refmans/data.table/html/test.data.table.html)).
  The main suite (`tests.Rraw`) runs everywhere; tests that need other
  packages (`other.Rraw`) and memory tests (`memtest`) run on request and
  before releases. *Separate scripts per tier, chosen by an argument or an
  environment variable.*
- **SciPy**, "Running SciPy tests locally"
  ([docs.scipy.org](https://docs.scipy.org/doc/scipy/dev/contributor/devpy_test.html)).
  The default run skips tests marked `slow`; `-m full` adds them; tests
  marked `xslow` (minutes each) run only with `SCIPY_XSLOW=1`. A
  discussion on SciPy's pull request #20487 (read only in a search
  summary) notes that the `xslow` tests are hardly ever run.
  *A slow tier must have a schedule of its own (here, weekly and before a
  release), or it rots.*
- **Stan Math's distribution tests**
  ([wiki](https://github.com/stan-dev/stan/wiki/Testing:-Probability-functions)).
  Unit tests run on every change; the generated distribution tests, many
  thousands of configurations of each density, are a separate, long
  stage. *Exhaustive configuration sweeps are their own tier.*
- **Google Testing Blog, "Code coverage best practices"** (Arguelles,
  Ivanković and Bender, 2020;
  [testing.googleblog.com](https://testing.googleblog.com/2020/08/code-coverage-best-practices.html);
  the post's text didn't load here, so this is from search summaries).
  Coverage tells you what is *not* tested; a high number doesn't mean the
  covered code is checked; no single percentage suits every project.
  *Coverage is a floor that the build tier must keep (100% with `nocov`
  marks that say why), not a measure of how good the tests are.*
- **The test pyramid** (Fowler,
  [martinfowler.com/bliki/TestPyramid.html](https://www.martinfowler.com/bliki/TestPyramid.html);
  Vocke, "The Practical Test Pyramid",
  [martinfowler.com/articles/practical-test-pyramid.html](https://martinfowler.com/articles/practical-test-pyramid.html)).
  Many fast, focused tests; few slow, broad ones; test the contract, not
  the implementation. *The build tier checks each function's contract and
  stored results; the validation tier holds the broad, slow comparisons.*
- **Testing scientific software** (Kanewala and Bieman, "Testing
  scientific software: a systematic literature review", 2014,
  [arXiv:1804.01954](https://arxiv.org/abs/1804.01954)). The oracle
  problem (no simple way to know the right answer) is the main difficulty;
  the answers are pseudo-oracles (another implementation), analytical
  solutions, and metamorphic relations (a known change in the input gives
  a known change in the output). *mieco's oracle is the reference
  implementation, in the validation tier. The cheap metamorphic checks
  (permuting samples permutes results, scaling counts leaves proportions
  alone, cpus doesn't change anything) are good build-tier checks: they
  need no stored values.*

## What was measured (2026-12-21)

On the development machine (4 cores, R 4.6.2, gcc 13.3, mieco installed at
`-O2`), shared with other work: the load average was 6 to 11 during most
runs, so wall times are inflated and noisy. CPU time (user + system of the
test process, threads included, not R's start-up) is the steadier
measure, and is what the tables give.

| | Files | Checks | CPU time |
|:--|--:|--:|--:|
| **Before**: CRAN suite | 1 | 978 | ~8 s |
| **Before**: full suite (every push, every platform) | 188 | 122,564 | 1,082 s |
| **After**: cran | 1 | 978 | ~8 s |
| **After**: build (every push, every platform) | 186 | 34,762 | 284 s |
| **After**: validation (weekly, by hand, R-hub) | 168 | 95,768 | 991 s |

- Every push now runs 28% of the checks and 26% of the CPU time it ran
  before. Through `tests/tinytest.r`, in one process, cran + build took
  404 s of wall time and 293 s of CPU (the build tier 6 min 29 s of it),
  with the machine's load average at 6 to 7: on an idle 2-core runner,
  expect 3 to 5 minutes.
- Validation and build together hold more checks than the old suite
  (130,530 against 122,564): a validation file repeats the setup it needs,
  and the few build tests that a validation test reads (a fitted model, a
  drawing) run in both.
- Where the old suite's time went: 120 of its 30,092 top-level expressions
  took 62% of it (schema sweeps: `test-mieco_schema.r` 208 s,
  `test-schema_needs.r` 136 s, `test-nonsyntactic_names.r` 42 s,
  `test-schema_choices.r` 38 s; `test-pairwise_letters.r` 53 s), and 230
  expressions made 77% of the checks (parity loops over reference cases,
  exhaustive sweeps). Those are the validation tier now.
- The build tier's biggest files are those whose tests the coverage needs:
  `test-plot.r`, `test-probes.r`, `test-coda_lasso.r`, `test-deseq2.r`,
  `test-da_sensitivity.r` (5 to 9 s of CPU each).

### How the existing tests were sorted

Mechanically, then checked by running both tiers (all pass):

1. Every top-level expression of every old file was timed and its checks
   counted (an instrumented `tinytest::run_test_file()`), and its R
   coverage recorded (covr's counters read after each expression).
2. The rule: more than 0.25 s, more than 40 checks, `at_home()`, or
   thread counts above 2 is validation (one thread comparison per file,
   the cheapest, stays in build); the rest is build.
3. Each test keeps the setup it reads: the last definition before it of
   every name it reads (a name called as a function, only definitions of
   functions), the random-number stream (from the last `set.seed()`), and
   the graphics device (a test that reads `par()` or `recordPlot()` needs
   the drawing before it); transitively. After a file's last test it
   keeps the check-free statements that undo what it kept (`dev.off()`
   for a device it opened, `options(old)`), so no file leaves a device
   open for the next. A build test that needs a
   validation test or slow setup becomes validation.
4. Greedy cover: validation expressions that alone reached a line of `R/`
   were moved back to build, best lines-per-second first, while they
   brought at least 5 lines per second and cost under 3 s.
5. Files whose tests share state the analysis doesn't follow were handled
   by hand: the graphics device as a stream in `test-lefse.r`,
   `test-limma.r`, `test-log_ratio_plots.r`, `test-plot_legend.r`,
   `test-ternary_plot.r`, `test-rarefaction_curve.r`,
   `test-composition_barplot.r`, `test-plot.r`, `test-abundance_heatmap.r`;
   whole files for `test-n_cpus.r` (environment variables and options),
   `test-subject_summary.r`, `test-ternary_plot.r`, `test-topics.r`
   (build) and `test-plot_legend.r` (a `trace()`; validation); and
   `test-alpha_gam.r`'s block on R's random-number state, all validation.
6. The table at the end lists every file.

The scripts are in the session's scratch space, not the repository;
`data-raw/split_tests.r` is the same analysis, for one file at a time
(steps 1 to 3 and 5, without the coverage step).

### Deleted outright

Almost nothing: a search for checks repeated with no change to what they
read found 16, of which 15 check state that changed in between (the
random-number state, the last legend drawn, options). The one true
repeat, `expect_error(permanova(d), '`groups` is required')` twice in
the same block of `test-permanova.r`, is gone. No test checked only base
R or a dependency. Nothing else was deleted: the evidence of correctness
is the validation tier.

Fixtures were not shrunk. The biggest (`limma.rds`, `deseq2.rds`,
`edger_lrt.rds`, `metagenomeseq.rds`, `edger.rds`: 275 to 330 kB) are
the references' outputs on realistic inputs, read only by validation
tests now; making them smaller means regenerating them with the
Bioconductor references, for no gain in the build tier's time. The one
new fixture, `expected/regression.rds` (330 kB), holds every probe's
values.

`test-probes.r` compares them with what the probes return to 1e-6 of
each value, its magnitude floored at 1/1000 of the largest in its vector
(and at 1e-5): `|got - stored| <= 1e-6 * max(|stored|, scale / 1000,
1e-5)`. It was 1e-8, floored at 1e-3, which the first CI runs
(2026-12-21) showed is finer than platforms agree: `deseq2()`'s `lfc_se`
on Windows (1e-7 relative, an iterative fit) and `ancombc2()`'s `log_fc`
of -8.6e-4 with OpenBLAS (3.4e-11 off, a difference of numbers of scale
0.4). The stored values catch changes; reference parity, in the
validation tier, stays at about 1e-10. mgcv's model objects (class
`gam`) are not stored at all: their QR factors' signs are the BLAS
library's.

Four functions are compared only where the package they call is the one
the values were stored from: `alpha_gam()` and `ord_surface()` (mgcv from
1.9), `combat_seq()` and `batch_correct()` (R's `qnbinom()` from 4.2). No
other is exempt. The second CI round (2026-12-22)
left three over it, and each was the package's to fix, not the probe's:
`tsne()` (another layout on every platform) and `umap()` (1e-6), whose
inputs differed in the last bit with the maths library, and now don't
(`src/fixed_math.h`); and `bioenv()` on macOS, whose tied distances
rounding broke. Before exempting a probe, find the bit that differs. A
maths library that differs in the last bit is easily had on Linux: an
`LD_PRELOAD`ed library that wraps `exp()`, `log()`, `pow()`, `hypot()` and
the rest and moves their results by an ulp, by a hash of the argument.
With one, eight ways, six probes moved, and each was the package's to fix
too (2026-12-23): `edger()`, `edger_exact()`, `edger_lrt()` and
`limma_voom()`, by TMM's trimming of features with equal ratios of counts
(`fx_log2()`, whose bits are the same everywhere, and glibc's);
`coda_lasso_pairwise()`, by a gradient that is at the threshold but for
rounding; and `core_features()`, by a last detection limit of `10 ^
log10(max)`. Now every probe holds, for every seed tried (13).

### Coverage

covr 4.1.0 with `-fprofile-update=atomic` (as `test-coverage.yaml`),
lines as covr counts them; the vendored GeographicLib
(`src/core/geographiclib/`) is left out (`.covrignore`).

| | `R/` | `src/` |
|:--|--:|--:|
| Before: CRAN + full suite | 98.16% (37,439 of 38,142) | 99.94% (gcov; 22 lines missed) |
| After: CRAN + build | 97.16% (37,058 of 38,142) | 99.03% (37,402 of 37,767) |
| After: CRAN + build + validation | the old suite's figures: nothing was deleted | |

So the build tier is not at 100% yet. What it misses, by file (lines):
"validation only" are reached by the validation tier, "never" by no test
at all (they were missed by the old full suite too: code added since the
November coverage work, and defensive branches), C lines either way (of
them, 22 were missed by the old suite too):

| File | R, validation only | R, never | C |
|:-----|--:|--:|--:|
| `R/mieco_schema.r` | 26 | 73 |  |
| `R/mieco_resolve.r` | 10 | 71 |  |
| `R/ord_surface.r` | 56 | 14 |  |
| `src/spiec_easi.c` |  |  | 55 |
| `R/alpha_gam.r` | 12 | 43 |  |
| `R/phylo_structure.r` | 53 | 1 |  |
| `src/feature_lm.c` |  |  | 49 |
| `R/alpha_tests.r` | 15 | 22 |  |
| `R/design.r` | 1 | 32 |  |
| `R/topics.r` | 33 |  |  |
| `R/plot_layout.r` |  | 32 |  |
| `R/batch_correct.r` | 26 | 6 |  |
| `src/hill_extrapolation.c` |  |  | 31 |
| `src/rq_simplex.c` |  |  | 28 |
| `src/nestedness.c` |  |  | 27 |
| `R/schema_specs.r` |  | 27 |  |
| `R/as_data_frame.r` |  | 25 |  |
| `src/batch_combat_seq.c` |  |  | 24 |
| `R/methods_text.r` | 1 | 20 |  |
| `src/lanczos.c` |  |  | 20 |
| `R/plot.r` | 3 | 16 |  |
| `R/coda_lasso.r` | 11 | 8 |  |
| `R/varpart.r` | 13 | 6 |  |
| `R/titan.r` | 1 | 16 |  |
| `R/count_rollup.r` | 10 | 5 |  |
| `src/cqr_simplex.c` |  |  | 14 |
| `src/nmds.c` |  |  | 14 |
| `src/pcoa.c` |  |  | 14 |
| `R/diablo.r` | 7 | 7 |  |
| `R/da_sensitivity.r` |  | 13 |  |
| `R/neutral_model.r` | 10 | 3 |  |
| `R/rarefaction_curve.r` | 13 |  |  |
| `src/lmm_slopes.c` |  |  | 11 |
| `R/plot_alpha.r` |  | 11 |  |
| `R/metric_values.r` | 1 | 10 |  |
| `R/mieco.r` | 1 | 10 |  |
| `R/lm_grid.r` | 3 | 8 |  |
| `R/hill_extrapolation.r` | 11 |  |  |
| `src/batch_conqur.c` |  |  | 10 |
| `R/backward_select.r` | 4 | 6 |  |
| `R/random_forest.r` | 5 | 5 |  |
| `src/coda_lasso.c` |  |  | 9 |
| `src/ecomatrix.c` |  |  | 9 |
| `R/core_features.r` | 2 | 7 |  |
| `R/species_accumulation.r` | 2 | 7 |  |
| `R/rarefied.r` | 9 |  |  |
| `src/sparcc.c` |  |  | 8 |
| `R/decontam.r` | 7 | 1 |  |
| `R/subject_summary.r` |  | 7 |  |
| `R/envfit.r` | 1 | 6 |  |
| `R/longitudinal.r` | 1 | 6 |  |
| `R/pairwise_letters.r` | 1 | 6 |  |
| `R/plot_ord.r` | 3 | 4 |  |
| `R/da_design.r` | 4 | 3 |  |
| `R/coda_diagnostics.r` | 5 | 2 |  |
| `R/conditions.r` | 6 | 1 |  |
| `R/maaslin3.r` | 6 | 1 |  |
| `R/rarefy.r` | 7 |  |  |
| `src/edger_glm.c` |  |  | 6 |
| `R/cross_assoc.r` |  | 6 |  |
| `R/splsda.r` | 1 | 5 |  |
| `src/philr.c` |  |  | 5 |
| `R/moran_i.r` |  | 5 |  |
| `R/plot_dist.r` | 1 | 4 |  |
| `R/lefse.r` | 4 | 1 |  |
| `src/edger.c` |  |  | 4 |
| `src/rarefied.c` |  |  | 4 |
| `R/assoc_pairs.r` |  | 4 |  |
| `R/mantel_regression.r` |  | 4 |  |
| `R/plot_tests.r` |  | 4 |  |
| `R/cca.r` | 2 | 2 |  |
| `R/deseq2.r` | 2 | 2 |  |
| `R/principal_response_curves.r` | 2 | 2 |  |
| `R/print.r` | 3 | 1 |  |
| `src/ancombc.c` |  |  | 3 |
| `R/abundance_classes.r` |  | 3 |  |
| `R/da_test.r` |  | 3 |  |
| `R/filter_features.r` |  | 3 |  |
| `R/mieco_test.r` |  | 3 |  |
| `R/ord_biplot.r` |  | 3 |  |
| `R/spiec_easi.r` |  | 3 |  |
| `R/forward_select.r` | 1 | 2 |  |
| `R/plot_da.r` | 1 | 2 |  |
| `R/rda.r` | 1 | 2 |  |
| `R/batch_conqur.r` | 3 |  |  |
| `R/feature_volatility.r` | 3 |  |  |
| `R/oplsda.r` | 3 |  |  |
| `R/plsda.r` | 3 |  |  |
| `src/mantel.c` |  |  | 2 |
| `src/null_models.c` |  |  | 2 |
| `src/pca.c` |  |  | 2 |
| `src/rarefy.c` |  |  | 2 |
| `src/rng_binomial.c` |  |  | 2 |
| `src/rpca.c` |  |  | 2 |
| `src/rpca_phylo.c` |  |  | 2 |
| `R/ancombc.r` |  | 2 |  |
| `R/assoc_network_robustness.r` |  | 2 |  |
| `R/beta_div.r` |  | 2 |  |
| `R/bioenv.r` |  | 2 |  |
| `R/capscale.r` |  | 2 |  |
| `R/dbrda.r` |  | 2 |  |
| `R/elastic_net.r` |  | 2 |  |
| `R/mantel.r` |  | 2 |  |
| `R/qmp.r` |  | 2 |  |
| `R/validate.r` |  | 2 |  |
| `R/assoc_correlation.r` | 1 | 1 |  |
| `R/community_types.r` | 1 | 1 |  |
| `R/feature_rule.r` | 1 | 1 |  |
| `R/ancombc_posthoc.r` | 2 |  |  |
| `R/dirmult_ttest.r` | 2 |  |  |
| `R/dpcoa.r` | 2 |  |  |
| `R/lda.r` | 2 |  |  |
| `R/nestedness.r` | 2 |  |  |
| `R/sourcetracker.r` | 2 |  |  |
| `R/sparcc.r` | 2 |  |  |
| `src/dbmem.c` |  |  | 1 |
| `src/diffusion_map.c` |  |  | 1 |
| `src/ebayes.c` |  |  | 1 |
| `src/limma.c` |  |  | 1 |
| `src/mieco.h` |  |  | 1 |
| `src/species_accumulation.c` |  |  | 1 |
| `R/assoc_cohesion.r` |  | 1 |  |
| `R/beta_partition.r` |  | 1 |  |
| `R/dirmult_lm.r` |  | 1 |  |
| `R/enterotype.r` |  | 1 |  |
| `R/linda.r` |  | 1 |  |
| `R/maaslin2.r` |  | 1 |  |
| `R/niche_breadth.r` |  | 1 |  |
| `R/norms.r` |  | 1 |  |
| `R/palettes.r` |  | 1 |  |
| `R/permanova.r` |  | 1 |  |
| `R/plot_log_ratio.r` |  | 1 |  |
| `R/plot_tree.r` |  | 1 |  |
| `R/secom.r` |  | 1 |  |
| `R/shared_features.r` |  | 1 |  |
| `R/umap.r` |  | 1 |  |
| `R/wrappers.r` |  | 1 |  |
| `R/assoc_network_compare.r` | 1 |  |  |
| `R/composition_barplot.r` | 1 |  |  |
| `R/dmm.r` | 1 |  |  |
| `R/edger.r` | 1 |  |  |
| `R/indicator_species.r` | 1 |  |  |
| `R/limma.r` | 1 |  |  |
| `R/metagenomeseq.r` | 1 |  |  |
| `R/mirkat.r` | 1 |  |  |
| `R/pacmap.r` | 1 |  |  |
| `R/pcoa_biplot.r` | 1 |  |  |
| `R/rpca.r` | 1 |  |  |
| `R/simper.r` | 1 |  |  |
| `R/size_factors.r` | 1 |  |  |

(Measured at commit 7fb7b61; the tests added since reach a few more:
`mieco_resolve.r` 52, 64, 77, 186, 192.)

Pulling more validation expressions into build buys little: with no
lines-per-second floor, the same greedy step would cut the R lines that
only validation reaches from 440 to about 270, for about a third more
build time. The rest needs small, deliberate tests. In order of yield:

- **Schema code** (`mieco_schema.r`, `mieco_resolve.r`, `schema_specs.r`,
  about 230 lines): reached only by the schema sweeps that run every
  function under every choice and rule (validation). A build test that
  runs one function's choices and one rule of each kind would reach most;
  many "never" lines here are the message texts of rule kinds no current
  rule uses.
- **C branches chosen by options** (`spiec_easi.c`, `feature_lm.c`,
  `hill_extrapolation.c`, `rq_simplex.c`, `nestedness.c`,
  `batch_combat_seq.c`, `lanczos.c`, about 250 lines): the greedy step saw
  R lines only (covr counts R per expression, C only per run), so a
  validation sweep that alone reaches a C branch stayed in validation.
  Among them: worker-thread paths that need a larger input
  (`lanczos.c` 538-560), `order = TRUE` of weighted NODF
  (`nestedness.c` 285-319), the residual-variance path of
  `feature_lm.c` (274-348), the test-only `C_combat_seq_glm()`
  (`batch_combat_seq.c` 697-723). One small case of each in build.
- **Never covered** (644 R lines): 93 are `stop_input()`/`warning()`
  branches (argument checks no test makes: one `expect_error()` each);
  the rest are option paths of `alpha_gam.r`, `design.r`,
  `plot_layout.r`, `batch_correct.r`, `as_data_frame.r`,
  `methods_text.r` and others. Each needs a short test or, where a line
  is unreachable (a defensive branch the R layer already rules out), a
  `# nocov` with its reason, as [coverage.md](coverage.md) did in
  November. None of these was marked `nocov` in this change: every one
  read so far is reachable.

## The coverage pass (2026-12-22)

cran + build cover all of `R/` and `src/` (GeographicLib excluded), but
for the lines marked `# nocov`, each with its reason. Measured with covr
as `test-coverage.yaml` does (`-fprofile-update=atomic`):

| | `R/` | `src/` | Total |
|:--|--:|--:|--:|
| Before (bf507a5) | 97.26% | 99.22% | 98.23% |
| After part 1 (40d8c69) | 97.65% | 99.80% | 98.71% |
| After part 2 (2869184) | 100% (41,575 lines) | 100% (40,628 lines) | 100% (82,203 lines) |

Part 2 adds 1,339 checks and about 30 s of CPU to cran + build: two runs
each of the branch (485 and 479 s) and of main at 4fa05d0 (424 and
479 s), on a machine under load. The most is test-alpha_gam.r's (about
8 s), then test-table_classes.r and test-resolve_rules.r (about 5 s each).

A line counts as covered only when each of its parts ran: both sides of
an `if (a) x else y` on one line, and an argument that the function
called never reads (a promise) counts as not run.

Measured again on 2026-12-23, with splitting (phases 1 to 4) and two rounds
of fixes in between: still 100% of what is this project's own, 45,257 lines
of `R/` and 43,916 of `src/` at 667c569. The moxi reader is covered since
2026-12-24 (next section).

**New build files** (each checks what the line does):

- `test-table_classes.r`: every function that takes a count table, by its
  probe call, on a Matrix table and on a slam table with samples in
  columns: the dense table's result. New functions join by their probe.
- `test-edge_cases.r`: one call each for the small branches of many
  methods, on the probes' data: singular and plural messages, metadata
  without row names, unnamed tables, results stripped of attributes,
  drawing functions called without a type, formulas as text.
- `test-c_corners.r`: the C code's: malformed sparse tables and trees,
  ties, threads at small sizes, edgeR's deviance moments, empty features.
- `test-resolve_rules.r`, `test-schema_types.r`: the parts of
  mieco_resolve() and mieco_check(), called directly (conditions, their
  words, needs, value checks, models).
- `test-argument_errors.r`: argument and drawing errors no method's file
  made. `test-as_data_frame.r`: as.data.frame()'s corners.

**Moved from validation**: the OLS kernel; ConQuR's quantile solvers;
ord_surface()'s argument errors; mpd()'s and kin's edge cases, errors and
plots; alpha_gam()'s errors, missing values, plots and non-syntactic
names. Elsewhere, short tests were added to the methods' build files.

**`# nocov`, by reason** (each marker says it):

| Reason | Part 1 | Part 2 |
|:--|--:|--:|
| A check behind an earlier one (`na_rule()` or `da_design()` left out the samples with NA; a count or argument already refused; a caller always gives the value) | 24 | 26 |
| A fallback, or an internal error, that no current function, method or schema entry reaches (kept for new ones) | | 17 |
| Run when the package is built, before covr traces | 10 | |
| Large inputs only: the validation tier runs them, or a test would take seconds to minutes | 5 | 2 |
| No input found | 1 | 3 |
| Another installation or R version (`pkgload::load_all()`, R < 4.0) | | 2 |
| Unreachable from R (coverage rows of an empty sample) | 1 | |
| gcov counts no run of a `for (;;)` line | | 1 |

**Bugs found and fixed**:

- na_rule(): a count table of another type (rbiom, data frame) given as
  `x` to forward_select() or varpart() was never read, so samples with
  missing metadata were not left out: validate_counts() ran in an
  environment without base's functions.
- mieco_resolve(), mieco_check(): an argument given with an unknown
  method stopped them with "EXPR must be a length 1 vector".
- A plot function refusing a result with no plots said "its plots are
  plot_()none".
- test-topics.r and test-schema_conditions.r, moved into tests/full/build/,
  looked for the repository one level short: the README and pkgdown
  comparison had stopped running.
- R/deseq2.r: a `# nocov` on the last line of a multi-line stop_input()
  did not exclude the call (covr counts its first line).

**Dead code deleted**: plot_legend(); pca_mult(); hx_sample()'s branch for
a level and its depth both; the zero-sum lasso's branches for
elastic_net(), which has its own solver; new_mieco_test()'s `class`
argument; new_mieco()'s classes for a data frame or dist without one;
as_data_frame_mieco_mantel_regression()'s `row.names`; cld_matrix()'s
step for a pair already apart (every pair is parted by its own step
only); the resolver's checks for methods without a function, name or
`random` column; an always-true check in the zero-pattern caption.

**Left as it is**:

- src/feature_lm.c: the HC0 and HC3 standard errors have no caller but
  the test entry C_feature_lm(); kept, tested.
- ancombc2() with a `bias_counts` whose features don't vary within the
  groups gives NaN for every estimate (se 0), without a warning.
- alpha_gam(): a metric without values in one of only two groups stops
  every metric with mgcv's "contrasts can be applied only to factors with
  2 or more levels"; with three groups or more, that group's rows are NaN.
- Functions that only tests call (kept): composition_xmcupo(),
  schema_rules(), nodf_null_tables(), niche_null_tables(),
  ord_overlays(), tree_children(), tree_preorder(), secom_perms(), and
  the C entry points C_feature_lm(), C_rq_simplex(), C_cqr_composite(),
  C_se_lasso_gram(), C_rng_binom(), C_rng_multinom(),
  C_combat_seq_glm(), C_edger_moments().

## The moxi reader (2026-12-24)

cran + build reach every line of the reader (`R/read_moxi.r`,
`R/moxi_object.r`, `src/moxi_glue.c`, `src/moxi/`) but for those marked.
Lines as `covr::tally_coverage(by = 'line')` counts them, with moxi 0.3.0 on
Linux; the bundled Zstandard decoder is left out by `.covrignore`, as
before.

| File | Lines | Tested | Marked |
|:-----|--:|--:|--:|
| `R/moxi_object.r` | 169 | 169 | 0 |
| `R/read_moxi.r` | 124 | 124 | 0 |
| `src/moxi_glue.c` | 0 (it only includes the next) | | |
| `src/moxi/moxi_r_read.c` | 461 | 452 | 9 |
| `src/moxi/moxi.c` | 1,835 | 1,709 | 126 |

- `tests/full/build/test-read_moxi_format.r` writes its own files: a writer
  in 150 lines of base R makes a moxi file of lists of records, so that a
  test changes one member (`bad('axis 1: unknown flags (8.1)',
  s$axes[[2]]$flags <- 2)`), and the CRC-32s and the SHA-256 are right
  again. It has every rule of the format broken once, with the message and
  the class of error it must give, and the forms that the moxi package never
  writes. The files that package does write (`expected/read_moxi*.moxi`)
  stay in `test-read_moxi.r`. After a change of the format, make them and
  `inst/extdata/example.moxi` again (`data-raw/example_moxi.r`,
  `data-raw/expected/read_moxi.r`), with the moxi R package of the same
  version in a scratch library.
- `src/moxi/moxi.c` and `moxi_r_read.c` are copies, so nobody types
  markers into them: `data-raw/sync_moxi.r` adds them as it copies, from
  the list `unreached` at its top, by the text of the lines. It stops when
  a line of the list isn't in moxi's file any more. The markers are at the
  ends of lines, so line numbers stay moxi's. To make the list for a new
  version, copy with an empty one, measure, and look at each line that
  is left.
- What is marked, 135 lines: parts of moxi's library that `read_moxi()` never
  calls (55), conversions to types that it never asks for (32), failed
  allocations (15), what the callers rule out (12), the byte order of
  big-endian computers (7), a file that changes while it is read (6), more
  than 2^31 - 1 elements (4), lists of lists, which the format no longer has
  (3), and a directory of more than 4 GiB (1).
- The C code's errors have classes (`moxi_invalid`, `moxi_memory`, ...), and
  `moxi_try()` goes by those alone: R's own errors pass through it as they
  are.
- Both test files run clean under the address and undefined-behaviour
  sanitizers (gcc, R-devel).

## CI

- **R CMD check** (`R-CMD-check.yaml`, 14 platforms): pushes to main and
  pull requests run cran + build. A weekly schedule (Mondays 09:17 UTC)
  and a manual run with `tiers: validation` run all three tiers, with a
  150-minute timeout instead of 60. Run it by hand before every release.
- **Coverage** (`test-coverage.yaml`): cran + build (`MIECO_TESTS: build`),
  the tiers that must reach 100%.
- **R-hub** (`rhub.yaml`, by hand): all three tiers under every
  sanitizer, compiler and valgrind; valgrind still split into five jobs
  (`MIECO_TEST_SHARD`), now over the build and validation files. That is
  where memory errors are found: the more code runs, the more they can
  show. The build tier alone does not run under sanitizers on every push;
  `rchk` (static) still runs on every change to `src/`. A per-push
  ASan/UBSan job of the build tier (a few minutes) would be a cheap
  addition if the owner wants one.
- **Alpine** (musl, pushes to main): cran + build.
- Every workflow still deletes `^tests/full$` from `.Rbuildignore` before
  building, so `tests/full/` (both tiers, fixtures, helpers) is in the
  tarball it checks; `MIECO_TESTS` decides what runs.

## Every file

Before: the old `tests/full/test-<name>.r`. "split": a file in each tier; CPU time of the test code, as above. `test-probes.r` is new; so, later, is `test-schema_json.r` (build, 2026-12-24: 12 checks, about 12 s, nearly all of it `mieco_schema()` for every function, which later files then have cached).

| File | Tier | Checks before | Build checks | Validation checks | CPU s before | Build CPU s | Validation CPU s |
|:-----|:-----|------:|------:|------:|------:|------:|------:|
| `test-abundance_classes.r` | split |    230 |   227 |      3 |   1.4 | 0.7 |   1.4 |
| `test-abundance_heatmap.r` | split |    280 |   218 |    254 |   2.3 | 2.8 |   3.6 |
| `test-aliases.r` | split |    481 |    16 |    465 |   0.4 | 0.2 |   0.4 |
| `test-alpha_curves.r` | split |    314 |    98 |    216 |   0.6 | 0.5 |   0.4 |
| `test-alpha_div.r` | split |  1,949 |    39 |  1,910 |   4.0 | 0.2 |   6.3 |
| `test-alpha_emmeans.r` | split |    985 |    75 |    910 |   1.6 | 0.4 |   1.5 |
| `test-alpha_gam.r` | split |    792 |   602 |    791 |  16.6 | 5.0 |  22.2 |
| `test-alpha_lm_statistic.r` | split |  5,451 |    73 |  5,378 |  13.0 | 0.8 |  13.0 |
| `test-alpha_lmm_ml.r` | split |  1,492 |    43 |  1,449 |   2.8 | 0.5 |   3.1 |
| `test-alpha_slopes.r` | split |    853 |    68 |    785 |   1.1 | 0.5 |   0.7 |
| `test-alpha_test.r` | split |    749 |   552 |    197 |   3.1 | 2.0 |   1.9 |
| `test-alpha_values.r` | build |     68 |    68 |  |   0.1 | 0.1 |  |
| `test-ancom.r` | split |  1,955 |   315 |  1,640 |   3.5 | 0.6 |   3.0 |
| `test-ancombc.r` | split |    640 |   145 |    495 |   2.4 | 1.9 |   1.8 |
| `test-ancombc_bias.r` | split |    169 |    49 |    120 |   2.7 | 2.2 |   1.8 |
| `test-ancombc_posthoc.r` | split |    610 |   609 |      1 |   2.2 | 1.7 |   0.9 |
| `test-anosim.r` | split |    146 |   113 |     33 |   0.7 | 0.8 |   0.1 |
| `test-assembly_processes.r` | split |    249 |   180 |     69 |   4.6 | 3.8 |   2.0 |
| `test-assoc_correlation.r` | build |    159 |   159 |  |   1.1 | 1.3 |  |
| `test-assoc_network.r` | split |    891 |   329 |    562 |   3.5 | 2.7 |   0.9 |
| `test-assoc_pairs.r` | build |     72 |    72 |  |   0.4 | 0.5 |  |
| `test-auto.r` | split |  1,105 |     7 |  1,098 |   5.1 | 0.3 |   7.5 |
| `test-backward_select.r` | split |    395 |    96 |    347 |   2.9 | 1.6 |   3.3 |
| `test-batch_combat_seq.r` | split |    112 |    88 |     24 |   1.4 | 1.3 |   1.9 |
| `test-batch_conqur.r` | split |    196 |    27 |    169 |   8.2 | 3.0 |   8.4 |
| `test-batch_correct.r` | split |    294 |    81 |    213 |   2.5 | 1.5 |   3.0 |
| `test-beta_div.r` | split |    110 |   109 |      1 |   0.9 | 0.3 |   1.0 |
| `test-beta_partition.r` | split |    470 |   251 |    219 |   2.0 | 1.2 |   1.1 |
| `test-bioenv.r` | split |    401 |   230 |    171 |   6.8 | 1.0 |   5.7 |
| `test-blas_threads.r` | build |     70 |    70 |  |   0.0 | 0.1 |  |
| `test-ca.r` | split |    221 |    86 |    135 |   1.1 | 0.3 |   1.3 |
| `test-capda.r` | split |    171 |   104 |     67 |   2.1 | 0.8 |   1.9 |
| `test-capscale.r` | split |    354 |    92 |    262 |   0.6 | 0.5 |   0.2 |
| `test-cca.r` | split |    482 |    86 |    396 |   2.0 | 0.5 |   1.9 |
| `test-coda_dendrogram.r` | split |    180 |   138 |     42 |   0.8 | 0.8 |   0.2 |
| `test-coda_diagnostics.r` | split |    174 |   170 |      4 |   1.9 | 1.3 |   1.9 |
| `test-coda_lasso.r` | split |    311 |   204 |    108 |  31.0 | 7.1 |  30.1 |
| `test-composition_barplot.r` | split |    115 |   110 |     80 |   1.8 | 2.0 |   2.0 |
| `test-conditions.r` | split |     75 |    73 |      2 |   1.7 | 2.1 |   1.6 |
| `test-core_features.r` | split |  1,052 |   290 |    780 |   4.0 | 1.1 |   2.3 |
| `test-count_ord.r` | split |    210 |    99 |    111 |   0.2 | 0.2 |   0.1 |
| `test-count_rollup.r` | split |     83 |    79 |      4 |   0.9 | 1.5 |   0.9 |
| `test-cross_assoc.r` | build |    197 |   197 |  |   1.8 | 3.2 |  |
| `test-da_lm.r` | split |    963 |    72 |    891 |   1.1 | 0.4 |   0.8 |
| `test-da_lm_pairs.r` | split |    824 |   118 |    706 |   1.5 | 0.9 |   1.0 |
| `test-da_plots.r` | split |    285 |   208 |     77 |   1.9 | 1.1 |   1.1 |
| `test-da_sensitivity.r` | split |    574 |   370 |    204 |   5.7 | 5.8 |   3.1 |
| `test-da_test.r` | split |  1,057 |   614 |    471 |  11.6 | 2.6 |  13.4 |
| `test-dbmem.r` | split |    318 |   113 |    207 |   0.9 | 0.5 |   0.5 |
| `test-dbrda.r` | split |    372 |    83 |    289 |   0.6 | 0.4 |   0.2 |
| `test-decontam.r` | split |  3,515 | 3,335 |  3,473 |   7.1 | 5.2 |   7.3 |
| `test-deseq2.r` | split |    626 |   508 |    118 |  11.5 | 5.9 |   8.6 |
| `test-design.r` | build |     46 |    46 |  |   0.1 | 0.1 |  |
| `test-diablo.r` | split |    530 |   273 |    255 |   6.4 | 2.3 |   6.1 |
| `test-diffusion_map.r` | split |    175 |    78 |     95 |   1.1 | 0.3 |   0.9 |
| `test-dirmult_lm.r` | split |    337 |   131 |    206 |   6.1 | 0.9 |   6.5 |
| `test-dirmult_ttest.r` | split |    528 |   186 |    342 |   2.4 | 1.2 |   1.2 |
| `test-dist_clust.r` | split |    840 |   131 |    709 |   0.9 | 0.7 |   0.4 |
| `test-dist_ord.r` | split |    179 |    69 |    110 |   0.2 | 0.1 |   0.1 |
| `test-dist_test.r` | build |    105 |   105 |  |   0.4 | 0.5 |  |
| `test-dmm.r` | split |    249 |   116 |    133 |   2.6 | 0.9 |   2.0 |
| `test-dpcoa.r` | split |    197 |    81 |    116 |   4.3 | 0.9 |   3.8 |
| `test-ecomatrix.r` | validation |     84 |  |     84 |   4.1 |  |   5.1 |
| `test-edger.r` | split |    183 |   167 |     16 |   9.8 | 2.6 |   7.8 |
| `test-edger_lrt.r` | split |    215 |   211 |      4 |   5.5 | 4.0 |   2.8 |
| `test-elastic_net.r` | split |    136 |    56 |     80 |   3.9 | 0.9 |   3.0 |
| `test-enterotype.r` | split |    281 |   143 |    138 |   0.8 | 0.6 |   0.2 |
| `test-envfit.r` | split |    228 |   121 |    107 |   1.6 | 0.6 |   1.3 |
| `test-fastancom.r` | split |  2,039 |   235 |  1,935 |   3.5 | 1.4 |   1.9 |
| `test-feature_rule.r` | split |    638 |    21 |    617 |   1.3 | 0.1 |   1.5 |
| `test-feature_volatility.r` | split |    422 |   173 |    249 |  13.0 | 1.4 |  13.3 |
| `test-filter_features.r` | split |    741 |   275 |    466 |   2.3 | 1.4 |   1.6 |
| `test-forward_select.r` | split |    184 |   118 |     66 |   0.9 | 0.7 |   0.5 |
| `test-geo_dist.r` | split |    148 |    93 |     55 |   2.0 | 0.2 |   1.8 |
| `test-hill_extrapolation.r` | split |    985 |   846 |    948 |   4.1 | 1.7 |   4.6 |
| `test-hill_incidence.r` | split |  1,131 |     8 |  1,126 |   2.9 | 1.1 |   3.6 |
| `test-indicator_species.r` | split |    526 |   157 |    397 |   3.9 | 1.6 |   4.7 |
| `test-isomap.r` | split |    284 |   135 |    145 |   0.9 | 0.4 |   0.5 |
| `test-kinds.r` | split |    159 |    17 |    142 |   1.3 | 1.4 |   2.0 |
| `test-lda.r` | split |    191 |    75 |    116 |   1.5 | 0.3 |   1.8 |
| `test-lefse.r` | split |    236 |    91 |    145 |   1.6 | 0.5 |   1.3 |
| `test-lefse_taxonomy.r` | split |    122 |    88 |     34 |   1.7 | 0.8 |   1.5 |
| `test-limma.r` | split |    287 |   234 |     53 |   1.9 | 2.1 |   1.5 |
| `test-linda.r` | split |    784 |   108 |    676 |   2.3 | 1.9 |   2.2 |
| `test-log_ratio.r` | split |    323 |   109 |    214 |   1.3 | 1.6 |   1.7 |
| `test-log_ratio_plots.r` | split |    344 |   178 |    211 |   1.6 | 1.0 |   1.8 |
| `test-log_ratio_transforms.r` | split |    199 |   148 |     51 |   1.1 | 0.5 |   1.3 |
| `test-longitudinal.r` | split |    255 |   254 |      1 |   1.6 | 2.5 |   1.3 |
| `test-maaslin2.r` | split |    364 |   165 |    199 |   1.7 | 2.2 |   1.2 |
| `test-maaslin3.r` | split |    281 |   105 |    176 |   3.1 | 1.1 |   2.6 |
| `test-mantel.r` | split |    138 |   133 |      5 |   2.3 | 0.5 |   2.2 |
| `test-mantel_correlogram.r` | split |    239 |   140 |     99 |   0.7 | 0.7 |   0.3 |
| `test-mantel_partial.r` | split |    133 |   109 |     18 |   0.4 | 0.5 |   0.2 |
| `test-mantel_regression.r` | split |    317 |   209 |    108 |   0.8 | 0.8 |   0.4 |
| `test-mds.r` | split |    173 |   126 |     10 |   1.1 | 0.8 |   0.4 |
| `test-metagenomeseq.r` | split |    407 |   346 |     61 |   2.2 | 1.3 |   1.4 |
| `test-method_info.r` | split |    380 |    45 |    335 |   3.7 | 2.5 |   3.9 |
| `test-methods.r` | build |     33 |    33 |  |   0.1 | 0.1 |  |
| `test-methods_text.r` | build |     49 |    49 |  |   0.2 | 0.3 |  |
| `test-metric_values.r` | split |    698 |    55 |    643 |   3.5 | 2.7 |   4.2 |
| `test-mieco.r` | split |    576 |   372 |    204 |   1.5 | 1.0 |   0.8 |
| `test-mieco_check.r` | split |    105 |   104 |      1 |   2.9 | 3.8 |   2.5 |
| `test-mieco_resolve.r` | split |    176 |   158 |     18 |  11.1 | 5.4 |  15.7 |
| `test-mieco_schema.r` | split | 22,778 |    33 | 22,745 | 194.1 | 2.7 | 207.3 |
| `test-mirkat.r` | split |    279 |   153 |    126 |   1.0 | 0.6 |   0.6 |
| `test-missing.r` | build |    115 |   115 |  |   0.6 | 0.8 |  |
| `test-moran_i.r` | split |    529 |   136 |    393 |   1.6 | 0.6 |   0.5 |
| `test-mrpp.r` | split |    197 |   140 |     57 |   0.6 | 0.6 |   0.1 |
| `test-n_cpus.r` | build |    107 |   107 |  |   0.2 | 0.3 |  |
| `test-nestedness.r` | split |  1,682 |   211 |  1,471 |  18.2 | 1.2 |  20.1 |
| `test-network_roles.r` | split |  1,211 |   248 |    963 |   4.9 | 3.0 |   1.6 |
| `test-neutral_model.r` | split |    563 |    35 |    530 |   2.7 | 1.6 |   2.9 |
| `test-niche_breadth.r` | split |    282 |   213 |     69 |   6.9 | 2.3 |   6.8 |
| `test-nmds.r` | split |    233 |   189 |     44 |   4.0 | 3.9 |   1.4 |
| `test-nonsyntactic_names.r` | split |    734 |    21 |    713 |  40.3 | 2.7 |  51.1 |
| `test-normalization_factors.r` | split |    801 |   154 |    647 |   2.5 | 1.8 |   2.4 |
| `test-normalize.r` | split |     92 |    74 |     18 |   1.1 | 0.2 |   1.0 |
| `test-norms.r` | split |    269 |   191 |     78 |   1.2 | 1.7 |   1.2 |
| `test-oplsda.r` | build |    233 |    72 |  |   1.3 | 0.4 |  |
| `test-ord_biplot.r` | split |     47 |    43 |      4 |   2.3 | 0.4 |   2.6 |
| `test-ord_ellipses.r` | split |    752 |   499 |    253 |   1.7 | 2.0 |   0.2 |
| `test-ord_surface.r` | split |    539 |   356 |    183 |   7.5 | 3.9 |   7.0 |
| `test-pacmap.r` | split |  1,734 |    88 |  1,646 |   5.7 | 1.0 |   3.2 |
| `test-paired_stratified.r` | split |    280 |   263 |     17 |   1.0 | 1.2 |   0.2 |
| `test-pairwise.r` | split |    239 |   112 |    127 |   3.4 | 1.7 |   2.9 |
| `test-pairwise_letters.r` | split | 12,573 |   143 | 12,430 |  49.8 | 1.4 |  21.8 |
| `test-palettes.r` | split |     72 |    67 |      5 |   2.7 | 3.3 |   2.3 |
| `test-pca.r` | split |    261 |   109 |    152 |   1.7 | 2.2 |   0.9 |
| `test-pcoa.r` | split |    171 |   110 |     61 |   4.5 | 0.8 |   4.2 |
| `test-pcoa_biplot.r` | split |    123 |   105 |     18 |   1.5 | 0.3 |   0.9 |
| `test-pcoa_correct.r` | split |    303 |   120 |    183 |   3.3 | 1.0 |   2.6 |
| `test-permanova.r` | split |    357 |   191 |    166 |   1.8 | 1.1 |   0.7 |
| `test-permdisp.r` | split |    243 |   147 |     96 |   2.0 | 0.7 |   1.4 |
| `test-philr.r` | split |    400 |   364 |     36 |   1.7 | 2.5 |   1.0 |
| `test-phylo_hill.r` | split |    238 |    87 |    173 |   3.3 | 0.4 |   3.2 |
| `test-phylo_structure.r` | split |    666 |   531 |    135 |  21.1 | 3.5 |  16.8 |
| `test-plot.r` | split |  1,610 |   651 |  1,464 |  10.0 | 9.3 |   8.2 |
| `test-plot_labels.r` | build |     11 |    11 |  |   0.5 | 0.8 |  |
| `test-plot_layout.r` | split |    108 |    74 |     34 |   0.4 | 0.3 |   0.3 |
| `test-plot_legend.r` | validation |    122 |  |    122 |   6.5 |  |   5.8 |
| `test-plsda.r` | split |    156 |    68 |     86 |   1.7 | 0.3 |   1.1 |
| `test-power_analysis.r` | split |    271 |   270 |      1 |   2.1 | 3.0 |   0.1 |
| `test-principal_response_curves.r` | split |    714 |   147 |    567 |   5.2 | 1.8 |   3.3 |
| `test-print.r` | build |    112 |   112 |  |   0.2 | 0.3 |  |
| `test-probes.r` | build |  | 1,847 |  |  | 7.9 |  |
| `test-procrustes.r` | split |    257 |   117 |    140 |   0.4 | 0.5 |   0.1 |
| `test-proportionality.r` | split |    249 |    92 |    157 |   3.9 | 0.4 |   3.2 |
| `test-prune_tree.r` | split |  2,179 |   108 |  2,071 |   5.8 | 2.6 |   3.5 |
| `test-qmp.r` | split |    318 |   157 |    161 |   2.2 | 1.5 |   1.7 |
| `test-random_forest.r` | split |    605 |   598 |      7 |   4.9 | 5.1 |   0.7 |
| `test-rarefaction_curve.r` | split |    282 |    76 |    232 |  10.0 | 1.7 |   9.1 |
| `test-rarefied_diversity.r` | split |    199 |    55 |    144 |  11.0 | 2.1 |   9.2 |
| `test-rarefy.r` | split |    352 |    26 |    326 |   1.5 | 0.1 |   1.4 |
| `test-rbiom_input.r` | split |    589 |    61 |    528 |  25.1 | 2.8 |  23.7 |
| `test-rda.r` | split |    619 |    85 |    534 |   2.1 | 0.4 |   1.3 |
| `test-read_tree.r` | build |     86 |    86 |  |   0.1 | 0.1 |  |
| `test-references.r` | split |     18 |    17 |      1 |   1.8 | 0.2 |   1.7 |
| `test-replace_zeros.r` | split |    301 |   233 |     68 |   1.4 | 0.6 |   1.0 |
| `test-replace_zeros_cmult.r` | split |    731 |   145 |    586 |   1.7 | 0.3 |   1.2 |
| `test-result_contract.r` | split |    637 |   201 |    436 |  17.4 | 5.0 |  16.4 |
| `test-root_midpoint.r` | split |    308 |    97 |    211 |   2.0 | 0.6 |   1.7 |
| `test-rpca.r` | split |    354 |   174 |    180 |   1.6 | 0.6 |   1.2 |
| `test-rpca_phylo.r` | split |    376 |    99 |    277 |   2.3 | 2.1 |   1.7 |
| `test-schema_choices.r` | split |  1,427 |    18 |  1,409 |  37.3 | 2.7 |  38.9 |
| `test-schema_conditions.r` | build |    112 |   112 |  |   0.1 | 0.1 |  |
| `test-schema_labels.r` | split |     46 |    44 |      2 |   3.9 | 4.5 |   2.8 |
| `test-schema_needs.r` | validation |    138 |  |    138 | 130.5 |  | 132.9 |
| `test-secom.r` | split |    322 |   301 |     21 |   2.0 | 1.5 |   0.9 |
| `test-shared_features.r` | split |    867 |   255 |    612 |   2.6 | 0.9 |   1.5 |
| `test-simper.r` | split |    389 |   130 |    259 |   2.4 | 0.4 |   1.8 |
| `test-sourcetracker.r` | split |    267 |   178 |     89 |   9.2 | 0.6 |   7.2 |
| `test-sparcc.r` | split |    693 |   233 |    460 |   3.3 | 1.3 |   1.6 |
| `test-species_accumulation.r` | split |    791 |   496 |    762 |   4.0 | 1.6 |   3.1 |
| `test-spiec_easi.r` | split |  1,222 |   100 |  1,122 |  10.5 | 0.4 |   9.6 |
| `test-splsda.r` | split |    385 |   211 |    172 |   2.4 | 2.2 |   1.7 |
| `test-subject_summary.r` | build |     88 |    88 |  |   0.8 | 1.1 |  |
| `test-ternary_plot.r` | build |    181 |   181 |  |   1.7 | 2.4 |  |
| `test-titan.r` | split |    138 |   108 |     30 |   4.3 | 3.6 |   3.4 |
| `test-topics.r` | build |    376 |   373 |  |   1.7 | 1.7 |  |
| `test-tree_plot.r` | split |    339 |   287 |     52 |   1.4 | 1.9 |   0.2 |
| `test-tsne.r` | split |    355 |   273 |    112 |   3.3 | 2.3 |   1.3 |
| `test-umap.r` | split |    131 |   129 |      2 |   1.1 | 1.0 |   0.4 |
| `test-valencia.r` | split |    161 |   154 |      7 |   1.6 | 1.7 |   1.1 |
| `test-validate.r` | split |     83 |    75 |     22 |   7.3 | 0.3 |   6.9 |
| `test-varpart.r` | split |    485 |   106 |    379 |   2.1 | 0.6 |   1.2 |
| `test-vegdist_metrics.r` | split |    232 |    82 |    150 |   2.8 | 0.9 |   2.2 |
| `test-vif.r` | split |    130 |    56 |     72 |   0.5 | 0.4 |   0.2 |
| `test-wrapper_args.r` | build |     30 |    30 |  |   0.2 | 0.2 |  |
| `test-wrappers.r` | split |    282 |   124 |    158 |   1.4 | 0.5 |   0.7 |

Added by the merge of main at bc19e76 (items 101, 104, 105, 106, 109,
111, 112, 113, 114) and split with `data-raw/split_tests.r`: at their
`# ---- validation ----` line (indented in two of them). Build and
validation checks:

- `test-assoc_network_random.r`: 191, 23
- `test-assoc_rmt.r`: 119, 13
- `test-core_occupancy.r`: 168, 14
- `test-distance_decay.r`: 132, 14
- `test-dysbiosis_score.r`: 83, 36
- `test-percentile_norm.r`: 156, 4
- `test-phylo_signal.r`: 77, 39
- `test-pr_curves.r`: 98, 6
- `test-varpart_hierarchical.r`: 117, 173
