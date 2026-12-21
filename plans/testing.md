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
  `schema_needs.r` and `regression.r`. Tests read them through `../`.
- Why directories, not an environment variable read inside each file
  (lme4's way) or tinytest's `at_home()` alone: the tier of a test is
  where its file is, visible in a listing and in a diff; R CMD check, covr
  and the shards need nothing new; a file moves between tiers with
  `git mv`. The variable only chooses how far the runner goes.
- In prose, `tests/full/{build,validation}/test-<name>.r` means the file of
  that name in each tier.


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

@@MEASURE@@

@@CLASSIFY@@
