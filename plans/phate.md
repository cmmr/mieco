# `phate()`: Potential of Heat-diffusion for Affinity-based Trajectory Embedding

**Priority:** 121. **Tier:** clean room, with a **license warning on the
reference itself**. Read [README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Owner, 2026-12-21: PHATE may be run to check the implementation, in scratch space only. **Its outputs are never committed**: no PHATE fixture goes into the repository. The committed tests use quality measures and the paper's own worked examples. No PHATE code is read.


## Decision (2026-12-23): a two-team clean room

Owner, 2026-12-23: "Use the two-team clean room approach to describe PHATE
from a reading of its source code, including the constant used by PHATE when
probabilities are exactly 0, and hand that information the the agent coding
the PHATE implementation in mieco."

- **The specification team** (an agent that never saw mieco's code) read
  PHATE's source and wrote a functional specification of what it computes:
  formulas, constants, rules and defaults, for a precomputed distance
  matrix, no landmarks, and metric MDS by SMACOF. It describes phate 2.0.0
  with graphtools 2.1.0, scikit-learn 1.10.0, scipy 1.18.1 and numpy 2.5.5.
- **The implementation team** (the agent that wrote `phate()`) never opened
  the source of PHATE or graphtools, nor the specification team's scripts.
- **The clean-room specification** ([phate_cleanroom_spec.md](phate_cleanroom_spec.md), archived 2026-12-23 at the owner's instruction) is the only
  material that crossed.
- No PHATE output is committed as a fixture or used by a test: that rule of
  2026-12-21 stands. The archived specification's worked example (its
  section 8) holds a few numbers computed by the reference; they came in
  with the document when the owner had it archived.

Where this section and the text below disagree, this section wins.


## Licensing (read first)

- PHATE's repository LICENSE.md is now the **Yale "Non-Commercial
  License"** (checked 2026-11-18 at
  [LICENSE.md](https://raw.githubusercontent.com/KrishnaswamyLab/PHATE/master/LICENSE.md)).
  It says "Any commercial use of the Software requires a separate
  commercial license from the copyright holder at Yale University", and
  requires derivatives to be shared on GitHub.
  - PyPI `phate` 2.0.0 still says GPL-2, and the old source headers say
    GPLv2.
  - Its dependency graphtools is **GPL-3**, and phateR is GPL-2.
- **No PHATE code may be read for porting.** Implement strictly from Moon
  et al. (2019) and the method's public documentation.
- **Fixtures:** before running phate to generate any, read the
  non-commercial terms and confirm with the user that generating fixtures
  for an MIT package is acceptable. If not, validate only on quality
  measures and the paper's own worked examples.


## What it is

PHATE (Moon et al. 2019) has five steps:

1. Build an adaptive α-decay kernel over the k nearest neighbours.
2. Row-normalise it into a diffusion operator P.
3. Raise P to a time t, chosen automatically by von Neumann entropy (the
   "knee").
4. Take potential distances: the distances between −log(P^t) rows.
5. Embed them with metric MDS (SMACOF).

It's used in single-cell work to show trajectories, with some microbiome
use for time series and gradients.


## Design

- **Signature:** `phate(dm, n_axes = 2L, n_neighbors = 5L, decay = 40, t = 'auto', gamma = 1, n_landmarks = NULL, seed = 0L, cpus = n_cpus())`.
  - The defaults are PHATE's documented ones (knn = 5, decay = 40,
    t = "auto", gamma = 1). Verify them against its documentation, not its
    code.
  - `gamma` is the potential transform: 1 is log, 0 is √.
  - `n_landmarks` (PHATE's speed-up for large n) is out of scope for v1.
- **Result:** an `mieco_ord` matrix with columns `PHATE1..`; `eig` and
  `prop` are `NA`. Attributes `t` (as used), `decay`, `n_neighbors`,
  `stress` (from the MDS step).
- **Wrapper:** joins `ORDINATIONS`, with alias `phate`.
- **Masking:** `phateR::phate`.


## Build from mieco's own code

- Neighbours: `knn_from_dist()`.
- Diffusion operator powers: sparse or dense, depending on n. For n up to
  a few thousand, dense P^t by repeated squaring is fine; parallelise the
  matrix products with a deterministic split.
- Von Neumann entropy for automatic t: needs P's eigenvalues, from
  `src/lanczos.c` or a dense symmetric solver.
- The final embedding: mieco's `mds()` engine (the SMACOF port in
  `src/nmds.c`), started from classical MDS as PHATE does.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically: pass
  `from = dv$title` (the input distance matrix's title, from
  `dist_vector()`), e.g. "PHATE of Bray-Curtis Dissimilarity". The
  existing `plot.mieco_ord()` uses it.
- The existing plot types need no extra attributes.
- Test: `display$title` for one call.

## Tests

- Quality measures, not coordinates:
  - neighbours kept;
  - correlation of the embedding's distances with the potential
    distances;
  - trajectory recovery on a synthetic branching dataset (as in the
    paper's examples).
- If fixtures are approved (see Licensing): compare the potential
  distances at 1e-8 for a fixed t, and the automatic t exactly.
- Results are identical for any `cpus`, and the same `seed` gives the same
  result; a smoke-test line.


## Docs

- An Rd page that notes the method's origin, and that mieco's
  implementation is independent.
- The method table in `vignettes/ordination.Rmd`, and NEWS.


## References

- Moon, K. R., van Dijk, D., Wang, Z., Gigante, S., Burkhardt, D. B.,
  Chen, W. S., Yim, K., van den Elzen, A., Hirn, M. J., Coifman, R. R.,
  Ivanova, N. B., Wolf, G., & Krishnaswamy, S. (2019). Visualizing
  structure and transitions in high-dimensional biological data. *Nature
  Biotechnology*, 37, 1482–1492.


## Decisions made while implementing

Item 121, 2026-12-23. First written that day from Moon et al. (2019:
PMC7073148, Online Methods equations 1–9, Table S1, Supplementary Note 1)
and PHATE's public documentation alone, with mieco's own choices where the
paper is silent; then brought in line with the clean-room specification the
same day. The rule since: **match the reference**, and say on the help page
where that departs from the paper.

Following the reference where the paper is silent or differs:

1. **1e-7 is added to every probability** before the logarithm, after P is
   raised to the power t, for `gamma = 1` only (`PH_ZERO` in
   `src/phate.c`). It replaces mieco's first choice.
2. **`n_neighbors`** doesn't count the sample itself, and is at most n - 2,
   with a warning.
3. **Kernel terms below 1e-4 are 0**, before they are averaged; a bandwidth
   of 0 (as many duplicates as neighbours) links only the duplicates.
4. **The entropy** is of the singular values of P, not its eigenvalues, with
   2^-52 added to each share. They are the square roots of the eigenvalues
   of P P', from `capscale()`'s threaded solver (`sym_eigenvalues()`); those
   within rounding of 0 are set to 0.
5. **The knee**: least-squares lines and summed absolute errors, over the
   entropies after 1 to 100 steps, with two peculiarities that the
   specification team thinks unintended, copied so that `t` agrees:
   - the curve's positions are numbered from 0, so `t` is one less than the
     number of steps at the knee (always one step);
   - the second line is fitted from the point before the knee, but its
     errors are counted from the knee (no difference, or one step: `t` would
     otherwise be one lower).
   Against the paper's description in full (eigenvalues, neither
   peculiarity), `t` is usually one step lower; in 36 datasets tried, from
   one higher to two lower. The plot hardly changes. The owner may prefer
   the paper's version: `find_knee()` and the two lines around its call.
6. **`gamma` between 0.99 and 1** is 0.99, with a warning.
7. **The MDS** starts from the PCoA axes multiplied by the square roots of
   their eigenvalues once more, takes plain SMACOF steps, and stops at a
   relative fall in raw stress below 1e-6 or after 3000 steps
   (`smacof_solve(init = , relax = FALSE)`).
8. **Coordinates** are fitted to that start by a symmetric Procrustes fit,
   so they have a sum of squares of at most 1 and no units, and each axis's
   largest coordinate is usually negative, where mieco's other ordinations
   make it positive. The `entropy` attribute's element i is after i steps,
   so the knee is at `t + 1`.

Where mieco differs, on purpose:

9. **Only SMACOF**, which the paper used; the reference's default is now
   stochastic gradient descent. No landmarks (the reference's default above
   2000 samples), and distances only. The help page says so.
10. **No `seed`**, which the plan had. The reference's only random step on
    this path is a randomised decomposition for the MDS's start; mieco's is
    exact, so nothing is left to seed. (When the start's leading eigenvalues
    are close, the reference's own coordinates vary with its seed in the
    third digit.)
11. **Bad input is an error**: missing distances (the reference takes them
    as a full link), and a `t` after which every potential distance is
    within rounding of 0, where the reference returns a plot of rounding
    errors.
12. **`n_axes` above n - 1** is reduced to it, as for `mds()`; **two samples**
    get one neighbour, where the reference's n - 2 would be none.
13. **Ties by tolerance**, mieco's rule: the knee, and which coordinate of an
    axis is the largest, allow for rounding. So on exactly symmetric data an
    axis may be mirrored, and when the entropy doesn't fall at all (every
    sample's walk stays among duplicates) `t` is 1, not whatever rounding
    picks.
14. **Axes beyond the potential distances' dimensions** are exactly 0.
15. **`n_neighbors = 'auto'`**, not the plan's `5L`: the scheme of
    `isomap()`, `umap()` and `diffusion_map()`; it uses 5, or n - 2.
16. **More attributes** than the plan's: `gamma`, `converged`, `n_iters`,
    `components`, `membership` and `entropy`. `stress` is measured before
    the rescaling of point 8.
17. **Separate pieces** of the kernel's graph give a warning, in mieco's
    words.

Implementation: `src/phate.c`. Rows of P^t are t products of a unit row with
the sparse P, 8 rows at a time, so nothing cancels. exp, log and hypot are
`fixed_math.h`'s. `td_run()` in `src/dbrda.c` read a missing vector when two
columns in a row needed no reflection, which a disconnected kernel gives;
fixed. `smacof_solve()` in `R/nmds.r` is the part of `mds()` and `nmds()`
that `phate()` shares.

**Comparison with PHATE, in scratch** (as a black box; precomputed distances
and its SMACOF solver; trees, a half circle, a circle, separate groups, a
cloud and iris, several values of each setting, 18 runs, and edge cases
from 2 to 1,100 samples). The kernel, the operator and the potential
distances agree to rounding for every `gamma`, and the automatic `t`
exactly. The coordinates agree to rounding, or to seven digits or better for
well separated groups, except where they are not determined: a mirrored axis
for exactly symmetric data, and the rotation of the full circle.

**Tests** rest on: a three-sample case worked out by hand; closed forms
(equidistant samples; the paper's circle, whose operator is circulant); an R
transcription of the specified equations, written by the implementation
team; and the paper's own quality measure (DEMaP) and trustworthiness on
simulated lines, stars and trees.
