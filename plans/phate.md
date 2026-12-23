# `phate()`: Potential of Heat-diffusion for Affinity-based Trajectory Embedding

**Priority:** 121. **Tier:** clean room, with a **license warning on the
reference itself**. Read [README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Owner, 2026-12-21: PHATE may be run to check the implementation, in scratch space only. **Its outputs are never committed**: no PHATE fixture goes into the repository. The committed tests use quality measures and the paper's own worked examples. No PHATE code is read.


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

Item 121, 2026-12-23.

**How it was written.** From Moon et al. (2019), the published paper
(PMC7073148): Online Methods equations 1–9, Supplementary Table S1 (the
exact algorithm's ten steps) and Supplementary Note 1 (equation 20, the γ
family); and PHATE's public documentation (the API page and phateR's
reference manual) for its arguments' names, meanings and defaults (knn 5,
decay 40, t auto up to 100, gamma 1). No PHATE, phateR or graphtools source
was read. PHATE was installed and run in scratch, as the owner allowed, to
check the work; neither its outputs nor numbers taken from them are in the
repository, its tests, docs or commit messages.

What the paper leaves open, and what mieco does:

1. **The k-th neighbour** does not count the sample itself, mieco's
   convention for `n_neighbors` everywhere.
2. **Kernel values below 1e-4 are 0**, in each of the kernel's two terms.
   The paper gives that value as an example for its scalable version,
   as "numerically insignificant"; it is what makes the kernel sparse.
3. **A bandwidth of 0** (as many duplicates as neighbours) is taken as the
   limit: linked to its duplicates only.
4. **Negative eigenvalues.** The α-decaying kernel need not be positive
   definite, though the paper calls the eigenvalues non-negative; the
   entropy uses their magnitudes.
5. **The knee.** The paper: two lines fitted to the curve, one from the
   first value to the suggested knee and one from there to the last, and the
   knee with the smallest error. Taken as least-squares lines sharing the
   knee, and the sum of absolute errors, since squares let the steep first
   few steps decide and put the knee among them; this reading was also the
   closest to PHATE's choices. The curve runs from t = 1
   to 100. The first of errors equal but for rounding wins.
6. **Zero probabilities.** Their logarithm is infinite, and after t steps
   most far-away pairs have one. 2^-26 (the square root of the machine
   epsilon, mieco's usual line between a number and none) is added to every
   probability, for `gamma = 1` only (the other potentials are finite at
   0). On simulated lines, stars and trees with known distances along them,
   the rank correlation of the plot's distances with those was near its best
   from about 1e-8 down for three of the four shapes tried (for the fourth,
   a tree with little noise, it kept rising with smaller constants), and
   lower for 1e-5 and more. **For a given `t`, this is the one place where
   `phate()` differs from PHATE by more than rounding or the MDS solver**
   (see below); it is one constant, `PH_FLOOR` in `src/phate.c`.
7. **MDS** starts from the PCoA solution alone, as Table S1 says, not from
   random starts too as `mds()` does. Random starts sometimes find a lower
   stress for branching data; not offered, to stay with the paper.
8. **`seed`** (in the plan's signature) only matters when the potential
   distances have fewer dimensions than `n_axes`, for the start of the axes
   left over, as in `mds(n_starts = 0)`. The docs say so.

Interface:

9. **`n_neighbors = 'auto'`**, not the plan's `5L`: the scheme that
   `isomap()`, `umap()` and `diffusion_map()` follow since; it uses 5, or
   n - 1, and says so. `n_landmarks` is not an argument, being out of scope.
10. **More attributes** than the plan's: `gamma`, `converged`, `n_iters`,
    `components` and `membership` (as `diffusion_map()`), and `entropy`
    (the curve, with `t = 'auto'`), which PHATE plots to show its choice.
11. **Separate pieces** of the kernel's graph give a warning, as in
    `diffusion_map()`: what separates them on the plot is only the constant
    of point 6. Common with clustered samples at 5 neighbours (iris needs
    about 30).
12. **A walk that has forgotten its start** (every potential distance
    within rounding of 0, for a very large `t`) is an error about `t`,
    rather than a plot of rounding errors.

Implementation: `src/phate.c`. Rows of P^t are t products of a unit row
with the sparse P, 8 rows at a time, so nothing cancels and an n x n matrix
is only needed for the potentials. All n eigenvalues are needed for the
entropy: `capscale()`'s threaded tridiagonal reduction, now callable as
`sym_eigenvalues()`. With it came a bug fix: `td_run()` read a missing
vector when two columns in a row needed no reflection, which the blocks of a
disconnected kernel give. exp, log and hypot are `fixed_math.h`'s.
`smacof_solve()` in `R/nmds.r` is the part of `mds()` and `nmds()` that
`phate()` shares.

**Comparison with PHATE, in scratch** (its exact mode, with precomputed
distances and its SMACOF solver; trees, a half circle, a circle, separate
groups, a cloud and iris; several values of each setting). The kernel and
the diffusion operator agree to rounding. So do the potential distances for
`gamma` below 1. For `gamma = 1` they correlate almost perfectly but differ
in scale, because of point 6; with PHATE's own constant in place of mieco's
they too agree to rounding. The embeddings, after a Procrustes rotation and
scaling, are nearly the same, and `phate()`'s stress is as low or lower in
all cases but one. The automatic `t` is close, but not equal: a step or two
later than PHATE's. mieco follows the paper's description of the knee.

**Tests** rest on: a three-sample case worked out by hand; closed forms
(equidistant samples; the paper's circle, whose operator is circulant); an R
transcription of the paper's equations; `mds()` of the potential distances;
and the paper's own quality measure (DEMaP) and trustworthiness on simulated
lines, stars and trees.
