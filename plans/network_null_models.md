# MENA-style network steps: random-matrix-theory thresholds (`assoc_rmt()`, `assoc_network(threshold = 'rmt')`) and comparison with random networks (`assoc_network_random()`)

**Priority:** 109 (RMT threshold) and 112 (random networks). **Tier:**

- RMT threshold: **clean room**. MENAP and iNAP are web pipelines with no
  downloadable code; RMThreshold 1.1 (CRAN, `License: GPL`) is
  output-only. Work from Luo et al. (2006, 2007), Zhou et al. (2010) and
  Deng et al. (2012).
- Random networks: **port** (NetworkX 3.x, BSD-3: "NetworkX is
  distributed with the 3-clause BSD license", `LICENSE.txt`, checked
  2026-12-03): `gnm_random_graph()`, `double_edge_swap()`,
  `random_reference()` and `sigma()` in `networkx/generators/random_graphs.py`,
  `algorithms/swap.py` and `algorithms/smallworld.py`. igraph (GPL) is
  output-only.

Read [README.md](README.md), [assoc_network.md](assoc_network.md) and
[network_roles.md](network_roles.md) first. The two items are independent
and share only this plan.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Name: `assoc_rmt()`, with `assoc_network(threshold = 'rmt')` (supervisor's choice, the plan's first name).
- `assoc_network_random()` as planned.


## Decisions made while implementing

### Item 109, `assoc_rmt()` (2026-12-21)

Sources read: Deng et al. (2012, full text, steps a-k of the threshold
algorithm), Luo et al. (2007, full text and Additional file 3), and
RMThreshold 1.1's Rd pages; RMThreshold run for outputs only
(`data-raw/expected/assoc_rmt.r`).

- **Matrix**: |r| (Deng et al.'s step b, "absolute value of correlation
  matrix"), diagonal 1, pairs below the cutoff (and zeros, and NA) set to
  0, features with nothing left off the diagonal dropped (Deng's step d;
  RMThreshold's `discard.zeros`). Luo et al. (2007) cut the signed matrix;
  not offered.
- **Eigenvalues**: mieco's own dense symmetric solver
  (`lz_sym_eigenvalues()`, tred2 + tql2), not LAPACK's `dsyevr`: it is
  thread-safe inside the pool and needs no BLAS thread juggling. Matches
  RMThreshold's (R's `eigen()`) to 1e-10.
- **Outliers**: left out beyond Tukey's fences (1.5 IQR from the type-7
  quartiles) before unfolding. Without this, the top eigenvalue(s) of an
  |r| matrix (its mean, each large module) wreck the spline unfolding and
  even a GOE matrix's spacings fail the GOE test. The rule reproduces
  RMThreshold's `discard.outliers` counts exactly on every fixture. New
  column `n_outliers`.
- **Unfolding**: `unfold = 'spline'` (default; Deng's "cubic spline"):
  monotone Fritsch-Carlson cubic (`splinefun(method = 'monoH.FC')`)
  through (λ_(j), j) at max(4, ceil(k/20) + 1) evenly spread ranks; ties at
  those ranks merged at their mean rank. One point per ~20 eigenvalues was
  chosen by simulation (GOE and block-Poisson spectra, k = 40 to 1,600:
  every 5 to 10 absorbs Poisson fluctuations at large k, every 30 is no
  better). `'gaussian'`: the cumulative count of a Gaussian kernel with
  `bw.nrd0()` (RMThreshold's default); matches RMThreshold's spacings to
  ~1e-3 (it evaluates its density on a grid).
- **Test**: Pearson chi-square on K bins equiprobable under each null, K =
  max(2, min(ceil(2 n^0.4), floor(n/5))) (Moore 1986; at least 5 expected
  per bin), df K - 1. Deng's formula is garbled and names no binning;
  Luo's isn't published. Both nulls are tested (columns `chisq_poisson`,
  `p_poisson`, `chisq_goe`, `p_goe`, `df`); rows with fewer than 11
  eigenvalues after the outliers are `NA`.
- **`alpha = 0.01`** (Deng et al. 2012, step i), not the plan's 0.05;
  Luo et al. used 0.001.
- **Cutoff rule**: the first cutoff at or above `threshold_goe` (the first
  with `p_goe < alpha`, Luo's r_l) at which `p_poisson >= alpha` (Luo's
  r_h). MENA tests the Poisson fit only; with few features both fits pass
  at the lowest cutoffs (the tests have little power) and the bare rule
  then picks a cutoff before any transition. Same cutoff as MENA's whenever
  the scan starts GOE-like and changes once. MENA's coarse 0.1 then fine
  0.01 search is replaced by scanning every cutoff (documented).
- **No cutoff**: `assoc_rmt()` returns the scan with `threshold = NA` and a
  warning saying why (no GOE departure, or no Poisson fit after it, with
  the largest p-value); `assoc_network(threshold = 'rmt')` is an input
  error with the same reason. Fewer than 11 features in `x`: an error.
- **Result**: kind `assoc_rmt` (a scan table, not `test`); attributes
  `threshold`, `threshold_goe`, `alpha`, `unfold`, `method = 'rmt'`,
  `spacings` and `spacings_threshold` (for the histogram; with no cutoff,
  the cutoff with the largest `p_poisson`). Plots: `plot_curve()`
  (-log10 p of both tests against the cutoff) and `plot_histogram()`
  (spacings with both densities).
- **`assoc_network(threshold = 'rmt')`** calls `assoc_rmt(x, cpus = cpus)`
  with its other defaults and stores the scan as attribute `rmt`.
- **Not done**: reproducing a published MENA threshold. No MENA dataset
  with its reported cutoff is redistributable or reachable here (the
  yeast data of Luo 2007, 5,293 genes, is beyond this machine for a
  70-cutoff dense scan); the RMThreshold fixtures (its own documented
  example's design: 4 Erdős-Rényi blocks plus Gaussian noise of sd 0.1,
  and a pure-noise correlation matrix) stand in. On the block matrix
  RMThreshold's Gaussian-unfolded spacings turn closer to the exponential
  at 0.30 and mieco's transition ends at 0.35 with either unfolding.


## What it is

The molecular ecological network approach (MENA; Zhou et al. 2010, Deng
et al. 2012), still the reference pipeline for environmental co-occurrence
networks (MENAP, and iNAP since 2022), adds two steps that mieco's
`assoc_network()` lacks:

1. **A data-driven correlation cutoff by random matrix theory (RMT).**
   Instead of an arbitrary |r| >= 0.6, scan cutoffs; at each, take the
   eigenvalues of the thresholded correlation matrix, "unfold" them, and
   compare the distribution of nearest-neighbour spacings with the two
   limits of random matrix theory: the Gaussian orthogonal ensemble
   (Wigner surmise, \eqn{P(s) = \frac{\pi s}{2} e^{-\pi s^2 / 4}}: noise)
   and the Poisson distribution (\eqn{P(s) = e^{-s}}: system-specific,
   modular structure). The cutoff is where the spacing distribution
   changes from GOE to Poisson (Luo et al. 2007).
2. **Comparison with random networks.** A property (modularity,
   clustering coefficient, average path length) means little without a
   null: MENA generates 100 random networks with the same numbers of nodes
   and links (rewiring, Maslov & Sneppen 2002), and reports each property
   as observed against the random mean +/- sd (a z-score), plus the
   small-world coefficient. Papers report it as a table next to the
   network figure ("modularity 0.75 versus 0.41 +/- 0.01 in random
   networks").

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`):

| Query (before that suffix) | Hits |
|:---------------------------|-----:|
| `("random matrix theory")` | 361 |
| `(("random matrix theory" OR RMT) AND ("co-occurrence" OR "molecular ecological network" OR MENA))` | **390** |
| `(("random network" OR "random networks" OR "Erdos-Renyi" OR "Erdős-Rényi" OR "Erdős–Rényi") AND "co-occurrence network")` | 189 |
| `(("random networks" OR "Erdős–Rényi" OR "Erdos-Renyi" OR "Erdős-Rényi") AND (network) AND ("modularity" OR "small-world"))` | **222** |
| `(MENAP OR "MENA pipeline" OR "molecular ecological network")` (from network_roles.md, 2026-11-28) | 368 |

OpenAlex citations 2022-26: Deng et al. (2012, W2148663653) 2,301 (cited
for the whole pipeline); Luo et al. (2007, W2094238140) 84. The review's
environmental corpus: RMT/MENA in 2.2% of Methods, 4 of 20 sampled
pipelines.

- RMT threshold: **Demand 3**, **Effort 3** (the unfolding and the
  stopping rule must be pinned down from papers and outputs). **D - E =
  0.**
- Random networks: **Demand 2**, **Effort 2** (a port, on the existing
  graph code). **D - E = 0.**


## Part 1: RMT threshold (item 109)

### Names

- `assoc_rmt()`: the scan, returning the chosen cutoff and the table of
  every cutoff tried (for its plot); `assoc_network(threshold = 'rmt')`
  calls it with defaults. The `assoc_` prefix keeps it in the networks
  family. Alternatives: `rmt_threshold()`. **Ask the user.**
- New glossary rows: `thresholds` (the cutoffs scanned), `unfold`.

### Signature

```r
assoc_rmt(x, thresholds = seq(0.3, 0.99, by = 0.01), unfold = 'spline',
          alpha = 0.05, cpus = n_cpus())
```

- `x`: what `assoc_network()` takes (a similarity `dist` from
  `feature_assoc()`, or a correlation matrix). MENA uses Pearson on
  log-transformed abundances (or Spearman): with item 86 that is
  `assoc_pearson(counts, norm = 'log')`.

### Algorithm (✱ every step to be confirmed from Luo et al. 2007's methods and RMThreshold's outputs)

For each cutoff \eqn{t}:

1. \eqn{A_t}: the correlation matrix with \eqn{|r_{ij}| < t} set to 0
   (diagonal 1; ✱ MENA may use \eqn{|r|} rather than signed \eqn{r}).
   Features with no remaining edge are dropped (they add the eigenvalue
   1 and distort the spacings; ✱ confirm).
2. Eigenvalues (dense symmetric, LAPACK `dsyevr` through R's own LAPACK
   headers, `R_ext/Lapack.h`: no new dependency).
3. Unfolding: sort; fit the cumulative count \eqn{N(\lambda)} with a
   smooth function (cubic spline through `stats::smooth.spline()`-like
   smoothing, or Gaussian broadening as RMThreshold offers); unfolded
   \eqn{\tilde\lambda_i = N_{fit}(\lambda_i)}; spacings \eqn{s_i =
   \tilde\lambda_{i+1} - \tilde\lambda_i}, rescaled to mean 1.
4. Goodness of fit of the spacings to Poisson and to GOE: chi-square on
   binned spacings (Luo 2007), or the Kullback-Leibler distances
   RMThreshold reports.
5. The chosen cutoff: the first \eqn{t} at which the Poisson fit is not
   rejected at `alpha` (MENA's "transition point"); ✱ and what to do when
   none qualifies (an error naming the largest p-value).

Thread over cutoffs (each eigen-decomposition is independent; with a
multithreaded BLAS, call `blas_threads()` to run LAPACK single-threaded
inside the pool, as other mieco kernels do; see the blas-threads notes).
Cost: one \eqn{O(p^3)} decomposition per cutoff: about 70 for the default
scan, seconds for p = 1,000, minutes for p = 5,000 (document; MENAP itself
caps p).

### Result

A data frame of kind `assoc_rmt` (its own kind: a scan table): `threshold`,
`n_nodes`, `n_edges`, `chisq_poisson`, `p_poisson`, `chisq_goe`, `p_goe`
(or the KL distances), with attribute `threshold` (the chosen cutoff) and
`method = 'rmt'`. `plot()` (the generic `'curve'` type): the two fit statistics
against the cutoff with the chosen one marked, and optionally the spacing
histogram at that cutoff with both curves. `assoc_network(threshold =
'rmt')` stores the scan as the network's `rmt` attribute and its cutoff as
`threshold`.

### Reference implementations and tests

- RMThreshold 1.1 `rm.get.threshold()` (output-only) on a simulated
  block-structured correlation matrix and on `assoc_pearson(ex_counts)`:
  the eigenvalues at 1e-10; the unfolded spacings and fit statistics
  statistically (RMThreshold's unfolding options differ; record which one
  matches MENA's published thresholds).
- A published MENA example (a dataset with its reported threshold, e.g.
  Zhou et al. 2010's or Deng et al. 2012's): reproduce the threshold to
  0.01.
- Edge cases: a matrix with no structure (no Poisson cutoff), p < 10
  (error: too few eigenvalues to fit), ties in eigenvalues.
- `identical()` for cpus 1, 2, 4; smoke line.


## Part 2: random-network comparison (item 112)

### Names

- `assoc_network_random()`: rule 2, a companion of `assoc_network()`,
  beside `assoc_network_robustness()` and `assoc_network_vulnerability()`.
- Arguments: `net`, `n_random` (new; MENA's and NetworkX's `nrand`),
  `model`, `n_swaps` (NetworkX's `niter`, per edge), `seed`, `cpus`.

### Signature

```r
assoc_network_random(net, n_random = 100L, model = 'rewire',
                     n_swaps = 10L, connected = FALSE, seed = 0L,
                     cpus = n_cpus())
```

- `net`: an `assoc_network()` result.
- `model = 'rewire'`: degree-preserving double-edge swaps (Maslov &
  Sneppen 2002; NetworkX `double_edge_swap()` / `random_reference()`,
  with `connected = TRUE` keeping the graph connected as
  `random_reference(connectivity = True)` does); MENA's choice.
  `model = 'gnm'`: Erdős-Rényi with the same numbers of nodes and edges
  (NetworkX `gnm_random_graph()`); what igraph users run
  (`erdos.renyi.game(n, m, type = 'gnm')`).

### Properties compared

Unweighted, on the random graphs and, for a like-for-like comparison, on
the observed graph's unweighted version (the observed weighted values in
`net$global` use edge lengths; the docs say which is which): modularity
(the same greedy algorithm `assoc_network()` uses), average clustering
coefficient (unweighted), average path length (unweighted geodesics, on
the largest component), and the small-world coefficient
\eqn{\sigma = (C / C_r) / (L / L_r)} (Humphries & Gurney 2008; NetworkX
`sigma()`). Each random graph from its own PCG stream; graphs in parallel;
fixed summation order.

### Result

A data frame of kind `c('assoc_network_random', 'test')` (✱ the `test`
kind promises one row; this has one per property, so use its own kind and
say so): `property`, `observed`, `random_mean`, `random_sd`, `z`,
`p_value` (two-sided, \eqn{(b + 1)/(n + 1)}). Attributes: `model`,
`n_random`, `sigma`, and the random values (`<property>_perm`-style, a
matrix) for `plot()`: the existing `'null'` plot type (histograms of the
random values with the observed marked), once per property.

### Reference implementations and tests

- NetworkX (Python fixtures, `data-raw/expected/network_random.py`):
  because the random streams differ, compare **statistically** (means and
  sds of each property over 1,000 graphs within Monte Carlo error), and
  check exactly that every rewired graph keeps each node's degree and
  every G(n, m) graph has m edges and no loops or duplicates.
- igraph (output-only): unweighted transitivity and mean distance of the
  observed graph at 1e-12.
- Edge cases: a network with fewer than 4 edges (no swap possible: error
  or a warning and `NA`), a complete graph, disconnected graphs with
  `connected = TRUE` (NetworkX raises; follow it).
- `identical()` for cpus 1, 2, 4; smoke line.


## References

- Luo, F., Zhong, J., Yang, Y., Scheuermann, R. H., & Zhou, J. (2006).
  Application of random matrix theory to biological networks. *Physics
  Letters A*, 357, 420-423.
- Luo, F., Yang, Y., Zhong, J., et al. (2007). Constructing gene
  co-expression networks and predicting functions of unknown genes by
  random matrix theory. *BMC Bioinformatics*, 8, 299.
- Zhou, J., Deng, Y., Luo, F., He, Z., Tu, Q., & Zhi, X. (2010).
  Functional molecular ecological networks. *mBio*, 1(4), e00169-10.
- Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
  Molecular ecological network analyses. *BMC Bioinformatics*, 13, 113.
- Feng, K., Peng, X., Zhang, Z., et al. (2022). iNAP: an integrated
  network analysis pipeline for microbiome studies. *iMeta*, 1, e13.
- Maslov, S., & Sneppen, K. (2002). Specificity and stability in topology
  of protein networks. *Science*, 296, 910-913.
- Humphries, M. D., & Gurney, K. (2008). Network "small-world-ness": a
  quantitative method for determining canonical network equivalence.
  *PLoS ONE*, 3(4), e0002002.
- Hagberg, A. A., Schult, D. A., & Swart, P. J. (2008). Exploring network
  structure, dynamics, and function using NetworkX. *Proceedings of the
  7th Python in Science Conference*, 11-15.

### Item 112, `assoc_network_random()` (2026-12-21)

Port of NetworkX 3.7 (BSD-3, read): `random_reference()`,
`gnm_random_graph()`, `sigma()`; igraph run for outputs only
(`data-raw/expected/network_random.r`, `.py`).

- **Signature as planned**, `connected = FALSE` default. `n_random` 1 to
  1e7, `n_swaps` 1 to 1e6 (iterations per edge, NetworkX's `niter`).
- **Nodes**: only the features with an edge (MENA's networks hold only
  linked features; G(n, m) over every feature would scatter edges onto
  isolated ones). `n_nodes`, `n_edges` attributes say what was compared.
- **Properties** (unweighted, observed and random alike): `modularity`
  (Newman's Q of `assoc_network()`'s CNM greedy partition with unit
  weights; the greedy code was moved into `nw_greedy_core()`, malloc-only,
  so threads can call it; `C_network_greedy()` now wraps it, results
  unchanged), `clustering_coefficient` (mean local, over nodes of degree
  >= 2, as `assoc_network()`'s Barrat mean and igraph's
  `transitivity(type = 'average')`), `transitivity` (added: NetworkX's
  `sigma()` uses it), `average_path_length` (over the ordered pairs joined
  by a path, not the plan's "largest component": the same for a connected
  network, and what igraph's `mean_distance()` and `assoc_network()` do).
- **sigma** = (C / C_r) / (L / L_r) with C the transitivity, as NetworkX's
  code (its docstring says "average clustering"); `NA` when not finite.
- **Rewiring port details**: an edge is drawn as a uniformly chosen edge
  end (the same distribution as NetworkX's degree-weighted node then
  uniform neighbour); `ntries = floor(2m / (n - 1))` as NetworkX; added a
  cap of 100 x ntries draws per iteration, since NetworkX loops for ever
  on a star (its `continue`s don't count). With `connected`, NetworkX 3.7
  does not raise on a disconnected input (the plan said it did): it only
  undoes swaps that leave a and b unjoined, so components never split;
  followed. `connected = TRUE` with `model = 'gnm'` is an input error.
  Fewer than 4 linked features or 2 edges with `'rewire'`: an input error
  (NetworkX raises); a network without edges: an error for both.
- **Tests of each property**: z = (obs - mean) / sd (`perm_z()`, `NA` when
  the random values don't vary); p two-sided about the random mean,
  (b + 1) / (n + 1) (`perm_p()` on centred values).
- **Result**: kind `network_random` only (not `test`: one row per
  property). Attribute `random` (n_random x 4 matrix) for `plot_null()`
  (a grid of histograms, `which =` picks properties). Internal hook
  `network_random_core(edges = TRUE)` returns every network's edges for
  the tests.
- **Validation**: over 1,000 networks per model (rewire, rewire kept
  connected, G(n, m)) on two networks (23 features / 51 edges, connected;
  13 / 9, five components), every property's mean is within |z| < 1.1 of
  NetworkX's and its sd within 10%; observed values equal igraph's to
  2e-16; every rewired network keeps every degree, every G(n, m) network
  has m distinct non-loop edges, every connected rewiring stays
  connected.
