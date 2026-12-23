<!--
Archived 2026-12-23 at the owner's instruction ("Archive phate's clean room
spec."). This is the clean-room specification of PHATE, exactly as the
specification team wrote it: the only material that crossed from the team
that read PHATE's source to the team that implemented `phate()` (see
phate.md, "Decisions made while implementing"). It contains no source code.
Its section 8, the worked example, holds a few numbers computed by the
reference; they are kept here as part of the record and are not used by
any test.
-->

# PHATE: functional specification

Describes the behaviour of the Python reference implementation: phate 2.0.0
with graphtools 2.1.0, scikit-learn 1.10.0, scipy 1.18.1 and numpy 2.5.5.
"The paper" is Moon et al. 2019 (Nat. Biotechnol.) and its supplement.

Path described: a precomputed distance matrix, no landmarks, metric MDS with
`mds_solver="smacof"`. **[Paper]** marks a departure from the paper or a point
the paper leaves open.

Notation: n samples; D the n × n distance matrix; k = `knn`; α = `decay`;
γ = `gamma`; m = `n_components`; natural logarithms; double precision.

## 1. Kernel

**Neighbour count.** If k > n − 2, k is lowered to n − 2 with a warning.

**Bandwidth.** σᵢ is the (k+1)-th smallest value in row i of D, counting the
sample's own zero distance. So a sample is *not* its own neighbour: σᵢ is the
distance to the k-th nearest *other* sample. Duplicates of a sample do count as
neighbours, at distance zero. **[Paper]** The paper says only "k-th nearest
neighbour distance".

**Decay.** Aᵢⱼ = exp(−(Dᵢⱼ / σᵢ)^α), over all pairs, each row using its own σᵢ.

**Zero bandwidth.** If σᵢ = 0 (at least k exact duplicates), entries at distance
zero get affinity 1 and all others get 0. More generally, any undefined
(NaN) affinity becomes 1, so a NaN in D silently becomes affinity 1.

**Threshold.** Every Aᵢⱼ strictly below 1e-4 is set to exactly 0. This happens
*before* symmetrisation, so nonzero values down to 5e-5 can appear in the final
kernel. **[Paper]** The paper mentions thresholding only for its scalable
variant; the reference applies it in the exact computation too.

**Symmetrisation.** K = (A + Aᵀ) / 2, as in the paper's equation 3.

**Diagonal.** Nothing special is done. A zero self-distance gives Kᵢᵢ = 1, and
that self-affinity is kept in all later steps.

If the kernel graph is disconnected there is a warning, and the computation
continues unchanged.

## 2. Diffusion operator

P = K with each row divided by its sum (diagonal included). P is row-stochastic
and generally not symmetric. The t-step operator is the ordinary matrix power
Pᵗ of this non-symmetric matrix. No thresholding or renormalisation follows.

## 3. Potential

Applied elementwise to Pᵗ:

| γ | U |
|---|---|
| 1 | −log(Pᵗ + 1e-7) |
| −1 | Pᵗ, unchanged |
| otherwise | (2 / (1 − γ)) · (Pᵗ)^((1 − γ)/2) |

So γ = 0 gives 2·√(Pᵗ).

**Zero probabilities.** For γ = 1 the constant is exactly **1e-7**.

- It is added after P has been raised to the power t and immediately before the
  logarithm.
- It is added to *every* entry, not only to zeros. It is not a floor or a
  replacement value.
- Rows are not renormalised afterwards.
- It is fixed: it does not depend on the data, n, t or the smallest nonzero
  probability.

A zero probability therefore has potential −log(1e-7) = 16.11809565…, the
largest value possible. A probability of 1 gives about −1e-7.

For every other γ no constant is added; a zero stays 0.

**[Paper]** The paper writes −log(Pᵗ) and gives no treatment of zeros. The
γ family matches the supplement's equation 20.

**γ near 1.** A `gamma` strictly between 0.99 and 1 is replaced by 0.99, with a
warning.

**Potential distance.** Vᵢⱼ is the plain Euclidean distance between rows i and j
of U, with no weighting (for example by the stationary distribution) and no
scaling. `mds_dist` can substitute another metric.

## 4. Automatic t

**Spectrum.** s₁ … sₙ are all n *singular values* of the non-symmetric P,
including the largest. **[Paper]** The paper uses the eigenvalues of the
symmetric conjugate of P (equal to those of P). Singular values of P are
different numbers, and the largest can slightly exceed 1.

**Entropy curve.** For x = 0, 1, …, 99:

- wᵢ(x) = sᵢ^(x+1) / Σⱼ sⱼ^(x+1)
- qᵢ(x) = wᵢ(x) + ε, with ε = 2⁻⁵² ≈ 2.220446e-16 (not renormalised)
- H(x) = −Σᵢ qᵢ(x) log qᵢ(x)

**[Paper]** Two points. The paper uses the convention 0·log 0 = 0 rather than an
added ε. And the axis is offset by one: the entropy at position x is that of
power x + 1, yet the *position* x is what is later returned and used as t.

**Range.** 100 positions by default (`t_max`, an argument of the transform step,
not of the constructor).

**Knee.** For each candidate b from 1 to 98 (interior positions only):

- *Left line*: ordinary least squares of H on x over positions 0 … b.
  Its error is the sum of absolute residuals over 0 … b.
- *Right line*: ordinary least squares over positions **b − 1** … 99.
  Its error is the sum of absolute residuals over **b** … 99 only.
- The score of b is the plain sum of the two errors, neither squared nor
  averaged.

The b with the smallest score is chosen; the smallest b wins ties. The selected
t is that position b itself, with no offset correction. Automatic t therefore
lies between 1 and 98.

The right line's fit range starts one position earlier than its error range.
This looks unintended but it is what is computed, and omitting it changes the
selected t by one on many data sets.

**[Paper]** The paper describes lines whose *endpoints* are the first or last
value and the knee, which reads as interpolation. The reference uses regression
lines that need not pass through those points. The paper does not name the error
measure.

## 5. Embedding

### 5.1 Starting configuration

1. Square V elementwise and double-centre it: C = J V² J, with J = I − 11ᵀ/n.
   The usual factor −1/2 is *not* applied.
2. Take the m eigenpairs (λⱼ, vⱼ) of C with the largest **|λⱼ|**, in decreasing
   order, with unit-length vⱼ.
3. Sign each vⱼ so that its entry of largest magnitude is positive (first such
   entry on ties).
4. Column j of the start is Y₀[,j] = λⱼ vⱼ.

**[Paper]** This is not textbook classical MDS: axes are scaled by the
eigenvalue, not by its square root, so the first axis is stretched relative to
the second. The overall scale is irrelevant (see 5.2 and 5.3) but the relative
stretch affects both the path of the solver and the final orientation. With
Euclidean potential distances the λⱼ are ≤ 0, so on each axis the coordinate of
largest magnitude is negative.

The decomposition is a randomised one (10 extra dimensions; 7 power iterations
when m < 0.1·n, else 4), and this is the only place where `random_state` acts on
this path. In tests an exact eigendecomposition gave the same embedding to
rounding, or to about 1e-7 when the data formed well-separated clusters.

### 5.2 Stress minimisation (SMACOF)

One run from Y₀. No random restarts.

- **Objective**: raw, unweighted stress S = Σ_{i<j} (Vᵢⱼ − dᵢⱼ)², where dᵢⱼ is
  the Euclidean distance in the embedding.
- **Update**: the standard unweighted Guttman transform,
  xᵢ ← (1/n) Σ_{j≠i} (Vᵢⱼ / dᵢⱼ)(xᵢ − xⱼ).
  A pair of coincident embedded points contributes nothing. The update does not
  depend on the overall scale of its input, so the inflated scale of Y₀
  disappears after one step.
- **Stopping**: after each update from the second onward, stop when
  (S_previous − S_current) / Σ_{i<j} dᵢⱼ² < **1e-6**, with d from the current
  configuration. The first update is never tested; the stress of Y₀ itself is
  not used.
- **Limit**: at most **3000** updates.
- **Result**: the configuration after the last update.

**[Paper]** The paper gives no tolerance or iteration limit, and writes a stress
normalised by Σ V², which has the same minimiser.

### 5.3 Final alignment and scaling

The solver's result Y₁ is aligned to the start by a Procrustes fit:

1. Column-centre Y₀ and Y₁ and divide each by its own Frobenius norm.
2. Find the orthogonal R (reflections allowed) that best maps Y₁ onto Y₀ in
   least squares, and c, the sum of the singular values of Y₀ᵀY₁ (both
   normalised).
3. Return c · Y₁R.

**[Paper]** This step is not in the paper. Consequences:

- The returned coordinates are centred and have Frobenius norm c ≤ 1 (0.86 to 1
  in tests), whatever n or the size of the potential distances. The scale of V
  is lost.
- Orientation follows Y₀. Axes are not re-rotated to principal axes.
- If all potentials coincide (for example, all distances zero) the normalisation
  is impossible and the reference stops with an error.

## 6. Public parameters

| Parameter | Default | Meaning on this path |
|---|---|---|
| `n_components` | 2 | m; more than n is an error |
| `knn` | 5 | k; positive integer, lowered to n − 2 if larger |
| `decay` | 40 | α; positive. `None` (unweighted neighbour graph) is an error with precomputed distances |
| `n_landmark` | 2000 | landmarks are used only when n > this; `None` disables them |
| `t` | `"auto"` | auto: section 4. Otherwise a positive integer (0 and fractions are errors) |
| `gamma` | 1 | −1 to 1 |
| `n_pca` | 100 | ignored for precomputed input |
| `mds_solver` | `"sgd"` | not SMACOF; see below |
| `knn_dist` | `"euclidean"` | `"precomputed_distance"` for this path; `"precomputed"` guesses distance if the first diagonal entry is 0, affinity otherwise |
| `knn_max` | `None` | ignored for precomputed input |
| `mds_dist` | `"euclidean"` | metric between potentials |
| `mds` | `"metric"` | alternatives `"classic"`, `"nonmetric"` |
| `n_jobs` | 1 | no effect on results |
| `random_state` | `None` | unseeded; negligible effect with SMACOF, real effect with SGD |
| `random_landmarking` | `False` | landmarks only |
| `verbose` | 1 | messages only |

`t` is the only parameter with an "auto" value.

**[Paper]** The paper suggests α of about 10; the default is 40. The paper's
figures used SMACOF, but the default solver is now stochastic gradient descent.

## 7. Other points that affect the numbers

- D must be square and non-negative. Neither symmetry nor a zero diagonal is
  checked; an asymmetric D is used row-wise and the kernel is then averaged.
- For n > 1000 the potential distances are computed through inner products
  rather than differences. This changes rounding only.
- Euclidean feature input (rather than distances) gives the same kernel to
  rounding, provided PCA is not applied. By default, features are first reduced
  to 100 principal components when both n and the number of features exceed 100.

## 8. Worked example

Eight samples on a line at 0, 1, 2, 4, 7, 11, 16, 22; D is their absolute
differences; `knn=2`, `decay=2`, SMACOF. These are outputs of the reference.

- σ = 2, 1, 2, 3, 4, 5, 6, 11
- K, first row: 1, 0.57334011, 0.36787944, 0.09366448, 0.02338531, 0.00395353,
  0.00040799, 0.00915782
- P, first row: 0.48267471, 0.27673677, 0.17756610, 0.04520947, 0.01128750,
  0.00190827, 0.00019693, 0.00442025
- Singular values of P: 1.0012913, 0.89188594, 0.61841421, 0.40620879,
  0.26897844, 0.19458549, 0.14823525, 0.10037748
- H(0) … H(3): 1.82624102, 1.42932462, 1.15642832, 0.98585129;
  H(99) = 0.00011864; selected t = 29
- With `t=1`, `gamma=1`: U, first row: 0.72841212, 1.28468814, 1.72841177,
  3.09644639, 4.48405065, 6.26150711, 8.53216295, 5.42153689
- With `t=1`, `gamma=1`: embedding

| sample | axis 1 | axis 2 |
|---|---|---|
| 1 | 0.39555539 | 0.13739381 |
| 2 | 0.35603735 | 0.05862063 |
| 3 | 0.30195812 | −0.02769136 |
| 4 | 0.14156761 | −0.13599826 |
| 5 | −0.07636800 | −0.16368924 |
| 6 | −0.31123203 | −0.08005894 |
| 7 | −0.53177585 | 0.10903212 |
| 8 | −0.27574260 | 0.10239124 |

- With `t=3`, `gamma=0`: U, first row: 1.02740868, 1.04111977, 0.97806502,
  0.72451510, 0.47405497, 0.27139721, 0.16725181, 0.22936872

## Not described

Left out deliberately:

- **Landmarks** (n > `n_landmark`): samples are grouped into landmarks, the
  steps from section 3 onward run on a landmark-to-landmark operator, and
  samples are placed by averaging landmark coordinates with their transition
  probabilities.
- **Neighbour search for feature input**, including `knn_max` and `decay=None`.
- **The SGD solver** (the default): it starts from the same Y₀, samples random
  pairs, and is followed by the same alignment as 5.3. Its results depend on the
  random generator.
- **Classic MDS** (returns Y₀ as is) and **nonmetric MDS** (a further SMACOF run
  started from the aligned metric result, then aligned again).
- Precomputed affinities or graphs as input, embedding of new samples, and
  kernel options that are not part of PHATE's own parameters.

Not determined: whether the one-position overlap in the right-hand fit and the
one-step offset of the entropy axis (section 4) are intentional; and behaviour
under other package versions.
