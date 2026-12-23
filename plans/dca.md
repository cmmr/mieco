# `dca()`: detrended correspondence analysis

**Priority:** 123. **Tier:** clean room, and **superseded**. vegan
`decorana()` (GPL-2) is output-only. **Build after `ca()`**
([cca_ca.md](cca_ca.md)). Read [README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Owner, 2026-12-21: build it, although superseded; the docs say NMDS is preferred.


## Status and why it's near the bottom

DCA (Hill & Gauch 1980) "detrends" CA's second and later axes, to remove
the arch effect, and rescales axes to SD units of species turnover. Its
first-axis gradient length (in SD units) is a classic rule of thumb for
choosing between linear methods (PCA, RDA) and unimodal ones (CA, CCA).

But the method is widely criticised (Minchin 1987; Oksanen & Minchin
1997), and vegan's own documentation keeps downweighting and some
transforms "only for compliance". NMDS is now preferred. Some users still
expect it (phyloseq `ordinate("DCA")`, microeco), so implement it last,
and aim to match vegan.

**Workflow review evidence (2026-12-03).** The environmental workflow
review (`plans/research_notes/Microbiome analysis workflows and
datasets/environmental_workflows.md`) found DCA in 289 of 12,777
environmental papers' Methods (2.3%), nearly always as the
gradient-length check before choosing RDA or CCA, the one use the docs
should show. Europe PMC microbiome full-text mentions 2022-26:
`("detrended correspondence analysis")` 178; with `"gradient length"`
23. That is consistent with demand 1-2 and does not change its place;
if it is built, the first-axis gradient length (in SD units) is the
output most users want, so print it prominently.


## Licensing

- Hill's original DECORANA Fortran is public domain, according to vegan's
  `decorana.Rd`. But **no unmodified copy was found**.
- vegan's `src/decorana.f` includes Minchin's (1997) and Oksanen's (2001)
  changes, under GPL-2; cornpy (GPL) wraps it too.
- So: **no code to port**. Write it from Hill & Gauch (1980), Hill (1979)
  and Oksanen & Minchin (1997), and from vegan's *documentation* of its
  options. Never from `decorana.f`.
- "Faithful to Hill" and "matches vegan" are different targets: vegan's
  documentation says its preparatory steps "may differ somewhat from the
  original", and that bugs were fixed. **Aim to match vegan's outputs**,
  and document where Hill's original would differ.


## Design

- **Signature:** `dca(counts, margin = 1L, n_axes = 3L, n_segments = 26L, n_rescales = 4L, downweight = FALSE, cpus = n_cpus())`.
  - The defaults mirror vegan's `decorana(iweigh = 0, iresc = 4, ira = 0,
    mk = 26)`; `n_rescales` is vegan's `iresc`, an exact count of
    rescaling cycles.
  - `n_axes` defaults to 3, like every ordination whose axes have
    eigenvalues (see [parameter_names.md](parameter_names.md) §3.1).
    DCA traditionally reports 4 axes, and `n_axes = 4` still works.
  - `downweight` is vegan's `iweigh`. `ira = 1` (basic reciprocal
    averaging, without detrending) is just `ca()`, so leave that option
    out and point to `ca()`.
- **Result:** an `mieco_ord` matrix with columns `DCA1..` (`DCA1..4`
  with `n_axes = 4`).
  - `eig` holds the "decorana values"; `prop` is `NA`, since DCA has no
    proper inertia decomposition.
  - Attributes `axis_lengths` (the gradient lengths in SD units, the most
    used output) and `loadings` (species scores).
- **Wrapper:** joins `COUNT_ORDS`, with aliases `dca`, `decorana` and
  `detrendedcorrespondenceanalysis`. Check `dca` against `dbrda`: no
  prefix clash.
- **Masking:** none (vegan's is `decorana`).


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically. Count tables have
  no title, so it is the method's name: "Detrended Correspondence
  Analysis". The existing `plot.mieco_ord()` uses it.
- The existing plot types need no extra attributes.
- Test: `display$title` for one call.

## Tests

- Fixtures from vegan 2.7-x `decorana()` on dune and varespec, with
  default and `iweigh = 1` settings.
  - Compare site and species scores (sign-matched), decorana values and
    axis lengths at 1e-6 or better.
  - Detrending by segments is iterative, so expect tolerances looser than
    1e-10. Document the achieved agreement.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

- An Rd page with a "Prefer NMDS" note citing Minchin (1987).
- The method table in `vignettes/ordination.Rmd`, and NEWS.


## References

- Hill, M. O. (1979). *DECORANA — A FORTRAN program for detrended
  correspondence analysis and reciprocal averaging*. Cornell University.
- Hill, M. O., & Gauch, H. G. (1980). Detrended correspondence analysis:
  an improved ordination technique. *Vegetatio*, 42, 47–58.
- Minchin, P. R. (1987). An evaluation of the relative robustness of
  techniques for ecological ordination. *Vegetatio*, 69, 89–107.
- Oksanen, J., & Minchin, P. R. (1997). Instability of ordination results
  under changes in input data order: explanations and remedies. *Journal
  of Vegetation Science*, 8, 447–454.


## Decisions made while implementing

Item 123, 2026-12-23.

**How it was written.** Clean room, from:

- *Documentation*: vegan's help pages for `decorana()` (2.7.8, 1.8-4 and
  1.6-9) and `tolerance()`, and ter Braak's CANOCO 2.1 manual (questions
  Q9 to Q12 and Q32, and its quotations from Hill's 1979 manual on the
  rescaling threshold and downweighting). They give: 26 segments, from 10
  to 46; a smoothing window of five segments with weights 1, 2, 3, 2, 1;
  rescaling as an equalizing of the within-sample variance of species
  scores, over segments whose number follows the axis's length; the
  detrended axes found from the sample scores; and downweighting below a
  fifth of the commonest species' frequency.
- *Experiments* on `decorana()`'s outputs for everything the documentation
  leaves out, each guess kept only when it explained the outputs to
  rounding. `data-raw/expected/dca.r` lists them.

The full texts of Hill & Gauch (1980), Hill (1979) and Oksanen & Minchin
(1997) could not be had (paywalled or not online), so their contents were
known only through abstracts and other authors' descriptions; the
documentation cites them for the method. No source was read: not vegan's,
natto's (Oksanen's R version, also GPL) or DECORANA's.

**What the experiments found**, and `src/dca.c` does:

1. *Detrending*: weighted running means over three segments, then the plain
   mean of three of those (1, 2, 3, 2, 1 only when the segments weigh the
   same). Along axes 1, 2, .. k-1, .. 2, 1 in turn, as finally rescaled.
2. *Within-sample variance*: about the sample's score, each sample counting
   the same whatever its total, corrected by 1 less the sum of its squared
   proportions, as a ratio of two smoothed sums.
3. *Linear step*, before and after each cycle: 20 segments, whose variances
   average to 1.
4. *Nonlinear step*: `floor(5 L) + 1` segments of an axis of length L, from
   10 to 45; a segment's length is divided by `sqrt(v + 0.2 / L)`.
5. *Smoothing*: (1/4, 1/2, 1/4), ends repeated, three passes and one more for
   each that began with a zero in any segment but the first two.
6. *Sign*: the species furthest from the centre is positive. It matters,
   because of point 5's first two segments.

**Agreement with vegan 2.7.8** (17 cases: dune, varespec, mite, and simulated
gradients of 1 to 14 SD, with every option): decorana values to 1e-10
relative or better (1e-13 without downweighting); sample scores to between
1e-9 and 1e-5 SD, mostly around 1e-7; axis lengths to 3e-6 or better. The
scores' differences are `decorana()`'s stopping rule: `dca()`'s own
satisfy the method's equations, written out in R in the validation tests, to
1e-8. In a sweep of 1,500 random sparse tables of 2 to 60 samples, every
table of three or more samples without the cases below agreed to 1e-4,
unless `decorana()` had warned that it hadn't converged. (With two samples,
the sign can be a tie, and `decorana()` sometimes finds no axis.)

**Where it differs, on purpose:**

7. *Samples with one species*. They have no variance, so segments of them
   alone are 0 and point 5 counts them as empty, but `decorana()`'s
   test for 0 is sensitive to the size of the table's values: it gives
   different results for a table and 10 times that table. `dca()` takes
   their variance as exactly 0. In the sweep with counts
   multiplied by 1,000, all but a few tables of very few species agree.
8. *Samples in groups that share no species* (an eigenvalue of 1): the axis
   can't be rescaled, by either program. `dca()` warns, and its length is
   `NA`, where `decorana()` reports the range of an arbitrary unit.
9. *Axes without an eigenvalue* are left out, with `ca()`'s warning.
10. *Ties*: a score on the edge of two segments goes to the upper one, within
    1e-9 of a segment, on every platform.

**Interface:**

11. *Coordinates* have their origin at the samples' weighted mean, as
    `vegan::scores()` and `ca()` have it; the `origin` attribute gives
    DECORANA's (lowest sample at 0).
12. *`eig`* is the decorana values, as planned; vegan's "Eigenvalues" are the
    attribute `dispersion`. "Additive eigenvalues" are not offered.
13. *The gradient length* is in `print()`'s header, the plots' subtitle, and
    `as.data.frame(x, part = 'axes')` (columns `dispersion` and `length`).
14. *`weights` and `downweights`* are kept as attributes; species scores are
    drawn as points, as `ca()`'s. `scaling` is refused.
15. `short`, `before` and `after` are not offered, and `ira = 1` is `ca()`.

**The solver.** With the earlier axes fixed, an axis is the leading
eigenvector of a nonsymmetric matrix, so Arnoldi iteration replaces the power
iteration. The products are `cca.c`'s. A 1,000 x 3,000 table (12% non-zero)
takes 0.13 s, and `decorana()` 0.36 s.
