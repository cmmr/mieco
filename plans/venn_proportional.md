# Venn diagrams with areas in proportion (`plot_venn(layout = "proportional")`)

**Item 139.** The owner's request (2026-12-24): "add eunoia/eulerr's
quantitative Venn diagram algorithm as an option to the existing venn
diagram plot function in mieco/atima", and, on the licences, "Port eunoia
then, including ellipses".

## Sources and licences

| Source | Licence | Used as |
|:-------|:--------|:--------|
| eunoia 1.12.1 (crates.io, commit `5bb4296`; Johan Larsson; <https://github.com/jolars/eunoia>), a Rust library | MIT OR Apache-2.0, taken under MIT | **port**, but for the files below; and the reference (built and run) |
| eunoia's `src/math/polynomial.rs`, and `src/geometry/projective/` and `src/math/linear_algebra.rs`, which go with it | The crate's, but the file says it "is based on RConics (GPL-3)" | **not read** (a search for licences showed three of its comment lines, and the imports of `conic.rs`) |
| Larsson & Lee (2026), arXiv 2611.02198: eunoia's paper | paper | read |
| Wilkinson (2012); Micallef & Rodgers (2014) | papers | cited for `stress` and `diagError`, by eunoia's formulas |
| eulerr | - | not used, at the owner's word (2026-12-24); it runs eunoia now. No output of it is kept, and its source was not read |

**One file of eunoia can't be ported.** The crate's licence is permissive, but
its cubic solver declares a GPL-3 origin, and the intersections of ellipses
are built on it. By [README.md](README.md)'s rule, that is output-only. So the
geometry (crossings, areas, derivatives) is mieco's own, by another method.
eunoia's author may want to know of the note; nobody has written to them.

Read and followed: `src/fitter.rs`, `src/fitter/initial_layout.rs`,
`src/fitter/final_layout.rs`, `src/fitter/layout.rs`,
`src/fitter/normalize.rs`, `src/fitter/packing.rs`,
`src/fitter/clustering.rs`, `src/loss.rs`, `src/constants.rs`. Of
`src/geometry/` only the names of functions.

## Method

`src/core/euler.c` (fit, areas, places for labels) and `src/core/plot_sets.c`
(arrangement, labels, figure).

1. **Target distances** (eunoia's): each set is a circle of its size; each pair
   has the distance at which two such circles share the pair's intersection;
   touching for disjoint sets, internally for one inside the other.
2. **First stage** (eunoia's): the centres are moved from random places by
   least squares of squared distances against the targets; no loss for disjoint
   sets further apart or nested ones nearer (Frederickson's relaxation).
3. **Final stage** (eunoia's): every centre and size (and an ellipse's two axes
   and angle) by Levenberg-Marquardt, on the loss of the regions' areas.
4. **Starts:** a Venn diagram when every pair meets (eunoia's), ten from the
   first stage (eunoia's number), then perturbations of the best so far.
5. **Arrangement** (after eunoia's): a set alone inside another halfway from the
   middle to the edge; groups of sets turned so that the first two are
   level; separate groups side by side.

**Areas** (mieco's own). Green's theorem over the arcs into which the ellipses
cut one another gives every region in one pass, with exact derivatives by
the boundary's speed. An ellipse's axes and angle are the matrix logarithm
`(s, p, q)`, which has a derivative at a circle too, where the angle has none.
The crossings are the zeros of a quartic, isolated between the zeros of
its derivatives.

### What differs from eunoia, and why

- **The CMA-ES search is left out.** Where eunoia's local fits stay above a
  loss of 1e-3, it searches with CMA-ES. Here the best layout is perturbed
  (one set put elsewhere, or all shaken) and fitted again. On 300 random
  cases it does at least as well (below), in milliseconds.
- **Ellipses start from the best circles**, so an exact diagram of circles stays
  one, and ellipses never fit worse than circles.
- **No randomness between runs.** The starts are from PCG with a fixed seed;
  there is no `seed` argument.
- **The same figure on every platform.** Whole families of ellipses can have
  the same areas, and which one a search ends in turns on last bits: with the
  system's maths library, noise of 1e-13 in the sizes gave another figure in
  12 of 44 cases with ellipses. So the fit calls only `src/fixed_math.h`'s
  functions (`fx_atan2()` is new), and rounds the sizes to 2^-32 of the total.
  With a preloaded maths library that moves every result by up to an ulp,
  five ways, all 128 fits of the fixture kept every bit.
- **Loss functions:** the six with a least-squares form: `sum_squared` (the
  default), `sum_squared_region_error`, `stress`, and the smooth surrogates
  of `sum_absolute`, `sum_absolute_region_error` and `log_sum_absolute`
  (eunoia's `Smooth*`, with a width of 1e-4 of the total, 1e-3 for logarithms).
  Left out: `root_mean_squared` (the same minimum as `sum_squared`), and the
  `max_*` and `diag_error` losses, which need derivative-free searches. For
  shares and stress, which leave the figure's size free, a residual
  holds the total at 1.
- **Left out:** squares and rectangles, the complement's container (the
  features in no group are written in the corner, as in the fixed layout),
  more than 5 sets, glyphs, member labels, and eunoia's label placement
  (mieco's own instead).

## Decisions made while implementing

1. **Arguments:** `layout = c('fixed', 'proportional')`, `shape = c('circle',
   'ellipse')`, `loss`. `layout` is what `plot_network()` and `plot_tree()` call
   theirs. The default draws what it always did, to the byte.
2. **Sets:** as the fixed layout: 5 for `shared_features()` (beyond, the UpSet
   plot), 4 for the partitionings (beyond, `plot_bar()`).
3. **Negative fractions** are taken as 0 and named in the caption with their
   values. Refusing them would refuse most real partitionings, whose shared
   fractions are often a little below 0.
4. **`weighted = TRUE`:** areas in proportion to the abundance, as the
   percentages are.
5. **What the caption says:** that areas are in proportion; when they are not
   to 0.05% of the total, the largest error, its region, and stress; regions
   without room, with their values; overlaps drawn with nothing in them,
   unless they are big enough to be marked `0`.
6. **Return value:** a data frame of the regions, invisibly, as
   `plot_tree()` returns its nodes, with the fit in attributes. The fixed layout
   returns `x`, as before. No new export.
7. **Labels** are placed where a box of their size has the most room, not at
   the pole of inaccessibility, which is for circles; smaller, or without the
   percentage, where it is tight; else outside, with a line.
8. **Split results:** none, as before.

## Validation

Reference: `data-raw/expected/euler.r` builds eunoia 1.12.1 with cargo and
writes `tests/full/expected/euler.rds`: 44 sets of sizes, with circles and
ellipses, and four of them with the other five losses (128 fits).

- **Loss:** by the default loss, no fit is worse than eunoia's by more than
  1 in 10,000; by the others, by more than 1 in 1,000.
- **Layouts:** where both reach one minimum with circles, radii agree to 1e-6
  and centre distances to 1e-5 of the figure. Ellipses with the same areas are
  often not the same ellipses: only their losses are compared.
- **300 random cases** (2 to 5 sets; not stored), against eunoia's
  defaults, counting differences of over 0.5% in the root of the loss: circles
  0 worse and 13 better; ellipses 1 worse and 76 better.
- **By themselves:** exact cases give the sizes back; areas equal counts on a
  1,500 x 1,500 grid; no small step lowers the loss.

A fit takes 1 to 25 ms with circles and up to about 0.15 s with ellipses; a
figure up to about 0.4 s.
