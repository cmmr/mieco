# Hierarchical clustering in the core

> **2026-12-30: ties are no longer `hclust()`'s** (the owner's decision). See [Ties](#ties). What is said below of the same
> bits as R's holds where no distances tie; the comparisons of tied matrices are of 2026-12-25.

What `stats::hclust()` stood before ([core_library.md](core_library.md), "What
the core still takes from R", part 3): the argument `clust` of every distance.
Built 2026-12-25. `clust` is native, in every binding, and R's functions use
the same C.

## What was built

| File | What |
|:--|:--|
| `src/core/hclust.c`, `.h` | `hclust_tree()`: `merge`, `height` and `order` as `stats::hclust()` gives them, for its eight methods, with `members`. Returns a status, raises nothing |
| `src/core/clust.c`, `.h` | `clust_by_linkage()`, `clust_by_pcoa()` and `clust_reorder()`: `dist_clust_order()` and `dist_reorder()` of `R/dist_clust.r` |
| `src/core/call_clust.c` | `mi_dist_clust()` (`frame.h`): `dist_clust()`, for the handlers of a call by name. A handler that makes a distance matrix calls it after `mi_new_mieco()` |
| `src/core_hclust.c` | `.Call(C_core_hclust, dist, n, method, members)`, for `hclust_core()` (`R/dist_clust.r`) and the tests |
| `src/core/hclust_cut.c` | Cutting, cophenetic distances and leaves by weight: "The last four", below |

What mieco's R code used of R's clustering (`grep hclust R/`): the order
(`dist_clust_order()`, `cross_assoc()`), the merges (`coda_dendrogram()`,
`icamp()`) and the whole object (`plot_abundance()`). It never called
`cutree()`, `cophenetic()`, `as.dendrogram()` or `reorder()`, nor gave
`hclust()` any `members`; `members` came for nothing. `halla()` has SciPy's clustering (`halla.c`), whose ties are
SciPy's on purpose; it stays apart.

## From what

`hclust.c` is a modified port of **fastcluster 1.3.0** (Daniel Müllner, Google
Inc.), under its 2-clause BSD licence: `generic_linkage()`, the update
formulas, `generate_R_dendrogram()` and `order_nodes()`. The licence is in the
file's header and `inst/COPYRIGHTS`, the authors in `DESCRIPTION`.

**A trap in fastcluster:** the class `R_dissimilarity` in
`src/fastcluster_R.cpp` holds distance functions that its author took from R's
`distance.c`, which is GPL. Nothing there may be ported, whatever the
package's licence says. Nothing was: they compute distances, which the core
does itself. The first functions of that class were on the screen when the
file was opened.

fastcluster promises `hclust()`'s result only where no distances tie, and up
to rounding. What `hclust()` does beyond that was found from its outputs, in
two steps; its source was not read.

1. **The formulas**, to the bit: with 3 points the second height is the update
   formula itself. 3,000 random triples, with sizes, per method and form:

   | Method | The one form without a difference |
   |:--|:--|
   | average | `(n1 d1 + n2 d2) / (n1 + n2)` |
   | mcquitty | `(d1 + d2) / 2` |
   | ward.D | `((nk + n1) d1 + (nk + n2) d2 - nk c) / (n1 + n2 + nk)` |
   | ward.D2 | the same of the squares, and the root of the height |
   | centroid | `(n1 d1 + n2 d2 - n1 n2 c / (n1 + n2)) / (n1 + n2)` |
   | median | `((d1 + d2) - c / 2) / 2` |

   fastcluster's own forms differ from R's in 7% (ward) to 38% (centroid) of
   the triples.

2. **The ties**: nine candidate rules against `hclust()` on 1,200 small random
   matrices, most of them of few distinct whole numbers. One had no
   difference: each row keeps its nearest later row (Anderberg's 1973
   algorithm, which the help page cites), the first of equals; the first row
   with the shortest distance is merged; the new cluster takes the lower row;
   a row whose neighbour was merged looks again, and another takes the new
   cluster only when it is strictly nearer. The plain rule, "the first of the
   shortest distances", is not R's: it differed in up to 3% of the matrices
   with ties, for single, centroid and median.

Since 2026-12-30 this is no longer the core's rule: "Ties", below.

## How accurate

Merges, heights and orders are **the same bits** as R's on x86-64: no
difference in 804,112 random trees (2 to 200 points; ties, equal points,
negative values, `members` whole or not) beside R 4.3.3, nor in the tests. The
formulas and 16 stored trees are the same from R 3.6.3 and 4.5.2.

| | R 4.3.3 | The core |
|:--|:--|:--|
| 1,000 points | 0.018 s | 0.009 s |
| 4,000 points | 0.50 s | 0.24 s |

**On Arm, R's own `hclust()` is another function.** Its Fortran is compiled to
fused multiply-adds there, so heights of average, ward.D, ward.D2 and centroid
differ from x86-64's in the last bit, and where distances tie but for
rounding, so do the merges. R 4.3.3 for arm64 (Ubuntu's, under QEMU) next to
the core compiled for arm64, 60 matrices of each kind, trees that differ:

| | average | ward.D | centroid | the other five |
|:--|:--|:--|:--|:--|
| no ties | 0 | 0 | 0 | 0 |
| whole numbers, 1 to 4 | 1 | 0 | 0 | 0 |
| tenths, 0.1 to 0.9 | 2 | 6 | 1 | 0 |

The core never fuses (`mieco_core.h`), so it gives x86-64's tree everywhere.
The tests against `hclust()` ask for the same bits on x86-64 only
(`tests/full/core_hclust.r`); `test_core.c` asks for them on every platform.

None of the 95 clusterings that the build tier's tests compare with
`stats::hclust()` (iris, small tables) has another order on arm64. macOS's R
was not tried: its Fortran compiler may fuse other pairs.

`test_core.c` (16 stored trees) passes on x86-64 with gcc, plain and under the
address and undefined-behaviour sanitizers, on aarch64 under QEMU, and as a
MinGW-w64 program under Wine.

**Where R has no answer, the core does or says so:** with distances from 1e300
on (or 1e150, squared by ward.D2) `hclust()` returns an order with points that
don't exist. The core clusters what it can, and otherwise returns
`HCLUST_TOO_LARGE`: "The distances are too large to cluster; rescale them."

## Ties

Built 2026-12-30. `hclust()` merges whatever is nearest to the last bit. Distances that are the same but were computed
differently (`exp()` of another library, another order of a sum) then give another tree on another computer.

**The rule** (`hclust.c`, for all eight methods and every caller):

1. A merge ties with the shortest one when its distance is within 1e-12 of the largest distance of it (ward.D2: of the largest square).
2. A cluster has the place of its first sample. Of tied merges, the one whose first cluster begins earliest goes first, and of
   these the one whose second does.
3. The heights of consecutive merges within that of the first of them are that one's. So they never decrease by a last bit, and
   a cut at a height takes all of a tie or none.

What isn't determined still: distances that differ by about 1e-12 itself (a tie to one computer and not to the other), which
data don't have but by accident; the rule moves the edge there from 0, where every real tie lies.

**Why 1e-12.** `data-raw/perturb/ties_linkage.r` puts the features of seven tables in another order (few values, repeated samples, features turned round; up to 500
samples, 30,000 features), for every metric but UniFrac: the distances part by up to 3.4e-14 of the largest (aitchison, 30,000
features), and the heights by 1.0e-13 (ward.D, 400 samples). With 1e-12 no tree had other merges. Distances of real data that
differ have more between them: Bray-Curtis of samples of 10^5 reads, 1e-11 at the least.

**Beside `hclust()`:** without ties, the same bits as before (`tests/full/core_hclust.r`: random trees of 2 to 200 points).
With ties, the tree is that of the rule done by hand in R (`hc_rule()`), and stays when the distances are moved by their last bits (`hc_moved()`).

**On other machines** (`data-raw/perturb/trees.r`: five tables with ties, every metric, the eight linkages, 12 stand-ins for another maths library or compiler):
of 20,544 trees, none has other merges than the plain build's; of R's `hclust()` of the same distances, 602 have. No stored outcome is beyond its tolerance in
`stored_test.r`, which had left one out.

**Stored again:** 4 of the 137,934 outcomes, `jaccard()` twice and `sorensen_nestedness()` once with `clust`, and `nmit(clust = "average")`. Each has ties
(5,349 exact ones; the other two, one pair that rounding had parted).

`halla()` keeps SciPy's own clustering (`halla.c`), ties included.

## `clust` in a call by name

The result is `dist_clust()`'s in all: the values, `Labels`, `order` before
`.mieco`, and `clust` in `.mieco`, with a name if it was given one. So are the
errors (`pairs` with `clust`, distances that are not finite, or for `'pcoa'`
negative or huge) and the warning of a `'pcoa'` without an axis.

- **One difference:** R's error for infinite distances lists every sample
  (`samples`); the core's has the first, as `mi_input_error()` takes one. The
  warning before it has them all.
- A `clust` with a name behaves oddly in R, and so here: `c(a = 'pcoa')` and
  `c(a = 'none')` go on to the linkage methods ("invalid clustering method
  pcoa"), as R's function compares with `identical()`. Dropping attributes in
  `validate_clust()` would end that in both.
- No argument is `MIECO_NOT_NATIVE` for a distance any more. The mechanism
  stays, with its test (`.fail`).

## What is left, and what to decide

1. **The other callers of `stats::hclust()` in R/:** done, see "The last
   four".
2. **`vlr()`, `rho_p()`, `phi_s()`, `sparcc()`**, which cluster features:
   `mi_dist_clust()` serves once they are native, but takes 1 - x of a
   similarity (`is_similarity()`) and moves the attributes of `DIST_PARALLEL`
   only in R so far.
3. **`samples` of an input error:** let `mi_input_error()` take several, as
   `mi_class_warning()` does? Recommended when a second function needs it.

## The last four

Built 2026-12-25. Nothing in `R/` calls `stats::hclust()` any more.

| Caller | What it takes | Now |
|:--|:--|:--|
| `cross_assoc.r` (`plot()`) | the order | `ca_clust_order()` |
| `coda_dendrogram.r` | the merges, `'ward.D2'` | `hclust_core()` |
| `icamp.r` (`taxa_dm`) | merges and heights, `'average'` | `hclust_core()` |
| `abundance_heatmap.r` | the object, which the user gets | `ah_hclust()`: R's form, all seven elements, filled from the core |

`hclust_core()` (`R/dist_clust.r`) is the one way from R to the core's tree.

**What changed.** On x86-64, nothing:

- 750 results of `plot_abundance()` (two metrics), `coda_dendrogram()` and
  `icamp_bins_dm()`, and 200 drawn `cross_assoc()` heatmaps (compared as PDF
  files), are identical before and after, two thirds of them on tables with
  tied distances or repeated samples. No fixture was regenerated.
- On Arm, R's own heights differ from the core's in the last digits. On 1,500
  matrices of distances as the four make them, R 4.3.3 for arm64 (under QEMU)
  gave the same merges and orders in all; its heights were up to 2.7e-15
  away. Trees can still differ where rounding decides a tie ("How accurate").
- `clust` of the `cross_assoc()` heatmap is not checked against a list, and
  `hclust()` took the start of a method's name (`'ave'`) and `'ward'` for
  `'ward.D'`. Both still work (`ca_linkage()`); the message for `'ward'` is
  mieco's own, given once and not twice.

**`src/core/hclust_cut.c`**, clean room, from R's help pages and outputs:
`hclust_cut()` (`cutree()`), `hclust_cophenetic()` (`cophenetic()`) and
`hclust_reorder()` (`reorder.dendrogram()` with `sum` or `mean`). **No
function of mieco uses them:** none ever called R's. They were asked for with
the four, and are for a function or binding to come.

| What the help pages leave open | Found from the outputs |
|:--|:--|
| The groups' numbers | as they come among the points |
| A merge at the very height of the cut | is kept together |
| Heights that decrease (centroid, median; or a last bit) | no cut at a height, by however little; a number of groups is fine |
| Equal weights | the branches stay as they are |
| `mean` | of the two branches, not of their leaves |
| A missing weight | the highest |

The same as R's in 72,789 random trees (2 to 25 points; tied, negative and
nearly equal distances; weights that tie), to the last bit; the 8 stored
trees are the same from R 3.6.3, 4.3.3 and 4.5.2. One difference, on purpose:
cut at `h = Inf`, a tree is one group, where `cutree()` makes each point its
own.

`test_core.c` passes on x86-64 (plain, and under the address and
undefined-behaviour sanitizers), on aarch64 under QEMU and as a MinGW-w64
program under Wine. macOS was not tried.

**To decide:**

1. **Keep `hclust_cut.c` without a caller?** Recommended: yes if cutting a
   tree is wanted soon (`plans/abundance_heatmap.md` lists clusters with gaps
   as left out); else drop its commit, which nothing else needs.
2. **Check `clust` of the `cross_assoc()` heatmap** as `validate_clust()` does
   elsewhere? Recommended: `'foo'` would be an input error that lists the
   methods, and `'pcoa'` could work. It would end `'ave'` and `'ward'`.
3. The inputs of the four are still R's: `stats::dist()` in the heatmap and
   `stats::cor()` in `cross_assoc()`'s. Both have a counterpart to use when
   these functions become native.
