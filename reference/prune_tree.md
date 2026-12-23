# Prune a phylogenetic tree to some of its tips

Keeps the tips named in `tips`, or the features of a count table, and
removes the others with the branches that lead only to them. A node left
with one child is merged into it, adding its branch to the child's. With
the default `root = "mrca"`, this is the tree that `ape::keep.tip()`,
phyloseq and `picante::prune.sample()` make, so that
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md) and the
UniFrac functions on it give phyloseq's results, and picante's on a
pruned tree.

## Usage

``` r
prune_tree(tree, tips, root = c("mrca", "keep"), margin = 1L)
```

## Arguments

- tree:

  A `phylo` object, as from
  [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md):
  rooted or unrooted, with or without branch lengths. Or a moxi object
  ([`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)),
  for the tree of its features. Not a phyloseq or rbiom object: replace
  the tree inside one yourself.

- tips:

  The tips to keep: their labels, as a character vector or a factor
  (repeats are ignored), or a count table, whose feature names are used:
  any table that mieco's functions take, such as a matrix, a data frame,
  a sparse matrix, or a phyloseq, rbiom, (Tree)SummarizedExperiment or
  moxi object. Every feature of a table is kept, also one with no
  counts. Each must be a tip of `tree`.

- root:

  Where the pruned tree is rooted. `"mrca"` (the default): at the most
  recent common ancestor of the kept tips, as ape and phyloseq root a
  pruned tree. `"keep"`: at the root of `tree`, so that
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md) and the
  UniFrac functions give the same results as on `tree` itself. See **The
  root**.

- margin:

  When `tips` is a plain count table: `1` if its samples are rows (its
  features are columns), `2` if they are columns. Ignored for labels,
  and for an object that says which it is (e.g. phyloseq). Default: `1`

## Value

A `phylo` object of the kept tips, in `'cladewise'` order, with branch
lengths (`edge.length`) and node labels (`node.label`) when `tree` has
them.

## Details

**Why prune?**
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md), the
UniFrac functions and mieco's other tree methods take a tree with more
tips than the count table has features, and treat the tips that aren't
features as absent. Those tips don't move the root: the tree keeps the
root it was given. Packages that prune the tree first move the root down
to the most recent common ancestor (MRCA) of the features that are left,
and the root-dependent results change. For example, with
`tree <- read_tree("((A:1,B:1):1,C:5);")` and a table of two samples,
one with only A and the other with only B:

|  |  |  |  |
|----|----|----|----|
|  | `tree` | `prune_tree(tree, counts)` | `prune_tree(tree, counts, root = "keep")` |
| [`faith()`](https://cmmr.github.io/mieco/reference/faith.md) | 2, 2 | 1, 1 (as `picante::pd()` on `ape::keep.tip()`'s tree) | 2, 2 |
| [`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md) | 0.667 | 1 (as `phyloseq::UniFrac()`) | 0.667 |

phyloseq prunes its tree whenever taxa are removed (`prune_taxa()`,
`subset_taxa()`), and `picante::prune.sample()` prunes a tree to a
community table's species, as is usual before `picante::pd()`. So to
reproduce their numbers, prune first: `prune_tree(tree, counts)`. To
prune to the features seen in some samples only, drop the features with
no counts first, e.g. `prune_tree(tree, x[, colSums(x) > 0])`.

**The root.** With `root = "mrca"`, the root is the MRCA of the kept
tips, and the branches above it are removed, as `ape::keep.tip()`,
`ape::drop.tip()`, phyloseq and picante do (scikit-bio's
`TreeNode.shear()` moves the root the same way, and keeps the stem's
length as the root's own, as ape's `root.edge` below). This is the
default because it is what every other package does when it prunes a
tree, so that a pruned tree gives the same results in mieco as in them.

With `root = "keep"`, the root of `tree` stays the root. When the kept
tips are all below one of its children, the root is left with that one
child, and the branch to it, the "stem", is as long as the path from the
old root down to the kept tips' MRCA. Every root-to-tip path keeps its
length, so [`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
the UniFrac functions,
[`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md),
[`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md)
and
[`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
give what they give on `tree` (to rounding); the tree is just smaller.
Nodes with one child are allowed in Newick and in ape's `phylo` objects
(`ape::read.tree()`,
[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
`ape::write.tree()` and `picante::pd()` handle them), but
`ape::checkValidPhylo()` reports one as an error and some ape functions
want `ape::collapse.singles()` first.
`ape::keep.tip(tree, tips, root.edge = k)` instead puts the stem's
length in `tree$root.edge`, which mieco's diversity functions ignore.

Results that use only distances between tips, such as
[`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md),
[`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md) and
[`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md),
are the same whichever root is chosen, and the same as on `tree` (see
the table in
[`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)).

**Unrooted trees.** Pruning doesn't root a tree. The root of an unrooted
tree (three children, as FastTree, IQ-TREE and RAxML write them) is left
with two children when the kept tips are below only two of them, and
then no longer looks unrooted, so
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md) and the
UniFrac functions won't warn about it. Root such a tree first, e.g. with
[`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md).

**The result.** The kept tips keep their order and their labels, and are
numbered `1` to `Ntip`; the root is node `Ntip + 1`, and the other nodes
and the edges are numbered in preorder (`'cladewise'`), as
[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md) and
ape number trees. Nodes with three or more kept children keep them all:
multifurcations are never resolved. Each node that is kept keeps its
label (`node.label`); a node merged into its only child loses its own,
and the merged branch keeps the child's, so a support value on the lower
of two merged branches stays. Keeping every tip returns the tree as it
is, renumbered as above, with any node of one child merged (or, for the
root with `root = "keep"`, kept).

**One tip.** With `root = "keep"`, the root and one branch down to the
tip, as long as the tip's distance from the root. With `"mrca"`, as
`ape::keep.tip()` returns it: the tip's parent and the tip's own branch.
A tree with no tips is an error.

**Same names in other packages.** `ape::keep.tip()` does what
`prune_tree()` does with `root = "mrca"`, and `ape::drop.tip()` takes
the tips to remove; on a tree, `phyloseq::prune_taxa()` does the same,
and `picante::prune.sample()` prunes a tree to a table's species. None
of ape, phyloseq, picante and vegan has a `prune_tree()`, so none is
masked.

## See also

[`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md),
[`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md),
[`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
[`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md)

## Examples

``` r
    tree   <- read_tree("((A:1,B:1):1,C:5);")
    counts <- matrix(c(1, 0, 0, 1), 2, dimnames = list(c('S1', 'S2'), c('A', 'B')))

    # Tip C is absent, but it doesn't move the root.
    faith(counts, tree)
#> S1 S2 
#>  2  2 
    unweighted_unifrac(counts, tree)
#> # A dist: 2 samples (lower triangle)
#> # Unweighted UniFrac
#>       S1
#> S2 0.667
#> # Attributes: method

    # Pruned as ape and phyloseq prune: rooted at A and B's MRCA.
    pruned <- prune_tree(tree, counts)
    faith(counts, pruned)
#> S1 S2 
#>  1  1 
    unweighted_unifrac(counts, pruned)
#> # A dist: 2 samples (lower triangle)
#> # Unweighted UniFrac
#>    S1
#> S2  1
#> # Attributes: method

    # The root kept, with the stem down to A and B's MRCA.
    prune_tree(tree, c('A', 'B'), root = 'keep')$edge.length
#> [1] 1 1 1

    # ex_tree pruned to the features seen in two samples.
    x  <- ex_counts[1:2, ]
    tr <- prune_tree(ex_tree, x[, colSums(x) > 0])
    length(tr$tip.label)
#> [1] 5
```
