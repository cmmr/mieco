# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# plot_tree() draws a rooted tree in one of several layouts (phylogram,
# cladogram, slanted, dendrogram, circular, radial, unrooted) with values on
# its nodes, and LEfSe's overlays (the reported clades in their class's
# colour, point sizes, shaded and labelled clades) on any of them.
#
# The layouts are the textbook constructions, written from first principles
# (src/plot_tree.c): tips evenly spaced in traversal order, each internal
# node at the midpoint of its first and last child, x by summed branch
# lengths or by height; the circular layouts map that onto a circle; the
# unrooted layout is the equal-angle algorithm (each clade a share of the
# circle in proportion to its tips; Felsenstein 2004). ape, ggtree,
# phytools, philr and metacoder were not read. The cladogram overlay's
# geometry (each rank a ring, the radii of the shaded wedges and their label
# bands, the abbreviated labels and their codes, the point sizes) is ported
# from LEfSe 1.1.2's lefse_plot_cladogram.py, under this license:
#
#   Copyright (c) 2012, Nicola Segata and Curtis Huttenhower
#
#   Permission is hereby granted, free of charge, to any person obtaining a
#   copy of this software and associated documentation files (the
#   "Software"), to deal in the Software without restriction, including
#   without limitation the rights to use, copy, modify, merge, publish,
#   distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to
#   the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.



#' Draw a Phylogenetic or Taxonomic Tree with Values on Its Nodes
#'
#' Draws a rooted tree, as a phylogram, cladogram, slanted tree, dendrogram,
#' circular or radial tree, or unrooted, and puts values on its tips and
#' internal nodes as coloured points: the clade loadings of [rpca_phylo()],
#' the balances of [philr()], any values you give, or what [lefse()]
#' reports, with LEfSe's overlays (its cladogram, in any layout).
#'
#' `plot_tree()` is also the tree plot of a [lefse()] result run with
#' `taxonomy`: `plot_tree(res)` and `plot(res, type = "tree")` draw the same
#' (see [lefse_plots]). Given a lefse() result, it takes the layout as
#' `layout`, as `plot()` does, not as `type`; for every other tree the
#' layout is `type`. Other mieco results that have no tree plot (see
#' [mieco_plots]) are an error, except those listed under `tree`.
#'
#' @param tree  What to draw: a tree, or a [lefse()] result. One of:
#'   * a `phylo` tree ([read_tree()], ape, or the `tree` attribute of a
#'     result);
#'   * an [rpca_phylo()] ordination: its tree, with the loadings on axis
#'     `axes` as values;
#'   * a [philr()] result: its tree, with the mean of each balance as
#'     values, or, with `groups`, the difference between two groups' means;
#'   * a [lefse()] result run with `taxonomy`: its clade tree, with LEfSe's
#'     overlays (see **LEfSe overlays**), drawn as `plot(x, type = "tree")`
#'     draws it, with the layout given as `layout` (default `"circular"`,
#'     LEfSe's cladogram) and the other arguments below except `values`,
#'     `type`, `groups`, `data` and `axes`;
#'   * a taxonomy table, one row per feature and one column per rank
#'     (highest first), or a character vector of `";"`-separated lineages:
#'     the tree of its clades (see **Taxonomy tables**).
#'
#' @param values  Values to show on the nodes: numeric (a diverging colour
#'        scale, symmetric about 0, and points sized by the absolute value),
#'        or categorical (a factor or character vector: one colour per
#'        level; or logical: `TRUE` highlighted). Named by tip labels and/or
#'        internal node labels (`tree$node.label`), or unnamed with one value
#'        per node in node-number order (tips `1:Ntip`, then internal
#'        nodes). `NA` shows nothing. Or a [lefse()] result, whose features
#'        are matched to the tip and node labels, to draw LEfSe's overlays
#'        on any tree (see **LEfSe overlays**). Default `NULL`: the values of
#'        `tree`'s result, or none.
#'
#' @param type  The layout (for a [lefse()] result given as `tree`, give
#'   it as `layout` instead; `type` is then an error):
#'   * `'phylogram'`: rectangular, root at the left, each
#'     node at its distance from the root (summed branch lengths);
#'   * `'cladogram'`: rectangular, branch lengths ignored, all tips aligned
#'     at the right and each internal node placed by its height (the most
#'     edges from it down to a tip);
#'   * `'slanted'`: a phylogram with each branch a straight line from
#'     parent to child;
#'   * `'dendrogram'`: a phylogram turned so that the root is at the top
#'     and the tips at the bottom, as [stats::hclust()] trees are drawn;
#'   * `'circular'` (the default): the phylogram wrapped around a circle,
#'     root at the centre, the first tip at 12 o'clock and the others
#'     clockwise (a fan; for a [lefse()] result, LEfSe's cladogram);
#'   * `'radial'`: the cladogram wrapped around a circle, all tips on the
#'     outer ring;
#'   * `'unrooted'`: each clade spread over a share of the full circle in
#'     proportion to its tips, branches drawn to scale from the root at the
#'     centre (the equal-angle layout).
#'
#'   A tree without branch lengths is drawn with aligned tips (`'cladogram'`
#'   for the rectangular types, `'radial'` for `'circular'`), and with branches
#'   of length 1 for `'unrooted'`.
#'
#' @param groups,data  For a [philr()] result only: two groups of samples,
#'        as the name of a column of `data` or one value per sample. The
#'        values are then the second group's mean balance minus the first's
#'        (the first in factor-level, else sorted, order).
#'
#' @param axes  For an [rpca_phylo()] result: which axis's loadings to show.
#'        A single number. Default `1`.
#'
#' @param labels  How many tip labels to write: `NULL` (the default) writes
#'        all of them when there are at most 60 tips and none above (none
#'        for a [lefse()] result's clade tree); a number writes that many,
#'        those with the largest absolute values (highlighted ones first for
#'        categorical values; the first tips without values); `TRUE` all;
#'        `FALSE` none.
#'
#' @param node_labels  With numeric values: how many internal nodes to name
#'        (their `node.label`), those with the largest absolute values.
#'        Default `5`.
#'
#' @param clade_labels  With categorical values: the depths (edges from the
#'        root; for a taxonomy tree, the ranks) whose highlighted clades are
#'        shaded and named. Default: for a [lefse()] result's clade tree,
#'        `2:5` (phylum to family when the first rank is the kingdom, as
#'        LEfSe), or `2:4` or `2:3` when the codes of that many clades would
#'        not fit in the key at the device's size; else none.
#'
#' @param legend  Whether to draw the colour key or legends. Default `TRUE`.
#'
#' @param colors  Colours: for numeric values, a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours
#'        (a ramp of two or more; default the diverging `"bluered"`,
#'        `hcl.colors(65, 'Blue-Red 3')`); for categorical values,
#'        one colour per level, named by level or in level order (default
#'        the Okabe-Ito palette, as mieco's other plots).
#'
#' @param ...  Passed on to [graphics::plot.default()], such as `main` or
#'        `sub`; for a [lefse()] result given as `tree`, also its `layout`.
#'
#' @return Invisibly, a data frame with one row per node in node-number
#'   order (tips `1:Ntip`, then internal nodes), so that you can add to the
#'   plot: `node`, `label` (the tip or node label), `parent` (`NA` at the
#'   root), `is_tip`, `x` and `y` (where the node is drawn, in the plot's
#'   coordinates), `value` (the value shown), `shaded` (whether its clade
#'   is shaded), and, for the `'circular'`, `'radial'` and `'unrooted'`
#'   types, `theta` (the angle, in radians clockwise from 12 o'clock: of the
#'   node, or of the direction of its branch for `'unrooted'`) and `r` (the
#'   distance from the root, 1 at the farthest node).
#'
#' @details
#' **The layouts.** Tips are spaced evenly in the order a depth-first walk
#' from the root meets them, taking each node's children in the order of
#' the rows of `tree$edge` (ape's "cladewise" order, as [read_tree()]
#' writes it): the first tip at the top (`'phylogram'`, `'cladogram'`,
#' `'slanted'`), at the left (`'dendrogram'`), or at 12 o'clock (the others,
#' clockwise). Each internal node sits midway between its first and last
#' child. Along the other axis a node sits at its distance from the root (the
#' sum of the branch lengths, plus `tree$root.edge`), or, for `'cladogram'`
#' and `'radial'`, at the root's height minus its own. The circular types
#' divide that distance by the largest, and map the tips' order onto the
#' circle, so an internal node is again midway between its first and last
#' child; their branches are radial segments joined by arcs. In the
#' `'unrooted'` layout each clade owns the share of the circle that its tips
#' would have on a circular tree, and its branch points to the middle of
#' that share. The phylogram and cladogram are the same as ape's
#' `plot.phylo()` draws (with `use.edge.length = FALSE, node.depth = 2` for
#' the cladogram), though this is not ape's code.
#'
#' **Values.** Numeric values are drawn as points filled on a diverging
#' scale symmetric about 0, sized by the square root of their absolute
#' value, with a colour key. Categorical values are drawn as points in one
#' colour per level, with a legend; an edge whose two ends share a level is
#' drawn again in its colour.
#'
#' **PhILR balances.** Each internal node of a [philr()] tree is one
#' balance: the log-ratio of the parts in its first child clade to those
#' in its second. With two `groups`, a positive value means that the first
#' child clade is relatively more abundant, against the second, in the
#' second group than in the first.
#'
#' **Taxonomy tables.** mieco doesn't parse taxonomy: give the table you
#' have (phyloseq's `tax_table()`, rbiom's taxonomy, or any matrix or data
#' frame with one column per rank), or lineage strings, which are split on
#' `";"` (each name trimmed of spaces, prefixes such as `"g__"` kept). A
#' clade is a lineage prefix, the names from the first rank to one rank,
#' so the same name under two parents is two clades; a lineage stops at
#' its first missing name (`NA` or `""`). Clades are labelled with their
#' names joined by `"|"` (`"Bacteria|Firmicutes|Clostridia"`), their
#' children sorted by name, every branch of length 1, so each rank is one
#' ring of a circular tree.
#'
#' **LEfSe overlays.** A [lefse()] result, as `tree` (run with `taxonomy`:
#' its clade tree) or as `values` (on any tree whose tip or node labels are
#' its features, such as the phylogenetic tree of its OTUs), is drawn as
#' LEfSe's `lefse_plot_cladogram.py` draws it (Segata et al. 2011): each of
#' its features a point sized by its largest class mean (`log_max_mean`,
#' linearly, as LEfSe), filled with the colour of the class it is enriched
#' in when it is reported (`reject`) and white otherwise; an edge whose ends
#' are reported for the same class drawn in its colour; reported clades at
#' the depths in `clade_labels` shaded past the tree, the shallower ones
#' farther, each labelled in its own band: the shallowest labelled depth
#' with its name (or a code, when the name is longer than its band), the
#' deeper ones with a code (`a` to `z`, then `a0` to `z9`, then `0`, `1`,
#' ...) listed in the key on the right; and a legend of the classes. The shading is a wedge in the circular types, a band across
#' the rectangular ones (below a dendrogram), and, unrooted, a wedge from
#' the clade's parent over the clade's share of the circle. LEfSe's own
#' figure is `type = 'circular'` on a clade tree (each rank one ring, as all
#' branches have length 1). Differences from LEfSe's script: branches are
#' radial segments and arcs at every rank (LEfSe joins the outermost ranks
#' by straight lines), tips are spaced evenly with no extra gaps between
#' clades (LEfSe's `clade_sep`), clades not reported are white rather than
#' yellow, a clade whose lineage stops early ends there (LEfSe extends it to
#' the outer ring; `type = 'radial'` aligns its tip with the others), and
#' the colours are mieco's palette, the same as `plot()`'s bar chart.
#'
#' **The key.** The legend and the key of codes are in the right margin,
#' outside the plot region; the tree has the plot region's full height
#' (and, for the rectangular layouts, at least 60% of the figure's width).
#' The key holds as many rows as the plot region's height holds under the
#' legend, in as many columns, each as wide as its widest entry, as the
#' figure's width spares beside the tree. When the coded clades don't all
#' fit, the key holds those with the largest LDA scores (with other
#' values, the first in the tree's order), its last row says how many more
#' there are, and the others are shaded with no code: all are in the
#' [lefse()] result. A larger device holds more.
#'
#' @references
#' `r mieco_refs('segata2011', 'silverman2017', 'martino2022', 'felsenstein2004')`
#'
#' @seealso [read_tree()], [rpca_phylo()], [philr()], [lefse()],
#'   [lefse_plots], [mieco_plots].
#'
#' @export
#' @examples
#'     # A tree in each layout: circular by default.
#'     plot_tree(ex_tree)
#'     plot_tree(ex_tree, type = 'phylogram')
#'     plot_tree(ex_tree, type = 'cladogram')
#'     plot_tree(ex_tree, type = 'unrooted')
#'
#'     # Clade loadings of phylogenetic robust Aitchison PCA.
#'     ord <- rpca_phylo(ex_counts, ex_tree, cpus = 1)
#'     plot_tree(ord)
#'
#'     # Values of your own, by tip label; the layout is returned.
#'     lay <- plot_tree(ex_tree, values = c(Bacteroides = 2, Haemophilus = -1))
#'     lay
#'
#'     # A taxonomy table.
#'     tax <- data.frame(
#'       Phylum = c('Firmicutes', 'Firmicutes', 'Firmicutes', 'Bacteroidetes'),
#'       Class  = c('Clostridia', 'Clostridia', 'Bacilli', 'Bacteroidia'),
#'       Genus  = c('Blautia', 'Roseburia', 'Lactobacillus', 'Bacteroides') )
#'     plot_tree(tax, type = 'radial')
#'
#'     # LEfSe's overlays on a phylogenetic tree of the features.
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 6, 50), 30, 6, dimnames = list(NULL, ex_tree$tip.label))
#'     x[16:30, 1:2] <- x[16:30, 1:2] * 4
#'     res <- lefse(x, rep(c('a', 'b'), each = 15), n_bootstraps = 5, cpus = 1)
#'     plot_tree(ex_tree, values = res, type = 'slanted')
#'
#'     # A lefse() result run with a taxonomy: LEfSe's cladogram, and the
#'     # same clade tree as a phylogram (`layout`, not `type`).
#'     tax <- data.frame(
#'       Phylum = rep(c('Firmicutes', 'Bacteroidetes'), each = 3),
#'       Genus  = ex_tree$tip.label )
#'     res <- lefse(x, rep(c('a', 'b'), each = 15), taxonomy = tax, n_bootstraps = 5, cpus = 1)
#'     plot_tree(res)
#'     plot_tree(res, layout = 'phylogram')
#'
plot_tree <- function (
    tree, values = NULL,
    type = c('circular', 'phylogram', 'cladogram', 'slanted', 'dendrogram', 'radial', 'unrooted'),
    groups = NULL, data = NULL, axes = 1L, labels = NULL, node_labels = 5L,
    clade_labels = NULL, legend = TRUE, colors = NULL, ... ) {

  # A mieco result with a tree plot (a lefse() result run with `taxonomy`)
  # is drawn by its own drawer, as plot(x, type = 'tree') draws it, which
  # takes the layout as `layout`; a mieco result that plot_tree() can't draw
  # gets the router's error.
  if (tree_routed(tree)) {
    if (!missing(type) && 'tree' %in% mieco_plots(tree))
      stop_input(
        'For a ', get_mieco(tree, 'fn'), '() result, give the layout as ',
        '`layout =`, not `type =` (see ?lefse_plots).', arg = 'type' )
    own  <- setdiff(names(match.call(expand.dots = FALSE)), c('', 'tree', 'type', '...'))
    args <- c(mget(own), list(...))
    return (invisible(do.call(plot_route, c(list('tree', tree), args))))
  }

  tree_plot_draw(
    tree, values, type = if (!missing(type)) type, groups = groups, data = sample_data(data),
    axes = axes, labels = labels, node_labels = node_labels,
    clade_labels = clade_labels, legend = legend, col = colors, ... )
}


# Whether plot_tree() hands `tree` to plot_route(): a mieco result that
# lists the tree in its plots, or one that plot_tree() can't draw itself
# (such as a lefse() result run without `taxonomy`), which gets the
# router's error. An rpca_phylo() ordination and a philr() table are
# plot_tree()'s own.
tree_routed <- function (tree) {
  if (!length(mieco_kind(tree)))    return (FALSE)
  if ('tree' %in% mieco_plots(tree)) return (TRUE)
  meth <- attr(tree, 'method', exact = TRUE)
  !((identical(meth, 'rpca_phylo') && is_mieco(tree, 'ord')) ||
    (identical(meth, 'philr') && is.matrix(tree)))
}


# plot_tree() of anything but a routed mieco result, and plot_tree() of a
# lefse() result (from plot_mieco_lefse()). `type` NULL is the default
# layout, 'circular'.
tree_plot_draw <- function (
    tree, values = NULL, type = NULL, groups = NULL, data = NULL, axes = 1L,
    labels = NULL, node_labels = 5L, clade_labels = NULL, legend = TRUE,
    col = NULL, ... ) {

  if (!isTRUE(legend) && !isFALSE(legend))
    stop_input('`legend` must be TRUE or FALSE.', arg = 'legend')

  src <- tree_plot_source(tree, values, groups, data, axes)
  tr  <- src$tree
  own <- src$kind == 'lefse'          # a lefse() result's own clade tree

  if (is.null(type)) type <- 'circular'
  type <- match.arg(type, TREE_TYPES)
  # LEfSe's default depths, 2 to 5; fewer when their codes don't fit
  # (tree_key_plan()).
  auto <- is.null(clade_labels) && own
  if (auto) clade_labels <- 2:5
  if (is.null(labels) && own) labels <- FALSE

  lay  <- tree_layout(tr, type %in% c('cladogram', 'radial'))
  ntip <- length(tr$tip.label)

  if (is_mieco(src$values, 'lefse'))
    src <- tree_lefse_values(src, src$values, lay$label)

  val <- tree_values(src$values, tr)
  cat <- !is.null(val) && !is.numeric(val)
  if (cat && !is.factor(val)) val <- tree_factor(val)

  d <- list(
    tree = tr, lay = lay, ntip = ntip, val = val, cat = cat, type = type,
    size = src$size, white = !is.null(src$size), col = col, legend = legend,
    n_lab  = tree_count_labels(labels, ntip),
    n_node = plot_count(node_labels, 'node_labels'),
    depths = tree_clade_depths(clade_labels), auto = auto,
    name = src$name, key = src$key, score = src$score )

  defaults <- list(
    main    = src$title,
    sub     = if (length(src$sub)) paste(src$sub, collapse = '; '),
    caption = plot_join_notes(c(src$caption, tree_note(lay, type))) )

  invisible(tree_draw(d, list(...), defaults))
}


# The layouts; those that ignore branch lengths, align tips, use circles.
TREE_TYPES    <- c('circular', 'phylogram', 'cladogram', 'slanted', 'dendrogram', 'radial', 'unrooted')
TREE_ALIGNED  <- c('cladogram', 'radial')
TREE_CIRCULAR <- c('circular', 'radial')


# The caption's note when the tree had no branch lengths to draw.
tree_note <- function (lay, type) {
  if (!isTRUE(attr(lay, 'no_lengths'))) return (NULL)
  if (type == 'unrooted') 'no branch lengths: all of length 1' else 'no branch lengths: tips aligned'
}



#------------------------------------------------------------------------------
# The tree walk, shared with coda_dendrogram() (item 102). `tree` has been
# through tree_check(). Returns C_tree_layout()'s list (see src/plot_tree.c):
# pre, parent, edge, y, lo, hi, depth, height, x, first, last, each indexed
# by node number.
#------------------------------------------------------------------------------
tree_walk <- function (tree) {
  N    <- length(tree$tip.label) + as.integer(tree$Nnode)
  rlen <- tree$root.edge
  rlen <- if (is.numeric(rlen) && length(rlen) == 1L && is.finite(rlen)) as.double(rlen) else 0
  .Call(C_tree_layout, tree$edge, tree$edge.length, N, rlen)
}


# Each node's children, in the order of the edge matrix's rows: a list
# indexed by node number (empty for tips).
tree_children <- function (tree) {
  N <- length(tree$tip.label) + as.integer(tree$Nnode)
  unname(split(tree$edge[, 2L], factor(tree$edge[, 1L], levels = seq_len(N))))
}


# The nodes in preorder.
tree_preorder <- function (tree) tree_walk(tree)$pre



#------------------------------------------------------------------------------
# The rectangular layout: a data frame of the nodes (node-number order)
# with node, label, parent, is_tip, depth, x, y, lo, hi (the tips' y range
# below), first, last (children), len (the branch above, 0 at the root);
# attribute `no_lengths` when the tree had no branch lengths (or only zero
# ones) to draw, and the tips were aligned instead. `aligned` ignores the
# branch lengths.
#------------------------------------------------------------------------------
tree_layout <- function (tree, aligned = FALSE) {

  tree <- tree_check(tree, lengths = FALSE)
  w    <- tree_walk(tree)
  ntip <- length(tree$tip.label)
  N    <- length(w$y)
  root <- w$pre[[1L]]

  no_len <- is.null(w$x) || all(tree$edge.length == 0)
  if (!aligned && !no_len && any(tree$edge.length < 0))
    stop_input('`tree` has negative branch lengths, which this type cannot ',
         'draw: use type = \'cladogram\' or \'radial\'.', arg = 'tree')

  x <- if (aligned || no_len) as.double(w$height[[root]] - w$height) else w$x

  nl <- tree$node.label
  if (is.null(nl)) nl <- rep('', N - ntip)
  par <- w$parent
  par[par == 0L] <- NA
  len <- rep(0, N)
  len[tree$edge[, 2L]] <- if (no_len) 1 else tree$edge.length

  lay <- data.frame(
    node   = seq_len(N),
    label  = c(tree$tip.label, nl),
    parent = par,
    is_tip = seq_len(N) <= ntip,
    depth  = w$depth,
    x      = x,
    y      = w$y,
    lo     = w$lo,
    hi     = w$hi,
    first  = w$first,
    last   = w$last,
    len    = len,
    stringsAsFactors = FALSE )
  attr(lay, 'pre')        <- w$pre
  attr(lay, 'edge')       <- tree$edge
  attr(lay, 'no_lengths') <- no_len && !aligned
  attr(lay, 'root_len')   <- if (no_len) 0 else x[[root]]
  lay
}



#------------------------------------------------------------------------------
# What `tree` is: returns list(tree, values, kind, title, sub, caption,
# key (the colour key's title), size (per node, or NULL), name (each node's
# short name, for clade labels)).
#------------------------------------------------------------------------------
tree_plot_source <- function (tree, values, groups, data, axes) {

  out <- list(
    tree = tree, values = values, kind = 'phylo', title = NULL, sub = NULL,
    caption = NULL, key = 'Value', size = NULL, name = NULL )

  only <- function (what) {
    if (!is.null(groups) || !is.null(data))
      stop_input('`groups` and `data` are only used with a philr() result.', arg = 'groups')
    if (!is.null(values))
      stop_input('`values` can\'t be given with ', what, ', which has its own.', arg = 'values')
  }
  meth <- attr(tree, 'method', exact = TRUE)

  if (is_mieco(tree, 'lefse')) {
    tr <- attr(tree, 'tree', exact = TRUE)
    # plot(x, type = 'tree') of a result without its tree.
    if (is.null(tr))
      stop_input('A lefse() result has no tree to draw: run lefse() with ',
           '`taxonomy` for its clade tree, or give it as `values` with a ',
           'tree whose labels are its features.')
    only('a lefse() result')
    out$tree   <- tr
    out$values <- tree
    out$kind   <- 'lefse'
    return (out)
  }

  if (identical(meth, 'rpca_phylo') && is_mieco(tree, 'ord')) {
    only('an rpca_phylo() result')
    L <- attr(tree, 'loadings', exact = TRUE)
    if (!is.numeric(axes) || length(axes) != 1L || is.na(axes) || axes %% 1 != 0 ||
        axes < 1 || axes > ncol(L))
      stop_input(sprintf('`axes` must be one axis number from 1 to %d.', ncol(L)), arg = 'axes')
    out$tree   <- attr(tree, 'tree', exact = TRUE)
    out$values <- stats::setNames(as.double(L[, axes]), rownames(L))
    out$kind   <- 'rpca_phylo'
    ttl        <- mieco_title(tree)
    if (is.null(ttl)) ttl <- 'Phylogenetic Robust Aitchison PCA'  # nocov: ord_result() always sets it
    out$title  <- sprintf('%s: loadings on axis %d', ttl, as.integer(axes))
    out$key    <- sprintf('Loading, axis %d', as.integer(axes))
    return (out)
  }

  if (identical(meth, 'philr') && is.matrix(tree)) {
    if (!is.null(values))
      stop_input('`values` can\'t be given with a philr() result, which has its own.', arg = 'values')
    tr <- attr(tree, 'tree', exact = TRUE)
    x  <- unclass(tree)
    nl <- tr$node.label
    if (!all(colnames(x) %in% nl) && all(rownames(x) %in% nl)) x <- t(x)   # margin = 2
    out$tree  <- tr
    out$kind  <- 'philr'
    out$title <- 'PhILR balances'
    if (is.null(groups)) {
      if (!is.null(data))
        stop_input('`data` is only used with `groups`.', arg = 'data')
      out$values <- colMeans(x)
      out$key    <- 'Mean balance'
    }
    else {
      g <- test_group_values(groups, data, nrow(x), rownames(x), ref = 'the philr() result')$groups
      lev <- if (is.factor(g)) levels(g) else sort(unique(g), method = 'radix')
      if (length(lev) != 2L)
        stop_input('`groups` must have exactly two groups; it has ', length(lev), '.', arg = 'groups')
      a <- g == lev[[1]]
      out$values <- colMeans(x[!a, , drop = FALSE]) - colMeans(x[a, , drop = FALSE])
      out$key    <- sprintf('Balance: %s - %s', lev[[2]], lev[[1]])
      out$caption <- sprintf('Mean balance in %s minus in %s', lev[[2]], lev[[1]])
    }
    return (out)
  }

  if (!is.null(groups) || !is.null(data))
    stop_input('`groups` and `data` are only used with a philr() result.', arg = 'groups')

  if (inherits(tree, 'phylo')) return (out)

  if (is.matrix(tree) || is.data.frame(tree) || (is.character(tree) && is.null(dim(tree))) || is.factor(tree)) {
    tt <- taxonomy_tree(taxonomy_table(tree))
    out$tree <- tt$tree
    lab <- c(tt$tree$tip.label, tt$tree$node.label)
    out$name <- tt$clades$name[match(lab, tt$clades$label)]
    out$kind <- 'taxonomy'
    return (out)
  }

  stop_input('`tree` must be a phylo tree, an rpca_phylo(), philr() or lefse() ',
       'result, or a taxonomy table.', arg = 'tree')
}


# LEfSe's overlays from a lefse() result `res`, its features matched to the
# node labels `lab`: the reported ones' classes as values, every matched
# feature's point size (log_max_mean), names, title and subtitle.
tree_lefse_values <- function (src, res, lab) {

  idx <- match(lab, res$feature)
  if (all(is.na(idx)))
    stop_input('None of the lefse() result\'s features are tip or node labels of `tree`.')

  grp  <- attr(res, 'groups', exact = TRUE)
  rep  <- res$reject %in% TRUE
  hit  <- !is.na(idx)
  what <- if (is.null(res$clade)) 'features' else 'clades'
  v    <- factor(ifelse(rep, res$enriched, NA), levels = grp)

  src$values <- v[idx]
  src$size   <- res$log_max_mean[idx]
  src$score  <- res$lda_score[idx]
  if (!is.null(res$clade)) src$name <- res$clade[idx]
  if (is.null(src$title))
    src$title <- if (src$kind == 'lefse') 'LEfSe cladogram' else paste0('LEfSe: ', what, ' reported')
  src$sub <- c(src$sub, sprintf(
    '%s: %d of %d %s reported', paste(grp, collapse = ' vs '),
    sum(rep[idx[hit]]), sum(hit), what ))
  src
}



#------------------------------------------------------------------------------
# `values` matched to the nodes of `tree`: a vector of length Ntip + Nnode in
# node-number order, or NULL.
#------------------------------------------------------------------------------
tree_values <- function (values, tree) {

  if (is.null(values)) return (NULL)

  ntip <- length(tree$tip.label)
  N    <- ntip + as.integer(tree$Nnode)
  ok   <- (is.numeric(values) || is.factor(values) || is.character(values) || is.logical(values)) &&
    is.null(dim(values))
  if (!ok)
    stop_input('`values` must be a numeric, factor, character or logical vector, ',
         'or a lefse() result.', arg = 'values')

  nm <- names(values)
  if (is.null(nm)) {
    if (length(values) != N)
      stop_input('`values` must be named by tip and node labels, or have one value ',
           'per node (Ntip + Nnode = ', N, ').', arg = 'values')
    return (values)
  }

  lab <- c(tree$tip.label, if (is.null(tree$node.label)) rep(NA_character_, N - ntip) else tree$node.label)
  idx <- match(nm, lab)
  bad <- unique(nm[is.na(idx)])
  if (length(bad))
    stop_input('`values` has names that are not tip or node labels of `tree`: ',
         paste0('"', utils::head(bad, 5L), '"', collapse = ', '),
         if (length(bad) > 5L) ', ...', '.', arg = 'values')

  out <- values[rep(NA_integer_, N)]
  out[idx] <- values
  names(out) <- NULL
  out
}


# Categorical values as a factor: logical TRUE is the one level (FALSE shows
# nothing); character levels sorted.
tree_factor <- function (v) {
  if (is.logical(v)) return (factor(ifelse(v %in% TRUE, 'TRUE', NA), levels = 'TRUE'))
  factor(v, levels = sort(unique(v[!is.na(v)]), method = 'radix'))
}


# How many tip labels: NULL is all up to 60 tips, none above.
tree_count_labels <- function (labels, ntip) {
  if (is.null(labels)) return (if (ntip <= 60L) Inf else 0)
  plot_count(labels, 'labels')
}


# The depths to shade and label.
tree_clade_depths <- function (clade_labels) {
  if (is.null(clade_labels) || isFALSE(clade_labels)) return (integer(0))
  ok <- is.numeric(clade_labels) && length(clade_labels) >= 1L && !anyNA(clade_labels) &&
    all(clade_labels %% 1 == 0) && all(clade_labels >= 1)
  if (!ok)
    stop_input('`clade_labels` must be depths (whole numbers of at least 1), or NULL.', arg = 'clade_labels')
  sort(unique(as.integer(clade_labels)))
}



#------------------------------------------------------------------------------
# Colours, sizes and the nodes that get points.
#------------------------------------------------------------------------------
tree_style <- function (d) {

  N   <- nrow(d$lay)
  val <- d$val
  out <- list(
    show = rep(FALSE, N), fill = rep(NA_character_, N), cex = rep(1, N),
    lwd = rep(1, N), key = NULL, levels = NULL, lcol = NULL )

  if (d$cat) {
    lev <- levels(val)
    k   <- length(lev)
    pal <- d$col
    if (is.null(pal)) pal <- plot_palette(k)
    else {
      if (!is.null(names(pal)) && all(lev %in% names(pal))) pal <- pal[lev]
      else if (length(pal) < k)
        stop_input('`colors` must have a colour per level of `values` (', k, '), or be named by level.', arg = 'colors')
      pal <- unname(pal[seq_len(k)])
    }
    code <- as.integer(val)
    out$fill[!is.na(code)] <- pal[code[!is.na(code)]]
    out$levels <- lev
    out$lcol   <- pal
    out$show   <- !is.na(code)
    out$cex[]  <- 1.2
  }
  else if (!is.null(val)) {
    pal <- d$col
    if (!is.null(pal) && !is_gradient(pal) && length(pal) < 2L)
      stop_input('`colors` must be two or more colours for numeric values, or a gradient\'s name (list_gradients()).', arg = 'colors')
    pal <- gradient_colors(pal, 65L, 'diverging')
    ok <- is.finite(val)
    m  <- if (any(ok)) max(abs(val[ok])) else 0
    if (m == 0) m <- 1
    brk <- seq(-m, m, length.out = length(pal) + 1L)
    idx <- findInterval(val[ok], brk, all.inside = TRUE)
    out$fill[ok] <- pal[idx]
    out$cex[ok]  <- 0.6 + 1.9 * sqrt(abs(val[ok]) / m)
    out$show     <- ok
    out$key      <- list(pal = pal, brk = brk)
  }

  # LEfSe: every feature a point, sized linearly by log_max_mean; the
  # unreported ones white, with thinner borders (LEfSe's are a third).
  if (d$white) {
    s  <- d$size
    ok <- !is.na(s)
    rg <- range(s[ok])
    out$cex[ok] <- if (diff(rg) > 0) 0.5 + 1.5 * (s[ok] - rg[[1]]) / diff(rg) else 1.25
    hl <- out$show
    out$fill[ok & !hl] <- 'white'
    out$lwd[]  <- 0.5
    out$lwd[hl] <- 1.5
    out$show   <- ok | hl
  }

  out
}


# A darker shade of colours, for labels in a group's colour (LEfSe's
# dark_colors).
tree_dark <- function (col) {
  m <- grDevices::col2rgb(col) * 0.55
  grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
}


# The labelled clades: the highlighted (categorical) nodes at `depths`, in
# the order LEfSe assigns their codes (a postorder walk), with each one's
# text: its name at the shallowest depth, a code deeper. With `keep` (node
# numbers), only those of the deeper ones get codes, the others no text
# (shaded, but not in the key). `score` orders the deeper ones for the key
# (tree_key_fit()): a lefse() result's LDA score, else NA. The nodes in
# `code`, at the shallowest depth, get codes too (names too long for
# their bands).
tree_clades <- function (d, st, keep = NULL, code = NULL) {

  lay <- d$lay
  if (!d$cat || !length(d$depths)) return (NULL)
  sel <- which(st$fill != 'white' & !is.na(d$val) & lay$depth %in% d$depths)
  if (!length(sel)) return (NULL)
  sel <- sel[order(-lay$lo[sel], -lay$depth[sel])]

  name <- d$name
  if (is.null(name)) name <- sub('.*\\|', '', lay$label)
  nm   <- name[sel]
  nm[is.na(nm) | !nzchar(nm)] <- lay$label[sel][is.na(nm) | !nzchar(nm)]

  top  <- min(d$depths)
  full <- lay$depth[sel] == top & !sel %in% code
  coded <- !full & (is.null(keep) | sel %in% keep)
  code <- rep(NA_character_, length(sel))
  code[coded] <- tree_codes(sum(coded))

  data.frame(
    node  = sel,
    depth = lay$depth[sel],
    text  = ifelse(full, nm, code),
    key   = ifelse(coded, paste0(code, ': ', nm), NA_character_),
    name  = nm,
    full  = full,
    score = if (is.null(d$score)) rep(NA_real_, length(sel)) else as.double(d$score[sel]),
    col   = st$fill[sel],
    stringsAsFactors = FALSE )
}


# LEfSe's uniqueid(): a to z, then a0 to z9, then 0, 1, ...
tree_codes <- function (n) {
  if (n == 0L) return (character(0))
  base <- c(letters, paste0(rep(letters, each = 10L), 0:9))
  if (n <= length(base)) return (base[seq_len(n)])
  c(base, as.character(seq_len(n - length(base)) - 1L))
}



#------------------------------------------------------------------------------
# The geometry of each type: where the nodes are drawn (X, Y), and, for
# the circular and unrooted types, each node's angle (theta, clockwise from
# 12 o'clock) and distance from the root (r). `ext` is the tree's extent
# along its depth axis, the unit of the shaded bands.
#------------------------------------------------------------------------------
tree_geometry <- function (lay, type, ntip) {

  N    <- nrow(lay)
  xmax <- max(lay$x)
  if (!(xmax > 0)) xmax <- 1   # nocov: tree_layout() aligns tips without lengths
  g <- list(type = type, theta = NULL, r = NULL)

  if (type %in% c('phylogram', 'cladogram', 'slanted')) {
    g$X <- lay$x
    g$Y <- lay$y
    g$ext <- xmax
  }
  else if (type == 'dendrogram') {
    g$X <- ntip + 1 - lay$y
    g$Y <- xmax - lay$x
    g$ext <- xmax
  }
  else if (type %in% TREE_CIRCULAR) {
    g$r     <- lay$x / xmax
    g$theta <- 2 * pi * (ntip - lay$y) / ntip
    g$X     <- g$r * sin(g$theta)
    g$Y     <- g$r * cos(g$theta)
    g$ext   <- 1
  }
  else {
    # Equal angles: each node's share of the circle is its tips' span, and
    # its branch points to the middle of that span.
    th  <- pi * (2 * ntip - lay$hi - lay$lo + 1) / ntip
    pre <- attr(lay, 'pre')
    par <- lay$parent
    X <- Y <- numeric(N)
    root <- pre[[1L]]
    X[[root]] <- 0
    Y[[root]] <- 0
    dep <- lay$depth
    for (k in seq_len(max(dep))) {
      v <- which(dep == k)
      X[v] <- X[par[v]] + lay$len[v] * sin(th[v])
      Y[v] <- Y[par[v]] + lay$len[v] * cos(th[v])
    }
    r <- sqrt(X ^ 2 + Y ^ 2)
    g$X <- X
    g$Y <- Y
    g$theta <- th
    g$r <- r / max(r)
    g$ext <- max(r)
  }
  g
}


# The branches into nodes `k` (with parents `p`): each one's own segment,
# and the piece of its parent's connector that joins it (a vertical line,
# an arc, a horizontal line; none for the slanted and unrooted types).
# Returns list(x0, y0, x1, y1: segments; ax, ay: arcs, NA-separated).
tree_branches <- function (g, lay, p, k) {
  X <- g$X
  Y <- g$Y
  out <- list(ax = numeric(0), ay = numeric(0))
  switch(
    EXPR = g$type,
    phylogram = , cladogram = {
      out$x0 <- c(X[p], X[p]); out$y0 <- c(Y[k], Y[p])
      out$x1 <- c(X[k], X[p]); out$y1 <- c(Y[k], Y[k]) },
    dendrogram = {
      out$x0 <- c(X[k], X[p]); out$y0 <- c(Y[p], Y[p])
      out$x1 <- c(X[k], X[k]); out$y1 <- c(Y[k], Y[p]) },
    circular = , radial = {
      r <- g$r; th <- g$theta
      out$x0 <- r[p] * sin(th[k]); out$y0 <- r[p] * cos(th[k])
      out$x1 <- X[k];              out$y1 <- Y[k]
      a <- tree_arcs(th[p], th[k], r[p])
      out$ax <- a$x; out$ay <- a$y },
    {   # slanted, unrooted
      out$x0 <- X[p]; out$y0 <- Y[p]
      out$x1 <- X[k]; out$y1 <- Y[k] } )
  out
}


# Draws the branches of tree_branches().
tree_draw_branches <- function (b, col, lwd = 1) {
  if (length(b$x0)) graphics::segments(b$x0, b$y0, b$x1, b$y1, col = col, lwd = lwd)
  if (length(b$ax)) graphics::lines(b$ax, b$ay, col = col, lwd = lwd)
}


# The shaded regions and label positions of the labelled clades `cl`: one
# polygon each (x, y, NA-separated, shallow clades first), and each label's
# x, y and rotation. `w` is the band per labelled depth (LEfSe's clto):
# LEfSe's perc_ext / D of the tree's extent.
tree_regions <- function (g, lay, cl, depths, ntip) {

  D   <- max(lay$depth)
  w   <- (if (1 / D > 0.1) 0.65 else 1) / D * g$ext
  top <- max(depths)
  v   <- cl$node
  d   <- cl$depth
  out <- list(w = w, outer = 0)
  n   <- length(v)
  b1  <- top - d + 1                   # bands from the tree's edge out
  bm  <- top - d + 0.5                 # the label's band

  if (g$type %in% c('phylogram', 'cladogram', 'slanted')) {
    edge <- max(g$X)
    x0 <- g$X[v]; x1 <- edge + w * b1
    y0 <- lay$lo[v] - 0.5; y1 <- lay$hi[v] + 0.5
    out$px <- as.vector(rbind(x0, x1, x1, x0, NA))
    out$py <- as.vector(rbind(y0, y0, y1, y1, NA))
    out$lx <- edge + w * bm
    out$ly <- (y0 + y1) / 2
    out$srt <- rep(90, n)
    out$len <- y1 - y0
    out$outer <- edge + w * (top - min(d) + 1)
  }
  else if (g$type == 'dendrogram') {
    edge <- min(g$Y)
    x0 <- ntip + 1 - lay$hi[v] - 0.5; x1 <- ntip + 1 - lay$lo[v] + 0.5
    y0 <- g$Y[v]; y1 <- edge - w * b1
    out$px <- as.vector(rbind(x0, x1, x1, x0, NA))
    out$py <- as.vector(rbind(y0, y0, y1, y1, NA))
    out$lx <- (x0 + x1) / 2
    out$ly <- edge - w * bm
    out$srt <- rep(0, n)
    out$len <- x1 - x0
    out$outer <- edge - w * (top - min(d) + 1)
  }
  else {
    half <- pi / ntip
    t0 <- 2 * pi * (ntip - lay$hi[v]) / ntip - half * (g$type != 'unrooted')
    t1 <- 2 * pi * (ntip - lay$lo[v] + 1) / ntip - half * (g$type != 'unrooted')
    if (g$type %in% TREE_CIRCULAR) {
      r0 <- g$r[v]; r1 <- 1 + w * b1
      pp <- tree_sectors(t0, t1, r0, r1)
      ox <- oy <- rep(0, n)
      rl <- 1 + w * bm
      out$outer <- 1 + w * (top - min(d) + 1)
    }
    else {
      # A wedge from the clade's parent over its share of the circle, out
      # past its farthest node.
      pa <- lay$parent[v]
      pa[is.na(pa)] <- v[is.na(pa)]
      ox <- g$X[pa]; oy <- g$Y[pa]
      far <- vapply(seq_len(n), function (i) {
        s <- which(lay$lo >= lay$lo[v[i]] & lay$hi <= lay$hi[v[i]] & lay$depth >= d[i])
        max(sqrt((g$X[s] - ox[i]) ^ 2 + (g$Y[s] - oy[i]) ^ 2)) }, 0)
      r1 <- far + w * b1
      rl <- far + w * bm
      pp <- tree_wedges(ox, oy, t0, t1, r1)
      out$outer <- max(far + w * b1)
    }
    out$px <- pp$x
    out$py <- pp$y
    tm <- (t0 + t1) / 2
    out$lx <- ox + rl * sin(tm)
    out$ly <- oy + rl * cos(tm)
    deg <- tm * 180 / pi
    out$srt <- ifelse(deg > 90 & deg < 270, 180 - deg, -deg)
    out$len <- rl * (t1 - t0)
  }
  out
}


# Polylines for arcs at radii r from angles t0 to t1 (clockwise from 12
# o'clock), a point at least every degree, separated by NAs; `id` says
# which arc each point belongs to (NA for the separators).
tree_arcs <- function (t0, t1, r) {
  if (!length(r)) return (list(x = numeric(0), y = numeric(0), id = integer(0)))
  k   <- pmax(2L, as.integer(ceiling(abs(t1 - t0) / (pi / 180))) + 1L)
  grp <- rep(seq_along(k), k + 1L)
  pos <- sequence(k + 1L)
  ok  <- pos <= k[grp]
  th  <- rep(NA_real_, length(grp))
  g   <- grp[ok]
  th[ok] <- t0[g] + (t1[g] - t0[g]) * (pos[ok] - 1) / (k[g] - 1)
  rr  <- r[grp]
  id  <- ifelse(ok, grp, NA_integer_)
  list(x = rr * sin(th), y = rr * cos(th), id = id)
}


# Polygons of annular sectors (angles t0 to t1, radii r0 to r1), separated
# by NAs.
tree_sectors <- function (t0, t1, r0, r1) {
  out <- tree_arcs(t0, t1, r1)
  inn <- tree_arcs(t1, t0, r0)
  px <- py <- list()
  for (i in seq_along(t0)) {
    a <- which(out$id == i)
    b <- which(inn$id == i)
    px[[i]] <- c(out$x[a], inn$x[b], NA)
    py[[i]] <- c(out$y[a], inn$y[b], NA)
  }
  list(x = unlist(px), y = unlist(py))
}


# Polygons of wedges with apexes (ox, oy), angles t0 to t1 and radii r.
tree_wedges <- function (ox, oy, t0, t1, r) {
  a  <- tree_arcs(t0, t1, r)
  px <- py <- list()
  for (i in seq_along(t0)) {
    j <- which(a$id == i)
    px[[i]] <- c(ox[[i]], ox[[i]] + a$x[j], NA)
    py[[i]] <- c(oy[[i]], oy[[i]] + a$y[j], NA)
  }
  list(x = unlist(px), y = unlist(py))
}



#------------------------------------------------------------------------------
# The window: limits that hold the tree (bounding box b = x0, x1, y0, y1),
# room for labels outside it (inches: left, right, bottom, top), and a
# reserve on the right for the key or code legend (inches). With asp = 1,
# one scale (user units per inch) for both axes.
#------------------------------------------------------------------------------
tree_window <- function (b, lab, key, asp) {
  pin <- graphics::par('pin')
  fx  <- min(0.75, (lab[[1]] + lab[[2]] + key) / pin[[1]])
  fy  <- min(0.75, (lab[[3]] + lab[[4]]) / pin[[2]])
  dx  <- max(b[[2]] - b[[1]], 1e-8)
  dy  <- max(b[[4]] - b[[3]], 1e-8)
  if (!asp) {
    W <- dx / (1 - fx)
    H <- dy / (1 - fy)
    sx <- W / pin[[1]]
    sy <- H / pin[[2]]
  }
  else {
    s <- max(dx / pin[[1]], dy / pin[[2]])
    for (i in 1:30) {
      W <- dx + fx * pin[[1]] * s
      H <- dy + fy * pin[[2]] * s
      s <- max(W / pin[[1]], H / pin[[2]])
    }
    W  <- s * pin[[1]]
    H  <- s * pin[[2]]
    sx <- sy <- s
  }
  # Any room to spare is at the right and the bottom: the tree is at the
  # top left, under the title.
  x0 <- b[[1]] - lab[[1]] * sx
  y1 <- b[[4]] + lab[[4]] * sy
  list(
    xlim = c(x0, x0 + max(W, dx + (lab[[1]] + lab[[2]] + key) * sx)),
    ylim = c(y1 - max(H, dy + (lab[[3]] + lab[[4]]) * sy), y1),
    sx = sx, sy = sy )
}


# The clades' key: its text size, the gap between its columns and the
# room between the plot region and the column on the right (inches).
TREE_KEY_CEX <- 0.7
TREE_KEY_GAP <- 0.15
TREE_KEY_PAD <- 0.12


# The column on the right of the tree, in the right margin: the legend of
# categories with the clades' key below it, or a numeric values' colour
# key. Sized to the figure as its margins stand (the titles' room made):
# the key's rows to the plot region's height under the legend, and its
# columns, each as wide as its widest entry, to the width the tree can
# spare (`spare`, inches). When the key can't hold every coded clade, it
# holds those with the largest scores (tree_key_fit()); with the default
# depths of a lefse() result (`d$auto`), the deepest are dropped first,
# down to two (LEfSe's 2:5, then 2:4, then 2:3). Returns list(w, d, cl,
# fit, cat_h, rh): the column's width, `d` with the depths used, the
# clades (tree_clades(), with `code`), the key's layout, the legend's
# height and a row's height (inches).
tree_key_plan <- function (d, st, spare, code = NULL) {

  pc  <- graphics::par('cex')
  ch  <- graphics::par('cin')[[2]]
  out <- list(w = 0, d = d, cl = NULL, fit = NULL, cat_h = 0, rh = ch * TREE_KEY_CEX * pc)
  if (!d$legend) {
    out$cl <- tree_clades(d, st, code = code)
    return (out)
  }

  if (!is.null(st$key))
    out$w <- max(1, plot_text_w(d$key, 0.75) + 0.3)
  if (!d$cat) return (out)

  out$w     <- tree_cat_width(st)
  out$cat_h <- (length(st$levels) + 1) * ch * 0.8 * pc
  fin  <- graphics::par('fin')
  mai  <- graphics::par('mai')
  rows <- floor((fin[[2]] - mai[[1]] - mai[[3]] - out$cat_h - 0.05) / out$rh)

  dep   <- d$depths
  cands <- list(dep)
  if (isTRUE(d$auto) && length(dep) > 2L)
    cands <- lapply(seq(max(dep), min(dep) + 1L), function (k) dep[dep <= k])
  for (dd in cands) {
    d$depths <- dd
    cl  <- tree_clades(d, st, code = code)
    fit <- NULL
    if (is.null(cl) || all(cl$full)) break
    fit <- tree_key_fit(cl$name[!cl$full], cl$score[!cl$full], rows, spare - 0.05)
    if (fit$more == 0L) break
  }
  if (!is.null(fit)) cl <- tree_clades(d, st, keep = cl$node[!cl$full][fit$keep], code = code)

  out$d   <- d
  out$cl  <- cl
  out$fit <- fit
  if (!is.null(fit)) out$w <- max(out$w, fit$w + 0.05)
  out
}


# The clades' key: the names `nm` of the coded clades (in their codes'
# order), in columns of `rows` rows, as many columns as fit in `wmax`
# inches. When not all fit, those with the largest `score` (NA last; ties
# in order) get codes, and the last row says how many more there are.
# Returns list(keep, lines, col, cw, rows, more, w): the kept ones (indices
# into `nm`), the key's lines and their columns, the columns' widths, the
# rows, how many are left out, and the key's width (inches).
tree_key_fit <- function (nm, score, rows, wmax, cex = TREE_KEY_CEX) {

  n    <- length(nm)
  rows <- as.integer(rows)
  none <- list(keep = integer(0), lines = character(0), col = integer(0),
               cw = numeric(0), rows = max(rows, 0L), more = n, w = 0)
  if (n == 0L || rows < 1L) return (none)

  rk   <- order(is.na(score), -score, seq_len(n))
  best <- NULL
  for (nc in seq_len(ceiling(n / rows))) {
    k <- min(n, nc * rows)
    if (k < n) k <- k - 1L               # the last row says how many more
    keep  <- sort(rk[seq_len(k)])
    lines <- paste0(tree_codes(k), ': ', nm[keep])
    if (k < n) lines <- c(lines, sprintf('... and %d more', n - k))
    col <- (seq_along(lines) - 1L) %/% rows + 1L
    cw  <- as.vector(tapply(plot_text_w(lines, cex), col, max))
    fit <- list(keep = keep, lines = lines, col = col, cw = cw, rows = rows,
                more = n - k, w = sum(cw) + TREE_KEY_GAP * (length(cw) - 1L))
    if (fit$w > wmax && !is.null(best)) break
    best <- fit
    if (fit$w > wmax) break
  }

  # One column, still too wide: the longest names cut short.
  if (best$w > wmax) {
    best$lines <- tree_shorten(best$lines, wmax, cex)
    best$cw    <- max(plot_text_w(best$lines, cex))
    best$w     <- best$cw
  }
  best
}


# Strings `s` cut short with "..." to at most `w` inches wide at `cex`.
tree_shorten <- function (s, w, cex) {
  for (i in which(plot_text_w(s, cex) > w)) {
    t <- s[[i]]
    while (nchar(t) > 1L && plot_text_w(paste0(t, '...'), cex) > w)
      t <- substr(t, 1L, nchar(t) - 1L)
    s[[i]] <- paste0(t, '...')
  }
  s
}


# Draws tree_key_plan()'s column `plan` in the right margin, its top at
# the plot region's top.
tree_key_draw <- function (plan, st, d) {

  rg <- plot_region()
  x  <- rg[[2]] + TREE_KEY_PAD
  if (!is.null(st$key)) {
    ph <- rg[[4]] - rg[[3]]
    dist_plot_key(
      st$key$pal, st$key$brk, d$key,
      x = plot_fx(x + c(0.1, 0.3)), y = plot_fy(rg[[3]] + c(0.2, 0.75) * ph) )
  }
  if (!d$cat) return (invisible())

  tree_cat_legend(st, plot_fx(x), plot_fy(rg[[4]]))
  fit <- plan$fit
  if (is.null(fit) || !length(fit$lines)) return (invisible())
  top <- rg[[4]] - plan$cat_h - 0.05
  x0  <- x + 0.05 + c(0, cumsum(fit$cw + TREE_KEY_GAP))
  r   <- (seq_along(fit$lines) - 1L) %% fit$rows + 1L
  more <- fit$more > 0L & seq_along(fit$lines) == length(fit$lines)
  graphics::text(
    plot_fx(x0[fit$col]), plot_fy(top - (r - 0.5) * plan$rh), fit$lines,
    adj = c(0, 0.5), cex = TREE_KEY_CEX, col = ifelse(more, 'grey30', 'black'),
    xpd = NA )
  invisible()
}


# The legend of categories, outside the tree, on the right: its top-left
# corner at (x, y). Its width (inches), for the room it takes.
tree_cat_legend <- function (st, x, y, bg = 'grey40') {
  graphics::legend(
    x, y, legend = st$levels, pch = 21, pt.bg = st$lcol, col = bg,
    pt.cex = 1.4, bty = 'n', cex = 0.8, xjust = 0, yjust = 1, xpd = NA )
}

tree_cat_width <- function (st) {
  max(graphics::strwidth(st$levels, 'inches', cex = 0.8), 0) + 0.45
}


# Which tips get labels.
tree_label_tips <- function (d) {
  n <- d$n_lab
  if (n <= 0) return (integer(0))
  tips <- which(d$lay$is_tip)
  tips <- tips[order(-d$lay$y[tips])]   # the first first
  if (is.finite(n) && n < length(tips)) {
    v <- d$val
    if (!is.null(v)) {
      key <- if (d$cat) as.numeric(is.na(v[tips])) else -abs(v[tips])
      key[is.na(key)] <- Inf
      tips <- tips[order(key)]
    }
    tips <- tips[seq_len(n)]
  }
  tips
}


# Names of the internal nodes with the largest absolute numeric values.
tree_node_labels <- function (d, x, y) {
  if (d$cat || is.null(d$val) || d$n_node <= 0) return (invisible())
  lay <- d$lay
  int <- which(!lay$is_tip & is.finite(d$val) & !is.na(lay$label) & nzchar(lay$label))
  int <- int[order(-abs(d$val[int]))]
  int <- utils::head(int, d$n_node)
  plot_label(x[int], y[int], lay$label[int], col = 'black', pos = 3, cex = 0.7)
}


# Points at the nodes that have them.
tree_points <- function (x, y, st) {
  s <- which(st$show)
  if (!length(s)) return (invisible())
  s <- s[order(st$cex[s], decreasing = TRUE)]   # small points on top
  graphics::points(
    x[s], y[s], pch = 21, bg = st$fill[s], col = 'grey20', cex = st$cex[s],
    lwd = st$lwd[s], xpd = NA )
}



#------------------------------------------------------------------------------
# The drawing, for every type.
#------------------------------------------------------------------------------
tree_draw <- function (d, args, defaults) {

  lay  <- d$lay
  type <- d$type
  ntip <- d$ntip
  N    <- nrow(lay)
  edge <- attr(lay, 'edge')
  st   <- tree_style(d)
  g    <- tree_geometry(lay, type, ntip)
  rect <- type %in% c('phylogram', 'cladogram', 'slanted')
  circ <- type %in% TREE_CIRCULAR
  unro <- type == 'unrooted'
  asp  <- circ || unro

  # Tip labels: how much room, and where.
  lab_i  <- tree_label_tips(d)
  lab_in <- if (length(lab_i)) max(graphics::strwidth(lay$label[lab_i], 'inches', cex = 0.7)) + 0.08 else 0

  # The margins: narrow, then the titles' room, then the key's on the
  # right. The tree keeps the plot region's full height, and as much width
  # as that needs (a circle as wide as it is high), or 60% of the figure's
  # width when it can stretch; the key has what is left.
  op <- graphics::par(mai = plot_squash_mai(rep(0.3, 4)))
  on.exit(graphics::par(op), add = TRUE)
  plot_heads_room(args, defaults)
  fin <- graphics::par('fin')
  mai <- graphics::par('mai')
  ph  <- fin[[2]] - mai[[1]] - mai[[3]]
  need <- 0.6 * fin[[1]] - mai[[2]]
  if (asp) {
    ar   <- if (circ) 1 else diff(range(g$X)) / max(diff(range(g$Y)), 1e-8)
    need <- max(0.5 * fin[[1]] - mai[[2]], (ph - 2 * lab_in) * ar + 2 * lab_in)
  }
  spare <- max(1, fin[[1]] - mai[[2]] - TREE_KEY_PAD - 0.1 - need)

  # Twice when a name at the shallowest labelled depth is too long for its
  # band: then it gets a code too, and a place in the key.
  code <- NULL
  right <- mai[[4]]
  for (pass in 1:2) {
    plan <- tree_key_plan(d, st, spare, code)
    cl   <- plan$cl
    mai[[4]] <- if (plan$w > 0) plan$w + TREE_KEY_PAD + 0.1 else right
    graphics::par(mai = plot_squash_mai(mai))

    reg <- if (!is.null(cl)) tree_regions(g, lay, cl, plan$d$depths, ntip)

    # The tree's bounding box, with its shading.
    if (rect) {
      b <- c(0, max(g$X, reg$outer), 0.5, ntip + 0.5)
      lab <- c(0, lab_in, 0, 0)
    }
    else if (type == 'dendrogram') {
      b <- c(0.5, ntip + 0.5, min(g$Y, if (!is.null(reg)) reg$outer), max(g$Y) + attr(lay, 'root_len'))
      lab <- c(0, 0, lab_in, 0)
    }
    else {
      px <- c(g$X, reg$px)
      py <- c(g$Y, reg$py)
      b  <- c(range(px, na.rm = TRUE), range(py, na.rm = TRUE))
      if (circ) b <- c(-1, 1, -1, 1) * max(abs(b))
      lab <- rep(lab_in, 4)
    }
    # A tree of fixed shape no wider than it is at full height, so that
    # the key is beside it.
    if (asp) {
      tw <- (ph - lab[[3]] - lab[[4]]) * diff(b[1:2]) / max(diff(b[3:4]), 1e-8) + lab[[1]] + lab[[2]]
      if (fin[[1]] - mai[[2]] - mai[[4]] > tw) {
        mai[[4]] <- fin[[1]] - mai[[2]] - tw
        graphics::par(mai = plot_squash_mai(mai))
      }
    }
    win <- tree_window(b, lab, 0, asp = asp)

    if (pass == 2L || is.null(cl) || !d$legend) break
    room <- reg$len / (if (rect) win$sy else win$sx)
    long <- cl$full & plot_text_w(cl$text, 0.6) > room
    if (!any(long)) break
    code <- cl$node[long]
  }
  d <- plan$d

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    c(defaults, list(
      type = 'n', axes = FALSE, xlab = '', ylab = '', xlim = win$xlim,
      ylim = win$ylim, asp = if (asp) 1, xaxs = 'i', yaxs = 'i' )))

  # Shading, behind the branches.
  shaded <- rep(FALSE, N)
  if (!is.null(reg)) {
    graphics::polygon(
      reg$px, reg$py, col = grDevices::adjustcolor(cl$col, alpha.f = 0.2),
      border = cl$col, xpd = NA )
    shaded[cl$node] <- TRUE
  }

  # Branches, and the root's own branch.
  bc <- 'grey40'
  tree_draw_branches(tree_branches(g, lay, edge[, 1L], edge[, 2L]), bc)
  root <- attr(lay, 'pre')[[1L]]
  rl   <- attr(lay, 'root_len')
  if (rl > 0) {
    if (rect)                    graphics::segments(0, g$Y[[root]], g$X[[root]], g$Y[[root]], col = bc)
    else if (type == 'dendrogram') graphics::segments(g$X[[root]], g$Y[[root]] + rl, g$X[[root]], g$Y[[root]], col = bc)
    else if (circ)               graphics::segments(0, 0, g$X[[root]], g$Y[[root]], col = bc)
  }

  # Coloured connectors: an edge whose ends share a level.
  if (d$cat) {
    p <- edge[, 1L]
    k <- edge[, 2L]
    same <- !is.na(d$val[p]) & !is.na(d$val[k]) & d$val[p] == d$val[k]
    for (cc in unique(st$fill[k[same]])) {
      s <- same & st$fill[k] == cc
      tree_draw_branches(tree_branches(g, lay, p[s], k[s]), cc, lwd = 2)
    }
  }

  tree_points(g$X, g$Y, st)

  # Tip labels.
  if (length(lab_i)) {
    if (rect) {
      xl <- if (is.null(reg)) g$X else rep(reg$outer, N)
      graphics::text(xl[lab_i], g$Y[lab_i], lay$label[lab_i], pos = 4, offset = 0.3, cex = 0.7, xpd = NA)
    }
    else if (type == 'dendrogram') {
      yl <- if (is.null(reg)) g$Y else rep(reg$outer, N)
      graphics::text(g$X[lab_i], yl[lab_i] - 0.08 * win$sy, lay$label[lab_i],
                     srt = 90, adj = c(1, 0.5), cex = 0.7, xpd = NA)
    }
    else {
      gap <- 0.06 * win$sx
      for (i in lab_i) {
        th  <- g$theta[[i]]
        deg <- (th * 180 / pi) %% 360
        left <- deg > 180
        if (circ) {
          rt <- if (is.null(reg)) g$r[[i]] else reg$outer
          x0 <- (rt * g$ext) * sin(th); y0 <- (rt * g$ext) * cos(th)
        }
        else {
          x0 <- g$X[[i]]; y0 <- g$Y[[i]]
        }
        graphics::text(
          x0 + gap * sin(th), y0 + gap * cos(th), lay$label[[i]],
          srt = if (left) 270 - deg else 90 - deg, adj = if (left) c(1, 0.5) else c(0, 0.5),
          cex = 0.7, xpd = NA )
      }
    }
  }

  tree_node_labels(d, g$X, g$Y)

  # Clade labels, in their bands.
  if (!is.null(reg)) {
    dk <- tree_dark(cl$col)
    for (i in which(!is.na(cl$text)))
      graphics::text(reg$lx[[i]], reg$ly[[i]], cl$text[[i]], srt = reg$srt[[i]],
                     cex = 0.6, col = dk[[i]], xpd = NA)
  }

  # Key and legends, in the margin on the right.
  if (d$legend) tree_key_draw(plan, st, d)

  out <- data.frame(
    node   = lay$node,
    label  = lay$label,
    parent = lay$parent,
    is_tip = lay$is_tip,
    x      = g$X,
    y      = g$Y,
    stringsAsFactors = FALSE )
  out$value  <- if (is.null(d$val)) rep(NA_real_, N) else d$val
  out$shaded <- shaded
  if (!is.null(g$theta)) {
    out$theta <- g$theta
    out$r     <- g$r
  }
  out
}
