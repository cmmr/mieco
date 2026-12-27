# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# plot_tree(): which tree and which values are drawn. The core lays it out
# (src/core/plot_phylo.c, whose LEfSe cladogram is ported from LEfSe 1.1.2 under its MIT
# license, there).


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
#'     result), or a moxi object ([read_moxi()]), for the tree of its
#'     features;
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
#' @param col  Colours: for numeric values, a gradient's name ([list_gradients()], such as `"roma"`; `"-roma"` reverses it) or colours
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
    clade_labels = NULL, legend = TRUE, col = NULL, ... ) {

  # A mieco result with a tree plot (a lefse() result run with `taxonomy`)
  # is drawn as plot(x, type = 'tree') draws it, which takes the layout as
  # `layout`; a mieco result that plot_tree() can't draw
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
    clade_labels = clade_labels, legend = legend, col = col, ... )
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


# plot_tree() of anything but a routed mieco result: what to draw, which the core does
# (src/core/plot_phylo.c, which says what it is given). `type` NULL is the default
# layout, 'circular'.
tree_plot_draw <- function (
    tree, values = NULL, type = NULL, groups = NULL, data = NULL, axes = 1L, ... ) {

  src   <- tree_plot_source(tree, values, groups, data, axes)
  type  <- match.arg(type %||% 'circular', TREE_TYPES)
  tr    <- tree_check(src$tree, lengths = FALSE)
  lefse <- if (is_mieco(src$values, 'lefse')) src$values
  val   <- if (is.null(lefse)) tree_values(src$values, tr)
  if (!is.null(val) && !is.numeric(val) && !is.factor(val)) val <- tree_factor(val)

  fig <- core_draw(
    core_object(list(
      tree = tr, values = val, lefse = lefse, name = src$name, title = src$title,
      sub = if (length(src$sub)) paste(src$sub, collapse = '; '), caption = src$caption, key = src$key ), 'tree'),
    'tree', list(layout = type, ...) )
  invisible(fig$value)
}


# The layouts, the default first.
TREE_TYPES    <- c('circular', 'phylogram', 'cladogram', 'slanted', 'dendrogram', 'radial', 'unrooted')


#------------------------------------------------------------------------------
# The walk of a tree, for coda_dendrogram() (the core's plot_tree() has its own). `tree` has been
# through tree_check(). Returns C_tree_layout()'s list (see src/core/plot_tree.c):
# pre, parent, edge, y, lo, hi, depth, height, x, first, last, each indexed
# by node number.
#------------------------------------------------------------------------------
tree_walk <- function (tree) {
  N    <- length(tree$tip.label) + as.integer(tree$Nnode)
  rlen <- tree$root.edge
  rlen <- if (is.numeric(rlen) && length(rlen) == 1L && is.finite(rlen)) as.double(rlen) else 0
  .Call(C_tree_layout, tree$edge, tree$edge.length, N, rlen)
}


#------------------------------------------------------------------------------
# What `tree` is: returns list(tree, values, kind, title, sub, caption,
# key (the colour key's title), name (each node's short name, for clade
# labels)).
#------------------------------------------------------------------------------
tree_plot_source <- function (tree, values, groups, data, axes) {

  tree <- moxi_tree(tree)
  out  <- list(
    tree = tree, values = values, kind = 'phylo', title = NULL, sub = NULL,
    caption = NULL, key = 'Value', name = NULL )

  only <- function (what) {
    if (!is.null(groups) || !is.null(data))
      stop_input('`groups` and `data` are only used with a philr() result.', arg = 'groups')
    if (!is.null(values))
      stop_input('`values` can\'t be given with ', what, ', which has its own.', arg = 'values')
  }
  meth <- attr(tree, 'method', exact = TRUE)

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
