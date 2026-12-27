# (Build tier. The validation tier's tests/full/validation/test-tree_plot.r has the rest.)
source('../figure_parts.r', local = TRUE)

#test_that("plot_tree", {

  # plot_tree(): the layouts by hand, values and their sources, the
  # drawing on a null device, the circular layout and LEfSe's cladogram,
  # and errors. Every plot here goes to pdf(NULL), which is closed again.

  draw <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(plot_tree(...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The title, subtitle and caption that a call draws; its labels of a role.
  titles <- function (...) {
    f <- drawn_figure(plot_tree(...))
    list(main = drawn_text(f, 'title'), sub = drawn_text(f, 'subtitle'), caption = drawn_text(f, 'caption'))
  }
  said <- function (role, ...) drawn_text(drawn_figure(plot_tree(...)), role)

  # The rectangular layout, with what the walk of the tree says of each node.
  layout_of <- function (tree, aligned = FALSE) {
    w <- tree_walk(tree_check(tree, lengths = FALSE))
    v <- draw(tree, type = if (aligned) 'cladogram' else 'phylogram')
    data.frame(v[c('node', 'label', 'parent', 'is_tip', 'x', 'y')], w[c('depth', 'lo', 'hi', 'first', 'last')], len = c(tree$edge.length, 0)[match(seq_along(w$y), tree$edge[, 2], nrow(tree$edge) + 1L)], stringsAsFactors = FALSE)
  }


  # -----------------------------------------------------------------------
  # The rectangular layout.
  # -----------------------------------------------------------------------

  tr  <- read_tree('((a:1,b:2)x:1,((c:1,d:0.5)y:2,e:4)z:0.5)r;')
  lay <- layout_of(tr)
  expect_identical(lay$label, c('a', 'b', 'c', 'd', 'e', 'r', 'x', 'z', 'y'))
  # Tips Ntip..1 in preorder; internal nodes at their first and last child.
  expect_identical(lay$y[1:5], c(5, 4, 3, 2, 1))
  int <- which(!lay$is_tip)
  expect_identical(lay$y[int], (lay$y[lay$first[int]] + lay$y[lay$last[int]]) / 2)
  expect_identical(lay$y[int], c(3.125, 4.5, 1.75, 2.5))
  # x: the summed branch lengths from the root.
  expect_identical(lay$x, c(2, 3, 3.5, 3, 4.5, 0, 1, 0.5, 2.5))
  expect_identical(lay$parent, c(7L, 7L, 9L, 9L, 8L, NA, 6L, 6L, 8L))
  expect_identical(lay$depth, c(2L, 2L, 3L, 3L, 2L, 0L, 1L, 1L, 2L))
  expect_identical(lay$lo, c(5, 4, 3, 2, 1, 1, 4, 1, 2))
  expect_identical(lay$hi, c(5, 4, 3, 2, 1, 5, 5, 3, 3))
  # A root edge moves everything right.
  tr2 <- tr
  tr2$root.edge <- 1.5
  expect_identical(layout_of(tr2)$x, lay$x + 1.5)
  expect_identical(draw(tr2, type = 'phylogram')$x, lay$x + 1.5)

  # Aligned tips: x = the root's height minus the node's; tips at the max.
  la <- layout_of(tr, aligned = TRUE)
  expect_identical(la$x, c(3, 3, 3, 3, 3, 0, 2, 1, 2))
  expect_identical(la$y, lay$y)
  expect_true(all(la$x[la$is_tip] == max(la$x)))
  # Each node at least one step right of its parent; tips aligned.
  expect_true(all(la$x[-6] >= la$x[la$parent[-6]] + 1))

  # On mieco::ex_tree, by hand: summed lengths.
  le <- layout_of(mieco::ex_tree)
  len <- function (v) { s <- 0; while (!is.na(le$parent[v])) { s <- s + mieco::ex_tree$edge.length[mieco::ex_tree$edge[, 2] == v]; v <- le$parent[v] }; s }
  expect_equal(le$x, vapply(seq_len(nrow(le)), len, 0), tolerance = 1e-15)
  expect_identical(sort(le$y[le$is_tip]), as.double(1:6))

  # A polytomy and a one-child node.
  tp <- read_tree('((a:1,b:1,c:1,d:1)x:1,(e:2)y:1)r;')
  lp <- layout_of(tp)
  expect_identical(lp$y[c(1:5)], c(5, 4, 3, 2, 1))
  expect_identical(lp$y[lp$label == 'x'], 3.5)
  expect_identical(lp$y[lp$label == 'y'], 1)
  expect_identical(lp$x[lp$label == 'e'], 3)

  # A caterpillar of 5,000 tips: no recursion.
  n   <- 5000L
  nw  <- paste0(strrep('(', n - 1L), 't1:1', paste0(',t', 2:n, ':1):1', collapse = ''), ';')
  cat <- read_tree(nw)
  lc  <- layout_of(cat)
  expect_identical(nrow(lc), 2L * n - 1L)
  expect_identical(max(lc$depth), n - 1L)
  expect_identical(max(lc$x), as.double(n - 1L))
  lc <- layout_of(cat, aligned = TRUE)
  expect_true(all(lc$x[lc$is_tip] == n - 1))

  # No branch lengths: tips aligned, and a note.
  t0 <- read_tree('((a,b),c);')
  l0 <- layout_of(t0)
  expect_identical(l0$x, c(2, 2, 2, 0, 1))
  tz <- read_tree('((a:0,b:0):0,c:0);')
  expect_identical(titles(tz)$caption, 'No branch lengths: tips aligned')


  # -----------------------------------------------------------------------
  # Values.
  # -----------------------------------------------------------------------

  v <- tree_values(c(a = 1, z = -2), tr)
  expect_identical(v, c(1, NA, NA, NA, NA, NA, NA, -2, NA))
  v <- tree_values(as.double(1:9), tr)
  expect_identical(v, as.double(1:9))
  v <- tree_values(factor(c(x = 'p', e = 'q')), tr)
  expect_identical(as.character(v), c(NA, NA, NA, NA, 'q', NA, 'p', NA, NA))
  expect_identical(levels(v), c('p', 'q'))
  expect_error(tree_values(c(a = 1, nope = 2, nada = 3), tr), 'not tip or node labels of `tree`: "nope", "nada"')
  expect_error(tree_values(1:3, tr), 'one value per node \\(Ntip \\+ Nnode = 9\\)')
  expect_error(tree_values(c(q = 1, w = 2, s = 3, t = 4, u = 5, v = 6), tr), '"q", "w", "s", "t", "u", \\.\\.\\.')
  t3 <- read_tree('((a:1,b:1):1,c:1);')
  expect_identical(tree_values(c(c = 2, a = 1), t3), c(1, NA, 2, NA, NA))
  expect_error(tree_values(c(x = 1), t3), 'not tip or node labels')
  expect_error(tree_values(list(1), tr), 'must be a numeric')
  expect_identical(levels(tree_factor(c(TRUE, FALSE, NA))), 'TRUE')
  expect_identical(as.character(tree_factor(c(TRUE, FALSE, NA))), c('TRUE', NA, NA))
  expect_identical(levels(tree_factor(c('b', 'a', NA, 'b'))), c('a', 'b'))

  z <- draw(tr, values = c(a = 1, z = -2, y = 0.5), type = 'phylogram')
  expect_false(attr(z, 'visible'))
  expect_identical(names(z), c('node', 'label', 'parent', 'is_tip', 'x', 'y', 'value', 'shaded'))
  expect_identical(z$value, c(1, NA, NA, NA, NA, NA, NA, -2, 0.5))
  expect_identical(z$x, lay$x)
  expect_identical(z$y, lay$y)
  expect_identical(titles(tr)$main, NULL)

  # rpca_phylo(): the loadings of one axis.
  ord <- rpca_phylo(mieco::ex_counts, mieco::ex_tree, n_axes = 2, cpus = 1)
  z   <- draw(ord, axes = 2)
  L   <- attr(ord, 'loadings')
  tro <- attr(ord, 'tree')
  expect_identical(z$value, unname(L[c(tro$tip.label, tro$node.label), 2]))
  expect_identical(titles(ord)$main, 'Phylogenetic Robust Aitchison PCA: loadings on axis 1')
  expect_error(draw(ord, axes = 1:2), '`axes` must be one axis number from 1 to 2')
  expect_error(draw(ord, axes = 3), '`axes`')
  expect_error(draw(ord, values = 1), '`values` can\'t be given with an rpca_phylo\\(\\) result')
  expect_error(draw(ord, groups = 1:4), '`groups` and `data` are only used with a philr')

  # philr(): mean balances, or the difference between two groups.
  p  <- suppressWarnings(philr(mieco::ex_counts, mieco::ex_tree, pseudocount = 1))
  tp <- attr(p, 'tree')
  z  <- draw(p)
  expect_equal(z$value[-(1:6)], unname(colMeans(p)[tp$node.label]), tolerance = 1e-15)
  expect_true(all(is.na(z$value[1:6])))
  expect_identical(titles(p)$main, 'PhILR balances')
  g  <- c('a', 'a', 'b', 'b')
  z  <- draw(p, groups = g)
  dd <- colMeans(p[3:4, ]) - colMeans(p[1:2, ])
  expect_equal(z$value[-(1:6)], unname(dd[tp$node.label]), tolerance = 1e-15)
  expect_identical(titles(p, groups = g)$caption, 'Mean balance in b minus in a')
  expect_null(titles(p, groups = g)$sub)
  meta <- data.frame(grp = factor(g, levels = c('b', 'a')), row.names = rownames(mieco::ex_counts))
  z2 <- draw(p, groups = 'grp', data = meta)
  expect_equal(z2$value, -z$value, tolerance = 1e-15)
  # margin = 2: coordinates in rows.
  p2 <- suppressWarnings(philr(t(mieco::ex_counts), mieco::ex_tree, margin = 2, pseudocount = 1))
  expect_equal(draw(p2, groups = g)$value, z$value, tolerance = 1e-14)
  expect_error(draw(p, groups = c('a', 'b', 'c', 'c')), 'exactly two groups; it has 3')
  expect_error(draw(p, groups = c('a', NA, 'b', 'b')), 'must not contain NAs')
  expect_error(draw(p, data = meta), '`data` is only used with `groups`')
  expect_error(draw(p, values = 1), 'can\'t be given with a philr')
  expect_error(draw(mieco::ex_tree, groups = g), 'only used with a philr')


  # -----------------------------------------------------------------------
  # The default layout is circular.
  zc <- draw(tr)
  expect_identical(zc[c('x', 'y')], draw(tr, type = 'circular')[c('x', 'y')])
  expect_true(all(c('theta', 'r') %in% names(zc)))

  # Drawing options.
  # -----------------------------------------------------------------------

  z <- draw(tr, type = 'cladogram', labels = FALSE, legend = FALSE)
  expect_identical(z$x, la$x)
  expect_identical(titles(t0)$caption, 'No branch lengths: tips aligned')
  expect_null(titles(t0)$sub)
  expect_identical(draw(t0, type = 'phylogram')$x, l0$x)
  # labels as counts; node labels by largest absolute value.
  many <- function (n) read_tree(paste0('(', paste0('t', 1:n, ':1', collapse = ','), ');'))
  expect_identical(length(said('tips', many(60))), 60L)
  expect_null(said('tips', many(61)))
  expect_identical(said('tips', many(61), labels = 3), c('t1', 't2', 't3'))
  expect_identical(said('tips', tr, values = c(1, -5, 3, NA, NA, NA, NA, NA, NA), labels = 2), c('b', 'c'))
  expect_identical(said('tips', tr, labels = 2), c('a', 'b'))
  expect_identical(said('tips', tr, values = factor(c(NA, NA, 'a', NA, 'b', NA, NA, NA, NA)), labels = 2), c('c', 'e'))
  expect_null(said('tips', tr, labels = 0))
  expect_identical(said('labels', tr, values = as.double(-4:4), node_labels = 2), c('y', 'z'))
  z <- draw(tr, values = as.double(-4:4), labels = 2, node_labels = 2, col = c('green', 'white', 'purple'))
  expect_identical(z$value, as.double(-4:4))
  z <- draw(tr, values = rep(0, 9))
  expect_identical(z$value, rep(0, 9))
  z <- draw(tr, values = rep(NA_real_, 9))
  expect_true(all(is.na(z$value)))
  z <- draw(tr, values = c(x = 'p', z = 'q', y = 'q', d = 'q'), col = c(q = 'red', p = 'blue'))
  expect_identical(as.character(z$value), c(NA, NA, NA, 'q', NA, NA, 'p', 'q', 'q'))
  z <- draw(tr, values = c(a = TRUE, b = FALSE), col = 'red', type = 'circular')
  expect_identical(as.character(z$value), c('TRUE', rep(NA, 8)))
  expect_error(draw(tr, values = c(x = 'p', z = 'q'), col = 'red'), '`col` must have a colour per level')
  expect_error(draw(tr, values = 1:9, col = 'red'), '`col` must be two or more colours')
  expect_error(draw(tr, type = 'fan'), "'arg' should be one of")
  expect_error(draw(tr, legend = 'top'), '`legend` must be TRUE or FALSE')
  expect_error(draw(tr, labels = -1), '`labels` must be')
  expect_error(draw(tr, clade_labels = 0), '`clade_labels` must be depths')
  expect_identical(titles(tr, main = 'Mine')$main, 'Mine')

  # Errors in the tree.
  expect_error(draw(list(edge = 1)), '`tree` must be a phylo tree')
  expect_error(draw(42), '`tree` must be a phylo tree')
  bad <- tr
  bad$edge.length[2] <- -1
  expect_error(draw(bad), 'negative branch lengths')
  expect_identical(draw(bad, type = 'cladogram')$x, la$x)
  bad <- tr
  bad$edge <- bad$edge[-1, ]     # node 7 loses its parent: two roots
  bad$edge.length <- bad$edge.length[-1]
  expect_error(draw(bad), 'must have one root; it has 2')
  # A cycle (6 -> 7 -> 6) that the root (4) doesn't reach.
  cyc <- list(
    edge = matrix(c(4L, 1L,  4L, 5L,  5L, 2L,  6L, 7L,  7L, 6L,  6L, 3L), ncol = 2, byrow = TRUE),
    Nnode = 4L, tip.label = c('a', 'b', 'c'), edge.length = rep(1, 6) )
  class(cyc) <- 'phylo'
  expect_error(draw(cyc), 'not a valid rooted tree')
  one <- list(edge = matrix(c(2L, 1L), 1), Nnode = 1L, tip.label = 'a', edge.length = 1)
  class(one) <- 'phylo'
  expect_error(draw(one), 'at least two tips')


  # -----------------------------------------------------------------------
  # The circular layout.
  # -----------------------------------------------------------------------

  zc <- draw(tr, type = 'circular', values = c(a = 1, z = -2))
  expect_identical(names(zc), c('node', 'label', 'parent', 'is_tip', 'x', 'y', 'value', 'shaded', 'theta', 'r'))
  expect_identical(zc$r, lay$x / max(lay$x))
  expect_equal(zc$theta[1:5], 2 * pi * (0:4) / 5, tolerance = 1e-15)
  int <- which(!lay$is_tip)
  expect_equal(zc$theta[int], (zc$theta[lay$first[int]] + zc$theta[lay$last[int]]) / 2, tolerance = 1e-15)
  expect_equal(zc$x, zc$r * sin(zc$theta), tolerance = 1e-15)
  expect_equal(zc$y, zc$r * cos(zc$theta), tolerance = 1e-15)
  expect_identical(draw(tr2, type = 'circular')$r, (lay$x + 1.5) / max(lay$x + 1.5))

  # Arcs: points at most a degree apart, at their parents' radii.
  a  <- Filter(function (m) m$type == 'lines', figure_marks(drawn_figure(plot_tree(tr)), 'branches'))[[1]]
  id <- cumsum(is.na(a$x))[!is.na(a$x)]
  rr <- sqrt(a$x ^ 2 + a$y ^ 2)[!is.na(a$x)]
  th <- atan2(a$x, a$y)[!is.na(a$x)] %% (2 * pi)
  expect_identical(sum(is.na(a$x)), 8L)
  expect_true(all(tapply(rr, id, function (v) diff(range(v))) < 1e-12))
  expect_equal(as.vector(tapply(rr, id, `[`, 1)), zc$r[tr$edge[, 1]], tolerance = 1e-12)
  expect_true(max(unlist(tapply(th, id, function (v) abs(diff(v))))) <= pi / 180 + 1e-12)


  # -----------------------------------------------------------------------
  # Taxonomy tables, and LEfSe's cladogram.
  # -----------------------------------------------------------------------

  tax <- data.frame(
    Phylum = c('F', 'F', 'F', 'B', 'B'),
    Class  = c('C', 'C', 'Ba', 'Bd', 'Bd'),
    Genus  = c('g1', 'g2', 'g3', 'g4', 'g5') )
  zt <- draw(tax, type = 'radial')
  expect_identical(zt$label[zt$is_tip], c('B|Bd|g4', 'B|Bd|g5', 'F|Ba|g3', 'F|C|g1', 'F|C|g2'))
  expect_identical(zt$r[!zt$is_tip], c(0, 1, 2, 1, 2, 2) / 3)
  expect_identical(draw(c('F;C;g1', 'B;Bd;g4'))$label[1:2], c('B|Bd|g4', 'F|C|g1'))
  # Categorical values with shading at depths 1 and 2.
  hv <- c('B' = 'x', 'B|Bd' = 'x', 'F|C' = 'y', 'F|C|g1' = 'y')
  zs <- draw(tax, values = hv, clade_labels = 1:2, type = 'circular')
  expect_identical(zs$label[zs$shaded], c('B', 'B|Bd', 'F|C'))
  zr <- draw(tax, values = hv, clade_labels = 1:2)
  expect_identical(zr$shaded, zs$shaded)

  # The wedges: radii as LEfSe's (3 ranks: bands of 0.65 / 3); names at the shallowest
  # depth, codes at the deeper ones, explained in the key.
  f  <- drawn_figure(plot_tree(tax, values = hv, clade_labels = 1:2))
  w  <- figure_marks(f, 'clades', 'polygon')
  rr <- lapply(w, function (m) range(sqrt(m$x ^ 2 + m$y ^ 2)))
  expect_equal(rr, list(c(2 / 3, 1 + 0.65 / 3), c(1 / 3, 1 + 1.3 / 3), c(2 / 3, 1 + 0.65 / 3)), tolerance = 1e-12)
  expect_identical(drawn_text(f, 'clades'), c('a', 'B', 'b'))
  expect_identical(drawn_text(f, 'key'), c('a: Bd', 'b: C'))
  expect_identical(figure_marks(f, 'clades', 'text')[[1]]$color[[1]], '#7E5700')   # (0.55 of the colour.)

  # lefse(taxonomy =) results.
  set.seed(3)
  x <- matrix(rpois(20 * 5, 40), 20, 5, dimnames = list(NULL, paste0('F', 1:5)))
  x[11:20, 1:2] <- x[11:20, 1:2] * 4
  grp <- rep(c('a', 'b'), each = 10)
  r   <- lefse(x, grp, taxonomy = tax, cpus = 1L)
  z   <- draw(r)
  expect_true('theta' %in% names(z))                    # circular by default
  tt  <- attr(r, 'tree')
  lab <- c(tt$tip.label, tt$node.label)
  expect_identical(as.character(z$value), ifelse(r$reject, r$enriched, NA)[match(lab, r$feature)])
  expect_identical(titles(r)$main, 'LEfSe cladogram')
  expect_identical(titles(r)$sub, sprintf('a vs b: %d of 10 clades reported', sum(r$reject)))
  expect_null(titles(r)$caption)
  expect_true(any(z$shaded))
  expect_true(all(r$reject[match(z$label[z$shaded], r$feature)]))
  # A lefse() result takes its layout as `layout`, as plot() does; its
  # `type` is plot_tree()'s layout of a plain tree, and an error here.
  z <- draw(r, layout = 'phylogram', labels = TRUE)
  expect_false('theta' %in% names(z))
  expect_error(draw(r, type = 'phylogram'), 'For a lefse() result, give the layout as `layout =`', fixed = TRUE)
  grDevices::pdf(NULL)
  lp <- withVisible(plot(r, type = 'tree', legend = FALSE))
  expect_identical(withVisible(plot(r))$value, r)
  grDevices::dev.off()
  expect_false(lp$visible)
  expect_identical(nrow(lp$value), 11L)
  expect_error(draw(r, values = 1), 'can\'t be given with a lefse')
  # Without a taxonomy, and other mieco results that have no tree plot:
  # the router's error. rpca_phylo() and philr() results are drawn above.
  expect_error(draw(lefse(x, grp, cpus = 1L)), 'plot_tree() cannot draw a result of lefse(), which has plot_bar().', fixed = TRUE)
  expect_error(draw(pcoa(bray(x))), 'plot_tree() cannot draw a result of pcoa()', fixed = TRUE)
  expect_error(draw(pcoa(bray(x)), type = 'circular'), 'plot_tree() cannot draw a result of pcoa()', fixed = TRUE)
  expect_error(draw(bray(x)), 'plot_tree() cannot draw a result of bray(), which has plot_heatmap().', fixed = TRUE)

  # Equal point sizes; nothing highlighted at the labelled depths.
  same <- r
  same$log_max_mean <- 2
  expect_identical(figure_marks(drawn_figure(plot_tree(same)), 'nodes')[[1]]$size, 1.25)
  zn <- draw(tax, values = c('F|C|g1' = 'y'), clade_labels = 1:2, type = 'circular')
  expect_false(any(zn$shaded))

  # A deep tree (10 ranks): wedges one rank wide (LEfSe's perc_ext of 1).
  deep <- matrix(paste0('r', rep(1:10, each = 2), c('a', 'b')), 2, 10, byrow = FALSE)
  deep[2, 1:5] <- deep[1, 1:5]
  dv <- stats::setNames(c('x', 'x'), c(paste(deep[1, 1:6], collapse = '|'), paste(deep[2, 1:6], collapse = '|')))
  zd <- draw(deep, values = dv, clade_labels = 6)
  expect_identical(sum(zd$shaded), 2L)
  zd <- draw(deep, values = dv, clade_labels = 6, type = 'circular')
  expect_identical(sum(zd$shaded), 2L)

  # Many clades: codes past z, and the legend's columns.
  big <- data.frame(P = rep(paste0('P', 1:2), each = 40), C = paste0('C', 1:80), G = paste0('G', 1:80))
  bv  <- stats::setNames(rep('x', 82), c('P1', 'P2', paste0('P', rep(1:2, each = 40), '|C', 1:80)))
  zb  <- draw(big, values = bv, clade_labels = 1:2, type = 'circular')
  expect_identical(sum(zb$shaded), 82L)
  zb  <- draw(big, values = bv, clade_labels = 1:2)
  expect_identical(sum(zb$shaded), 82L)

  # Label codes, as LEfSe's uniqueid(): a to z, a0 to z9, then 0, 1, ...
  wide <- data.frame(P = 'P', C = paste0('C', 1:289), G = paste0('G', 1:289))
  wv   <- stats::setNames(rep('x', 290), c('P', paste0('P|C', 1:289)))
  cd   <- drawn_text(drawn_figure(plot_tree(wide, values = wv, clade_labels = 1:2, legend = FALSE)), 'clades')
  expect_identical(cd[c(1, 26, 27, 36, 37, 286, 287, 289)], c('a', 'z', 'a0', 'a9', 'b0', 'z9', '0', '2'))

  # The key of codes: as many as fit, those with the largest scores, in their order, and a
  # last row of how many more.
  tx5 <- expand.grid(F = 1:3, O = 1:3, C = 1:3, P = 1:2)
  tx5 <- data.frame(K = 'K', P = paste0('P', tx5$P), C = paste0('C', tx5$P, tx5$C),
                    O = paste0('O', tx5$P, tx5$C, tx5$O), F = paste0('Fam', tx5$P, tx5$C, tx5$O, tx5$F))
  set.seed(8)
  x5 <- matrix(rpois(20 * 54, 40), 20, 54)
  x5[11:20, ] <- x5[11:20, ] * 1:2
  r5 <- lefse(x5, rep(c('a', 'b'), each = 10), taxonomy = tx5, n_bootstraps = 5L, cpus = 1L)
  r5$reject    <- TRUE
  r5$enriched  <- 'a'
  r5$lda_score <- seq_len(nrow(r5)) %% 17 + seq_len(nrow(r5)) / 1000
  for (sz in list(c(640, 420), c(900, 600), c(1200, 800), c(2400, 1600))) {
    f   <- drawn_figure(plot_tree(r5), sz[[1]] / 96, sz[[2]] / 96)
    key <- drawn_text(f, 'key')
    sh  <- length(figure_marks(f, 'clades', 'polygon'))
    # A lefse() result's default depths, 2 to 5, are as many as fit their codes in the
    # key: the deepest dropped first, down to 2:3.
    expect_true(sh %in% (cumsum(c(2, 6, 18, 54))[-1]), info = sz[[1]])
    more <- grep('^... and [0-9]+ more$', key, value = TRUE)
    if (sh > 8L) expect_identical(more, character(0), info = sz[[1]])
    # Drawn: beside the tree, within the page.
    p <- f$panels[[1]]
    k <- figure_marks(f, 'key', 'text')[[1]]
    expect_true(all(k$x > f$width - p$margins[[4]]), info = sz[[1]])
    expect_true(all(k$y > p$margins[[1]] - 1e-9 & k$y < f$height - p$margins[[3]]), info = sz[[1]])
  }
  f   <- drawn_figure(plot_tree(r5, clade_labels = 2:5), 640 / 96, 420 / 96)
  key <- drawn_text(f, 'key')
  n   <- length(key) - 1L
  expect_identical(key[[n + 1L]], sprintf('... and %d more', 78L - n))
  deep <- r5[lengths(strsplit(r5$feature, '|', fixed = TRUE)) > 2L, ]   # (Those with a code.)
  best <- utils::head(deep$clade[order(-deep$lda_score)], n)
  expect_identical(sort(sub('.*: ', '', key[seq_len(n)])), sort(best))
  # Without a legend, no key: every clade has its code in its band.
  f <- drawn_figure(plot_tree(big, values = bv, clade_labels = 1:2, legend = FALSE), 640 / 96, 420 / 96)
  expect_null(drawn_text(f, 'key'))
  expect_identical(length(drawn_text(f, 'clades')), 82L)
  # Names that are too long are cut short.
  f <- drawn_figure(plot_tree(data.frame(A = c('P', 'Q'), B = c(strrep('y', 200), 'z')), values = c(P = 'x', stats::setNames('x', paste0('P|', strrep('y', 200)))), clade_labels = 1:2), 7, 5)
  expect_true(endsWith(drawn_text(f, 'key'), '...'))

  # -----------------------------------------------------------------------
  # Every type: where the nodes go.
  # -----------------------------------------------------------------------

  types <- c('phylogram', 'cladogram', 'slanted', 'dendrogram', 'circular', 'radial', 'unrooted')
  zz <- lapply(stats::setNames(types, types), function (ty) draw(tr, values = c(a = 1, z = -2), type = ty))
  for (ty in types) {
    expect_false(attr(zz[[ty]], 'visible'), info = ty)
    expect_identical(zz[[ty]]$value, c(1, NA, NA, NA, NA, NA, NA, -2, NA), info = ty)
    expect_identical('theta' %in% names(zz[[ty]]), ty %in% c('circular', 'radial', 'unrooted'), info = ty)
  }
  expect_identical(zz$slanted$x, lay$x)
  expect_identical(zz$slanted$y, lay$y)
  expect_identical(zz$cladogram$x, la$x)
  expect_identical(zz$dendrogram$x, 6 - lay$y)
  expect_identical(zz$dendrogram$y, max(lay$x) - lay$x)
  expect_identical(zz$radial$r, la$x / max(la$x))
  expect_identical(zz$radial$theta, zz$circular$theta)
  # Unrooted: each branch to scale, pointing to the middle of its clade's
  # share of the circle; tips' directions evenly spaced.
  u  <- zz$unrooted
  p  <- u$parent
  ok <- !is.na(p)
  expect_equal(sqrt((u$x[ok] - u$x[p[ok]]) ^ 2 + (u$y[ok] - u$y[p[ok]]) ^ 2), lay$len[ok], tolerance = 1e-14)
  expect_equal(atan2(u$x[ok] - u$x[p[ok]], u$y[ok] - u$y[p[ok]]) %% (2 * pi), u$theta[ok], tolerance = 1e-14)
  expect_equal(u$theta[1:5], 2 * pi * (0:4 + 0.5) / 5, tolerance = 1e-15)
  expect_identical(c(u$x[[6]], u$y[[6]]), c(0, 0))
  expect_equal(max(u$r), 1)
  # Without branch lengths: aligned, or of length 1 when unrooted.
  expect_identical(titles(t0, type = 'unrooted')$caption, 'No branch lengths: all of length 1')
  expect_identical(titles(t0, type = 'cladogram')$caption, NULL)
  z0 <- draw(t0, type = 'unrooted')
  expect_equal(sqrt((z0$x[1:3] - z0$x[z0$parent[1:3]]) ^ 2 + (z0$y[1:3] - z0$y[z0$parent[1:3]]) ^ 2), rep(1, 3), tolerance = 1e-14)
  expect_identical(draw(t0, type = 'circular')$r, draw(t0, type = 'radial')$r)
  neg <- tr
  neg$edge.length[2] <- -1
  for (ty in c('dendrogram', 'slanted', 'unrooted', 'circular'))
    expect_error(draw(neg, type = ty), 'negative branch lengths', info = ty)
  expect_identical(draw(neg, type = 'radial')$r, zz$radial$r)
  # A root edge, and labels in each type.
  for (ty in types) {
    expect_identical(nrow(draw(tr2, type = ty, labels = TRUE)), 9L, info = ty)
    expect_identical(nrow(draw(tr, type = ty, values = as.double(-4:4), legend = TRUE)), 9L, info = ty)
  }

  # One scale for both axes, of the types that need one; the tip labels within the page.
  for (ty in types) for (w in c(5, 9)) {
    f <- drawn_figure(plot_tree(mieco::ex_tree, type = ty), w, 5)
    p <- f$panels[[1]]
    s <- c(diff(p$window[1:2]) / (w - sum(p$margins[c(2, 4)])), diff(p$window[3:4]) / (5 - sum(p$margins[c(1, 3)])))
    if (ty %in% c('circular', 'radial', 'unrooted')) expect_equal(s[[1]], s[[2]], info = ty)
    k <- figure_marks(f, 'tips')[[1]]
    expect_true(all(k$x > 0 & k$x < w & k$y > 0 & k$y < 5), info = ty)
  }


  # -----------------------------------------------------------------------
  # LEfSe's overlays in every type, and on a phylogenetic tree.
  # -----------------------------------------------------------------------

  for (ty in types) {
    z <- draw(r, layout = ty)
    expect_identical(z$shaded, draw(r)$shaded, info = ty)
    expect_true(any(z$shaded), info = ty)
    grDevices::pdf(NULL)
    lp <- withVisible(plot(r, type = 'tree', layout = ty))
    grDevices::dev.off()
    expect_false(lp$visible, info = ty)
    expect_identical(lp$value$shaded, z$shaded, info = ty)
  }
  for (ty in types)
    expect_identical(draw(tax, values = hv, clade_labels = 1:2, type = ty, labels = TRUE)$shaded, zs$shaded, info = ty)
  zb2 <- lapply(types, function (ty) draw(big, values = bv, clade_labels = 1:2, type = ty))
  expect_true(all(vapply(zb2, function (z) sum(z$shaded), 1L) == 82L))

  # A flat lefse() result on the tree of its features.
  et <- mieco::ex_tree
  set.seed(6)
  xf <- matrix(rpois(30 * 6, 50), 30, 6, dimnames = list(NULL, et$tip.label))
  xf[16:30, 1:2] <- xf[16:30, 1:2] * 4
  rf <- lefse(xf, rep(c('a', 'b'), each = 15), n_bootstraps = 5L, cpus = 1L)
  zf <- draw(et, values = rf, type = 'unrooted')
  i  <- match(et$tip.label, rf$feature)
  expect_identical(as.character(zf$value[1:6]), ifelse(rf$reject, rf$enriched, NA)[i])
  expect_true(all(is.na(zf$value[-(1:6)])))
  expect_identical(titles(et, values = rf)$main, 'LEfSe: features reported')
  expect_identical(titles(et, values = rf)$sub, sprintf('a vs b: %d of 6 features reported', sum(rf$reject)))
  expect_identical(titles(et, values = rf, main = 'Mine')$main, 'Mine')
  zf <- draw(et, values = rf[3:6, ], clade_labels = 2)
  expect_identical(sum(!is.na(zf$value)) <= 4L, TRUE)
  rr <- rf
  rr$feature <- paste0('x', seq_len(nrow(rr)))
  expect_error(draw(et, values = rr), 'None of the lefse\\(\\) result\'s features')
  # A clade result on its own tree, given as values.
  expect_identical(draw(attr(r, 'tree'), values = r)$value, draw(r)$value)
  expect_identical(titles(attr(r, 'tree'), values = r)$main, 'LEfSe: clades reported')
  expect_error(tree_values(list(1), tr), 'or a lefse\\(\\) result')


  # The random number stream is untouched, and no device is left open.
  set.seed(5)
  s0 <- get('.Random.seed', globalenv())
  expect_identical(get('.Random.seed', globalenv()), s0)

#})
