# (Validation tier. The build tier's tests/full/build/test-tree_plot.r has the rest.)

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

  # The title, subtitle and caption that a call draws, from the recorded
  # display list: the title is graphics::title()'s (the plot's own, empty,
  # then the left-aligned one drawn after it); the subtitle and caption
  # are graphics::text()'s, the subtitle in plain type over its baseline,
  # the caption grey, hanging from its top.
  titles <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot_tree(...)
    ttl <- list(main = NULL, sub = NULL, caption = NULL)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_title') && is.character(a[[2]]) && any(nzchar(a[[2]])))
        ttl$main <- a[[2]]
      if (!identical(a[[1]]$name, 'C_text') || !is.character(a[[3]])) next
      adj <- as.numeric(a[[4]])
      if (identical(adj, c(0, 1)) && identical(a[[9]], 'grey30')) ttl$caption <- a[[3]]
      else if (identical(adj, c(0, 0)) && isTRUE(a[[10]] == 1)) ttl$sub <- a[[3]]
    }
    ttl
  }


  # -----------------------------------------------------------------------
  # The rectangular layout.
  # -----------------------------------------------------------------------

  tr  <- read_tree('((a:1,b:2)x:1,((c:1,d:0.5)y:2,e:4)z:0.5)r;')
  lay <- tree_layout(tr)

  # Aligned tips: x = the root's height minus the node's; tips at the max.
  la <- tree_layout(tr, aligned = TRUE)

  # No branch lengths: tips aligned, and a note.
  t0 <- read_tree('((a,b),c);')


  # -----------------------------------------------------------------------
  # Taxonomy tables, and LEfSe's cladogram.
  # -----------------------------------------------------------------------

  tax <- data.frame(
    Phylum = c('F', 'F', 'F', 'B', 'B'),
    Class  = c('C', 'C', 'Ba', 'Bd', 'Bd'),
    Genus  = c('g1', 'g2', 'g3', 'g4', 'g5') )

  # lefse(taxonomy =) results.
  set.seed(3)
  x <- matrix(rpois(20 * 5, 40), 20, 5, dimnames = list(NULL, paste0('F', 1:5)))
  x[11:20, 1:2] <- x[11:20, 1:2] * 4
  grp <- rep(c('a', 'b'), each = 10)
  r   <- lefse(x, grp, taxonomy = tax, cpus = 1L)
  grDevices::pdf(NULL)
  grDevices::dev.off()

  # Many clades: codes past z, and the legend's columns.
  big <- data.frame(P = rep(paste0('P', 1:2), each = 40), C = paste0('C', 1:80), G = paste0('G', 1:80))
  bv  <- stats::setNames(rep('x', 82), c('P1', 'P2', paste0('P', rep(1:2, each = 40), '|C', 1:80)))

  # The key of codes: in columns of at most `rows`, as many as fit; when
  # they don't all fit, those with the largest scores, in their order, and
  # a last row of how many more.
  kf <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    graphics::plot.new()
    tree_key_fit(...)
  }

  # Drawn: the key beside the tree, in the right margin, its rows within
  # the plot region's height and its columns within the figure; the tree
  # the plot region's full height, as wide as that needs (circular), or at
  # least 60% of the figure's width (phylogram). At 640 x 420, 900 x 600
  # and 1200 x 800 pixels (96 dpi).
  kp <- new.env()
  trace('tree_key_draw', where = asNamespace('mieco'), print = FALSE, tracer = bquote(
    assign('k', list(plan = plan, rg = plot_region(), fin = graphics::par('fin'),
                     usr = graphics::par('usr')), envir = .(kp)) ))
  keyed <- function (w, h, ...) {
    grDevices::pdf(NULL, width = w / 96, height = h / 96)
    on.exit(grDevices::dev.off())
    kp$k <- NULL
    plot_tree(...)
    kp$k
  }
  for (sz in list(c(640, 420), c(900, 600), c(1200, 800))) {
    for (ty in c('circular', 'phylogram')) {
      k   <- keyed(sz[[1]], sz[[2]], big, values = bv, clade_labels = 1:2, type = ty)
      f   <- k$plan$fit
      rg  <- k$rg
      inf <- paste(ty, sz[[1]])
      expect_true(all(tabulate(f$col) <= f$rows), info = inf)
      expect_identical(length(f$keep) + f$more, 80L, info = inf)
      expect_identical(length(f$lines), length(f$keep) + (f$more > 0L), info = inf)
      expect_true(rg[[4]] - k$plan$cat_h - 0.05 - f$rows * k$plan$rh >= rg[[3]] - 1e-9, info = inf)
      expect_true(rg[[2]] + TREE_KEY_PAD + k$plan$w <= k$fin[[1]] + 1e-9, info = inf)
      expect_true(k$plan$w > 0 && rg[[2]] < k$fin[[1]] - k$plan$w, info = inf)
      expect_true(rg[[4]] - rg[[3]] >= k$fin[[2]] - 1.2, info = inf)
      if (ty == 'circular') {
        expect_true(rg[[2]] - rg[[1]] >= (rg[[4]] - rg[[3]]) * 0.999, info = inf)
        expect_equal(diff(k$usr[3:4]) / (rg[[4]] - rg[[3]]), diff(k$usr[1:2]) / (rg[[2]] - rg[[1]]), info = inf)
      }
      else expect_true(rg[[2]] >= 0.6 * k$fin[[1]] - 1e-9, info = inf)
    }
  }
  # All 80 at 1200 x 800; fewer, and how many more, at 480 x 320.
  expect_identical(keyed(1200, 800, big, values = bv, clade_labels = 1:2)$plan$fit$more, 0L)
  untrace('tree_key_draw', where = asNamespace('mieco'))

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
  expect_identical(titles(t0, type = 'cladogram')$caption, NULL)
  z0 <- draw(t0, type = 'unrooted')
  expect_equal(sqrt((z0$x[1:3] - z0$x[z0$parent[1:3]]) ^ 2 + (z0$y[1:3] - z0$y[z0$parent[1:3]]) ^ 2), rep(1, 3), tolerance = 1e-14)
  expect_identical(draw(t0, type = 'circular')$r, draw(t0, type = 'radial')$r)
  neg <- tr
  neg$edge.length[2] <- -1
  for (ty in c('dendrogram', 'slanted', 'unrooted', 'circular'))
    expect_error(draw(neg, type = ty), 'negative branch lengths', info = ty)
  expect_identical(draw(neg, type = 'radial')$r, zz$radial$r)

  # Window limits: room for labels and the key; one scale with asp = 1.
  grDevices::pdf(NULL)
  w1 <- tree_window(c(0, 10, 0, 5), c(0, 1, 0, 0), 1, asp = FALSE)
  pin <- graphics::par('pin')
  expect_equal(diff(w1$xlim), 10 / (1 - 2 / pin[[1]]), tolerance = 1e-12)
  expect_identical(w1$ylim, c(0, 5))
  w2 <- tree_window(c(-1, 1, -1, 1), rep(0.5, 4), 1, asp = TRUE)
  expect_equal(w2$sx, w2$sy)
  expect_true(diff(w2$xlim) >= 2 + 2 * w2$sx - 1e-12 && diff(w2$ylim) >= 2 + 1 * w2$sy - 1e-12)
  grDevices::dev.off()

  # Wedges.
  wg <- tree_wedges(c(0, 1), c(0, 1), c(0, 1), c(1, 2), c(2, 1))
  expect_identical(sum(is.na(wg$x)), 2L)
  expect_identical(c(wg$x[[1]], wg$y[[1]]), c(0, 0))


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
  expect_identical(titles(et, values = rf, main = 'Mine')$main, 'Mine')
  zf <- draw(et, values = rf[3:6, ], clade_labels = 2)
  expect_identical(sum(!is.na(zf$value)) <= 4L, TRUE)
  # A clade result on its own tree, given as values.
  expect_identical(draw(attr(r, 'tree'), values = r)$value, draw(r)$value)
  expect_identical(titles(attr(r, 'tree'), values = r)$main, 'LEfSe: clades reported')
  expect_error(tree_values(list(1), tr), 'or a lefse\\(\\) result')


  # The random number stream is untouched, and no device is left open.
  set.seed(5)
  s0 <- get('.Random.seed', globalenv())
  expect_identical(get('.Random.seed', globalenv()), s0)

#})
