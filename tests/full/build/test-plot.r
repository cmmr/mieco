# (Build tier. The validation tier's tests/full/validation/test-plot.r has the rest.)

#test_that("plot", {

  # The plot() methods draw on a null device. They return their argument
  # invisibly, take their labels from the result, and leave R's random
  # number generator alone.

  grDevices::pdf(NULL)

  cpus <- 1L
  dm   <- bray(iris[, 1:4], cpus = cpus)
  cnt  <- round(iris[, 1:4] * 10)
  two  <- droplevels(subset(iris, Species != 'setosa'))

  # Returns its argument invisibly.
  invisibly <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }

  # The subtitle and caption that plot(...) draws, from the recorded
  # display list: graphics::text() draws both, the subtitle left-aligned
  # over its baseline in plain type (the title, in a frame, is bold), the
  # caption hanging from its top, in grey.
  heads <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(...)
    out <- list(sub = NULL, caption = NULL)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (!identical(a[[1]]$name, 'C_text') || !is.character(a[[3]])) next
      adj <- as.numeric(a[[4]])
      if (identical(adj, c(0, 1)) && identical(a[[9]], 'grey30')) out$caption <- a[[3]]
      else if (identical(adj, c(0, 0)) && isTRUE(a[[10]] == 1)) out$sub <- a[[3]]
    }
    out
  }



  # Ordinations. ====

  ord <- pcoa(dm, cpus = cpus)
  expect_true(invisibly(ord))
  expect_true(invisibly(ord, 'Species', iris))
  expect_true(invisibly(ord, iris$Species, axes = c(1, 3)))
  expect_true(invisibly(ord, 'Sepal.Length', iris))           # a gradient
  expect_true(invisibly(ord, col = iris$Species))              # as for a matrix
  expect_true(invisibly(ord, 'Species', iris, col = c('red', 'blue', 'green')))
  # The default colors: Okabe-Ito, then even hues for 9 or more.
  expect_identical(plot_palette(3), c('#E69F00', '#56B4E9', '#009E73'))
  expect_identical(length(plot_palette(8)), 8L)
  expect_identical(length(unique(plot_palette(12))), 12L)
  expect_identical(plot_palette(0), character(0))
  expect_true('col' %in% vapply(mieco_schema('plot_scatter')$kinds$ord$args, `[[`, '', 'name'))
  expect_true(invisibly(ord, 'Species', iris, legend = NULL, main = 'x', asp = NA))
  expect_true(invisibly(ord, 'Species', iris, col = c(setosa = 'red', versicolor = 'blue', virginica = 'green')))

  # Every method, with its overlays.
  ords <- list(
    pcoa      = pcoa(dm, correction = 'cailliez', cpus = cpus),
    mds       = mds(dm, cpus = cpus),
    nmds      = nmds(dm, cpus = cpus),
    isomap    = isomap(dm, n_neighbors = 50, cpus = cpus),
    tsne      = tsne(dm, cpus = cpus),
    umap      = umap(dm, cpus = cpus),
    dbrda     = dbrda(dm, 'Species', iris, cpus = cpus),
    capscale  = capscale(dm, data = iris, formula = ~ Species + Sepal.Width, cpus = cpus),
    rda       = rda(cnt, data = iris, formula = ~ Species + Sepal.Width, norm = 'hellinger', cpus = cpus),
    rda_u     = rda(cnt, norm = 'hellinger', cpus = cpus),
    cca       = cca(cnt, 'Species', iris, cpus = cpus),
    ca        = ca(cnt, cpus = cpus),
    pca       = pca(iris[, 1:4], scale = TRUE, cpus = cpus),
    rpca      = rpca(cnt, cpus = cpus),
    rpca_phy  = rpca_phylo(mieco::ex_counts, mieco::ex_tree, n_axes = 2, cpus = cpus),
    lda       = lda(iris[, 1:4], 'Species', iris),
    plsda     = plsda(cnt, 'Species', iris),
    oplsda    = oplsda(round(two[, 1:4] * 10), 'Species', two),
    procr     = procrustes(pcoa(dm, n_axes = 2, cpus = cpus), pca(iris[, 1:4], n_axes = 2, cpus = cpus)) )

  for (nm in names(ords)) {
    o <- ords[[nm]]
    expect_true(invisibly(o), info = nm)
    if (nrow(o) == nrow(iris))
      expect_true(invisibly(o, 'Species', iris), info = nm)
    expect_true(invisibly(o, loadings = Inf, biplot = FALSE, centroids = FALSE, target = FALSE), info = nm)
    # The scatter plot first; the rank plot when there are loadings to rank,
    # and never listed when there aren't.
    plots <- attr(o, '.mieco')$plots
    expect_identical(plots[[1]], 'scatter', info = nm)
    expect_true(all(plots %in% c('scatter', 'rank')), info = nm)
    expect_true(invisibly(o, type = 'scatter'), info = nm)
    expect_identical(withVisible(plot_scatter(o))$value, o, info = nm)
    if ('rank' %in% plots) expect_silent(plot_rank(o))
    else expect_error(plot_rank(o), 'cannot draw', class = 'mieco_input_error', info = nm)
    expect_identical('rank' %in% plots, !is.null(attr(o, 'loadings')), info = nm)
  }

  # One axis: a strip chart, by group, with the same colours, symbols and
  # legends as two.
  ord1 <- lda(two[, 1:4], 'Species', two)
  expect_identical(ncol(ord1), 1L)
  expect_true(invisibly(ord1))
  expect_true(invisibly(ord1, groups = NULL, legend = NULL))
  expect_silent(plot(ord1, pch = c(1, 2)))
  pc1 <- pca(iris[, 1:4], n_axes = 1, cpus = cpus)
  expect_true(invisibly(pc1))
  expect_silent(plot(pc1, iris$Sepal.Length))
  expect_silent(plot(pc1, col = iris$Species))
  expect_silent(plot(pc1, 'Species', iris, xaxt = 'n'))

  # Titles and labels, from the attributes.
  expect_identical(ord_method_name('pcoa'), 'Principal Coordinates Analysis')
  expect_identical(ord_method_name('oplsda'), 'Orthogonal Partial Least Squares Discriminant Analysis')
  expect_identical(ord_method_name('procrustes'), 'Procrustes Rotation')
  expect_identical(ord_method_name('other'), 'other')

  expect_identical(ord_axis_labels(ord)[1:2], c('PCoA1 (89.0%)', 'PCoA2 (9.3%)'))

  # Fit statistics in the subtitle, settings in the caption.
  expect_null(ord_subtitle(ord))
  expect_null(ord_caption(ord))
  expect_identical(
    ord_subtitle(ords$dbrda),
    sprintf('R-squared = %s, adj. R-squared = %s',
            plot_num(attr(ords$dbrda, 'r_squared')), plot_num(attr(ords$dbrda, 'adj_r_squared'))) )
  h <- heads(ords$nmds)
  h <- heads(ords$pcoa, 'Species', iris, hulls = TRUE)
  h <- heads(ords$tsne, caption = 'Mine', sub = '')

  # Groups: by column name (which titles the legend), or by vector, matched
  # by name when both are named.
  g <- ord_plot_groups(ord, 'Species', iris)
  expect_identical(g$f, iris$Species)
  expect_identical(g$title, 'Species')
  g <- ord_plot_groups(ord, as.character(iris$Species), NULL)
  expect_identical(levels(g$f), levels(iris$Species))
  expect_null(g$title)

  named <- ord
  rownames(named) <- paste0('s', 1:150)
  v <- setNames(as.character(iris$Species), paste0('s', 1:150))[150:1]
  expect_identical(as.character(ord_plot_groups(named, v, NULL)$f), as.character(iris$Species))

  g <- ord_plot_groups(ord, c(NA, as.character(iris$Species[-1])), NULL)
  expect_identical(nlevels(g$f), 4L)   # NA is a group of its own

  g <- ord_plot_groups(ord, 'Sepal.Length', iris)
  expect_null(g$f)
  expect_identical(g$values, iris$Sepal.Length)

  # Unused levels keep their colours, and are left out of the legend.
  f    <- factor(rep(c('a', 'c'), 75), levels = c('a', 'b', 'c'))
  look <- ord_plot_look(ord_plot_groups(ord, f, NULL), c('red', 'green', 'blue'), NULL)
  expect_identical(unique(look$col), c('red', 'blue'))
  expect_identical(look$legend, c('a', 'c'))
  expect_identical(look$legend_col, c('red', 'blue'))
  expect_identical(look$used, c(TRUE, FALSE, TRUE))

  # Colours: one per level, the user's (by name or in order) or the palette.
  g    <- ord_plot_groups(ord, 'Species', iris)
  look <- ord_plot_look(g, NULL, NULL)
  expect_identical(look$pal, plot_palette(3))
  expect_identical(look$col, plot_palette(3)[as.integer(iris$Species)])
  expect_identical(look$legend, levels(iris$Species))
  expect_identical(look$pch, 16)
  look <- ord_plot_look(g, c(virginica = 'c', setosa = 'a', versicolor = 'b'), 1)
  expect_identical(look$pal, c('a', 'b', 'c'))
  expect_identical(look$pch, 1)
  look <- ord_plot_look(g, c('x', 'y'), NULL)
  expect_identical(look$pal, c('x', 'y', 'x'))
  look <- ord_plot_look(list(f = NULL, values = NULL), NULL, NULL)
  expect_identical(look$pch, 1)

  # A gradient: low to high, with a legend of round values in the range.
  g    <- ord_plot_groups(ord, 'Sepal.Length', iris)
  look <- ord_plot_look(g, c('white', 'black'), NULL)
  expect_identical(look$col[which.min(iris$Sepal.Length)], '#FFFFFF')
  expect_identical(look$col[which.max(iris$Sepal.Length)], '#000000')
  at <- as.numeric(look$legend)

  # A constant one has one value in its legend; one of NAs, none.
  look <- ord_plot_look(ord_plot_groups(ord, rep(3, 150), NULL), NULL, NULL)
  expect_identical(look$legend, '3')
  look <- ord_plot_look(ord_plot_groups(ord, rep(NA_real_, 150), NULL), NULL, NULL)
  expect_null(look$legend)
  expect_identical(look$col, rep(PLOT_MUTED, 150))
  expect_silent(plot(ord, rep(NA_real_, 150)))

  # Centroids of the plotted groups are labelled with the group.
  g    <- ord_plot_groups(ords$dbrda, 'Species', iris)
  look <- ord_plot_look(g, NULL, NULL)
  lc   <- ord_centroid_labels(rownames(attr(ords$dbrda, 'centroids')), g, look)
  expect_identical(lc$col, plot_palette(3))
  lc <- ord_centroid_labels(c('Speciessetosa', 'Other'), list(f = NULL), NULL)
  expect_identical(lc$labels, c('Speciessetosa', 'Other'))

  m <- plot_arrow_mul(cbind(c(1, -2), c(0.5, 1)), c(4, 1))

  # Errors.
  expect_error(plot(ord, axes = c(1, 1)), 'two different axis numbers from 1 to 3')
  expect_error(plot(ord, axes = c(1, 4)), 'two different axis numbers from 1 to 3')
  expect_error(plot(ord, axes = 1), 'two different axis numbers')
  expect_error(plot(ord, legend = 'middle'), '`legend` must be "right", "bottom", or NULL')
  expect_error(plot(ord, loadings = -1), '`loadings` must be a number')
  expect_error(plot(ord, biplot = NA), '`biplot` must be TRUE or FALSE')
  expect_error(plot(ord, iris$Species[1:10]), 'has 10 values, but `x` has 150 samples')
  expect_error(plot(ord, 'Species'), 'names a column, but `data` is not given')
  expect_error(plot(ord, 'Nope', iris), 'not one')
  expect_error(plot(ord, 'Species', iris[1:10, ]), 'has 10 rows, but `x` has 150 samples')



  # Biplot scalings. ====

  # Reference coordinates, written by data-raw/expected/biplot_scaling.r:
  # vegan 2.7.8's scores() in scalings 1-3, easyCODA's unweighted PCA() and
  # compositions' princomp.acomp().
  ref <- readRDS(file.path('..', 'expected', 'biplot_scaling.rds'))

  # `a` with each column's sign matched to `b`'s.
  sign_to <- function (a, b) sweep(a, 2, sign(colSums(a * b)), '*')

  sc_fn <- ord_plot_scaling

  # Canonical names, vegan's numbers and names, and prefixes.
  expect_identical(ord_scaling_arg(NULL), NULL)
  expect_identical(ord_scaling_arg(1), 'form')
  expect_identical(ord_scaling_arg(2L), 'covariance')
  expect_identical(ord_scaling_arg(3), 'symmetric')
  expect_identical(ord_scaling_arg('sites'), 'form')
  expect_identical(ord_scaling_arg('species'), 'covariance')
  expect_identical(ord_scaling_arg('cov'), 'covariance')
  expect_identical(ord_scaling_arg('contr'), 'contribution')
  expect_identical(ord_scaling_arg('Form'), 'form')
  expect_error(ord_scaling_arg('x'), "`scaling` must be 'form', 'covariance', 'contribution' or 'symmetric'")
  expect_error(ord_scaling_arg('co'), '`scaling` must be')    # ambiguous
  expect_error(ord_scaling_arg(4), '`scaling` must be')
  expect_error(ord_scaling_arg(c(1, 2)), '`scaling` must be')
  expect_error(ord_scaling_arg(NA), '`scaling` must be')

  # Round multipliers: 1, 2 or 5 times a power of 10, rounded down.
  expect_identical(ord_round_mult(0.37), 0.2)
  expect_identical(ord_round_mult(23), 20)
  expect_identical(ord_round_mult(7.9), 5)
  expect_identical(ord_round_mult(1), 1)
  expect_identical(ord_round_mult(0.05), 0.05)
  expect_identical(ord_round_mult(Inf), 1)


  # A zero-free composition: its clr PCA on all axes.
  bx  <- ref$clr$counts
  bn  <- nrow(bx)
  bp  <- ncol(bx)
  bk  <- bp - 1L
  clr <- log(bx) - rowMeans(log(bx))
  bo  <- pca(bx, norm = 'clr', n_axes = bk, cpus = cpus)
  S   <- unclass(bo)[, ]
  V   <- attr(bo, 'loadings')
  lam <- attr(bo, 'eig')
  expect_identical(attr(bo, 'norm'), 'clr')
  expect_false(attr(bo, 'scale'))
  expect_identical(attr(pca(bx, norm = 'Hellinger', scale = TRUE, cpus = cpus), 'norm'), 'hellinger')

  # Covariance column points over all axes: their lengths are the clr
  # values' standard deviations, and the links between them the standard
  # deviations of the log ratios (Aitchison & Greenacre 2002, section 3).
  cv <- sweep(V, 2, sqrt(lam), '*')
  expect_equal(sqrt(rowSums(cv ^ 2)), apply(clr, 2, stats::sd), tolerance = 1e-12)
  expect_equal(as.matrix(stats::dist(cv)), sqrt(as.matrix(vlr(bx))), tolerance = 1e-12, check.attributes = FALSE)
  lr_sd <- outer(seq_len(bp), seq_len(bp), Vectorize(function (i, j) stats::sd(log(bx[, i] / bx[, j]))))
  expect_equal(as.matrix(stats::dist(cv)), lr_sd, tolerance = 1e-12, check.attributes = FALSE)

  # On two axes, each link is its planar length, and no longer than the
  # full value ("from below").
  r <- suppressWarnings(sc_fn(bo, 1:2, 'covariance', 0, links = colnames(bx)))
  expect_identical(nrow(r$links), as.integer(choose(bp, 2)))
  expect_identical(nrow(r$cols), bp)        # the linked features, though loadings = 0
  nm   <- rownames(r$cols)
  full <- lr_sd[cbind(match(nm[r$links$from], colnames(bx)), match(nm[r$links$to], colnames(bx)))]
  expect_equal(r$links$length, sqrt(rowSums((cv[nm[r$links$from], 1:2] - cv[nm[r$links$to], 1:2]) ^ 2)), tolerance = 1e-12, check.attributes = FALSE)
  expect_true(all(r$links$length <= full + 1e-12))
  expect_true(any(r$links$length < full - 1e-3))

  # Each scaling, on every axis pair: rows x cols / mult = S V', and the
  # references.
  v1 <- ref$clr$vegan
  ec <- ref$clr$easycoda
  expect_equal(attr(bo, 'trace'), v1$tot_chi, tolerance = 1e-12)
  expect_equal(lam, ref$clr$compositions$sdev[1:bk] ^ 2, tolerance = 1e-10)
  expect_equal(sign_to(V, ref$clr$compositions$loadings[, 1:bk]), ref$clr$compositions$loadings[, 1:bk], tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(sign_to(S, ref$clr$compositions$scores[, 1:bk]), ref$clr$compositions$scores[, 1:bk], tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(ec$sv[1:bk], sqrt(lam * (bn - 1) / (bn * bp)), tolerance = 1e-12)

  # The default is the form biplot, without a subtitle or caption. The
  # scaling goes in the caption; the plane's share of the variance, in a
  # covariance biplot, in the subtitle.
  d0 <- sc_fn(bo, 1:2, NULL, 10)
  expect_identical(d0[c('rows', 'cols', 'mult')], sc_fn(bo, 1:2, 'form', 10)[c('rows', 'cols', 'mult')])
  expect_null(d0$sub)
  expect_null(d0$caption)
  expect_identical(sc_fn(bo, 1:2, 1, 10)$rows, d0$rows)
  expect_identical(sc_fn(bo, 1:2, 2, 10)$rows, cvr <- sc_fn(bo, 1:2, 'covariance', 10)$rows)
  expect_identical(sc_fn(bo, 1:2, 'form', 10)$caption, 'form biplot')
  expect_null(sc_fn(bo, 1:2, 'form', 10)$sub)
  sc_cv <- sc_fn(bo, 1:2, 'covariance', 10)
  expect_identical(sc_cv$caption, 'covariance biplot')
  expect_identical(
    sc_cv$sub,
    sprintf('plane explains %s%% of the variance', round(100 * sum(attr(bo, 'prop')[1:2]))) )
  h <- heads(bo, scaling = 'covariance')
  expect_identical(h$sub, plot_capitalise(sc_cv$sub))
  expect_identical(h$caption, 'Covariance biplot')
  ct <- sc_fn(bo, 1:2, 'contribution', 10)
  expect_null(ct$sub)
  expect_identical(ct$caption, paste('contribution biplot, feature coordinates', print_sym()$times, format(ct$mult)))

  # Which features: the longest, or (contribution) those contributing most
  # to the plane, highlighted and labelled when above average on an axis.
  expect_equal(colSums(V ^ 2), rep(1, bk), tolerance = 1e-12, check.attributes = FALSE)
  r <- sc_fn(bo, 2:3, 'contribution', 3)
  contrib <- (lam[2] * V[, 2] ^ 2 + lam[3] * V[, 3] ^ 2) / (lam[2] + lam[3])
  expect_identical(rownames(r$cols), names(sort(contrib, decreasing = TRUE))[1:3])
  hi <- unname(V[rownames(r$cols), 2] ^ 2 > 1 / bp | V[rownames(r$cols), 3] ^ 2 > 1 / bp)
  expect_identical(r$label, hi)
  expect_identical(r$col, ifelse(hi, PLOT_HIGHLIGHT, PLOT_MUTED))
  r <- sc_fn(bo, 1:2, 'covariance', 2)
  expect_identical(rownames(r$cols), names(sort(rowSums(cv[, 1:2] ^ 2), decreasing = TRUE))[1:2])
  r <- sc_fn(bo, 1:2, 'form', 2)
  expect_identical(rownames(r$cols), names(sort(rowSums(V[, 1:2] ^ 2), decreasing = TRUE))[1:2])

  # Links: every pair of a vector, or the rows of a pair matrix, by name or
  # position, with their features always drawn.
  expect_identical(ord_link_pairs(c('b', 'a', 'c'), letters[1:4]), rbind(c(2L, 1L), c(2L, 3L), c(1L, 3L)))
  expect_identical(ord_link_pairs(c(4, 1), letters[1:4]), rbind(c(4L, 1L)))
  expect_identical(ord_link_pairs(rbind(c('a', 'd'), c('b', 'c')), letters[1:4]), rbind(c(1L, 4L), c(2L, 3L)))
  expect_identical(ord_link_pairs(data.frame(x = 1:2, y = 3:4), letters[1:4]), rbind(c(1L, 3L), c(2L, 4L)))
  expect_identical(ord_link_pairs(factor(c('a', 'b')), letters[1:4]), rbind(c(1L, 2L)))
  expect_error(ord_link_pairs('a', letters[1:4]), 'needs at least two features')
  expect_error(ord_link_pairs(c('a', 'a'), letters[1:4]), 'needs at least two features')
  expect_error(ord_link_pairs(c('a', 'x', 'y'), letters[1:4]), "not in the loadings: 'x', 'y'")
  expect_error(ord_link_pairs(c(1, 5), letters[1:4]), "not in the loadings: '5'")
  expect_error(ord_link_pairs(rbind(c('a', 'a')), letters[1:4]), 'pairs a feature with itself')
  expect_error(ord_link_pairs(matrix(1:6, 2), letters[1:4]), 'two-column matrix')
  expect_error(ord_link_pairs(c(TRUE, FALSE), letters[1:4]), 'must be a vector')
  expect_error(ord_link_pairs(c('a', NA), letters[1:4]), 'must be a vector')

  r <- suppressWarnings(sc_fn(bo, 1:2, 'covariance', 1, links = c('F6', 'F7')))
  expect_identical(nrow(r$cols), 3L)
  expect_identical(rownames(r$cols)[r$links$from], 'F6')
  expect_identical(rownames(r$cols)[r$links$to],   'F7')


  # Drawing: each scaling and alias, with links; existing calls unchanged.
  lx <- colnames(bx)
  expect_true(invisibly(bo))
  for (s in list('form', 'covariance', 'contribution', 1, 2, 'sites', 'species'))
    expect_true(invisibly(bo, scaling = s), info = format(s))
  expect_true(invisibly(bo, scaling = 'covariance', links = lx[1:3]))
  expect_true(invisibly(bo, scaling = 'covariance', links = rbind(lx[1:2], lx[c(3, 5)]), loadings = 0))
  expect_true(invisibly(bo, 'g', data.frame(g = rep(c('a', 'b'), c(12, 13))), scaling = 'contribution', axes = c(2, 3), legend = NULL))
  expect_true(invisibly(bo, scaling = 'covariance', sub = 'mine', main = 'x'))
  expect_identical(ord_links_norm_msg('clr', FALSE), NULL)
  expect_true(grepl('the untransformed values', ord_links_norm_msg('none', FALSE)))
  expect_true(grepl('may not show', ord_links_norm_msg(NULL, NULL)))
  expect_true(grepl('of relative abundances, not', ord_links_norm_msg('percent', FALSE)))
  expect_true(grepl('of rclr values, whose zeros stay 0', ord_links_norm_msg('rclr', FALSE)))
  # Without a method: no subtitle or caption, and no scaling.
  o_nm <- ord
  attr(o_nm, 'method') <- NULL
  expect_null(ord_subtitle(o_nm))
  expect_null(ord_caption(o_nm))
  expect_true(sum(attr(bo, 'prop')[1:2]) >= 0.5)

  # A plane with under half the variance: independent features.
  set.seed(1)
  flat <- matrix(round(exp(rnorm(40 * 10, 4))), 40, 10, dimnames = list(NULL, paste0('f', 1:10)))
  fo   <- pca(flat + 1, norm = 'clr', cpus = cpus)
  expect_true(sum(attr(fo, 'prop')[1:2]) < 0.5)



  # simper(), dirmult_ttest(), ancom(). ====

  sp <- simper(cnt, 'Species', iris, permutations = 19, cpus = cpus)

  # The rows go to dotchart() in the order it sorts them to, last pair
  # first, so that it moves none of them (R < 3.6.2 didn't move `pch`), each
  # pair's largest last (at the top).
  rows <- simper_plot_rows(sp$pair, unique(sp$pair), 2)
  expect_identical(sort.list(as.numeric(rows$groups), decreasing = TRUE), seq_along(rows$groups))
  expect_identical(levels(rows$groups), unique(sp$pair))
  for (p in unique(sp$pair)) {
    a <- sp$average[rows$idx[rows$groups == p]]
    expect_identical(a, sort(sp$average[sp$pair == p], decreasing = TRUE)[2:1], info = p)
  }

  dt <- dirmult_ttest(cnt, 'Species', iris, cpus = cpus)

  # Log fold changes are labelled from the result's `log_base`.
  expect_identical(attr(dt, 'log_base'), 2)
  expect_identical(lfc_label(dt), 'Log2 fold change')
  expect_identical(lfc_label(structure(1, log_base = exp(1))), 'Log fold change')
  expect_identical(lfc_label(structure(1, log_base = 10)), 'Log10 fold change')
  expect_identical(lfc_label(structure(1, log_base = 3)), 'Log fold change (base 3)')
  expect_identical(lfc_label(structure(1, log_base = NA_real_)), 'Log fold change')
  expect_identical(lfc_label(1), 'Log fold change')

  set.seed(1)



  # Distance matrices. ====

  # mieco's distances have class c('mieco', 'dist'), and every
  # function for dist objects works on them.
  rho <- rho_p(mieco::ex_counts + 1)
  m  <- as.matrix(bray(mieco::ex_counts))
  d0 <- stats::as.dist(m)
  expect_equal(as.vector(bray(mieco::ex_counts)), as.vector(d0))
  expect_identical(class(stats::as.dist(bray(mieco::ex_counts))), c('mieco', 'dist'))
  expect_true(any(grepl('Saliva', capture.output(print(bray(mieco::ex_counts))))))
  expect_identical(dist_plot_name(rho)$unit, 'features')
  expect_identical(dist_plot_name(rho)$key, 'rho_p')



  # ancombc() and its post-hoc tests. ====

  ax <- rbind(
    c(1, 10, 16, 0, 0, 12, 0, 7), c(0, 10, 45, 2, 1, 25, 1, 9),
    c(4,  8, 22, 1, 5, 14, 1, 5), c(1, 11, 22, 1, 4, 14, 1, 3),
    c(4,  7, 36, 0, 0, 19, 0, 9), c(2, 30, 26, 0, 0, 12, 1, 0),
    c(1, 36, 10, 1, 5, 15, 2, 9), c(1, 25, 11, 2, 2,  8, 0, 5),
    c(1, 36, 23, 0, 2, 11, 1, 2), c(3, 60, 33, 3, 4, 14, 1, 6),
    c(3, 57, 30, 3, 1,  3, 0, 4), c(0, 65, 23, 0, 2,  2, 0, 8),
    c(2, 46, 19, 0, 1,  2, 0, 1), c(0, 41, 26, 0, 2,  0, 0, 3),
    c(3, 46, 20, 0, 0,  3, 0, 0) )
  dimnames(ax) <- list(paste0('S', 1:15), paste0('F', 1:8))
  am <- data.frame(
    status = rep(c('mild', 'moderate', 'severe'), each = 5),
    age    = c(25, 48, 23, 35, 52, 51, 18, 29, 40, 29, 44, 39, 26, 37, 46),
    row.names = rownames(ax) )
  fit  <- ancombc2(ax, ~ status + age, am, term = 'status', cpus = cpus)
  fit1 <- ancombc(ax + 1, ~ status + age, am, cpus = cpus)
  expect_identical(ancombc_plot_name(fit), 'ANCOM-BC2')
  expect_identical(ancombc_plot_name(fit1), 'ANCOM-BC')
  expect_identical(ancombc_plot_groups(fit), 'status')
  expect_identical(ancombc_plot_groups(fit1), 'the groups')
  expect_identical(attr(fit, 'log_base'), exp(1))
  expect_identical(attr(fit1, 'log_base'), exp(1))
  expect_identical(lfc_label(fit), 'Log fold change')

  # Heatmaps of the comparisons; dot charts of the global and trend tests.
  ap <- ancombc_pairwise(fit, cpus = cpus)
  ad <- ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)
  ag <- ancombc_global(fit, cpus = cpus)
  at <- ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)
  expect_identical(attr(ap, 'log_base'), exp(1))
  expect_identical(attr(ad, 'log_base'), exp(1))
  expect_null(attr(ag, 'log_base'))   # no log fold changes
  expect_null(attr(at, 'log_base'))


  # bioenv(), forward_select(), varpart(). ====


  fs <- forward_select(
    iris[, 3:4], ~ Species + Sepal.Length + Sepal.Width, iris,
    norm = 'hellinger', permutations = 19, cpus = cpus )
  expect_identical(forward_select_how(fs), 'RDA (hellinger)')
  fs1 <- forward_select(iris[, 3:4], ~ Species, iris, permutations = 19, cpus = cpus)
  expect_null(attr(fs1, 'next_best'))
  expect_identical(forward_select_how(fs1), 'RDA')
  expect_null(venn_layout(6))

#})
