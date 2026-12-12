#test_that("ord_biplot", {

  # ord_biplot(): features regressed on an ordination's axes; the arrows
  # of plot_scatter(arrows =).

  plain <- function (x) {
    x <- mieco_plain(x)
    attributes(x) <- list(dim = dim(x), dimnames = dimnames(x))
    x
  }

  set.seed(2)
  m <- matrix(rpois(30 * 8, 6) * rbinom(30 * 8, 1, 0.7), 30, 8)
  m[, 1] <- m[, 1] + 1
  dimnames(m) <- list(paste0('S', 1:30), paste0('F', 1:8))
  g <- matrix(0, 30, 3, dimnames = list(rownames(m), c('G1', 'G2', 'G3')))
  g[, 1] <- rowSums(m[, 1:3]); g[, 2] <- rowSums(m[, 4:6]); g[, 3] <- rowSums(m[, 7:8])

  ord <- pcoa(bray(m), n_axes = 4)


  # A pcoa() result: the internal pcoa_biplot()'s scores (scikit-bio's),
  # as a mieco result. pcoa_biplot() itself is not exported.
  expect_false('pcoa_biplot' %in% getNamespaceExports('mieco'))
  a <- ord_biplot(ord, g, norm = 'percent', cpus = 1L)
  expect_true(is_mieco(a, 'ord_biplot'))
  expect_identical(dimnames(a), list(colnames(g), colnames(ord)))
  expect_identical(attr(a, 'method'), 'ord_biplot')
  expect_identical(plain(a), unclass(pcoa_biplot(ord, g, norm = 'percent', cpus = 1L))[, , drop = FALSE] + 0)
  expect_identical(names(attr(a, 'r2')), colnames(g))
  expect_true(all(attr(a, 'r2') >= 0 & attr(a, 'r2') <= 1 + 1e-12))
  # The regressions (any ordination) give the same for a PCoA, whose axes
  # are uncorrelated.
  om <- unclass(ord)
  attributes(om) <- list(dim = dim(ord), dimnames = dimnames(ord))
  expect_equal(plain(ord_biplot(om, g, norm = 'percent', cpus = 1L)), plain(a), tolerance = 1e-10)
  # Any axes: the same columns.
  expect_identical(plain(ord_biplot(ord, g, norm = 'percent', axes = c(3, 1), cpus = 1L)), plain(a)[, c(3, 1)])
  expect_identical(colnames(ord_biplot(ord, g, axes = c('PCoA2', 'PCoA1'), cpus = 1L)), c('PCoA2', 'PCoA1'))
  # Its r2: of each feature's regression on the axes.
  pg <- g / rowSums(g)
  r2 <- vapply(1:3, function (j) summary(stats::lm(pg[, j] ~ om))$r.squared, 0)
  expect_equal(unname(attr(a, 'r2')), r2, tolerance = 1e-10)

  # A PCA of the same table and norm: the arrows are its loadings.
  p  <- pca(m, norm = 'clr', pseudocount = 1, n_axes = 3)
  ap <- ord_biplot(p, m, norm = 'clr', pseudocount = 1, cpus = 1L)
  expect_equal(plain(ap), unclass(attr(p, 'loadings')), tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(plain(ord_biplot(p, m, norm = 'clr', pseudocount = 1, axes = 1:2, cpus = 1L)),
               unclass(attr(p, 'loadings'))[, 1:2], tolerance = 1e-10, check.attributes = FALSE)

  # envfit()'s directions, for any ordination (here NMDS, and an RDA's
  # correlated constrained axes).
  meta <- data.frame(row.names = rownames(m), x = seq(0, 1, length.out = 30), grp = rep(c('a', 'b', 'c'), 10))
  for (o in list(nmds(bray(m), seed = 1), rda(m, data = meta, formula = ~ x + grp))) {
    ab <- ord_biplot(o, g, cpus = 1L)
    ef <- envfit(o, counts = g, permutations = 0, cpus = 1L)
    u  <- plain(ab) / sqrt(rowSums(plain(ab) ^ 2))
    expect_equal(u, as.matrix(ef[, colnames(o)]), tolerance = 1e-10, check.attributes = FALSE)
    expect_equal(unname(attr(ab, 'r2')), ef$r2, tolerance = 1e-12)
  }

  # Samples matched by name; others ignored; a sample missing is an error.
  sh <- g[c(30:1), ]
  expect_identical(plain(ord_biplot(ord, sh, cpus = 1L)), plain(ord_biplot(ord, g, cpus = 1L)))
  ex <- rbind(g, X1 = c(5, 5, 5))
  expect_identical(plain(ord_biplot(ord, ex, cpus = 1L)), plain(ord_biplot(ord, g, cpus = 1L)))
  expect_error(ord_biplot(ord, g[-1, ], cpus = 1L), 'S1')
  # Samples features in columns, and an object: the same.
  expect_identical(plain(ord_biplot(ord, t(g), margin = 2L, cpus = 1L)), plain(ord_biplot(ord, g, cpus = 1L)))
  # Missing coordinates: those samples left out, with a warning.
  on <- om
  on[2, 1] <- NA
  expect_warning(an <- ord_biplot(on, g, cpus = 1L), class = 'mieco_na_dropped')
  expect_equal(plain(an), plain(ord_biplot(om[-2, ], g, cpus = 1L)), tolerance = 1e-12)

  # Refused: embeddings, and results that aren't ordinations.
  ts <- ord
  attr(ts, 'method') <- 'tsne'
  expect_error(ord_biplot(ts, g), 'mislead on a tsne() embedding', fixed = TRUE)
  expect_error(ord_biplot(bray(m), g), '`ord` must be an ordination')
  expect_error(ord_biplot(ord, g, axes = 7), '`axes`')

  # The methods text.
  expect_true(grepl('fitted onto the axes of the ordination', methods_text(a)[['text']], fixed = TRUE))
  expect_identical(mieco_title(a), 'Biplot Arrows of Principal Coordinates Analysis of Bray-Curtis Dissimilarity')


  # -----------------------------------------------------------------------
  # Drawn: plot(ord, arrows = ).
  # -----------------------------------------------------------------------

  # The longest on the plotted axes, as arrows, in place of the loadings.
  sc <- ord_plot_scaling(p, 1:2, NULL, 2, NULL, ord_biplot(p, g, cpus = 1L))
  ab <- plain(ord_biplot(p, g, cpus = 1L))[, 1:2]
  expect_identical(sc$style, 'arrows')
  expect_identical(rownames(sc$cols), names(sort(rowSums(ab ^ 2), decreasing = TRUE))[1:2])
  expect_identical(sc$caption, 'Arrows: features fitted to the axes')
  # In a covariance biplot, per unit of each drawn axis: for the PCA's own
  # table, its loadings as that biplot draws them.
  s1 <- ord_plot_scaling(p, 1:2, 'covariance', Inf, NULL, ap)
  s0 <- ord_plot_scaling(p, 1:2, 'covariance', Inf)
  expect_equal(s1$cols / s1$mult, s0$cols[rownames(s1$cols), ] / s0$mult, tolerance = 1e-10)
  # A plain matrix of scores works too; by position without column names.
  pb <- pcoa_biplot(ord, g)
  expect_identical(rownames(ord_plot_scaling(ord, 2:3, NULL, 1, NULL, pb)$cols),
                   names(which.max(rowSums(pb[, 2:3] ^ 2))))
  nn <- unname(plain(a))
  rownames(nn) <- colnames(g)
  expect_equal(ord_plot_scaling(ord, 1:2, NULL, 3, NULL, nn)$cols, ord_plot_scaling(ord, 1:2, NULL, 3, NULL, a)$cols)

  grDevices::pdf(NULL)
  expect_identical(plot(ord, arrows = a, loadings = 2), ord)
  expect_identical(plot(p, arrows = ap, scaling = 'covariance'), p)
  expect_error(plot(p, arrows = ap, type = 'rank'), '`arrows` are drawn over the samples')
  expect_error(plot(p, arrows = ap, scaling = 'covariance', links = c('F1', 'F2')), 'give one or the other')
  expect_error(plot(p, arrows = ap, scaling = 'contribution'), "use 'form' or 'covariance'")
  expect_error(plot(ord, arrows = ord_biplot(ord, g, axes = 1, cpus = 1L)), "no column for the axes 'PCoA2'")
  expect_error(plot(ord, arrows = 'G1'), 'must be the result of ord_biplot()', fixed = TRUE)
  grDevices::dev.off()

  # The arrows keep inside the samples' extent on each side of the origin.
  e <- plot_arrow_ext(cbind(c(-1, 4), c(-3, 0.5)))
  expect_identical(e, rbind(c(4 / 3, 4), c(3, 1)))
  expect_equal(plot_arrow_mul(cbind(c(-2, 1), c(0, 1)), e), 0.8 * min(4 / 3 / 2, 4 / 1, 1 / 1))


  # -----------------------------------------------------------------------
  # The schema: plot_scatter()'s `arrows` of an ordination.
  # -----------------------------------------------------------------------

  sa <- mieco_schema('plot_scatter')$kinds$ord$args
  ar <- sa[[which(vapply(sa, `[[`, '', 'name') == 'arrows')]]
  expect_identical(ar$type, 'result')
  expect_identical(ar$made_by, 'ord_biplot')
  expect_true(isTRUE(ar$r_only))
  expect_true('pcoa' %in% ar$methods && !'tsne' %in% ar$methods)

#})
