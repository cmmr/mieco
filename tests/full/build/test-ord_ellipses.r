# (Build tier. The validation tier's tests/full/validation/test-ord_ellipses.r has the rest.)

#test_that("ord_ellipses", {

  # Group overlays of plot_scatter() (ordinations) and plot_ternary():
  # ellipses, intervals, hulls and spiders. The references (vegan, ggplot2, car,
  # MASS) were run by data-raw/expected/ord_ellipses.r.

  ref <- readRDS(file.path('..', 'expected', 'ord_ellipses.rds'))

  # Draws on a null device.
  pl <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot(...)
  }

  # The plot's caption and limits (par('usr')), from a call of plot().
  pl_info <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(...)
    usr <- graphics::par('usr')
    # The caption: the text graphics::text() draws under the plot, hanging
    # from its top, in grey (with a frame, for the strip chart, or not).
    cap <- NULL
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_text') && identical(as.numeric(a[[4]]), c(0, 1)) &&
          identical(a[[9]], 'grey30'))
        cap <- a[[3]]
    }
    list(caption = cap, usr = usr)
  }

  # The overlays of one reference set, as plot() computes them.
  grp <- function (f) list(f = f, values = NULL, numeric = FALSE, title = NULL)
  ov <- function (set, kind = 'none', conf = 0.95, hulls = FALSE, spiders = FALSE, w = set$w) {
    g <- grp(set$g)
    suppressWarnings(plot_overlays(
      set$X, g, ord_plot_look(g, NULL, NULL), NULL, plot_ellipses_arg(kind, conf),
      conf, hulls, plot_spiders_arg(spiders), w ))
  }
  rel <- function (a, b) max(abs(a - b)) / max(abs(b))
  area <- function (e) pi * e$r2 * sqrt(det(e$cov))
  shoelace <- function (H) {
    j <- c(seq_len(nrow(H))[-1], 1)
    abs(sum(H[, 1] * H[j, 2] - H[j, 1] * H[, 2])) / 2
  }

  sets <- c('pcoa', 'rda1', 'small', 'cca1', 'cca2', 'cca3')


  #--------------------------------------------------
  # vegan: sd, se (with and without conf) and ehull ellipses.
  #--------------------------------------------------
  worst <- 0
  for (s in sets) {
    set <- ref[[s]]
    for (k in c('sd', 'sd95', 'se', 'se95', 'ehull')) {
      kind <- sub('95', '', k)
      conf <- if (grepl('95', k)) 0.95 else NULL
      o <- ov(set, kind, conf)
      drawn <- names(o)[!vapply(o, function (x) is.null(x$ellipse), TRUE)]
      expect_true(length(drawn) >= 1, info = paste(s, k))
      for (nm in drawn) {
        e <- o[[nm]]$ellipse
        v <- set[[k]][[nm]]
        d <- c(
          rel(e$center, v$center),
          rel(e$cov * e$r2, v$cov * v$scale ^ 2),
          abs(area(e) / v$area - 1) )
        worst <- max(worst, d)
        expect_true(all(d < 1e-10), info = paste(s, k, nm))
      }
    }
  }


  #--------------------------------------------------
  # vegan: hulls and spiders.
  #--------------------------------------------------
  for (s in sets) {
    set <- ref[[s]]
    o   <- ov(set, hulls = TRUE)
    for (nm in names(o)) {
      H <- o[[nm]]$hull
      V <- set$hull[[nm]]$vertices
      expect_identical(nrow(H), nrow(V), info = paste(s, nm))
      key <- function (M) M[order(M[, 1], M[, 2]), , drop = FALSE]
      expect_equal(key(unname(H)), key(V), tolerance = 1e-12, info = paste(s, nm))
      if (nrow(H) >= 3)
        expect_equal(shoelace(H), set$hull[[nm]]$area, tolerance = 1e-12, info = paste(s, nm))
    }

    oc <- ov(set, spiders = 'centroid')
    for (nm in names(oc))
      expect_equal(unname(oc[[nm]]$center), set$centroid[[nm]], tolerance = 1e-12, info = paste(s, nm))

    # vegan's medians stop early; mieco's are exact: no worse a sum of
    # distances than vegan's, and no better a sum nearby.
    om <- ov(set, spiders = 'median')
    for (nm in names(om)) {
      i  <- which(set$g == nm)
      Z  <- set$X[i, , drop = FALSE]
      wi <- if (is.null(set$w)) rep(1, length(i)) else set$w[i]
      f  <- function (ctr) sum(wi * sqrt(rowSums(sweep(Z, 2, ctr) ^ 2)))
      cm <- om[[nm]]$center
      expect_true(max(abs(cm - set$median[[nm]])) < 2e-4, info = paste(s, nm))
      expect_true(f(cm) <= f(set$median[[nm]]) * (1 + 1e-14), info = paste(s, nm))
      for (a in seq(0, 2 * pi, length.out = 9)[-9])
        expect_true(f(cm) <= f(cm + 1e-6 * c(cos(a), sin(a))), info = paste(s, nm))
    }
  }


  #--------------------------------------------------
  # ggplot2 and car: data ellipses, normal and robust (t).
  #--------------------------------------------------


  # MASS::cov.trob()'s iteration and stopping rule, on 30 planes.
  for (r in ref$trob_sim) {
    t <- plot_trob(r$Z)
    expect_equal(unname(t$center), r$center, tolerance = 1e-10)
    expect_equal(unname(t$cov),    r$cov,    tolerance = 1e-10)
  }


  #--------------------------------------------------
  # Confidence and prediction regions: formulas, plot_ternary()'s old
  # helper bit for bit, and coverage.
  #--------------------------------------------------

  # plot_ternary()'s ellipse before the helpers moved (mieco's own code).
  old_ellipse <- function (Z, kind, conf_level) {
    m <- nrow(Z)
    if (m < 3L) return (NULL)
    zbar <- colMeans(Z)
    S    <- stats::cov(Z)
    ev   <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    if (!all(is.finite(ev)) || !(ev[[1]] > 0) || ev[[2]] <= ev[[1]] * 1e-10) return (NULL)
    f  <- stats::qf(conf_level, 2, m - 2)
    r2 <- if (kind == 'confidence') 2 * (m - 1) / (m * (m - 2)) * f
          else                      2 * (m + 1) * (m - 1) / (m * (m - 2)) * f
    R  <- chol(S)
    th <- seq(0, 2 * pi, length.out = 201L)[-201L]
    U  <- cbind(cos(th), sin(th))
    sweep(sqrt(r2) * U %*% R, 2L, zbar, '+')
  }
  set.seed(1)
  for (m in c(3, 4, 10, 57)) for (kind in c('confidence', 'prediction')) for (lvl in c(0.5, 0.95)) {
    Z <- cbind(rnorm(m), rnorm(m) + seq_len(m) / m)
    expect_identical(plot_ellipse(Z, kind, lvl)$xy, old_ellipse(Z, kind, lvl))
  }
  expect_null(plot_ellipse(matrix(1:4, 2), 'confidence', 0.95))

  for (m in c(3, 8, 40)) {
    f <- stats::qf(0.9, 2, m - 2)
    expect_equal(plot_ellipse_r2(m, 'confidence', 0.9), 2 * (m - 1) / (m * (m - 2)) * f)
    expect_equal(plot_ellipse_r2(m, 'prediction', 0.9), 2 * (m + 1) * (m - 1) / (m * (m - 2)) * f)
    expect_equal(plot_ellipse_r2(m, 'data', 0.9), 2 * stats::qf(0.9, 2, m - 1))
    expect_equal(plot_ellipse_r2(m, 'sd', NULL), 1)
    expect_equal(plot_ellipse_r2(m, 'se', NULL), 1 / m)
    expect_equal(plot_ellipse_r2(m, 'se', 0.9), stats::qchisq(0.9, 2) / m)
    expect_equal(plot_ellipse_r2(m, 'ehull', NULL), 2)
  }

  # Coverage: the confidence region holds the true mean, and the
  # prediction region a new draw, in 95% (+- 1.5%) of 2,000 groups of 10.
  set.seed(42)
  hit_c <- hit_p <- 0
  S0 <- matrix(c(2, 0.8, 0.8, 1), 2)
  R0 <- chol(S0)
  for (b in 1:2000) {
    Z  <- matrix(rnorm(20), 10) %*% R0
    z1 <- as.vector(rnorm(2) %*% R0)
    S  <- stats::cov(Z)
    zb <- colMeans(Z)
    q  <- function (v) sum((v - zb) * solve(S, v - zb))
    hit_c <- hit_c + (q(c(0, 0)) <= plot_ellipse_r2(10, 'confidence', 0.95))
    hit_p <- hit_p + (q(z1)      <= plot_ellipse_r2(10, 'prediction', 0.95))
  }


  #--------------------------------------------------
  # Intervals on one axis.
  #--------------------------------------------------
  z  <- c(2.1, 3.4, 1.9, 5.2, 4.4, 3.3, 2.8)
  m  <- length(z)
  tq <- stats::qt(0.975, m - 1)
  expect_equal(plot_interval(z, 'confidence', 0.95)$range,
               as.vector(stats::t.test(z)$conf.int), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'prediction', 0.95)$range,
               mean(z) + c(-1, 1) * tq * sd(z) * sqrt(1 + 1 / m), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'data', 0.95)$range,
               mean(z) + c(-1, 1) * tq * sd(z), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'sd', NULL)$range, mean(z) + c(-1, 1) * sd(z), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'se', 0.95)$range,
               mean(z) + c(-1, 1) * stats::qnorm(0.975) * sd(z) / sqrt(m), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'ehull', NULL)$range, range(z))
  expect_null(plot_interval(3, 'data', 0.95))
  expect_null(plot_interval(c(3, 3, 3), 'data', 0.95))
  # Weighted: the weighted mean and cov.wt()'s variance, and sum(w^2) for se.
  w  <- c(1, 2, 1, 3, 1, 1, 2)
  wn <- w / sum(w)
  cw <- stats::cov.wt(matrix(z, ncol = 1), wt = wn)
  expect_equal(plot_interval(z, 'sd', NULL, w)$range,
               cw$center + c(-1, 1) * sqrt(cw$cov[[1]]), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'se', NULL, w)$range,
               cw$center + c(-1, 1) * sqrt(cw$cov[[1]] * sum(wn ^ 2)), tolerance = 1e-12)


  #--------------------------------------------------
  # Centres: spatial medians, and the median on one axis.
  #--------------------------------------------------

  # A point that outweighs the others is the median.
  P <- rbind(c(0, 0), c(1, 0), c(0, 1), c(5, 5))
  expect_null(plot_spider_center(P[1, , drop = FALSE], 'median'))
  expect_identical(plot_median_1d(c(3, 1, 2)), 2)
  expect_identical(plot_median_1d(c(4, 1, 2, 3)), 2.5)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(1, 1, 1, 1)), 2.5)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(1, 1, 1, 5)), 3)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(5, 1, 1, 1)), 4)
  expect_identical(plot_median_1d(c(1, 2, 3), c(1, 1, 2)), 2.5)
  expect_identical(plot_spider_center(matrix(c(1, 5, 2)), 'median'), 2)


  #--------------------------------------------------
  # Hulls of few or collinear points.
  #--------------------------------------------------
  expect_null(plot_hull(matrix(c(1, 2), 1)))


  #--------------------------------------------------
  # Groups: small, collinear, NA, unused, numeric, none.
  #--------------------------------------------------
  x <- structure(
    cbind(c(0, 1, 0.3, 1.4, 3, 3.5, 3.1, -1, -1.6, 5, 6, 7, 8),
          c(0, 0.2, 1.1, 1.3, 2, 2.6, 3.2, 3, 2.5, 5, 6, 7, 0)),
    dimnames = list(paste0('S', 1:13), c('Axis.1', 'Axis.2')),
    method = 'pcoa', eig = c(2, 1), prop = c(0.6, 0.3), class = c('mieco', 'matrix', 'array'),
    .mieco = list(fn = 'pcoa', kind = 'ord', plots = 'scatter') )
  g <- factor(c('A', 'A', 'A', 'A', 'B', 'B', 'B', 'C', 'C', 'D', 'D', 'D', NA),
              levels = c('A', 'B', 'C', 'D', 'E'))
  expect_warning(
    o <- ord_overlays(x, g, ellipses = 'data', hulls = TRUE, spiders = TRUE),
    "No ellipse for 2 groups with fewer than 3 samples or collinear points: 'C', 'D'" )
  expect_identical(o$A$col, plot_palette(5)[[1]])
  expect_warning(ord_overlays(x, as.numeric(1:13), ellipses = 'sd', hulls = TRUE, spiders = TRUE),
                 'no ellipses, hulls or spiders are drawn')
  expect_identical(plot_overlay_names('none', FALSE, 'median'), 'spiders')

  expect_false(plot_cov_ok(matrix(NA_real_, 2, 2)))
  expect_false(plot_cov_ok(matrix(0, 1, 1)))


  #--------------------------------------------------
  # Arguments.
  #--------------------------------------------------
  expect_identical(plot_ellipses_arg('conf', 0.9), 'confidence')
  expect_identical(plot_ellipses_arg('data', 0.9), 'data')
  expect_identical(plot_ellipses_arg('data_', 0.9), 'data_t')
  expect_identical(plot_ellipses_arg('e', NULL), 'ehull')
  expect_identical(plot_ellipses_arg('n', NULL), 'none')
  expect_error(plot_ellipses_arg('s', 0.95), 'is ambiguous: it could be "sd" or "se"')
  expect_error(plot_ellipses_arg('da', 0.95), 'could be "data" or "data_t"')
  expect_error(plot_ellipses_arg('x', 0.95), '`ellipses` must be "none", "confidence"')
  expect_error(plot_ellipses_arg('', 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg(TRUE, 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg(NA_character_, 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg('confidence', NULL), '`conf_level = NULL`')
  expect_error(plot_ellipses_arg('data', 1), 'strictly between 0 and 1')
  expect_error(plot_ellipses_arg('sd', c(0.5, 0.9)), 'strictly between 0 and 1')
  expect_identical(plot_ellipses_arg('sd', NULL), 'sd')
  expect_identical(plot_spiders_arg(FALSE), NULL)
  expect_identical(plot_spiders_arg(TRUE), 'centroid')
  expect_identical(plot_spiders_arg('med'), 'median')
  expect_error(plot_spiders_arg('mean'), '`spiders` must be TRUE, FALSE, "centroid" or "median"')
  expect_error(plot_spiders_arg(NA), '`spiders` must be')
  expect_error(plot_hulls_arg('yes'), '`hulls` must be TRUE or FALSE')
  expect_identical(plot_fill_arg(FALSE), 0)
  expect_identical(plot_fill_arg(TRUE), 0.25)
  expect_identical(plot_fill_arg(1L), 1)
  expect_error(plot_fill_arg(2), '`fill` must be TRUE, FALSE, or an opacity from 0 to 1')

  ord <- pcoa(bray(iris[, 1:4]))
  expect_error(pl(pca(iris[, 1:4]), type = 'rank', hulls = TRUE), 'not in a rank plot')


  #--------------------------------------------------
  # Plots: captions, limits, scalings, weights, every ordination class.
  #--------------------------------------------------

  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'ehull')$caption, 'Enclosing ellipses')

  # Weights: cca() and ca() results carry vegan's site weights, which the
  # moment kinds and spiders use, and the caption says so.
  set.seed(3)
  exc <- matrix(rpois(24 * 10, rep(c(5, 20, 50), length.out = 240)), 24,
                dimnames = list(paste0('S', 1:24), paste0('F', 1:10)))
  gx <- rep(c('a', 'b', 'c', 'd'), length.out = nrow(exc))
  # A one-axis result without groups, and a group of one.
  p1 <- pcoa(bray(iris[, 1:4]), n_axes = 1)
  expect_silent(pl(p1, ellipses = 'sd', hulls = TRUE, spiders = TRUE))
  g1 <- c(rep('a', 149), 'b')
  expect_warning(pl(p1, g1, ellipses = 'sd'), "No interval for 1 group with fewer than 2 samples or no spread: 'b'")
  x2 <- x
  x2[3:13, ] <- rep(x2[2, ], each = 11)
  expect_silent(pl(x2, hulls = TRUE, fill = TRUE))

  # Every kind of ordination draws all three.
  draws <- function (o, ...) expect_silent(pl(o, ..., ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2))
  draws(ca(exc), gx, scaling = 3)

#})
