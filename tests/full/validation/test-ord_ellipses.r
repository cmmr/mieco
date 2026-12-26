# (Validation tier. The build tier's tests/full/build/test-ord_ellipses.r has the rest.)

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
          a[[9]] %in% c('grey30', '#4D4D4D'))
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

  # The largest |q / r2 - 1| over points P, for the quadratic form q of
  # centre `ctr` and covariance S.
  qf_err <- function (P, ctr, S, r2) {
    D <- sweep(P, 2, ctr)
    max(abs(rowSums((D %*% solve(S)) * D) / r2 - 1))
  }
  rel <- function (a, b) max(abs(a - b)) / max(abs(b))
  area <- function (e) pi * e$r2 * sqrt(det(e$cov))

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
  expect_true(worst < 1e-10)


  #--------------------------------------------------
  # ggplot2 and car: data ellipses, normal and robust (t).
  #--------------------------------------------------
  for (s in c('pcoa', 'rda1', 'small')) {
    set <- ref[[s]]
    on  <- ov(set, 'data', w = NULL)
    ot  <- ov(set, 'data_t', w = NULL)
    for (nm in names(set$gg_norm)) {
      e <- on[[nm]]$ellipse
      expect_true(qf_err(set$gg_norm[[nm]], e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_true(qf_err(set$car[[nm]],     e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      e <- ot[[nm]]$ellipse
      expect_true(qf_err(set$gg_t[[nm]],       e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_true(qf_err(set$car_robust[[nm]], e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_equal(unname(e$center), set$trob[[nm]]$center, tolerance = 1e-10)
      expect_equal(unname(e$cov),    set$trob[[nm]]$cov,    tolerance = 1e-10)
      # The stored points lie on the quadratic form, the data ellipse's.
      m <- sum(set$g == nm)
      expect_equal(e$r2, 2 * stats::qf(0.95, 2, m - 1), tolerance = 1e-14)
    }
  }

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

  set.seed(1)

  # Coverage: the confidence region holds the true mean, and the
  # prediction region a new draw, in 95% (+- 1.5%) of 2,000 groups of 10.
  set.seed(42)


  #--------------------------------------------------
  # Plots: captions, limits, scalings, weights, every ordination class.
  #--------------------------------------------------


  # Weights: cca() and ca() results carry vegan's site weights, which the
  # moment kinds and spiders use, and the caption says so.
  set.seed(3)


  #--------------------------------------------------
  # plot_ternary(): the new kinds, hulls and spiders, in ilr coordinates.
  #--------------------------------------------------
  tp <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot_ternary(...)
  }
  V   <- rbind(c(1, -1, 0) / sqrt(2), c(1, 1, -2) / sqrt(6))
  ilr <- function (P) log(as.matrix(P)) %*% t(V)

  set.seed(5)
  xt  <- matrix(rpois(30 * 4, 50) + 1, 30, dimnames = list(NULL, paste0('F', 1:4)))
  gt  <- rep(c('A', 'B', 'C'), each = 10)
  r   <- tp(xt, parts = 1:3, groups = gt, ellipses = 'data_t', hulls = TRUE, spiders = TRUE, fill = 0.3)
  Z   <- ilr(r[, 1:3])
  for (k in c('A', 'B', 'C')) {
    i <- gt == k
    # Ellipses: the robust data ellipse of the group's ilr points.
    e <- plot_ellipse(Z[i, ], 'data_t', 0.95)
    expect_true(qf_err(ilr(attr(r, 'ellipses')[[k]][, 1:3]), e$center, e$cov, e$r2) < 1e-10)
    # Hulls: every 50th point is a vertex of the ilr points' hull.
    H  <- attr(r, 'hulls')[[k]]
    hv <- ilr(H[seq(1, nrow(H), by = 50), 1:3])
    expect_equal(unname(hv), unname(plot_hull(Z[i, ])), tolerance = 1e-12)
    expect_equal(unname(H[, 'x']), unname(tp_xy(H[, 1:3])[, 'x']))
    # Spiders: to the closed geometric mean.
    gm <- exp(colMeans(log(as.matrix(r[i, 1:3]))))
    expect_equal(unname(attr(r, 'spiders')[[k]][1, 1:3]), unname(gm / sum(gm)), tolerance = 1e-13)
  }
  r  <- tp(xt, parts = 1:3, groups = gt, spiders = 'median', center = TRUE, hulls = TRUE)
  Zc <- ilr(r[, 1:3])
  med <- .Call(C_spatial_median, Zc[gt == 'B', ] * 1, NULL)
  expect_equal(as.vector(ilr(attr(r, 'spiders')$B[, 1:3, drop = FALSE])), med, tolerance = 1e-12)

#})
