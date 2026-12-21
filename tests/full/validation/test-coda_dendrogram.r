# (Validation tier. The build tier's tests/full/build/test-coda_dendrogram.r has the rest.)

#test_that("coda_dendrogram", {

  # coda_dendrogram(): compositions::CoDaDendrogram()'s balances, means,
  # variances and drawing (data-raw/expected/coda_dendrogram.r), the
  # identities, the partitions, the layout, groups, and errors. Every plot
  # here goes to pdf(NULL), which is closed again.

  draw <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(coda_dendrogram(...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The segments, title and subtitle a call draws, from its display list.
  recorded <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    coda_dendrogram(...)
    calls <- grDevices::recordPlot()[[1]]
    seg <- NULL
    ttl <- NULL
    cap <- NULL
    for (cl in calls) {
      fn <- cl[[2]][[1]]$name
      a  <- cl[[2]]
      if (identical(fn, 'C_segments'))
        seg <- rbind(seg, cbind(x0 = a[[2]], y0 = a[[3]], x1 = a[[4]], y1 = a[[5]]))
      # (The plot's own titles, then the left-aligned ones drawn after it.)
      if (identical(fn, 'C_title')) {
        if (is.null(ttl)) ttl <- list(main = NULL, sub = NULL, xlab = NULL, ylab = NULL)
        for (i in 1:4) {
          v <- a[[i + 1L]]
          if (is.character(v) && (any(nzchar(v)) || is.null(ttl[[i]]))) ttl[i] <- list(v)
        }
      }
      # (The caption: grey text, under the plot.)
      if (identical(fn, 'C_text') && identical(a[[9]], 'grey30')) cap <- c(cap, a[[3]])
    }
    list(segments = seg, title = ttl, caption = cap)
  }

  # Segments as a set: ends ordered, zero-length ones dropped, rows sorted.
  canon <- function (m) {
    sw <- m[, 'x0'] > m[, 'x1'] | (m[, 'x0'] == m[, 'x1'] & m[, 'y0'] > m[, 'y1'])
    m[sw, ] <- m[sw, c(3, 4, 1, 2)]
    m <- m[abs(m[, 1] - m[, 3]) + abs(m[, 2] - m[, 4]) > 1e-12, , drop = FALSE]
    m[do.call(order, as.data.frame(round(m, 9))), , drop = FALSE]
  }

  rowkey <- function (m) apply(m, 1L, paste, collapse = ',')

  # A matrix without its attributes but its dimensions.
  plain <- function (m) {
    m <- unclass(m)
    attributes(m) <- list(dim = dim(m))
    m
  }

  dev0  <- grDevices::dev.cur()


  # -----------------------------------------------------------------------
  # compositions::CoDaDendrogram() (outputs): balances, means, variances,
  # and every segment drawn, with horiz = FALSE (compositions' orientation)
  # and axes (-4, 4).
  # -----------------------------------------------------------------------

  cases <- readRDS('../expected/coda_dendrogram.rds')
  for (nm in names(cases)) {
    cs   <- cases[[nm]]
    args <- list(cs$x, horiz = FALSE, limits = c(-4, 4), type = 'mean', labels = FALSE)
    if (is.null(cs$merge) && is.null(cs$tree)) args$basis <- cs$sbp
    if (!is.null(cs$tree)) args$tree <- cs$tree
    r <- do.call(draw, args)

    # The same partition, row for row (no sign flips).
    sbp <- attr(r, 'sbp')
    i   <- match(rowkey(sbp), rowkey(cs$sbp[, colnames(sbp)]))
    expect_false(anyNA(i), info = nm)
    expect_equal(r$mean, unname(cs$mean[i]), tolerance = 1e-12, info = nm)
    expect_equal(r$var,  unname(cs$var[i]),  tolerance = 1e-12, info = nm)
    b <- plain(ilr(cs$x, basis = sbp))
    expect_equal(b, plain(cs$balances[, i, drop = FALSE]), tolerance = 1e-12, info = nm)

    # Every segment: axes, variance bars and the leaves' lines.
    mine   <- canon(do.call(recorded, args)$segments)
    theirs <- canon(cs$segments)
    expect_identical(dim(mine), dim(theirs), info = nm)
    expect_true(max(abs(mine - theirs)) < 1e-12, info = nm)
  }


  # -----------------------------------------------------------------------
  # Identities: balances are ilr() coordinates; their variances add up to
  # the total variance.
  # -----------------------------------------------------------------------

  set.seed(2)
  xs <- matrix(
    stats::rpois(20 * 10, exp(stats::rnorm(200, 2, 1.2))), 20, 10,
    dimnames = list(sprintf('S%02d', 1:20), paste0('G', 1:10)) )


  # -----------------------------------------------------------------------
  # Partitions.
  # -----------------------------------------------------------------------


  # A tree: philr()'s uniform coordinates, by node label.
  r  <- draw(mieco::ex_counts, tree = mieco::ex_tree, pseudocount = 1)

  # The tree inside `counts` is used; tree = FALSE clusters instead.
  xt <- mieco::ex_counts
  attr(xt, 'tree') <- mieco::ex_tree
  axes_of <- function (r) sprintf('; axes (%s, %s)', plot_num(attr(r, 'limits')[[1]]), plot_num(attr(r, 'limits')[[2]]))
  expect_identical(
    recorded(xt, pseudocount = 1)$caption,
    paste0('Partition: from the tree', axes_of(r)) )
  rw <- draw(xt, tree = FALSE, pseudocount = 1)
  expect_identical(
    recorded(xt, tree = FALSE, pseudocount = 1)$caption,
    paste0('Partition: Ward clustering of log-ratio variances', axes_of(rw)) )
  # A given basis wins over the tree inside `counts`.
  hel <- sign(helmert_basis(6L))
  rb  <- draw(xt, hel, pseudocount = 1)
  expect_identical(recorded(xt, hel, pseudocount = 1)$caption, paste0('Partition: given', axes_of(rb)))


  # -----------------------------------------------------------------------
  # The layout.
  # -----------------------------------------------------------------------

  x <- xs
  r <- draw(x, pseudocount = 1)
  sbp <- attr(r, 'sbp')
  D   <- ncol(sbp)
  phy <- sbp_tree(sbp)
  w   <- tree_walk(phy)
  par <- w$parent[D + 1:(D - 1)] - D

  # x: each axis is its variance left of its parent's; the first balance's
  # line ends at the right edge W; all x >= 0, one at 0.
  ch <- which(par > 0)
  expect_equal(r$x[ch] + r$var[ch], r$x[par[ch]], tolerance = 1e-12)
  W <- r$x[[1]] + r$var[[1]]
  expect_equal(max(vapply(seq_len(D - 1), function (k) {
    s <- 0
    while (k > 0) { s <- s + r$var[[k]]; k <- par[[k]] }
    s }, 0)), W, tolerance = 1e-12)


  # -----------------------------------------------------------------------
  # Groups.
  # -----------------------------------------------------------------------

  set.seed(1)
  x   <- matrix(rpois(30 * 6, 20), 30, 6, dimnames = list(sprintf('S%02d', 1:30), paste0('F', 1:6)))
  x[1:10, 1] <- x[1:10, 1] * 8
  grp <- rep(c('b', 'a', 'c'), each = 10)
  meta <- data.frame(site = grp, row.names = rownames(x))
  r   <- draw(x, groups = grp)
  tot <- tapply(r$var, r$group, sum)
  expect_identical(recorded(x, groups = 'site', data = meta)$title$xlab,
                   sprintf('Variance (total = %s in %s)', plot_num(max(tot)), attr(r, 'layout_group')))
  expect_identical(recorded(x)$title$xlab, sprintf('Variance (total = %s)', plot_num(sum(draw(x)$var))))


  # -----------------------------------------------------------------------
  # Drawing, and what it leaves behind.
  # -----------------------------------------------------------------------

  rec <- recorded(x, groups = grp, main = 'Mine', type = 'mean', labels = 2, legend = 'bottomleft')
  expect_identical(rec$title$main, 'Mine')
  # No statistics, so no subtitle; the partition and the axes' limits in
  # the caption.
  expect_false(any(nzchar(rec$title$sub)))
  expect_identical(recorded(x)$title$main, 'CoDa-dendrogram')
  expect_identical(draw(x, groups = grp, cpus = 1L), draw(x, groups = grp, cpus = 2L))

  expect_identical(grDevices::dev.cur(), dev0)

#})
