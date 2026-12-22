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

#})
