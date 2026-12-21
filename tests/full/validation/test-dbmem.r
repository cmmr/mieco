# (Validation tier. The build tier's tests/full/build/test-dbmem.r has the rest.)

#test_that("dbmem", {

  ex <- readRDS('../expected/dbmem.rds')

  autocors <- c('positive', 'negative', 'non-null', 'all')

  # The largest difference between the columns of a and b (MEMs of length
  # n): column by column up to sign where an eigenvalue (`vals`) is alone,
  # and as the projection onto their span where eigenvalues are equal (any
  # orthogonal basis of their space is right).
  mem_diff <- function (a, b, vals) {
    a <- unclass(a); b <- unclass(b)
    attributes(a) <- list(dim = dim(a)); attributes(b) <- list(dim = dim(b))
    cl <- cumsum(c(TRUE, abs(diff(vals)) > 1e-9 * max(abs(vals))))
    max(0, vapply(unique(cl), function (g) {
      j <- which(cl == g)
      if (length(j) == 1) {
        s <- if (sum(a[, j] * b[, j]) < 0) -1 else 1
        max(abs(a[, j] - s * b[, j]))
      } else {
        max(abs(tcrossprod(a[, j]) - tcrossprod(b[, j]))) / nrow(a)
      }
    }, 0))
  }



  # Same MEMs, eigenvalues and Moran's I as adespatial 0.3.30's dbmem()
  # (Moran's I from spdep 1.3.1's moran() with adespatial's weights), and the
  # same threshold as vegan's spantree(): stored results. ====

  for (cs in names(ex)) {

    k <- ex[[cs]]
    n <- if (inherits(k$space, 'dist')) attr(k$space, 'Size') else nrow(k$space)

    for (a in autocors) {

      info <- paste(cs, a)
      res  <- if (cs == 'mite_dist_t08') {
        expect_warning(
          dbmem(k$space, threshold = k$threshold, autocor = a, cpus = 1),
          'below the longest edge of the minimum spanning tree', info = info )
        suppressWarnings(dbmem(k$space, threshold = k$threshold, autocor = a, cpus = 1))
      } else {
        dbmem(k$space, threshold = k$threshold, autocor = a, cpus = 1)
      }

      v <- k$values[[a]]
      expect_identical(ncol(res), length(v), info = info)
      expect_equal(unname(attr(res, 'values')), v, tolerance = 1e-12, scale = 1, info = info)
      expect_equal(attr(res, 'threshold'), k$t, tolerance = 1e-15, info = info)
      expect_equal(attr(res, 'threshold'), if (is.null(k$threshold)) k$mst else k$threshold, info = info)

      # The stored MEMs are those of "all" (or of "positive", the first
      # columns of those of "all"); each autocor's MEMs are some of them,
      # in order.
      va  <- k$values$all
      tol <- sqrt(.Machine$double.eps) * max(abs(va))
      sel <- switch(a,
        positive   = which(va >  tol),
        negative   = which(va < -tol),
        `non-null` = which(abs(va) > tol),
        all        = seq_along(va) )
      cols <- which(sel <= ncol(k$vectors))
      j    <- sel[cols]
      if (length(j)) {
        expect_true(
          mem_diff(res[, cols, drop = FALSE], k$vectors[, j, drop = FALSE], va[j]) < 1e-10,
          info = info )
        expect_equal(
          unname(attr(res, 'moran_i'))[cols], k$moran[j],
          tolerance = 1e-12, scale = 1, info = info )
      }
    }

    # vegan's pcnm(): PCoA of the truncated distances, with eigenvalues
    # 8 t^2 (n * values + 1) (the positive ones are compared: with
    # duplicate positions, pcnm() leaves some others out), and (for mite)
    # its unit eigenvectors.
    if (!is.null(k$pcnm)) {
      all <- dbmem(k$space, threshold = k$threshold, autocor = 'all', cpus = 1)
      pv  <- 8 * k$t^2 * (n * unname(attr(all, 'values')) + 1)
      np  <- sum(k$pcnm$values > 1e-8 * max(k$pcnm$values))
      expect_true(np > 0 && all(pv[seq_len(np)] > 0) && !(pv[[np + 1]] > 1e-8 * max(pv)), info = cs)
      expect_equal(pv[seq_len(np)], k$pcnm$values[seq_len(np)], tolerance = 1e-12, scale = max(pv), info = cs)
      if (length(k$pcnm$values) == n - 1)
        expect_equal(pv, k$pcnm$values, tolerance = 1e-12, scale = max(pv), info = cs)
      expect_equal(k$pcnm$threshold, k$t, info = cs)
      if (!is.null(k$pcnm$vectors)) {
        expect_identical(ncol(k$pcnm$vectors), np, info = cs)
        expect_true(
          mem_diff(all[, seq_len(np)] / sqrt(n), k$pcnm$vectors, pv[seq_len(np)]) < 1e-10,
          info = cs )
      }
    }
  }



  # Independent checks: the threshold is the MST's longest edge; the MEMs are
  # orthogonal, centred eigenvectors of the doubly centred weights; and their
  # Moran's I is that of moran_i() with the weights as given. ====

  set.seed(1)
  pts <- data.frame(east = runif(60, 0, 10), north = runif(60, 0, 5), row.names = paste0('P', 1:60))
  d   <- dist(pts)
  res <- dbmem(pts, autocor = 'all', cpus = 1)
  expect_true(all(diff(attr(res, 'values')) <= 0))

  # A larger set, against R's eigen() (BLAS-dependent). Its
  # closest eigenvalues are 1.8e-5 apart, so eigenvectors from two correct
  # solvers can differ by about 1e-9 there: the MEMs are checked by their
  # residuals and orthogonality instead, and the eigenvalues (which are
  # well-conditioned) against eigen()'s.
  set.seed(2)
  xy <- matrix(runif(600), ncol = 2)



  # The forms of `space`, and `data`. ====

  r_d <- dbmem(d, cpus = 1)


  # Duplicates, collinear points, and small n. ====


  # An equilateral triangle: every pair a neighbour, at the same distance, so
  # both eigenvalues are equal, and negative.
  tri <- data.frame(x = c(0, 1, 0.5), y = c(0, 0, sqrt(3) / 2))
  rt  <- dbmem(tri, autocor = 'all', cpus = 1)
  expect_identical(dim(rt), c(3L, 2L))
  expect_equal(attr(rt, 'values')[[1]], attr(rt, 'values')[[2]])
  expect_true(all(attr(rt, 'values') < 0))



  # Results are identical for any `cpus`. ====

  set.seed(3)
  big <- matrix(runif(2 * 250), ncol = 2)
  cpus <- c(1, 2, 3, 4, 8)
  for (a in c('positive', 'all')) {
    ref <- dbmem(big, autocor = a, cpus = 1)
    for (cp in cpus[-1])
      expect_identical(dbmem(big, autocor = a, cpus = cp), ref, info = paste(a, cp))
  }



  # Printing and plotting. ====

  out <- capture.output(print(r_d))
  expect_true(any(grepl("Moran's Eigenvector Maps", out, fixed = TRUE)))
  expect_true(any(grepl('60 samples', out, fixed = TRUE)))
  expect_true(any(grepl('Threshold:', out, fixed = TRUE)))
  expect_identical(capture.output(r_d), out)

  pdf(NULL)
  dev.off()


  # Invalid arguments. ====

  expect_error(dbmem(d, autocor = 'up'), '`autocor` must be')
  expect_error(dbmem(d, threshold = c(1, 2)), '`threshold` must be a positive number')
  expect_error(dbmem(d, threshold = NA), '`threshold` must be a positive number')
  expect_error(dbmem(d, threshold = Inf), '`threshold` must be a positive number')
  expect_error(dbmem(c('east', 'up'), pts), 'not in `data`')
  expect_error(dbmem(c('east', 'north')), '`data` is not given')
  expect_error(dbmem(data.frame(x = c(1, NA, 3))), class = 'mieco_na_error')
  expect_error(dbmem(d, cpus = 0))



  # Regular grids and a line (tied distances, equal eigenvalues): the MEMs
  # are centred and orthogonal, with squared norm n.
  for (g in list(expand.grid(x = 1:3, y = 1:3), expand.grid(x = 1:4, y = 1:2), data.frame(x = 1:5, y = 0))) {
    rg <- suppressWarnings(dbmem(g, autocor = 'all', cpus = 1))
    expect_true(all(is.finite(rg)))
    v  <- unclass(rg); attributes(v) <- list(dim = dim(rg))
    expect_equal(crossprod(v), diag(nrow(g), ncol(v)), tolerance = 1e-10)
    expect_true(max(abs(colSums(v))) < 1e-10)
  }


  # The result as mieco records it; its rows are named by sample. ====

  inf <- attr(r_d, '.mieco')
  expect_identical(inf$fn, 'dbmem')
  expect_identical(inf$plots, c('bar', 'map'))
  expect_identical(eval(formals(plot_mieco_dbmem)$type), c('bar', 'map'))
  expect_identical(rownames(dbmem(pts, cpus = 1)), rownames(pts))
  r_t <- dbmem(d, threshold = 3, cpus = 1)
  expect_identical(attr(r_t, '.mieco')$history[[1]]$args, list(threshold = 3))
  pdf(NULL)
  expect_identical(plot_map(r_d, pts, mems = 1:2), r_d)

#})
