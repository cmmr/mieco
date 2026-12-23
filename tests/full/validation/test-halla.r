# (Validation tier. The build tier's tests/full/build/test-halla.r has the rest.)

# halla() against HAllA 0.8.40 itself (MIT) and SciPy 1.18.1's linkage()
# (BSD-3), from data-raw/expected/halla.py: on HAllA's own synthetic data,
# zero-inflated taxa and clinical variables with NAs, across fnr,
# rank_by, gini_tolerance, the four linkages, alpha, max_freq and Pearson.

f   <- readRDS(file.path('..', 'expected', 'halla.rds'))
inp <- f$inputs

ids <- function (v, m) ifelse(v < m, -(v + 1), v - m + 1)


#--------------------------------------------------
# Every run: the pairs' similarities, p- and q-values,
# the rejects, the features kept, both trees and the
# blocks (members, in tree order, and ranks).
#--------------------------------------------------
for (rn in names(f$runs)) {
  run <- f$runs[[rn]]
  x   <- inp[[paste0(run$x, '_x')]]
  y   <- inp[[paste0(run$y, '_y')]]
  res <- do.call(halla, c(list(x, y, norm = 'none', cpus = 2L), run$args))
  a   <- attr(res, 'associations')
  e   <- run$assoc

  expect_identical(attr(res, 'x_features'), run$kept$x, info = rn)
  expect_identical(attr(res, 'y_features'), run$kept$y, info = rn)
  expect_identical(a$x, run$kept$x[e$i], info = rn)
  expect_identical(a$y, run$kept$y[e$j], info = rn)
  expect_equal(a$association, e$similarity, tolerance = 1e-12, info = rn)
  expect_equal(a$p_value, e$p_value, tolerance = 1e-10, info = rn)
  expect_equal(a$p_adjusted, e$q_value, tolerance = 1e-10, info = rn)
  expect_identical(a$reject, e$reject, info = rn)

  for (s in c('x', 'y')) {
    h <- attr(res, paste0(s, '_tree'))
    Z <- run[[paste0(s, 'link')]]
    m <- length(h$labels)
    expect_identical(h$merge, cbind(as.integer(ids(Z[, 1], m)), as.integer(ids(Z[, 2], m))), info = paste(rn, s))
    expect_equal(h$height, Z[, 3], tolerance = 1e-12, info = paste(rn, s))
  }

  expect_identical(nrow(res), nrow(run$blocks), info = rn)
  expect_identical(unname(res$x_features), run$blocks$x, info = rn)
  expect_identical(unname(res$y_features), run$blocks$y, info = rn)
  expect_equal(res[[if (identical(run$args$rank_by, 'average')) 'mean_q' else 'best_q']],
               run$blocks$q, tolerance = 1e-10, info = rn)
}

# The relative abundances that halla() takes by default are those HAllA
# was given.
a <- halla(inp$counts, inp$taxa_y)
b <- halla(inp$taxa_x, inp$taxa_y, norm = 'none')
expect_identical(as.data.frame(a), as.data.frame(b))
expect_identical(as.data.frame(a, part = 'associations'), as.data.frame(b, part = 'associations'))


#--------------------------------------------------
# SciPy's linkage() of distances with many exact ties
# (and all tied), each method; R's hclust() heights
# without ties.
#--------------------------------------------------
for (case in names(f$ties$d)) for (mth in names(f$ties$link[[case]])) {
  Z <- .Call(mieco:::C_halla_linkage, list(f$ties$d[[case]]), mieco:::HALLA_LINKAGES[[mth]], 1L)[[1]]
  E <- f$ties$link[[case]][[mth]]
  expect_identical(unname(Z[, c(1, 2, 4)]), unname(E[, c(1, 2, 4)] + 0), info = paste(case, mth))
  expect_identical(unname(Z[, 3]), unname(E[, 3]), info = paste(case, mth))
}
set.seed(7)
for (m in c(2, 3, 17, 60)) {
  dd <- dist(matrix(rnorm(m * 3), m))
  for (mth in c('average', 'complete', 'single', 'mcquitty')) {
    code <- mieco:::HALLA_LINKAGES[[if (mth == 'mcquitty') 'weighted' else mth]]
    Z <- .Call(mieco:::C_halla_linkage, list(as.vector(dd)), code, 1L)[[1]]
    expect_equal(sort(Z[, 3]), sort(hclust(dd, mth)$height), tolerance = 1e-13, info = paste(m, mth))
  }
}


#--------------------------------------------------
# The block search against a plain port of HAllA's
# recursion, on many random reject matrices and trees.
#--------------------------------------------------
halla_ref <- function (R, Zx, Zy, fnr, gini) {
  p <- nrow(R); q <- ncol(R)
  pre <- function (Z, nd, m) if (nd < m) as.integer(nd + 1L) else c(pre(Z, Z[nd - m + 1L, 1], m), pre(Z, Z[nd - m + 1L, 2], m))
  kids <- function (Z, nd, m) if (nd < m) NULL else list(Z[nd - m + 1L, 1], Z[nd - m + 1L, 2])
  g1 <- function (b) { pt <- sum(b) / length(b); pf <- 1 - pt; 1 - pt^2 - pf^2 }
  g2 <- function (a, b) { t <- length(a) + length(b); 0 + length(a) / t * g1(a) + length(b) / t * g1(b) }
  out <- list()
  rec <- function (xn, yn) {
    xf <- pre(Zx, xn, p); yf <- pre(Zy, yn, q)
    blk <- R[xf, yf, drop = FALSE]
    if (sum(blk) / length(blk) >= 1 - fnr) { out[[length(out) + 1L]] <<- list(xf, yf); return (invisible()) }
    xk <- kids(Zx, xn, p); yk <- kids(Zy, yn, q)
    if (is.null(xk) && is.null(yk)) return (invisible())
    if (is.null(xk))      { xb <- list(xn); yb <- yk }
    else if (is.null(yk)) { xb <- xk; yb <- list(yn) }
    else {
      s1 <- g2(R[pre(Zx, xk[[1]], p), yf], R[pre(Zx, xk[[2]], p), yf])
      s2 <- g2(R[xf, pre(Zy, yk[[1]], q)], R[xf, pre(Zy, yk[[2]], q)])
      if (gini > 0 && abs(s1 - s2) < gini && length(xf) * length(yf) > 25) {
        if (length(xf) > length(yf)) { xb <- xk; yb <- list(yn) } else { xb <- list(xn); yb <- yk }
      }
      else if (s1 < s2) { xb <- xk; yb <- list(yn) } else { xb <- list(xn); yb <- yk }
    }
    for (a in xb) for (b in yb) rec(a, b)
  }
  rec(2L * p - 2L, 2L * q - 2L)
  out
}
blocks_c <- function (R, Zx, Zy, fnr, gini) {
  tx <- mieco:::halla_tree(Zx, as.character(seq_len(nrow(R))), 'average', 'spearman')
  ty <- mieco:::halla_tree(Zy, as.character(seq_len(ncol(R))), 'average', 'spearman')
  rm <- matrix(as.integer(R), nrow(R))[tx$order, ty$order, drop = FALSE]
  bl <- .Call(mieco:::C_halla_blocks, rm, tx$left, tx$right, tx$lo, tx$hi, tx$root,
              ty$left, ty$right, ty$lo, ty$hi, ty$root, fnr, gini)
  lapply(seq_len(nrow(bl)), function (k) list(
    tx$order[(tx$lo[bl[k, 1] + 1L] + 1L):tx$hi[bl[k, 1] + 1L]],
    ty$order[(ty$lo[bl[k, 2] + 1L] + 1L):ty$hi[bl[k, 2] + 1L]] ))
}
# Trees from distances with ties (integers), by every method.
link <- function (m, mth) .Call(mieco:::C_halla_linkage, list(as.numeric(sample(1:3, m * (m - 1) / 2, TRUE))), mth, 1L)[[1]]

set.seed(8)
for (it in 1:60) {
  p  <- sample(2:16, 1); q <- sample(2:16, 1)
  # Blocky: a few dense rectangles in noise.
  R  <- matrix(runif(p * q) < runif(1, 0, 0.3), p, q)
  for (k in 1:2) R[sample(p, sample(1:p, 1)), sample(q, sample(1:q, 1))] <- runif(1) < 0.8
  Zx <- link(p, sample(c(0L, 1L, 2L, 6L), 1)); Zy <- link(q, sample(c(0L, 1L, 2L, 6L), 1))
  fnr  <- sample(c(0, 0.1, 0.2, 0.5), 1)
  gini <- sample(c(0, 0.02, 0.1), 1)
  expect_identical(blocks_c(R, Zx, Zy, fnr, gini), halla_ref(R, Zx, Zy, fnr, gini),
                   info = paste(it, p, q, fnr, gini))
}


#--------------------------------------------------
# The same for any cpus, on tables big enough for the
# clusterings to run in parallel too.
#--------------------------------------------------
set.seed(9)
nb <- 60
bx <- matrix(rpois(nb * 1100, 3), nb, 1100, dimnames = list(paste0('S', 1:nb), paste0('X', 1:1100)))
by <- matrix(rnorm(nb * 1000), nb, 1000, dimnames = list(rownames(bx), paste0('Y', 1:1000)))
by[, 1:20] <- by[, 1:20] + bx[, 1:20] / 2
r1 <- halla(bx, by, cpus = 1L)
expect_true(nrow(r1) > 0)
for (cp in c(2L, 4L)) expect_identical(halla(bx, by, cpus = cp), r1, info = cp)
by[sample(length(by), 5000)] <- NA
r1 <- halla(bx[, 1:200], by[, 1:300], cpus = 1L)
for (cp in c(2L, 4L)) expect_identical(halla(bx[, 1:200], by[, 1:300], cpus = cp), r1, info = cp)
