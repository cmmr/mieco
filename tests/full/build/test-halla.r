# halla(): HAllA's blocks of associated features. The build tier: argument
# checks, the result contract, edge cases, the block search against a
# plain port of HAllA's recursion, SciPy's linkage on a small case with
# ties, and cpus. Parity with HAllA itself is in the validation tier.

# Two latent factors: T01-T04 and M1-M3 follow f1, T05-T08 and M4-M6
# follow f2 (M4-M6 negatively); the rest is noise. x is used as given
# (norm = 'none') where the blocks are checked: relative abundances would
# add the associations that closure makes.
set.seed(1)
n   <- 30
f1  <- rnorm(n); f2 <- rnorm(n)
tx  <- cbind(
  sapply(1:4, function (i) exp(2 + f1 + rnorm(n, sd = 0.3))),
  sapply(1:4, function (i) exp(2 + f2 + rnorm(n, sd = 0.3))),
  sapply(1:3, function (i) exp(rnorm(n))) )
dimnames(tx) <- list(sprintf('S%02d', 1:n), sprintf('T%02d', 1:11))
ty <- cbind(
  sapply(1:3, function (i) f1 + rnorm(n, sd = 0.4)),
  sapply(1:3, function (i) -f2 + rnorm(n, sd = 0.4)),
  sapply(1:2, function (i) rnorm(n)) )
dimnames(ty) <- list(rownames(tx), sprintf('M%d', 1:8))


#--------------------------------------------------
# The result.
#--------------------------------------------------
res <- halla(tx, ty, norm = 'none', cpus = 1L)
expect_identical(class(res), c('mieco', 'data.frame'))
expect_identical(attr(res, '.mieco')$kind, 'halla')
expect_identical(attr(res, '.mieco')$fn, 'halla')
expect_identical(attr(res, '.mieco')$plots, 'heatmap')
expect_null(attr(res, '.mieco')$norm)
expect_identical(attr(halla(tx, ty, cpus = 1L), '.mieco')$norm, 'percent')
expect_identical(names(res), c('block', 'x_features', 'y_features', 'n_x', 'n_y', 'best_q',
                               'fraction_significant', 'mean_association'))
expect_identical(nrow(res), 2L)
expect_identical(res$block, 1:2)
expect_true(setequal(lapply(res$x_features, sort), list(sprintf('T%02d', 1:4), sprintf('T%02d', 5:8))))
expect_identical(res$n_x, lengths(res$x_features))
expect_identical(res$n_y, lengths(res$y_features))
expect_true(all(res$fraction_significant >= 0.8))
expect_true(all(diff(res$best_q) >= 0))
# One positive block (f1) and one negative (f2).
expect_identical(sort(sign(res$mean_association)), c(-1, 1))

a <- attr(res, 'associations')
expect_true(is_mieco(a, 'cross_assoc'))
expect_identical(nrow(a), 11L * 8L)
expect_identical(a$x, rep(colnames(tx), each = 8))
expect_identical(a$p_adjusted, p.adjust(a$p_value, 'BH'))
expect_identical(a$reject, a$p_adjusted <= 0.05)
# The pairs are cross_assoc()'s.
ca <- cross_assoc(tx, ty, norm = 'none', cpus = 1L)
expect_identical(a$association, ca$association)
expect_identical(a$p_value, ca$p_value)
# Each block's columns, from the pairs.
qm <- as.matrix(a, 'p_adjusted'); rm <- as.matrix(a); rj <- as.matrix(a, 'reject')
for (k in seq_len(nrow(res))) {
  xf <- res$x_features[[k]]; yf <- res$y_features[[k]]
  expect_identical(res$best_q[[k]], min(qm[xf, yf]))
  expect_identical(res$fraction_significant[[k]], mean(rj[xf, yf]))
  expect_identical(res$mean_association[[k]], mean(rm[xf, yf]))
}

for (s in c('x', 'y')) {
  h <- attr(res, paste0(s, '_tree'))
  expect_identical(class(h), 'hclust')
  expect_identical(h$labels, attr(res, paste0(s, '_features')))
  expect_identical(sort(h$order), seq_along(h$labels))
  expect_true(all(diff(h$height) >= 0))
  expect_identical(h$method, 'average')
  # Each block's features are consecutive in its tree's order.
  for (k in seq_len(nrow(res))) {
    pos <- match(res[[paste0(s, '_features')]][[k]], h$labels[h$order])
    expect_identical(pos, seq(pos[[1]], length.out = length(pos)))
  }
}
expect_identical(attr(res, 'method'), 'spearman')
expect_identical(attr(res, 'alpha'), 0.05)
expect_identical(attr(res, 'p_adjust'), 'BH')
expect_identical(attr(res, 'fnr'), 0.2)
expect_identical(attr(res, 'rank_by'), 'best')
expect_identical(attr(res, 'linkage'), 'average')
expect_identical(attr(res, 'n_samples'), 30L)
expect_identical(attr(res, 'x_dropped'), character(0))

# as.data.frame() parts.
expect_identical(result_parts(res), c('blocks', 'members', 'associations'))
d <- as.data.frame(res)
expect_identical(d$x_features, vapply(res$x_features, paste, '', collapse = '; '))
expect_null(attr(d, 'associations'))
m <- as.data.frame(res, part = 'members')
expect_identical(names(m), c('block', 'table', 'feature'))
expect_identical(nrow(m), sum(res$n_x + res$n_y))
expect_identical(m$feature[m$block == 2 & m$table == 'y'], res$y_features[[2]])
expect_identical(names(as.data.frame(res, part = 'associations')),
                 c('x', 'y', 'association', 'statistic', 'p_value', 'p_adjusted', 'reject'))

# print() and methods_text().
out <- utils::capture.output(print(res))
expect_true(any(grepl('HAllA \\(Spearman Correlation\\): 2 blocks of 11 x 8 features, 30 samples', out)))
expect_true(any(grepl('pairs with BH-adjusted p <= 0.05; blocks with at least 80%', out)))
expect_true(any(grepl('+ 1 more', out, fixed = TRUE)))
mt <- paste(methods_text(res), collapse = ' ')
expect_true(grepl('hierarchical all-against-all association testing (HAllA)', mt, fixed = TRUE))
expect_true(grepl('Ghazi', mt))
expect_null(mieco:::halla_label(data.frame()))
expect_identical(mieco:::halla_details(data.frame()), character(0))

# rank_by = 'average'; options recorded.
r2 <- halla(tx, ty, rank_by = 'average', linkage = 'complete', fnr = 0, cpus = 1L)
expect_true('mean_q' %in% names(r2))
expect_true(all(diff(r2$mean_q) >= 0))
expect_true(all(r2$fraction_significant == 1))
expect_identical(attr(attr(r2, 'x_tree'), 'class'), 'hclust')
expect_identical(attr(r2, 'x_tree')$method, 'complete')


#--------------------------------------------------
# Argument checks.
#--------------------------------------------------
expect_error(halla(tx, ty, method = 'kendall'), "`method` must be 'spearman' or 'pearson'")
expect_error(halla(tx, ty, fnr = 1), '`fnr` must be')
expect_error(halla(tx, ty, fnr = -0.1), '`fnr` must be')
expect_error(halla(tx, ty, gini_tolerance = -1), '`gini_tolerance` must be')
expect_error(halla(tx, ty, max_freq = 0), '`max_freq` must be')
expect_error(halla(tx, ty, alpha = 0), '`alpha` must be')
expect_error(halla(tx, ty, rank_by = 'mean'), "`rank_by` must be 'best' or 'average'")
expect_error(halla(tx, ty, linkage = 'ward'), "`linkage` must be 'average', 'complete', 'single', or 'weighted'")
expect_error(halla(tx, ty, data = 1:3), '`data` must be a data frame')
expect_error(halla(tx, ty, p_adjust = 'nope'), 'p_adjust')
expect_error(halla(tx[1:2, ], ty[1:2, ]), 'at least 3 samples')
# Samples are matched by name.
expect_error(halla(tx, `rownames<-`(ty, paste0('Z', 1:n))), class = 'mieco_input_error')
# Nothing left after max_freq.
expect_error(halla(tx, cbind(a = rep(1, n), b = rep(2, n))), 'No feature of `y` is left: each is constant')
expect_error(halla(tx * 0 + 1, ty, norm = 'none'), 'No feature of `x` is left')
z <- tx; z[] <- 0; z[1, ] <- 1
expect_error(halla(z, ty, norm = 'none', max_freq = 0.9), 'at least 90% of the samples')


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------
# Constant and mostly-constant features are left out (max_freq).
tc <- cbind(tx, Const = 5L, Rare = c(rep(0L, n - 2), 3L, 4L))
r3 <- halla(tc, ty, norm = 'none', max_freq = 0.9, cpus = 1L)
expect_identical(attr(r3, 'x_dropped'), c('Const', 'Rare'))
expect_true(any(grepl('Left out \\(max_freq\\): 2 of x features', utils::capture.output(print(r3)))))
r3 <- halla(tc, ty, norm = 'none', cpus = 1L)
expect_identical(attr(r3, 'x_dropped'), 'Const')
r3 <- halla(tc, cbind(ty, C1 = 1, C2 = 2), norm = 'none', cpus = 1L)
expect_identical(attr(r3, 'y_dropped'), c('C1', 'C2'))
expect_true(any(grepl('Left out \\(max_freq\\): 1 of x and 2 of y features', utils::capture.output(print(r3)))))

# One feature in a table: no tree, still blocks.
r4 <- halla(tx, ty[, 1, drop = FALSE], cpus = 1L)
expect_null(attr(r4, 'y_tree'))
expect_true(nrow(r4) >= 1L)
expect_true(all(lengths(r4$y_features) == 1L))
grDevices::pdf(NULL)
expect_silent(plot(r4))
grDevices::dev.off()
r4 <- halla(tx, ty[, 1, drop = FALSE], norm = 'none', cpus = 1L)
expect_identical(nrow(r4), 1L)
expect_true(any(grepl(': 1 block of 11 x 1 features', utils::capture.output(print(r4)))))
r4 <- halla(tx[, 1, drop = FALSE], ty, norm = 'none', cpus = 1L)
expect_null(attr(r4, 'x_tree'))
grDevices::pdf(NULL)
expect_silent(plot(r4))
grDevices::dev.off()

# y as columns of `data`; y_norm.
dat <- as.data.frame(ty)
ra <- halla(tx, c('M1', 'M4'), data = dat, cpus = 1L)
rb <- halla(tx, ty[, c('M1', 'M4')], cpus = 1L)
expect_identical(as.data.frame(ra), as.data.frame(rb))
expect_identical(as.data.frame(ra, part = 'associations'), as.data.frame(rb, part = 'associations'))
r5 <- halla(tx, tx[, 1:6], y_norm = 'percent', cpus = 1L)
expect_true(nrow(r5) >= 1L)

# NAs in y: pairwise complete samples, in the pairs and in y's tree; a pair
# with too few samples, or constant over them, is 0 with p = 1.
yn <- ty
yn[c(2, 5, 9), 'M2'] <- NA
yn[, 'M7'] <- c(rep(1, 26), NA, NA, 2, 3)
yn[, 'M8'] <- c(rnorm(2), rep(NA, n - 2))
r6 <- suppressWarnings(halla(tx, yn, cpus = 1L))
a6 <- attr(r6, 'associations')
expect_true('n' %in% names(a6))
expect_identical(unique(a6$n[a6$y == 'M2']), 27L)
expect_error(halla(tx, yn, y_norm = 'percent'), 'must not contain NAs when `y_norm`')
expect_true(all(a6$association[a6$y == 'M8'] == 0 & a6$p_value[a6$y == 'M8'] == 1))
expect_true(all(a6$statistic[a6$y == 'M8'] == 0))
ok <- !is.na(yn[, 'M2'])
expect_equal(a6$association[a6$x == 'T01' & a6$y == 'M2'],
             cor(rank((tx[, 1] / rowSums(tx))[ok]), rank(yn[ok, 'M2'])), tolerance = 1e-12)
# y's tree from pairwise correlations: 1 - |r| on the shared samples.
dy <- .Call(mieco:::C_halla_pairwise, yn, 1L, 3L, 1L)
ok <- !is.na(yn[, 'M1']) & !is.na(yn[, 'M2'])
expect_equal(dy[[1]], cor(rank(yn[ok, 'M1']), rank(yn[ok, 'M2'])), tolerance = 1e-12)
dp <- .Call(mieco:::C_halla_pairwise, yn, 0L, 3L, 1L)
expect_equal(dp[[1]], cor(yn[ok, 'M1'], yn[ok, 'M2']), tolerance = 1e-12)
# M7 and M8 (the last pair) share only samples 1 and 2: too few.
expect_true(is.nan(dp[[28]]) && is.nan(dy[[28]]))

# No significant pair: no blocks; print and plot say so.
set.seed(2)
r7 <- halla(tx, matrix(rnorm(n * 3), n, dimnames = list(rownames(tx), c('a', 'b', 'c'))), cpus = 1L)
expect_identical(nrow(r7), 0L)
expect_true(any(grepl('No densely associated blocks', utils::capture.output(print(r7)))))
expect_identical(nrow(as.data.frame(r7, part = 'members')), 0L)


#--------------------------------------------------
# The hallagram.
#--------------------------------------------------
seed <- .Random.seed
grDevices::pdf(NULL)
op <- par(no.readonly = TRUE)
expect_identical(plot(res), res)
expect_identical(plot_heatmap(res, n_blocks = 1, mask = TRUE, dots = FALSE, key = FALSE), res)
# Lower blocks partly shown get a dotted outline (rank 1 shows T01-T04).
expect_silent(plot(r2, n_blocks = 1))
expect_silent(plot(r7))
# Blocks ranked below n_blocks: in grey where all their features are
# shown, dotted where only some are, left out where none are.
r8 <- res[c(1, 1, 1, 2), ]
r8$block <- 1:4
r8$x_features[[2]] <- res$x_features[[1]][1:2]
r8$x_features[[3]] <- c(res$x_features[[1]][[1]], res$x_features[[2]][[1]])
expect_silent(plot(r8, n_blocks = 1))
np <- par(no.readonly = TRUE)
keep <- setdiff(names(op), c('usr', 'xaxp', 'yaxp'))   # set by each new plot
expect_identical(np[keep], op[keep])
expect_error(plot(res, n_blocks = 0), '`n_blocks` must be a number of at least 1')
expect_error(plot(res, mask = NA), '`mask` must be TRUE or FALSE')
expect_error(plot(res, dots = 'yes'), '`dots` must be TRUE or FALSE')
grDevices::dev.off()
expect_identical(.Random.seed, seed)


#--------------------------------------------------
# The block search, against a plain port of HAllA's
# compare_and_find_dense_block() (recursion, no prefix sums,
# no pruning of empty blocks).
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
link <- function (m) .Call(mieco:::C_halla_linkage, list(as.vector(dist(matrix(rnorm(m * 2), m)))), 2L, 1L)[[1]]

set.seed(3)
for (it in 1:6) {
  p  <- sample(4:9, 1); q <- sample(4:9, 1)
  R  <- matrix(runif(p * q) < c(0.2, 0.5, 0.8)[it %% 3 + 1], p, q)
  Zx <- link(p); Zy <- link(q)
  for (fnr in c(0, 0.2)) for (gini in c(0, 0.02, 0.5))
    expect_identical(blocks_c(R, Zx, Zy, fnr, gini), halla_ref(R, Zx, Zy, fnr, gini),
                     info = paste(it, fnr, gini))
}
# A full block is found at the root; a checkerboard splits to single cells.
Zx <- link(4); Zy <- link(5)
expect_identical(blocks_c(matrix(TRUE, 4, 5), Zx, Zy, 0.2, 0.02), list(list(Zx_o <- mieco:::halla_tree(Zx, letters[1:4], 'average', 'spearman')$order, mieco:::halla_tree(Zy, letters[1:5], 'average', 'spearman')$order)))
cb <- outer(1:4, 1:5, function (i, j) (i + j) %% 2 == 0)
b  <- blocks_c(cb, Zx, Zy, 0, 0)
expect_identical(length(b), sum(cb))
expect_true(all(vapply(b, function (k) length(k[[1]]) == 1 && length(k[[2]]) == 1, TRUE)))
expect_identical(blocks_c(matrix(FALSE, 4, 5), Zx, Zy, 0.2, 0.02), list())
# More blocks than the first allocation (64).
cb <- outer(1:12, 1:12, function (i, j) (i + j) %% 2 == 0)
expect_identical(length(blocks_c(cb, link(12), link(12), 0, 0)), 72L)
# The size rule of gini_tolerance: above 25 pairs the larger side splits.
set.seed(4)
R  <- matrix(runif(8 * 4) < 0.5, 8, 4)
Zx <- link(8); Zy <- link(4)
expect_identical(blocks_c(R, Zx, Zy, 0.2, 1), halla_ref(R, Zx, Zy, 0.2, 1))


#--------------------------------------------------
# The linkage: SciPy's merge order on tied distances (8
# points, distances 1 or 2: SciPy 1.18.1's linkage() of
# data-raw/expected/halla.py's first case), and R's hclust()
# heights without ties.
#--------------------------------------------------
ties <- readRDS(file.path('..', 'expected', 'halla.rds'))$ties
d8   <- ties$d[[1]]
expect_identical(length(d8), 28L)
for (mth in c('average', 'complete', 'single', 'weighted')) {
  Z <- .Call(mieco:::C_halla_linkage, list(d8), mieco:::HALLA_LINKAGES[[mth]], 1L)[[1]]
  expect_identical(unname(Z), unname(ties$link[[1]][[mth]] + 0), info = mth)
}
set.seed(5)
dd <- dist(matrix(rnorm(40), 20))
for (mth in c('average', 'complete', 'single')) {
  Z <- .Call(mieco:::C_halla_linkage, list(as.vector(dd)), mieco:::HALLA_LINKAGES[[mth]], 1L)[[1]]
  expect_equal(sort(Z[, 3]), sort(hclust(dd, mth)$height), tolerance = 1e-14, info = mth)
}
Z <- .Call(mieco:::C_halla_linkage, list(as.vector(dd)), 6L, 1L)[[1]]
expect_equal(sort(Z[, 3]), sort(hclust(dd, 'mcquitty')$height), tolerance = 1e-14)


#--------------------------------------------------
# The same for any cpus (threads start at 100 tasks).
#--------------------------------------------------
set.seed(6)
nb <- 120
bx <- matrix(rpois(nb * 110, 4), nb, 110, dimnames = list(paste0('S', 1:nb), paste0('X', 1:110)))
by <- matrix(rnorm(nb * 60), nb, 60, dimnames = list(rownames(bx), paste0('Y', 1:60)))
by[, 1:5] <- by[, 1:5] + bx[, 1]
by[sample(length(by), 200)] <- NA
expect_identical(halla(bx, by, cpus = 1L), halla(bx, by, cpus = 2L))
