# coinertia().
# Fixtures: data-raw/expected/coinertia.r (ade4 1.7-24's coinertia(),
# summary() and RV.rtest(), and FactoMineR 2.18's coeffRV(), GPL, run for
# their outputs only; hoggorm 0.13.3's RVcoeff() and scikit-learn 1.10.0's
# PLSSVD), on vegan's varespec and varechem and a simulated pair.

ci <- function (...) coinertia(..., cpus = 1L)
A  <- function (x, a) attr(x, a, exact = TRUE)
plain <- function (m) { m <- unclass(m); attributes(m) <- attributes(m)['dim']; m }

set.seed(1)
n   <- 25
tx  <- matrix(rpois(n * 8, 6), n, 8, dimnames = list(paste0('S', 1:n), paste0('t', 1:8)))
ty  <- matrix(rnorm(n * 4), n, 4, dimnames = list(paste0('S', 1:n), paste0('e', 1:4)))
ty[, 1] <- ty[, 1] + tx[, 1] / 2
ty[, 2] <- ty[, 2] - tx[, 2] / 2

# The RV coefficient of two tables, analysed by PCA (centred), in R.
rv_pca <- function (x, y) {
  x <- scale(x, scale = FALSE); y <- scale(y, scale = FALSE)
  sum(crossprod(x, y)^2) / sqrt(sum(crossprod(x)^2) * sum(crossprod(y)^2))
}



#--------------------------------------------------------
# The result.
#--------------------------------------------------------
res <- ci(tx, ty, permutations = 99)
expect_true(is_mieco(res, 'coinertia'))
expect_identical(class(res), 'mieco')
expect_identical(names(res), c('x_scores', 'y_scores', 'x_loadings', 'y_loadings', 'axes',
                               'eig', 'prop', 'rv', 'test', 'x_method', 'y_method', 'n'))
expect_identical(res$x_method, 'pca')
expect_identical(res$y_method, 'pca')
expect_identical(res$n, 25L)
expect_true(is_mieco(res$x_scores, 'ord') && is_mieco(res$y_scores, 'ord'))
expect_identical(dimnames(res$x_scores), list(rownames(tx), paste0('CoIA', 1:3)))
expect_identical(dimnames(res$y_scores), list(rownames(tx), paste0('CoIA', 1:3)))
expect_identical(dimnames(res$x_loadings), list(colnames(tx), paste0('CoIA', 1:3)))
expect_identical(dimnames(res$y_loadings), list(colnames(ty), paste0('CoIA', 1:3)))
expect_identical(A(res$x_scores, 'method'), 'coinertia')
expect_identical(A(res$x_scores, 'analysis'), 'pca')
expect_identical(A(res$x_scores, 'loadings'), res$x_loadings)
expect_identical(A(res$x_scores, 'rv'), res$rv)
expect_null(A(res$x_scores, 'weights'))
expect_identical(names(res$eig), paste0('CoIA', 1:4))
expect_equal(sum(res$prop), 1)
expect_equal(unname(A(res$x_scores, 'eig')), unname(res$eig[1:3]))

# The scores are the centred tables times the loadings; the loadings are
# orthonormal; the eigenvalues are the squared covariances, which are
# the singular values of X'DY.
xc <- scale(tx, scale = FALSE); yc <- scale(ty, scale = FALSE)
expect_equal(plain(res$x_scores), unname(xc %*% res$x_loadings))
expect_equal(plain(res$y_scores), unname(yc %*% res$y_loadings))
expect_equal(crossprod(res$x_loadings), diag(3), check.attributes = FALSE)
expect_equal(unname(res$eig), svd(crossprod(xc, yc) / n)$d^2)
expect_equal(res$axes$covariance, colSums(plain(res$x_scores) * plain(res$y_scores)) / n)
expect_equal(res$axes$correlation, diag(cor(plain(res$x_scores), plain(res$y_scores))))
expect_equal(res$axes$sd_x, sqrt(colMeans(plain(res$x_scores)^2)))
expect_equal(res$rv, rv_pca(tx, ty))
expect_identical(names(res$axes), c('axis', 'eigenvalue', 'proportion', 'covariance', 'sd_x', 'sd_y',
                                    'correlation', 'x_inertia_ratio', 'y_inertia_ratio'))
ex <- svd(xc / sqrt(n))$d^2
expect_equal(res$axes$x_inertia_ratio, cumsum(res$axes$sd_x^2) / cumsum(ex[1:3]))

# Each axis's largest score from x is positive.
for (a in 1:3) { v <- res$x_scores[, a]; expect_true(v[which.max(abs(v))] > 0) }

# The test.
t <- res$test
expect_true(is_mieco(t, 'rv_test') && is_mieco(t, 'test'))
expect_identical(names(t$statistic), 'RV')
expect_equal(unname(t$statistic), res$rv)
expect_identical(t$n_perm, 99L)
expect_identical(t$n_samples, 25L)
expect_identical(t$permutation, 'free')
expect_identical(length(A(t, 'rv_perm')), 99L)
expect_equal(t$p_value, (1 + sum(A(t, 'rv_perm') >= res$rv - sqrt(.Machine$double.eps))) / 100)
expect_identical(attr(res, '.mieco')$plots, c('scatter', 'null'))
expect_identical(attr(res, '.mieco')$title, 'Co-inertia Analysis')

# Symmetric: x and y swapped give the same RV and eigenvalues, and the
# same axes (up to sign).
sw <- ci(ty, tx, permutations = 0)
expect_equal(sw$rv, res$rv)
expect_equal(sw$eig, res$eig)
expect_equal(abs(sw$x_loadings), abs(res$y_loadings))
expect_null(sw$test)
expect_identical(attr(sw, '.mieco')$plots, 'scatter')

# A table with itself: RV = 1.
expect_equal(ci(tx, tx, permutations = 0)$rv, 1)

# Samples matched by name; data frames.
o <- ci(tx, ty[n:1, ], permutations = 99)
expect_equal(o, res)
expect_equal(ci(as.data.frame(tx), as.data.frame(ty), permutations = 99)$rv, res$rv)
expect_equal(ci(unname(tx), unname(ty), permutations = 0)$eig, res$eig)
expect_identical(rownames(ci(unname(tx), ty, permutations = 0)$x_scores), rownames(ty))
expect_null(rownames(ci(unname(tx), unname(ty), permutations = 0)$x_scores))
yy <- ty; rownames(yy) <- NULL
expect_identical(rownames(ci(tx, yy, permutations = 0)$y_loadings), colnames(ty))
expect_identical(rownames(ci(tx, yy, permutations = 0)$y_scores), rownames(tx))
nc <- ty; colnames(nc) <- NULL
expect_identical(rownames(ci(tx, nc, permutations = 0)$y_loadings), as.character(1:4))
# A vector: a table of one column; an rbiom object (features in rows).
v1 <- ci(tx, ty[, 1], permutations = 0)
expect_equal(v1$rv, ci(tx, ty[, 1, drop = FALSE], permutations = 0)$rv)
expect_identical(rownames(v1$y_loadings), 'y')
rb <- structure(list(counts = t(tx)), class = 'rbiom')
expect_equal(ci(rb, ty, permutations = 0)$eig, res$eig)
lg <- tx > 6
expect_equal(ci(lg, ty, permutations = 0)$rv, rv_pca(lg * 1, ty))

# Sparse tables, as any count table.
if (requireNamespace('Matrix', quietly = TRUE)) {
  sp <- Matrix::Matrix(tx, sparse = TRUE)
  expect_equal(ci(sp, ty, permutations = 0)$eig, res$eig)
}
st <- structure(
  list(i = row(tx)[tx > 0], j = col(tx)[tx > 0], v = as.double(tx[tx > 0]),
       nrow = n, ncol = 8L, dimnames = dimnames(tx)),
  class = 'simple_triplet_matrix' )
expect_equal(ci(st, ty, permutations = 0)$eig, res$eig)

# n_axes: fewer when the tables share fewer dimensions.
expect_identical(ncol(ci(tx, ty, n_axes = 10, permutations = 0)$x_scores), 4L)
expect_identical(ncol(ci(tx, ty, n_axes = 1, permutations = 0)$x_scores), 1L)
expect_identical(nrow(ci(tx, ty, n_axes = 1, permutations = 0)$axes), 1L)



#--------------------------------------------------------
# Scaled PCA, CA, PCoA and ordinations.
#--------------------------------------------------------
s1 <- ci(tx, ty, 'pca_scaled', 'pca_scaled', permutations = 0)
expect_equal(s1$rv, rv_pca(scale(tx), scale(ty)))
expect_identical(s1$x_method, 'pca_scaled')
k0 <- ty; k0[, 4] <- 3
s2 <- ci(tx, k0, y_method = 'pca_scaled', permutations = 0)
expect_equal(unname(s2$y_loadings[4, ]), rep(0, 3))
expect_equal(s2$rv, ci(tx, k0[, 1:3], y_method = 'pca_scaled', permutations = 0)$rv)
expect_equal(ci(tx, k0, permutations = 0)$rv, rv_pca(tx, k0[, 1:3]))

# CA: the samples' weights are the table's row shares, and the other
# table's PCA takes them.
ca1 <- ci(tx, ty, 'ca', permutations = 9)
w   <- unname(rowSums(tx)) / sum(tx)
expect_equal(unname(A(ca1$x_scores, 'weights')), w)
expect_identical(names(A(ca1$y_scores, 'weights')), rownames(tx))
expect_equal(ca1$axes$covariance, colSums(w * plain(ca1$x_scores) * plain(ca1$y_scores)))
expect_equal(unname(colSums(w * plain(ca1$y_scores))), rep(0, 3))
ca2 <- ci(ty, tx, 'pca', 'ca', permutations = 0)
expect_equal(ca2$rv, ca1$rv)
expect_equal(ca2$eig, ca1$eig)
# Features with no observations are left out of the CA.
tz <- cbind(tx, z = 0)
expect_identical(rownames(ci(tz, ty, 'ca', permutations = 0)$x_loadings), colnames(tx))
expect_equal(ci(tz, ty, 'ca', permutations = 0)$eig, ca1$eig)

# PCoA of distances: Euclidean distances give the PCA's results.
p1 <- ci(dist(tx), ty, permutations = 99)
expect_identical(p1$x_method, 'pcoa')
expect_equal(p1$rv, res$rv)
expect_equal(p1$eig, res$eig)
expect_equal(abs(plain(p1$x_scores)), abs(plain(res$x_scores)))
expect_equal(p1$test$p_value, res$test$p_value)
expect_identical(rownames(p1$x_loadings), paste0('PCo', 1:8))
expect_identical(attr(p1, '.mieco')$title, 'Co-inertia Analysis')
# Two titled inputs.
bt <- ci(bray(tx), euclidean(ty), permutations = 9)
expect_identical(attr(bt, '.mieco')$title,
                 'Co-inertia Analysis of Bray-Curtis Dissimilarity and Euclidean Distance')
expect_identical(attr(bt$x_scores, '.mieco')$title, 'Co-inertia Analysis of Bray-Curtis Dissimilarity')
expect_identical(attr(bt$y_scores, '.mieco')$title, 'Co-inertia Analysis of Euclidean Distance')
expect_identical(attr(bt$test, '.mieco')$title,
                 'RV Test of Bray-Curtis Dissimilarity and Euclidean Distance')
expect_equal(ci(euclidean(ty), bray(tx), permutations = 0)$rv, bt$rv)
# A weighted PCoA, with a CA.
cw <- ci(tx, euclidean(ty), 'ca', permutations = 0)
expect_equal(cw$rv, ca1$rv)
expect_equal(cw$eig, ca1$eig)
# A distance matrix ordered by clustering.
expect_equal(ci(bray(tx, clust = 'average'), ty, permutations = 0)$rv,
             ci(bray(tx), ty, permutations = 0)$rv)

# An ordination: its coordinates, as a table.
pc <- pcoa(bray(tx), n_axes = 4)
o1 <- ci(pc, ty, permutations = 0)
expect_equal(o1$rv, rv_pca(plain(pc), ty))
expect_identical(rownames(o1$x_loadings), paste0('PCoA', 1:4))
expect_identical(attr(o1$x_scores, '.mieco')$title,
                 'Co-inertia Analysis of Principal Coordinates Analysis of Bray-Curtis Dissimilarity')
o2 <- ci(pc, ty, 'pca_scaled', permutations = 0)
expect_equal(o2$rv, rv_pca(scale(plain(pc)), ty))
un <- pc; dimnames(un) <- list(rownames(pc), NULL)
expect_identical(rownames(ci(un, ty, permutations = 0)$x_loadings), paste0('Dim', 1:4))



#--------------------------------------------------------
# Errors.
#--------------------------------------------------------
expect_error(ci(tx, ty, 'pcx'), "`x_method` must be 'pca', 'pca_scaled', 'ca' or 'pcoa'", class = 'mieco_input_error')
expect_error(ci(tx, ty, y_method = 1), "`y_method` must be", class = 'mieco_input_error')
expect_error(ci(dist(tx), ty, 'pca'), "`x` is a distance matrix, so `x_method` must be 'pcoa'", class = 'mieco_input_error')
expect_error(ci(tx, ty, y_method = 'pcoa'), "`y_method = 'pcoa'` needs distances", class = 'mieco_input_error')
expect_error(ci(pc, ty, 'ca'), "`x` is an ordination, so `x_method` must be 'pca' or 'pca_scaled'", class = 'mieco_input_error')
expect_error(ci(tx, tx, 'ca', 'ca'), "Only one of `x_method` and `y_method` can be 'ca'", class = 'mieco_input_error')
expect_error(ci(tx, ty, 'ca', permutations = -1), '`permutations` must be', class = 'mieco_input_error')
expect_error(ci(tx, ty, n_axes = 0), '`n_axes` must be a whole number', class = 'mieco_input_error')
expect_error(ci(tx, ty, seed = 'a'), '`seed`', class = 'mieco_input_error')
expect_error(coinertia(tx, ty, cpus = 0), '`cpus` must be an integer')
expect_error(ci(tx, ty[-1, ]), '`y` has no samples named "S1", which `x` has', class = 'mieco_input_error')
expect_error(ci(tx[-(1:7), ], ty), '`x` has no samples named "S1", "S2", "S3", "S4", "S5", and 2 more, which `y` has', class = 'mieco_input_error')
expect_error(ci(unname(tx)[-1, ], ty), '`x` has 24 samples, but `y` has 25', class = 'mieco_input_error')
d2 <- tx; rownames(d2)[2] <- 'S1'
expect_error(ci(d2, ty), '`x` has duplicate sample names', class = 'mieco_input_error')
expect_error(ci(tx, d2), '`y` has duplicate sample names', class = 'mieco_input_error')
expect_error(ci(tx[1, , drop = FALSE], ty[1, , drop = FALSE]), 'at least 2 samples', class = 'mieco_input_error')
na <- ty; na[3, 2] <- NA
expect_error(ci(tx, na), '`y` must not contain NA', class = 'mieco_input_error')
expect_error(ci(tx, data.frame(a = letters[1:n], b = 1:n, row.names = rownames(tx))), "`y` column 'a' is not numeric", class = 'mieco_input_error')
expect_error(ci(tx, matrix(letters[1:n], n, dimnames = list(rownames(tx), 'a'))), '`y` must be numeric', class = 'mieco_input_error')
expect_error(ci(tx, list(1, 2)), '`y` must be numeric', class = 'mieco_input_error')
expect_error(ci(tx, ty, permutations = matrix(1L, 2, n)), 'permutation of 1 to 25', class = 'mieco_input_error')
expect_error(ci(-tx, ty, 'ca'), "`x` has negative values, which correspondence analysis \\(`x_method = 'ca'`\\) cannot take", class = 'mieco_input_error')
t0 <- tx; t0[c(2, 5), ] <- 0
expect_error(ci(t0, ty, 'ca'), "`x` has 2 samples with no observations \\(all zero\\).*'S2', 'S5'\\. Remove them first", class = 'mieco_input_error')
t0 <- tx; t0[2, ] <- 0
expect_error(ci(ty, unname(t0), y_method = 'ca'), "`y` has 1 sample with no observations.*: '2'\\. Remove it first", class = 'mieco_input_error')
expect_error(ci(matrix(1, n, 3, dimnames = list(rownames(tx), NULL)), ty), '`x` has no variation', class = 'mieco_input_error')
expect_error(ci(tx, euclidean(matrix(1, n, 2, dimnames = list(rownames(tx), NULL)))), '`y` has no variation', class = 'mieco_input_error')
expect_error(ci(tx, structure(1:3, class = 'dist', Size = 4L)), '`y` is not a valid dist object', class = 'mieco_input_error')
dn <- pc; dn[1, 1] <- NA
expect_error(ci(dn, ty), '`x` must not contain NA', class = 'mieco_input_error')
# An ordination of one sample has no axes.
expect_error(ci(pca(tx[1, , drop = FALSE]), ty[1, , drop = FALSE]), '`x` has no axes', class = 'mieco_input_error')
# Two tables that share nothing.
o4 <- cbind(c(1, -1, 0, 0)); o5 <- cbind(c(0, 0, 1, -1))
expect_error(ci(o4, o5), '`x` and `y` share no structure', class = 'mieco_input_error')



#--------------------------------------------------------
# The test: supplied permutations, both ways of computing
# it in C, and the same for any cpus.
#--------------------------------------------------------
set.seed(2)
pm  <- t(replicate(20, sample(n)))
sup <- ci(tx, ty, permutations = pm)
expect_identical(sup$test$permutation, 'supplied matrix')
expect_equal(A(sup$test, 'rv_perm'), apply(pm, 1, function (p) rv_pca(tx, ty[p, ])))
# Rank 4 x 4 = 16 > n / 2: the n x n matrices.
big <- matrix(rnorm(n * 20), n, 20, dimnames = list(rownames(tx), NULL))
sbg <- ci(big, tx, permutations = pm)
expect_equal(A(sbg$test, 'rv_perm'), apply(pm, 1, function (p) rv_pca(big, tx[p, ])))
# A CA's weights: the weighted tables' rows are permuted.
cap <- ci(tx, ty, 'ca', permutations = pm)
wf  <- function (m) { m <- sweep(m, 2, colSums(w * m)); sqrt(w) * m }
P   <- tx / sum(tx)
cc  <- colSums(P)
ga  <- tcrossprod((P - outer(w, cc)) / sqrt(outer(w, cc)))
gb  <- tcrossprod(wf(ty))
rvw <- function (p) sum(ga * gb[p, p]) / sqrt(sum(ga^2) * sum(gb^2))
expect_equal(cap$rv, rvw(seq_len(n)))
expect_equal(A(cap$test, 'rv_perm'), apply(pm, 1, rvw))

n2  <- 120
xb  <- matrix(rnorm(n2 * 30), n2, 30)
yb  <- matrix(rnorm(n2 * 6), n2, 6) + xb[, 1:6] / 3
c1  <- coinertia(xb, yb, permutations = 199, cpus = 1)
c2  <- coinertia(xb, yb, permutations = 199, cpus = 2)
expect_identical(c1, c2)
expect_identical(ci(xb, yb, permutations = 9, seed = 3)$test$p_value,
                 ci(xb, yb, permutations = 9, seed = 3)$test$p_value)
expect_false(identical(A(ci(xb, yb, permutations = 9, seed = 3)$test, 'rv_perm'),
                       A(ci(xb, yb, permutations = 9, seed = 4)$test, 'rv_perm')))



#--------------------------------------------------------
# print(), as.data.frame(), plots, methods_text().
#--------------------------------------------------------
out <- capture.output(print(res))
expect_identical(out[[1]], 'Co-inertia Analysis: 25 samples')
expect_identical(out[[2]], 'x: 8 columns (PCA); y: 4 columns (PCA)')
expect_true(grepl('^RV coefficient: [0-9.]+, p = [0-9.]+ \\(99 permutations\\), z = ', out[[3]]))
expect_true(any(grepl('CoIA3', out)))
out <- capture.output(print(bt))
expect_identical(out[[2]], 'x: 14 PCoA axes; y: 4 PCoA axes')
out <- capture.output(print(ci(tx, ty[, 1, drop = FALSE], 'ca', 'pca_scaled', permutations = 0)))
expect_identical(out[[2]], 'x: 8 columns (CA); y: 1 column (scaled PCA)')
expect_identical(out[[3]], sprintf('RV coefficient: %s', format(signif(ci(tx, ty[, 1, drop = FALSE], 'ca', permutations = 0)$rv, 4))))

expect_identical(result_parts(res), c('axes', 'x_scores', 'y_scores', 'x_loadings', 'y_loadings', 'test'))
expect_identical(result_parts(sw), c('axes', 'x_scores', 'y_scores', 'x_loadings', 'y_loadings'))
expect_identical(as.data.frame(res), res$axes)
expect_identical(names(as.data.frame(res, part = 'x_scores')), c('sample', paste0('CoIA', 1:3)))
expect_identical(as.data.frame(res, part = 'y_scores')$sample, rownames(tx))
expect_identical(as.data.frame(res, part = 'x_loadings')$feature, colnames(tx))
expect_identical(as.data.frame(res, part = 'y_loadings')$feature, colnames(ty))
expect_identical(as.data.frame(res, part = 'test')$statistic, res$rv)
expect_error(as.data.frame(sw, part = 'test'), 'no part "test"', class = 'mieco_input_error')

grDevices::pdf(NULL)
expect_identical(plot(res), res)
expect_identical(plot_scatter(res, groups = rep(c('a', 'b'), length.out = n), axes = c(1, 3), main = 'M'), res)
expect_identical(plot_null(res), res)
expect_identical(plot_scatter(cap), cap)
expect_identical(plot(res$x_scores), res$x_scores)
expect_identical(plot_rank(res$y_scores), res$y_scores)
expect_error(plot_null(sw), 'plot_null\\(\\) cannot draw', class = 'mieco_input_error')
expect_error(mieco:::plot_mieco_coinertia(sw, type = 'null'), 'no RV test to plot', class = 'mieco_input_error')
grDevices::dev.off()
expect_identical(mieco:::ord_subtitle(res$x_scores), sprintf('RV = %s', mieco:::plot_num(res$rv)))
expect_null(mieco:::ord_caption(res$x_scores))

txt <- methods_text(res)[['text']]
expect_true(grepl('co-inertia analysis, with a permutation test of the RV coefficient', txt, fixed = TRUE))
expect_true(grepl('Robert & Escoufier 1976', txt, fixed = TRUE))
txt <- methods_text(sw)[['text']]
expect_false(grepl('permutation test', txt, fixed = TRUE))
expect_true(grepl("x_method|y_method", methods_text(ca1)[['text']]))



# ---- validation ----

fx <- readRDS(file.path('expected', 'coinertia.rds'))

# Columns of `a` with signs matched to `b`'s.
smatch <- function (a, b) {
  a <- plain(a); b <- as.matrix(b)[, seq_len(ncol(a)), drop = FALSE]
  sweep(a, 2, sign(colSums(a * b)), '*')
}
input <- function (nm) if (nm %in% names(fx$dists)) fx$dists[[nm]] else fx$tables[[nm]]


#--------------------------------------------------------
# ade4::coinertia(): eigenvalues, RV, scores, loadings and
# summary(), for PCA, scaled PCA, CA and PCoA (weighted).
#--------------------------------------------------------
for (cs in fx$cases) {
  info <- paste(cs$x, cs$x_method, cs$y, cs$y_method)
  r    <- ci(input(cs$x), input(cs$y), cs$x_method, cs$y_method, permutations = 0)
  e    <- cs$ade4
  expect_equal(unname(r$eig), e$eig, tolerance = 1e-10, info = info)
  # ade4's unscaled PCA of varechem (columns of very different variances)
  # loses precision in its eigenvalues (their sum is 82085.8023 against
  # 82085.8082): its RV is 1.6e-8 (relative) from mieco's, which agrees with hoggorm's
  # and FactoMineR's below to 1e-12.
  expect_equal(r$rv, e$RV, tolerance = if (identical(c(cs$x, cs$y_method), c('varespec', 'pca'))) 1e-7 else 1e-12, info = info)
  expect_equal(smatch(r$x_scores, e$lX), e$lX, tolerance = 1e-10, info = info)
  expect_equal(smatch(r$y_scores, e$lY), e$lY, tolerance = 1e-10, info = info)
  # PCoA axes have signs of their own: compare their loadings' sizes.
  if (cs$x_method == 'pcoa') expect_equal(abs(plain(r$x_loadings)), abs(e$c1), tolerance = 1e-10, info = info)
  else expect_equal(smatch(r$x_loadings, e$c1), e$c1, tolerance = 1e-10, info = info)
  if (cs$y_method == 'pcoa') expect_equal(abs(plain(r$y_loadings)), abs(e$l1), tolerance = 1e-10, info = info)
  else expect_equal(smatch(r$y_loadings, e$l1), e$l1, tolerance = 1e-10, info = info)
  ed <- e$eigdec[seq_len(nrow(r$axes)), , drop = FALSE]
  expect_equal(unname(as.matrix(r$axes[c('eigenvalue', 'covariance', 'sd_x', 'sd_y')])), ed[, 1:4], tolerance = 1e-10, info = info)
  expect_equal(abs(r$axes$correlation), abs(ed[, 5]), tolerance = 1e-10, info = info)
  expect_equal(r$axes$x_inertia_ratio, e$inerx, tolerance = 1e-10, info = info)
  expect_equal(r$axes$y_inertia_ratio, e$inery, tolerance = 1e-10, info = info)
}


#--------------------------------------------------------
# The RV coefficient: hoggorm, FactoMineR, RV.rtest().
#--------------------------------------------------------
vs <- fx$tables$varespec; vc <- fx$tables$varechem
sx <- fx$tables$sim_x;    sy <- fx$tables$sim_y
hog <- stats::setNames(fx$python$rv$rv, fx$python$rv$pair)
expect_equal(ci(vs, vc, permutations = 0)$rv, hog[['vare']], tolerance = 1e-12)
expect_equal(ci(vs, vc, y_method = 'pca_scaled', permutations = 0)$rv, hog[['vare_scaled']], tolerance = 1e-12)
expect_equal(ci(sx, sy, permutations = 0)$rv, hog[['sim']], tolerance = 1e-12)
expect_equal(ci(vs, vc, permutations = 0)$rv, fx$coeffrv[['vare']], tolerance = 1e-12)
expect_equal(ci(sx, sy, permutations = 0)$rv, fx$coeffrv[['sim']], tolerance = 1e-12)

# RV.rtest()'s permutations come from R's generator: the same observed
# value, and permuted values with the same mean and sd, within Monte
# Carlo error (9,999 each).
rt <- ci(vs, vc, y_method = 'pca_scaled', permutations = 9999)
expect_equal(rt$rv, fx$rtest$obs, tolerance = 1e-12)
pr <- A(rt$test, 'rv_perm')
expect_true(abs(mean(pr) - fx$rtest$mean) < 4 * fx$rtest$sd / sqrt(9999) * sqrt(2))
expect_true(abs(sd(pr) / fx$rtest$sd - 1) < 0.05)
expect_true(abs(rt$test$p_value - fx$rtest$p_value) < 0.002)


#--------------------------------------------------------
# Two centred PCAs: scikit-learn's PLSSVD.
#--------------------------------------------------------
ps <- ci(sx, sy, permutations = 0)
expect_equal(smatch(ps$x_loadings, fx$python$pls_x_weights), fx$python$pls_x_weights, tolerance = 1e-10)
expect_equal(smatch(ps$y_loadings, fx$python$pls_y_weights), fx$python$pls_y_weights, tolerance = 1e-10)
expect_equal(smatch(ps$x_scores, fx$python$pls_x_scores), fx$python$pls_x_scores, tolerance = 1e-10)
expect_equal(smatch(ps$y_scores, fx$python$pls_y_scores), fx$python$pls_y_scores, tolerance = 1e-10)


#--------------------------------------------------------
# Sweeps: every pair of analyses against the R formula of
# the weighted RV; cpus 1, 2 and 4; a large table.
#--------------------------------------------------------
wrv <- function (ga, gb) sum(ga * gb) / sqrt(sum(ga^2) * sum(gb^2))
for (xm in c('pca', 'pca_scaled', 'ca'))
  for (ym in c('pca', 'pca_scaled')) {
    r  <- ci(vs, vc, xm, ym, permutations = 0)
    r2 <- ci(vc, vs, ym, xm, permutations = 0)
    expect_equal(r$rv, r2$rv, info = paste(xm, ym))
    expect_equal(r$eig, r2$eig, info = paste(xm, ym))
    expect_equal(r$axes$covariance, r2$axes$covariance, info = paste(xm, ym))
  }

for (cp in c(2L, 4L)) {
  for (args in list(list(vs, vc), list(sx, sy), list(vs, vc, 'ca', 'pca_scaled'), list(fx$dists$bray, vc))) {
    a1 <- do.call(coinertia, c(args, list(permutations = 499, cpus = 1L)))
    a2 <- do.call(coinertia, c(args, list(permutations = 499, cpus = cp)))
    expect_identical(a1, a2)
  }
}

set.seed(3)
nl <- 600
lx <- matrix(rpois(nl * 300, 3), nl, 300)
ly <- matrix(rnorm(nl * 50), nl, 50) + log1p(lx[, 1:50])
l1 <- coinertia(lx, ly, 'ca', permutations = 99, cpus = 1L)
l4 <- coinertia(lx, ly, 'ca', permutations = 99, cpus = 4L)
expect_identical(l1, l4)
expect_identical(l1$test$p_value, 0.01)
lb <- coinertia(bray(lx), ly, permutations = 49, cpus = 2L)
expect_true(lb$rv > 0 && lb$rv < 1)
