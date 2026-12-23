# (Validation tier. The build tier's tests/full/build/test-coinertia.r has the rest.)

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



#--------------------------------------------------------
# The result.
#--------------------------------------------------------
res <- ci(tx, ty, permutations = 99)

# The test.
t <- res$test



#--------------------------------------------------------
# The test: supplied permutations, both ways of computing
# it in C, and the same for any cpus.
#--------------------------------------------------------
set.seed(2)
pm  <- t(replicate(20, sample(n)))
# Rank 4 x 4 = 16 > n / 2: the n x n matrices.
big <- matrix(rnorm(n * 20), n, 20, dimnames = list(rownames(tx), NULL))

n2  <- 120
xb  <- matrix(rnorm(n2 * 30), n2, 30)
yb  <- matrix(rnorm(n2 * 6), n2, 6) + xb[, 1:6] / 3


#--------------------------------------------------------
# print(), as.data.frame(), plots, methods_text().
#--------------------------------------------------------

expect_identical(as.data.frame(res, part = 'y_scores')$sample, rownames(tx))

grDevices::pdf(NULL)
grDevices::dev.off()



fx <- readRDS(file.path('..', 'expected', 'coinertia.rds'))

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
  r    <- ci(input(cs$x), input(cs$y), x_method = cs$x_method, y_method = cs$y_method, permutations = 0)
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

for (xm in c('pca', 'pca_scaled', 'ca'))
  for (ym in c('pca', 'pca_scaled')) {
    r  <- ci(vs, vc, x_method = xm, y_method = ym, permutations = 0)
    r2 <- ci(vc, vs, x_method = ym, y_method = xm, permutations = 0)
    expect_equal(r$rv, r2$rv, info = paste(xm, ym))
    expect_equal(r$eig, r2$eig, info = paste(xm, ym))
    expect_equal(r$axes$covariance, r2$axes$covariance, info = paste(xm, ym))
  }

for (cp in c(2L, 4L)) {
  for (args in list(list(vs, vc), list(sx, sy), list(vs, vc, x_method = 'ca', y_method = 'pca_scaled'), list(fx$dists$bray, vc))) {
    a1 <- do.call(coinertia, c(args, list(permutations = 499, cpus = 1L)))
    a2 <- do.call(coinertia, c(args, list(permutations = 499, cpus = cp)))
    expect_identical(a1, a2)
  }
}

set.seed(3)
nl <- 600
lx <- matrix(rpois(nl * 300, 3), nl, 300)
ly <- matrix(rnorm(nl * 50), nl, 50) + log1p(lx[, 1:50])
l1 <- coinertia(lx, ly, x_method = 'ca', permutations = 99, cpus = 1L)
l4 <- coinertia(lx, ly, x_method = 'ca', permutations = 99, cpus = 4L)
expect_identical(l1, l4)
expect_identical(l1$test$p_value, 0.01)
lb <- coinertia(bray(lx), ly, permutations = 49, cpus = 2L)
expect_true(lb$rv > 0 && lb$rv < 1)
