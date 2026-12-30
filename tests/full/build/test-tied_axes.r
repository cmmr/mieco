# The axes of tied eigenvalues (lz_tied_axes(), src/core/lanczos.c): of any basis of their
# vectors, the one that the data lay down, and not the one that rounding would leave.
# Regular layouts, balanced designs and equal distances have such ties
# (plans/perturbation.md, "Tied eigenvalues").

n    <- 12L
turn <- function (v) t(sapply(seq_len(n), function (k) v[(seq_len(n) - k) %% n + 1L]))
named <- function (X) `dimnames<-`(X, list(sprintf('S%02d', seq_len(nrow(X))), sprintf('F%02d', seq_len(ncol(X)))))
bare <- function (x) { x <- unclass(x); matrix(as.vector(x), nrow(x)) }

# Each sample is the last one moved on by a feature: every eigenvalue but two is double.
X  <- named(turn(c(9, 5, 2, 1, 0, 0, 0, 0, 0, 1, 2, 5)))
Y  <- named(turn(c(9, 6, 2, 1, 0, 0, 3, 0, 0, 1, 2, 5)))
L  <- named(rbind(X, Y, X + Y, 2 * X + Y))
dX <- bray(X)
grid  <- as.matrix(expand.grid(a = 1:4, b = 1:4))
dGrid <- dist(grid)
same  <- function (n) as.dist(1 - diag(n))
meta  <- data.frame(g = rep(c('a', 'b', 'c'), 4), t = rep(1:4, each = 3), u = cos(2 * pi * 1:12 / 12), v = sin(2 * pi * 1:12 / 12), row.names = rownames(X))
base  <- matrix(c(2, 6, 1, 5, 3, 1, 1, 4, 5, 2, 2, 8), 4)
C     <- named(rbind(base, base[, c(2, 3, 1)], base[, c(3, 1, 2)]) + 5 * diag(3)[rep(1:3, each = 4), ])
class <- factor(rep(c('a', 'b', 'c'), each = 4))


#--------------------------------------------------
# The rule by hand, from the projection onto a tie's space alone, which any basis gives.
#--------------------------------------------------
by_hand <- function (B) {
  n   <- nrow(B)
  e   <- eigen(B, symmetric = TRUE)
  out <- NULL
  tie <- cumsum(c(TRUE, diff(e$values) < -1e-9 * max(abs(e$values))))
  for (k in unique(tie)) {
    P <- tcrossprod(e$vectors[, tie == k, drop = FALSE])
    for (a in seq_len(sum(tie == k))) {
      i <- which(diag(P) >= (1 - 1e-8) / n)[[1L]]
      x <- P[, i] / sqrt(P[i, i])
      P <- P - tcrossprod(x)
      out <- cbind(out, x * sign(x[[which(abs(x) >= max(abs(x)) * (1 - 1e-8))[[1L]]]]))
    }
  }
  list(values = e$values, vectors = unname(out))
}
centred <- function (A) { J <- diag(nrow(A)) - 1 / nrow(A); J %*% A %*% J }
for (d in list(grid = dGrid, turned = dX, same = same(9L), three = dist(expand.grid(1:3, 1:3, 1:3)))) {
  h <- by_hand(centred(-0.5 * as.matrix(d)^2))
  k <- sum(h$values > 1e-9 * h$values[[1L]])
  expect_equal(bare(pcoa(d, n_axes = k)), h$vectors[, 1:k] %*% diag(sqrt(h$values[1:k])), tolerance = 1e-10)
}
W <- as.matrix(dGrid)
W <- ifelse(W > 0 & W <= 1, 1 - (W / 4)^2, 0)
h <- by_hand(centred(W) - 10 * matrix(1 / 16, 16, 16))   # (The constant vector is no map.)
expect_equal(bare(dbmem(grid, autocor = 'all')), 4 * h$vectors[, 1:15], tolerance = 1e-10)


#--------------------------------------------------
# The first axes are the same however many are asked for, though a tie is cut; one of
# n - 1 too, whose axes are found one by one (LZ_MANY), and any number of threads.
#--------------------------------------------------
for (d in list(dGrid, dX, dist(expand.grid(1:4, 1:4, 1:4)), same(12L), same(150L))) {
  all <- bare(suppressWarnings(pcoa(d, n_axes = min(attr(d, 'Size') - 1L, 100L))))
  for (k in 1:min(7L, ncol(all))) expect_equal(bare(pcoa(d, n_axes = k, cpus = 1L)), all[, 1:k, drop = FALSE], tolerance = 1e-10, info = k)
}
expect_identical(pcoa(same(500L), n_axes = 3L, cpus = 1L)[, ], pcoa(same(500L), n_axes = 3L, cpus = 4L)[, ])
expect_equal(bare(pcoa(same(400L), n_axes = 1L))[, 1L], c(1 - 1 / 400, rep(-1 / 400, 399)) / sqrt(1 - 1 / 400) * sqrt(0.5), tolerance = 1e-12)

# Two hundred samples close together, and a hundred as far from them as from each other:
# with 8 axes, the eigenvalues found were up to 453,208 where the largest is 34.
set.seed(1)
D <- matrix(1, 300, 300)
D[1:200, 1:200] <- as.matrix(dist(matrix(rnorm(600), 200))) / 100
diag(D) <- 0
for (k in c(4L, 8L, 20L)) {
  p <- pcoa(as.dist(D), n_axes = k)
  expect_equal(as.vector(attr(p, 'eig')), eigen(centred(-0.5 * D^2), TRUE, TRUE)$values[1:k], tolerance = 1e-12)
}


#--------------------------------------------------
# Moving the last bits of the input moves only last bits of the result: with a tie left to
# rounding, everything (0.05 to 2 of the largest number of each of these).
#--------------------------------------------------
jitter <- function (x, seed) { set.seed(seed); x[] <- as.vector(x) * (1 + sample(c(-1, 0, 1), length(x), TRUE) * 2^-52); x }
numbers <- function (x) {
  out  <- list()
  walk <- function (x) {
    if (is.double(x)) out[[length(out) + 1L]] <<- as.vector(unclass(x))
    else if (is.list(x)) for (k in seq_along(x)) walk(.subset2(x, k))
    for (a in setdiff(names(attributes(x)), c('names', 'dimnames', 'class', 'row.names', '.mieco'))) walk(attr(x, a))
  }
  walk(x)
  out
}
moved <- function (a, b) max(mapply(function (x, y) {
  ok  <- is.finite(x) & is.finite(y)
  top <- max(abs(x[ok]), 0)
  max(abs(x - y)[ok], 0) / if (top > 1e-9) top else 1
}, numbers(a), numbers(b)))
calls <- list(
  pcoa      = function (e) pcoa(e(dX)),
  one_axis  = function (e) pcoa(e(dX), n_axes = 1L),
  lingoes   = function (e) pcoa(e(dX), correction = 'lingoes'),
  cailliez  = function (e) pcoa(e(dX), correction = 'cailliez'),
  dbmem     = function (e) dbmem(e(dGrid), autocor = 'non-null'),
  pca       = function (e) pca(e(X)),
  pca_long  = function (e) pca(e(L)),
  ca        = function (e) ca(e(X)),
  rda       = function (e) rda(e(X), ~ g, meta),
  cca       = function (e) cca(e(X), ~ u + v, meta, permutations = 9L),
  dbrda     = function (e) dbrda(e(dX), ~ u + v, meta),
  capscale  = function (e) capscale(e(dX), ~ u + v, meta),
  diffusion = function (e) diffusion_map(e(dX)),
  dpcoa     = function (e) dpcoa(e(X), taxa_dm = dist(diag(12))),
  coinertia = function (e) coinertia(e(X), e(Y), permutations = 9L),
  by_dist   = function (e) coinertia(e(dX), e(Y), permutations = 9L),
  capda     = function (e) capda(e(dX), meta$g, permutations = 9L),
  lda       = function (e) lda(e(C), class),
  rpca      = function (e) rpca(e(X + 1), n_axes = 2L),
  plsda     = function (e) plsda(e(X), meta$g),
  splsda    = function (e) splsda(e(C), class, n_features = 2L),
  diablo    = function (e) diablo(list(a = e(C), b = e(2 * C + 1)), class),
  prc       = function (e) principal_response_curves(e(X), 'g', 't', meta, permutations = 9L),
  procrustes = function (e) procrustes(pcoa(e(dX)), pcoa(e(dist(X)))),
  phate     = function (e) phate(e(dX)),
  mds       = function (e) mds(e(dX)),
  dca       = function (e) dca(e(X)) )
for (nm in names(calls)) {
  quiet <- function (e) suppressWarnings(suppressMessages(calls[[nm]](e)))
  plain <- quiet(identity)
  worst <- max(vapply(1:4, function (s) moved(plain, quiet(function (x) jitter(x, s))), 0))
  expect_true(worst < 1e-9, info = sprintf('%s: %.2g', nm, worst))
}
