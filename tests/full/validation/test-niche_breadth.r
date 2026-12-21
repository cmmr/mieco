# (Validation tier. The build tier's tests/full/build/test-niche_breadth.r has the rest.)

# niche_breadth(), niche_breadth_test(), niche_breadth_community(): Levins'
# niche breadth and relatives, the generalist / specialist null model, and
# the community mean.
#
# References (data-raw/expected/niche_breadth.r, folded into
# expected/niche_breadth.rds):
#   * spaa's niche.width(), microeco's cal_niche_breadth(), MicroNiche's
#     levins.Bn(), hurlberts.Bn() and feinsingers.PS(), and EcoNiche's
#     niche_width_calc(), levins_calc_binned() and levins_calc_group();
#   * EcolUtils' spec.gen(), with its null tables (rebuilt from vegan's
#     permatswap()) given to mieco through the internal hook;
#   * vegan's quasiswap_count: per-feature null means and sds of Levins' B
#     over 5,000 tables, and the frequencies of every final table of three
#     tiny tables over 10^5 tables.

E <- readRDS(file.path('..', 'expected', 'niche_breadth.rds'))

rel  <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300), na.rm = TRUE)
A    <- function (x, nm) attr(x, nm, exact = TRUE)
core <- mieco:::niche_test_core
ntab <- mieco:::niche_null_tables
ALL  <- c('levins', 'levins_std', 'shannon', 'hurlbert', 'feinsinger', 'occurrence')

# Plain-R indices: x (samples x features), states from `groups` (means) or
# samples, per-sample normalization, resources q (NULL: equal).
ref_nb <- function (x, norm = 'percent', groups = NULL, q = NULL) {
  x  <- x[rowSums(x) > 0, , drop = FALSE]
  y  <- switch(
    norm,
    none      = x,
    percent   = x / rowSums(x),
    hellinger = sqrt(x / rowSums(x)),
    chord     = x / sqrt(rowSums(x ^ 2)),
    binary    = (x > 0) * 1 )
  if (!is.null(groups)) {
    g <- factor(groups[seq_len(nrow(x))])
    y <- apply(y, 2, function (v) tapply(v, g, mean))
  }
  K <- nrow(y)
  if (is.null(q)) q <- rep(1 / K, K) else q <- q / sum(q)
  T <- colSums(y)
  p <- sweep(y, 2, T, '/')
  B <- 1 / colSums(p ^ 2)
  data.frame(
    total = T, occurrence = colSums(y > 0),
    levins = B, levins_std = (B - 1) / (K - 1),
    shannon = -colSums(ifelse(p > 0, p * log(p), 0)),
    hurlbert = 1 / colSums(p ^ 2 / q),
    feinsinger = colSums(pmin(p, q)) )
}


#--------------------------------------------------
# vegan's quasiswap_count, statistically.
#--------------------------------------------------


# Every final table of tiny tables, as often as vegan's (two-sample
# chi-square, and each table's share within 4.5 SE).
for (nm in names(E$vegan_freq)) {
  v  <- E$vegan_freq[[nm]]
  N  <- 20000L
  et <- ntab(v$x, 'quasiswap_count', N, 5L)
  expect_true(all(vapply(et, function (m)
    all(rowSums(m) == rowSums(v$x)) && all(colSums(m) == colSums(v$x)) &&
      sum(m > 0) == sum(v$x > 0), logical(1))), info = nm)
  h  <- table(vapply(et, paste, character(1), collapse = ','))
  ks <- union(names(h), names(v$freq))
  a  <- as.numeric(h[ks]);      a[is.na(a)] <- 0
  b  <- as.numeric(v$freq[ks]); b[is.na(b)] <- 0
  pa <- a / N; pb <- b / v$nsim
  se <- sqrt(pmax(pa, pb, 1 / N) * (1 - pmin(pa, pb)) * (1 / N + 1 / v$nsim))
  expect_true(max(abs(pa - pb) / se) < 4.5, info = nm)
  # Two-sample chi-square for unequal sizes.
  k1 <- sqrt(v$nsim / N); k2 <- sqrt(N / v$nsim)
  ok <- a + b > 0
  chi <- sum((k1 * a[ok] - k2 * b[ok]) ^ 2 / (a[ok] + b[ok]))
  expect_true(stats::pchisq(chi, sum(ok) - 1, lower.tail = FALSE) > 1e-4, info = nm)
}


# Tables where the fill must rise: binary (r2dtable can give 2 x a
# permutation matrix, from which vegan's moves only keep the fill), and
# with no zeros (vegan's moves can't fill a last empty cell); vegan never
# finishes on these; mieco turns to moves of one read when stuck.
bx <- matrix(c(1L, 0L, 1L, 1L, 1L, 0L, 0L, 1L, 1L), 3, 3)
set.seed(9)
dx <- matrix(stats::rpois(20 * 12, 5) + 1L, 20, 12)
for (m in list(bx, dx)) {
  tb <- ntab(m, 'quasiswap_count', 200L, 1L)
  expect_true(all(vapply(tb, function (u) sum(u > 0) == sum(m > 0) &&
    all(rowSums(u) == rowSums(m)) && all(colSums(u) == colSums(m)), logical(1))))
}


#--------------------------------------------------
# Null tables: margins, fill.
#--------------------------------------------------
set.seed(11)
mb <- matrix(0L, 30, 80)
for (i in 1:30) mb[i, ] <- stats::rmultinom(1, 2000, stats::rgamma(80, 0.1) * (stats::runif(80) < 0.3))
mb <- mb[, colSums(mb) > 0]

# The hypergeometric sampler: mean and variance over 10^6 draws, and the
# distribution against dhyper(), for both of its algorithms (and the
# complement of a large sample).
hg <- function (n, good, bad, smp, seed = 1L)
  .Call(mieco:::C_rng_hypergeom, as.integer(n), good, bad, smp, seed)
for (a in list(c(60, 40, 50), c(5, 95, 8), c(95, 5, 97), c(3000, 7000, 2500), c(1, 0, 1), c(0, 5, 3))) {
  d <- hg(1e6, a[1], a[2], a[3])
  Nt <- a[1] + a[2]; mu <- a[3] * a[1] / Nt
  vr <- a[3] * a[1] / Nt * (a[2] / Nt) * (Nt - a[3]) / max(Nt - 1, 1)
  expect_true(abs(mean(d) - mu) <= 4.5 * sqrt(vr / 1e6) + 1e-12, info = paste(a, collapse = ' '))
  if (vr > 0) expect_true(abs(stats::var(d) / vr - 1) < 0.01, info = paste(a, collapse = ' '))
  if (vr > 0 && Nt < 200) {
    k  <- 0:a[3]
    pr <- stats::dhyper(k, a[1], a[2], a[3])
    o  <- tabulate(d + 1, length(k))
    ok <- pr * 1e6 > 5
    chi <- sum((o[ok] - 1e6 * pr[ok]) ^ 2 / (1e6 * pr[ok]))
    expect_true(stats::pchisq(chi, sum(ok) - 1, lower.tail = FALSE) > 1e-4, info = paste(a, collapse = ' '))
  }
}


#--------------------------------------------------
# Indices against plain R: every norm, groups, resources.
#--------------------------------------------------
set.seed(2)
x <- matrix(stats::rnbinom(9 * 7, mu = 6, size = 0.5), 9, 7,
            dimnames = list(paste0('S', 1:9), paste0('F', 1:7)))
x[, 3] <- 0L               # an absent feature
x[1, ] <- c(0, 0, 0, 0, 0, 0, 4)
for (norm in c('percent', 'none', 'hellinger', 'chord', 'binary')) {
  r <- niche_breadth(x, index = ALL, norm = norm)
  e <- ref_nb(x, norm)
  for (ix in setdiff(names(e), 'occurrence'))
    expect_true(rel(r[[ix]], e[[ix]]) < 1e-12, info = paste(norm, ix))
  expect_identical(r$occurrence, as.integer(e$occurrence), info = norm)
  expect_true(all(is.na(unlist(r[3, ALL[-6]]))) && r$total[3] == 0 && r$occurrence[3] == 0L, info = norm)
  expect_identical(A(r, 'norm'), norm)
}


#--------------------------------------------------
# Input types, threads, determinism.
#--------------------------------------------------
xs <- E$econiche$counts
r1 <- niche_breadth(xs, index = ALL, cpus = 1L)
if (requireNamespace('Matrix', quietly = TRUE)) {
  expect_identical(niche_breadth(Matrix::Matrix(xs, sparse = TRUE), index = ALL), r1)
}

t1 <- niche_breadth_test(xs, n_draws = 40L, cpus = 1L, seed = 7L)
# Feature blocks (each regenerating the same null tables).
for (lim in c(8 * 40 * 3, 1)) {
  tb <- core(xs, n_draws = 40L, cpus = 2L, seed = 7L, mem_limit = lim)
  attr(tb, 'null') <- NULL
  expect_identical(no_mieco(tb), no_mieco(t1))
}
