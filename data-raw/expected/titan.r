# Expected results for tests/full/{build,validation}/test-titan.r, from TITAN2 2.4.4
# (titan(), and its internal env.part() as a black box). TITAN2 is GPL-2:
# only its outputs are used (clean room; see plans/titan.md). Simulated
# data only: TITAN2's own data (glades.*) are GPL package data, compared in
# data-raw/expected/titan_glades.r instead. Run from the package root:
#
#     Rscript data-raw/expected/titan.r
#
# Writes tests/full/expected/titan.rds.
#
# What it holds:
#
# * `a`: 60 samples x 24 taxa, a gradient with tied values. For TITAN2's
#   runs with set.seed(101), the order it drew for the tied samples
#   (`order`: the samples along the gradient), its IndVal, group, z and p
#   at every split (`ivz`), its sppmax and sum(z). The tests give mieco
#   the gradient nudged within ties into that order, so its splits are
#   TITAN2's. Variants: ivTot = TRUE, imax = TRUE, minSplt = 3.
# * `draws`: TITAN2's permutations of three splits of `a`. TITAN2 draws,
#   for each split in turn, `sample()` of the split's group vector numPerm
#   times (replayed here exactly: z to 1e-13), so they are recovered with
#   the same seed. With them as a `permutations` matrix, mieco's z must
#   equal TITAN2's at those splits; `n_ge` and `n_gt` count, in R, the
#   permuted IndVals at least as large (within a relative 1e-12) and
#   larger, between which TITAN2's own count falls (it compares values
#   computed two ways, so it counts ties by rounding noise).
# * `b`: 50 samples x 20 taxa, a gradient without ties, sparse taxa.
#   TITAN2's z at every split for 10 seeds (for the distribution of z),
#   and two bootstrapped runs (200 resamples, 100 permutations).

library(TITAN2)
stopifnot(packageVersion('TITAN2') == '2.4.4')

quiet <- function (expr) suppressWarnings(suppressMessages(expr))


#--------------------------------------------------------
# Data.
#--------------------------------------------------------
set.seed(7)

# a: tied gradient values (one decimal), taxa that decline, increase,
# peak in the middle, are rare (3 samples), everywhere, or constant.
n  <- 60L
ea <- round(sort(runif(n, 0, 30)) + rep(0, n), 0) / 2
ea <- sample(ea)                         # samples in no particular order
sa <- function (mu) rpois(n, mu)
xa <- cbind(
  sapply(1:6,  function (j) sa(pmax(0, (8 + j) * (ea < 4 + j) + 0.3))),   # decline at 4 .. 9
  sapply(1:6,  function (j) sa(pmax(0, (5 + j) * (ea > 6 + j)))),         # increase at 7 .. 12
  sapply(1:3,  function (j) sa(6 * exp(-((ea - 5 - 2 * j) / 2)^2))),      # peaks
  sapply(1:4,  function (j) sa(runif(1, 0.5, 3))),                        # noise
  sapply(1:2,  function (j) sa(3) + 1),                                   # everywhere
  rep(2, n),                                                              # constant
  replace(rep(0, n), c(3, 17, 40), c(2, 5, 1)),                           # 3 samples
  replace(rep(0, n), which(ea > 12)[1:3], 4) )                            # 3, high end
storage.mode(xa) <- 'double'
dimnames(xa) <- list(sprintf('S%02d', seq_len(n)), sprintf('T%02d', seq_len(ncol(xa))))
stopifnot(all(colSums(xa > 0) >= 3), anyDuplicated(ea) > 0)

# b: no ties; sparse taxa, a few rare.
nb <- 50L
eb <- sample(seq(1, 99, length.out = nb) + runif(nb, -0.5, 0.5))
xb <- cbind(
  sapply(1:6, function (j) rpois(nb, (10 - j) * (eb < 20 + 8 * j)) * rbinom(nb, 1, 0.8)),
  sapply(1:6, function (j) rpois(nb, (4 + j) * (eb > 30 + 8 * j)) * rbinom(nb, 1, 0.8)),
  sapply(1:5, function (j) rpois(nb, 2) * rbinom(nb, 1, 0.3)),
  sapply(1:3, function (j) replace(rep(0, nb), sample(nb, 3 + j), rpois(3 + j, 3) + 1)) )
storage.mode(xb) <- 'double'
dimnames(xb) <- list(sprintf('U%02d', seq_len(nb)), sprintf('B%02d', seq_len(ncol(xb))))
stopifnot(all(colSums(xb > 0) >= 3), !anyDuplicated(eb))


#--------------------------------------------------------
# A TITAN2 run without bootstraps, and the order it drew
# for tied gradient values (replayed with the same seed).
#--------------------------------------------------------
run <- function (env, x, seed, ms = 5, perm = 100, ivTot = FALSE, imax = FALSE) {
  set.seed(seed)
  r <- quiet(titan(env, as.data.frame(x), minSplt = ms, numPerm = perm, boot = FALSE,
                   imax = imax, ivTot = ivTot, ncpus = 1, messaging = FALSE))
  set.seed(seed)
  ep <- quiet(TITAN2:::env.part(env, as.data.frame(x), minSplt = ms))
  cl <- ep[[7]]
  nt <- ncol(x)
  K  <- ncol(cl)
  stopifnot(K == length(env) - 2 * ms + 1)
  list(
    order  = order(-rowSums(cl == 1), env),

    grp    = r$ivzScores[seq_len(nt), ],
    z      = r$ivzScores[nt + seq_len(nt), ],
    iv     = r$ivzScores[2 * nt + seq_len(nt), ],
    p      = r$ivzScores[3 * nt + seq_len(nt), ],
    sppmax = r$sppmax,
    sumz   = r$ivz,
    sumzcp = r$sumz.cp,
    srtEnv = r$srtEnv )
}

a <- list(
  x = xa, env = ea,
  main  = run(ea, xa, 101),
  total = run(ea, xa, 102, ivTot = TRUE),
  imax  = run(ea, xa, 103, imax = TRUE),
  ms3   = run(ea, xa, 104, ms = 3) )


#--------------------------------------------------------
# TITAN2's permutations of three splits of a$main: its
# getivz() draws, split by split, sample(group vector)
# numPerm times, after env.part() (replayed: its z to
# 1e-13 at every split).
#--------------------------------------------------------
iv_mine <- function (g1, x) {
  n1 <- sum(g1); n2 <- sum(!g1)
  s1 <- colSums(x[g1, , drop = FALSE]); s2 <- colSums(x[!g1, , drop = FALSE])
  p1 <- colSums(x[g1, , drop = FALSE] > 0); p2 <- colSums(x[!g1, , drop = FALSE] > 0)
  m1 <- s1 / n1; m2 <- s2 / n2
  i1 <- 100 * m1 / (m1 + m2) * p1 / n1; i2 <- 100 * m2 / (m1 + m2) * p2 / n2
  i1[is.na(i1)] <- 0; i2[is.na(i2)] <- 0
  pmax(i1, i2)
}

set.seed(101)
ep <- quiet(TITAN2:::env.part(ea, as.data.frame(xa), minSplt = 5))
cl <- ep[[7]]
K  <- ncol(cl)
keep_k <- c(1L, 23L, K)
draws  <- list(k = keep_k, groups = list(), n_ge = list(), n_gt = list(), z = list())
zmax   <- 0
for (k in seq_len(K)) {
  g  <- t(replicate(100, sample(cl[, k])))
  P  <- apply(g, 1, function (gg) iv_mine(gg == 1, xa))
  ob <- iv_mine(cl[, k] == 1, xa)
  z  <- (ob - rowMeans(P)) / apply(P, 1, stats::sd)
  z[is.na(z)] <- 0
  zmax <- max(zmax, abs(z - a$main$z[, k]))
  if (k %in% keep_k) {
    j <- as.character(k)
    draws$groups[[j]] <- g
    draws$n_ge[[j]]   <- rowSums(P >= ob - 1e-12 * abs(ob))
    draws$n_gt[[j]]   <- rowSums(P >  ob + 1e-12 * abs(ob))
    draws$z[[j]]      <- z
  }
}
stopifnot(zmax < 1e-12)
cat('Replayed TITAN2 z: largest difference', zmax, '\n')


#--------------------------------------------------------
# b: z at every split for 10 seeds, and bootstraps.
#--------------------------------------------------------
zb <- lapply(1:10, function (s) run(eb, xb, 200 + s)$z)

boot <- function (seed) {
  set.seed(seed)
  r <- quiet(titan(eb, as.data.frame(xb), minSplt = 5, numPerm = 100, boot = TRUE,
                   nBoot = 200, ncpus = 1, messaging = FALSE))
  list(sppmax = r$sppmax, sumzcp = r$sumz.cp, ivz = r$ivz, ivz.f = r$ivz.f)
}
b <- list(x = xb, env = eb, z = zb, boot1 = boot(301), boot2 = boot(302))

saveRDS(list(a = a, draws = draws, b = b), 'tests/full/expected/titan.rds', version = 2)
cat('Wrote tests/full/expected/titan.rds\n')
