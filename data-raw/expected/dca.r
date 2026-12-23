# Writes tests/full/expected/dca.rds: inputs and vegan::decorana()'s results
# for test-dca.r, so that the tests need no reference package.
#
# Run from the package root: Rscript data-raw/expected/dca.r
#
# vegan is GPL: only its outputs are used, never its source (nor that of
# DECORANA, which decorana() carries). Generated with vegan 2.7.8.
#
# Each case holds:
#   name, counts, args  A label, a samples x features matrix, and dca()'s
#                       arguments other than their defaults.
#   warn                TRUE if decorana() warned that an axis had not
#                       converged.
#   sites, species      scores(), display 'sites' and 'species': from the
#                       weighted mean of the samples.
#   evals, decorana     evals (dca()'s `dispersion`) and evals.decorana
#                       (its `eig`).
#   lengths, origin     The range of the raw site scores, and the origin.
#   v                   downweight()'s weights, with iweigh = 1.
#
#
# How decorana()'s rules were found
# ---------------------------------
#
# Descriptions of the method, and the documentation of decorana() and
# CANOCO, leave out numbers that the results depend on. They were found from outputs
# alone, with experiments that anyone can repeat:
#
# 1. Detrending. With iresc = 0, axis 2's species scores u are the weighted
#    means of the detrended sample scores x: C x = u, with C = Dc^-1 P'.
#    With more species than samples, solve it for x, and compare x, times
#    the decorana value, with the sample scores y: y - x is constant within
#    each of 26 equal segments of axis 1, and is the plain mean of three
#    running means of three segments, weighted by sample totals. (Older
#    documentation gives the window as 1, 2, 3, 2, 1, which this is when
#    every segment has the same weight.) Axis 3 needs the order 1, 2, 1, and
#    axis 4 the order 1, 2, 3, 2, 1. With iresc > 0, the earlier axes are the
#    rescaled ones.
# 2. Rescaling moves species along a piecewise linear map. Plotted for
#    iresc = 1 against iresc = 0 with thousands of species, its breaks are
#    evenly spaced over the range of the sample scores, and its slopes s
#    are fixed to rounding by 1 / s^2 = a (v + b), for v the ratio of two
#    sums over each segment's samples (the variance of their species' scores,
#    and 1 less the sum of their squared proportions), each smoothed three
#    times by (1/4, 1/2, 1/4).
# 3. Regressing b on small random changes of the table shows that it depends
#    on the same sums over 20 segments, and on the axis's length: it is
#    0.2 / length once the axis is scaled so that v averages 1 over 20
#    segments. The finished axis has that average too, and the number of
#    breaks is 5 x the scaled length, rounded up, from 10 to 45.
# 4. Where segments are empty, each sum is smoothed once more for every pass
#    that began with a zero, but for the first two segments; and the species
#    furthest from the centre is at the positive end. Samples with one
#    species count 1 - 0.9999 (in single precision) in the second sum.

library(vegan)

data(dune, varespec, mite)

dune <- as.matrix(dune)
vare <- as.matrix(varespec)
mite <- as.matrix(mite)

# Normal response curves along a gradient of `len` SD, with uneven depths.
gradient <- function (seed, n, p, len, mu = 3) {
  set.seed(seed)
  g <- runif(n, 0, len)
  u <- runif(p, -1, len + 1)
  x <- matrix(rpois(n * p, mu * rgamma(n, 3, 3) * exp(-outer(g, u, '-') ^ 2 / 2)), n, p)
  x <- x[rowSums(x > 0) > 1, , drop = FALSE]
  x <- x[, colSums(x) > 0, drop = FALSE]
  dimnames(x) <- list(sprintf('S%02d', seq_len(nrow(x))), sprintf('F%02d', seq_len(ncol(x))))
  x
}

# Two stretches of a gradient with nothing between them, and a sample with
# one species: segments without samples.
gap <- gradient(11, 60, 60, 8)
g   <- cca(gap)$CA$u[, 1]
gap <- gap[rank(g) <= 18 | rank(g) >= 40, ]
gap <- gap[, colSums(gap) > 0] * 100
one <- rbind(gap, One = 0)
one['One', which.max(colSums(one > 0))] <- 500

cs <- function (name, counts, ...) list(name = name, counts = counts, args = list(...))

cases <- list(
  cs('dune',                 dune),
  cs('dune, downweighted',   dune, downweight = TRUE),
  cs('dune, no rescaling',   dune, n_rescales = 0),
  cs('dune, 1 rescaling',    dune, n_rescales = 1),
  cs('dune, 10 segments',    dune, n_segments = 10),
  cs('varespec',             vare),
  cs('varespec, downweighted', vare, downweight = TRUE),
  cs('varespec, 46 segments, 10 rescalings', vare, n_segments = 46, n_rescales = 10),
  cs('varespec, no rescaling, downweighted', vare, n_rescales = 0, downweight = TRUE),
  cs('mite',                 mite),
  cs('mite, downweighted, 40 segments', mite, downweight = TRUE, n_segments = 40),
  cs('short gradient',       gradient(1, 40, 60, 1)),
  cs('long gradient',        gradient(2, 60, 70, 7)),
  cs('very long gradient',   gradient(3, 90, 90, 14)),
  cs('empty segments',       gap),
  cs('empty segments, downweighted', gap, downweight = TRUE),
  cs('a sample of one species', one) )

for (i in seq_along(cases)) {
  z    <- cases[[i]]
  a    <- utils::modifyList(list(n_segments = 26, n_rescales = 4, downweight = FALSE), z$args)
  warn <- FALSE
  d <- withCallingHandlers(
    decorana(z$counts, iweigh = as.integer(a$downweight), iresc = a$n_rescales, mk = a$n_segments),
    warning = function (w) { warn <<- TRUE; message(z$name, ': ', conditionMessage(w)); invokeRestart('muffleWarning') } )
  cases[[i]] <- c(z, list(
    warn     = warn,
    sites    = unclass(scores(d, display = 'sites'))[, ],
    species  = unclass(scores(d, display = 'species'))[, ],
    evals    = unname(d$evals),
    decorana = unname(d$evals.decorana),
    lengths  = unname(apply(d$rproj, 2, function (y) diff(range(y)))),
    origin   = unname(d$origin),
    v        = if (a$downweight) attr(downweight(z$counts), 'v') ))
}

saveRDS(list(cases = cases), 'tests/full/expected/dca.rds', version = 2)
