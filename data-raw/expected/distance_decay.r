# Expected results for tests/full/{build,validation}/test-distance_decay.r, from vegan 2.7-8
# and betapart 1.6.1 (both GPL: run for their outputs only) on the oribatid
# mites (vegan's `mite`, `mite.xy` and `mite.env`). Run from the package
# root:
#
#     Rscript data-raw/expected/distance_decay.r
#
# Writes tests/full/expected/distance_decay.rds.
#
# * vegan::mantel() with a supplied permutation matrix: the Pearson r of
#   1 - d against the geographic distances, and its permuted values, from
#   which the test computes the two-sided p-value that distance_decay()
#   must give for the linear model with the same matrix.
# * betapart::decay.model(): the exponential and power models, fitted by
#   nonlinear least squares, which fit = 'glm' must match to betapart's
#   convergence tolerance (its first.parameter is exp(intercept)).
# * betapart::boot.coefs.decay() and zdep(): the site-block bootstrap's
#   standard errors of the slopes of two groups (the mites on the two
#   topographies), and Z_dep for the slopes, from many draws, which
#   distance_decay() must match statistically (its draws differ).

library(vegan)
library(betapart)

data(mite)
data(mite.xy)
data(mite.env)

n   <- nrow(mite)
dm  <- vegdist(mite, 'bray')
xy  <- as.matrix(mite.xy)
geo <- dist(xy)
sim <- 1 - dm

set.seed(1)
perms <- shuffleSet(n, 199)
attributes(perms) <- list(dim = dim(perms))

mt <- mantel(sim, geo, method = 'pearson', permutations = perms)


# decay.model()'s fits: exponential and power, of all the samples.
fit <- function (model.type) {
  m <- decay.model(sim, geo, model.type = model.type, y.type = 'similarities', perm = 9)
  c(first = unname(m$first.parameter), second = unname(m$second.parameter),
    pseudo_r2 = unname(m$pseudo.r.squared))
}
exponential <- fit('exponential')
power       <- fit('power')


# The two topographies' slopes, and their comparison.
topo <- as.character(mite.env$Topo)
grp  <- lapply(split(seq_len(n), topo), function (i) {
  decay.model(as.dist(as.matrix(sim)[i, i]), dist(xy[i, ]),
              model.type = 'exponential', y.type = 'similarities', perm = 9)
})

set.seed(2)
boot <- lapply(grp, function (m) boot.coefs.decay(m, resamples = 2000)$sd.boot[['second.parameter']])
set.seed(3)
zd   <- zdep(grp[[1]], grp[[2]], resamples = 2000)

saveRDS(
  object = list(
    dm          = dm,
    xy          = xy,
    topo        = topo,
    perms       = perms,
    mantel_r    = unname(mt$statistic),
    mantel_perm = unname(mt$perm),
    exponential = exponential,
    power       = power,
    groups      = names(grp),
    group_fits  = lapply(grp, function (m) c(first = unname(m$first.parameter), second = unname(m$second.parameter))),
    boot_sd     = unlist(boot),
    z_dep       = zd['Second parameter', 'Z.dep'] ),
  file    = 'tests/full/expected/distance_decay.rds',
  version = 2 )
