# (Validation tier. The build tier's tests/full/build/test-distance_decay.r has the rest.)

# distance_decay().
# Fixtures: data-raw/expected/distance_decay.r (vegan 2.7-8's mantel() with
# a supplied permutation matrix; betapart 1.6.1's decay.model(),
# boot.coefs.decay() and zdep()), on vegan's oribatid mites. Least squares
# and the GLM are also checked against stats::lm() and stats::glm() here.

fx <- readRDS(file.path('..', 'expected', 'distance_decay.rds'))

# 20 samples on a plane, whose communities change along it, in two groups.
set.seed(1)
xy <- matrix(runif(40, 0, 10), 20, 2, dimnames = list(paste0('S', 1:20), c('east', 'north')))
cm <- matrix(rpois(20 * 8, 4), 20, 8, dimnames = list(rownames(xy), NULL))


#--------------------------------------------------------
# Arguments.
#--------------------------------------------------------

perms <- t(replicate(9, sample(20)))


#--------------------------------------------------------
# The result: kind, title, parts, printing, plots and the
# methods text.
#--------------------------------------------------------


grDevices::pdf(NULL)
grDevices::dev.off()



#--------------------------------------------------------
# betapart's site-block bootstrap and Z_dep, statistically:
# 2,000 draws each, so the standard errors agree to a few
# percent (their own sampling error is about 1.6%).
#--------------------------------------------------------
res <- distance_decay(
  fx$dm, fx$xy, fx$topo, model = 'exponential', fit = 'glm',
  permutations = 0, n_draws = 2000, cpus = 2 )
expect_identical(res$group, fx$groups)
expect_equal(res$slope, unname(vapply(fx$group_fits, `[[`, 0, 'second')), tolerance = 1e-5)
expect_equal(res$slope_se, unname(fx$boot_sd), tolerance = 0.08)
expect_true(abs(attr(res, 'comparisons')$z - fx$z_dep) < 0.2)

# The least-squares and GLM refits of each permutation give the same
# p-values as the shortcut (least squares), for a larger matrix.
set.seed(2)
xyb <- matrix(runif(240), 120, 2)
cb  <- matrix(rpois(120 * 30, 3), 120, 30)
cb[, 1:5] <- cb[, 1:5] + round(5 * xyb[, 1])
db  <- bray(cb)
res <- distance_decay(db, xyb, permutations = 199, seed = 7, cpus = 2)
b_all <- .Call(mieco:::C_decay_refit, as.vector(dist(xyb)), 1 - as.vector(db), NULL, NULL, c(120L, 0L, 0L, 199L, 7L, 2L))
expect_identical(res$p_value, (sum(abs(b_all[-1]) >= abs(b_all[[1]]) * (1 - 1e-9)) + 1) / 200)

# cpus 1, 2 and 4, larger: least squares and GLM, with groups.
g4 <- rep(c('a', 'b', 'c', 'd'), 30)
for (f in c('ols', 'glm')) {
  rr <- lapply(c(1, 2, 4), function (cp) distance_decay(
    db, xyb, g4, model = 'exponential', fit = f, permutations = 99, n_draws = 100, cpus = cp ))
  expect_identical(rr[[1]], rr[[2]], info = f)
  expect_identical(rr[[1]], rr[[3]], info = f)
}

# More than 50,000 pairs are drawn as a density.
set.seed(3)
xyl <- matrix(runif(640), 320, 2)
dl  <- bray(matrix(rpois(320 * 10, 3), 320, 10) + 1)
res <- distance_decay(dl, xyl, permutations = 0)
grDevices::pdf(NULL)
expect_silent(plot(res))
expect_silent(plot(distance_decay(dl, xyl, log_space = TRUE, permutations = 0)))
# All at one similarity, or all at one distance.
expect_silent(plot(distance_decay(stats::as.dist(matrix(0.5, 320, 320)), xyl, permutations = 0)))
expect_warning(res <- distance_decay(dl, stats::as.dist(matrix(1, 320, 320)), permutations = 0), 'same distance')
expect_silent(plot(res))
grDevices::dev.off()
