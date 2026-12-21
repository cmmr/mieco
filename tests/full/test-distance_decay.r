# distance_decay().
# Fixtures: data-raw/expected/distance_decay.r (vegan 2.7-8's mantel() with
# a supplied permutation matrix; betapart 1.6.1's decay.model(),
# boot.coefs.decay() and zdep()), on vegan's oribatid mites. Least squares
# and the GLM are also checked against stats::lm() and stats::glm() here.

fx <- readRDS(file.path('expected', 'distance_decay.rds'))

# 20 samples on a plane, whose communities change along it, in two groups.
set.seed(1)
xy <- matrix(runif(40, 0, 10), 20, 2, dimnames = list(paste0('S', 1:20), c('east', 'north')))
cm <- matrix(rpois(20 * 8, 4), 20, 8, dimnames = list(rownames(xy), NULL))
cm[, 1:3] <- cm[, 1:3] + round(xy[, 1])
dm   <- bray(cm)
meta <- data.frame(xy, grp = rep(c('a', 'b'), 10), blk = rep(1:4, each = 5),
                   t = seq(0, 19), stringsAsFactors = FALSE)

S <- 1 - as.vector(dm)
D <- as.vector(dist(xy))

# The pairs within the samples `i`.
sub <- function (v, i) as.vector(as.dist(as.matrix(stats::as.dist(v))[i, i]))
pk  <- function (v) { m <- matrix(0, 20, 20); m[lower.tri(m)] <- v; m + t(m) }
within <- function (v, i) { m <- pk(v)[i, i]; m[lower.tri(m)] }



#--------------------------------------------------------
# Least squares: stats::lm() on the pairs, every model.
#--------------------------------------------------------
res <- distance_decay(dm, xy, permutations = 0)
cf  <- stats::coef(stats::lm(S ~ D))
expect_equal(res$intercept, unname(cf[[1]]), tolerance = 1e-12)
expect_equal(res$slope, unname(cf[[2]]), tolerance = 1e-12)
expect_equal(res$r_squared, summary(stats::lm(S ~ D))$r.squared, tolerance = 1e-12)
expect_true(is.na(res$p_value) && is.na(res$halving_distance) && is.na(res$slope_se))

res <- distance_decay(dm, xy, log_space = TRUE, permutations = 0)
cf  <- stats::coef(stats::lm(S ~ log10(D)))
expect_equal(c(res$intercept, res$slope), unname(cf), tolerance = 1e-12)

res <- distance_decay(dm, xy, model = 'exponential', permutations = 0)
fm  <- stats::lm(log(S) ~ D)
expect_equal(c(res$intercept, res$slope), unname(stats::coef(fm)), tolerance = 1e-12)
expect_equal(res$r_squared, summary(fm)$r.squared, tolerance = 1e-12)
expect_equal(res$halving_distance, -log(2) / res$slope, tolerance = 1e-14)

res <- distance_decay(dm, xy, model = 'power', permutations = 0)
expect_equal(c(res$intercept, res$slope), unname(stats::coef(stats::lm(log(S) ~ log(D)))), tolerance = 1e-12)

# Dissimilarities: the same line, upside down.
r1 <- distance_decay(dm, xy, permutations = 0)
r2 <- distance_decay(dm, xy, similarity = FALSE, permutations = 0)
expect_equal(r2$slope, -r1$slope, tolerance = 1e-12)
expect_equal(r2$intercept, 1 - r1$intercept, tolerance = 1e-12)
expect_identical(names(as.data.frame(r2, part = 'pairs'))[[5]], 'dissimilarity')



#--------------------------------------------------------
# The GLM: stats::glm(gaussian(link = 'log')), tightly
# converged.
#--------------------------------------------------------
x  <- as.vector(dist(fx$xy))
y  <- 1 - as.vector(fx$dm)
ctl <- stats::glm.control(epsilon = 1e-15, maxit = 200)
for (m in c('exponential', 'power')) {
  xm  <- if (m == 'power') log(x) else x
  g   <- stats::glm(y ~ xm, family = stats::gaussian(link = 'log'), control = ctl, start = c(log(mean(y)), 0))
  res <- distance_decay(fx$dm, fx$xy, model = m, fit = 'glm', permutations = 0)
  expect_equal(c(res$intercept, res$slope), unname(stats::coef(g)), tolerance = 1e-9, info = m)
  expect_equal(res$r_squared, 1 - g$deviance / g$null.deviance, tolerance = 1e-9, info = m)
  # betapart's nonlinear least squares, to its tolerance; its first
  # parameter is exp(intercept).
  expect_equal(c(exp(res$intercept), res$slope, res$r_squared), unname(fx[[m]]), tolerance = 1e-5, info = m)
}



#--------------------------------------------------------
# The test: vegan::mantel()'s permuted r, given the same
# permutations, two-sided.
#--------------------------------------------------------
res <- distance_decay(fx$dm, fx$xy, permutations = fx$perms, cpus = 1)
expect_equal(res$slope / stats::sd(y) * stats::sd(x), fx$mantel_r, tolerance = 1e-12)
p_ref <- (sum(abs(fx$mantel_perm) >= abs(fx$mantel_r) - sqrt(.Machine$double.eps)) + 1) / 200
expect_identical(res$p_value, p_ref)
expect_identical(attr(res, 'permutation'), 'supplied matrix')
expect_identical(attr(res, 'n_perm'), 199L)

# Refitting the slope for each permutation gives the same p-value: the
# permuted slopes are the permuted correlations times a constant.
xt <- as.vector(dist(xy))
b_all <- .Call(mieco:::C_decay_refit, xt, S, NULL, NULL, c(20L, 0L, 0L, 199L, 3L, 1L))
res   <- distance_decay(dm, xy, permutations = 199, seed = 3, cpus = 1)
expect_equal(b_all[[1]], res$slope, tolerance = 1e-14)
expect_identical(res$p_value, (sum(abs(b_all[-1]) >= abs(b_all[[1]]) * (1 - 1e-9)) + 1) / 200)

# The GLM's permutations refit; the identity first.
res <- distance_decay(dm, xy, model = 'exponential', fit = 'glm', permutations = 99, seed = 3, cpus = 1)
b_all <- .Call(mieco:::C_decay_refit, xt, S, NULL, NULL, c(20L, 1L, 0L, 99L, 3L, 1L))
expect_equal(b_all[[1]], res$slope, tolerance = 1e-14)
expect_identical(res$p_value, (sum(abs(b_all[-1]) >= abs(b_all[[1]]) * (1 - sqrt(.Machine$double.eps))) + 1) / 100)



#--------------------------------------------------------
# Groups: each fitted from its own pairs, and compared.
#--------------------------------------------------------
res <- distance_decay(dm, xy, 'grp', meta, permutations = 49, n_draws = 99, cpus = 1)
expect_identical(res$group, c('a', 'b'))
expect_identical(res$n_samples, c(10L, 10L))
expect_identical(res$n_pairs, c(45L, 45L))
for (k in 1:2) {
  i  <- which(meta$grp == res$group[[k]])
  cf <- stats::coef(stats::lm(within(S, i) ~ within(D, i)))
  expect_equal(c(res$intercept[[k]], res$slope[[k]]), unname(cf), tolerance = 1e-12)
  # Each group's test permutes its own samples.
  one <- distance_decay(as.dist(as.matrix(dm)[i, i]), xy[i, ], permutations = 49, cpus = 1)
  expect_identical(res$p_value[[k]], one$p_value)
}
cmp <- attr(res, 'comparisons')
expect_identical(names(cmp), c('group1', 'group2', 'slope_diff', 'z', 'p_value', 'p_adjusted'))
expect_equal(cmp$slope_diff, res$slope[[1]] - res$slope[[2]], tolerance = 1e-14)
expect_true(all(res$slope_se > 0))
expect_equal(cmp$p_value, 2 * stats::pnorm(-abs(cmp$z)), tolerance = 1e-14)
expect_identical(attr(res, 'n_draws'), 99L)
expect_identical(as.data.frame(res, part = 'comparisons'), cmp)

# Three groups: three comparisons, adjusted together.
g3  <- rep(c('a', 'b', 'c'), length.out = 20)
res <- distance_decay(dm, xy, g3, permutations = 0, n_draws = 50, p_adjust = 'bonferroni', cpus = 1)
cmp <- attr(res, 'comparisons')
expect_identical(nrow(cmp), 3L)
expect_equal(cmp$p_adjusted, pmin(1, 3 * cmp$p_value), tolerance = 1e-14)
# Groups given as values (too long for the history's arguments) still
# count as groups in the methods paragraph.
expect_true(grepl('Z_dep', methods_text(res)[['text']], fixed = TRUE))
expect_true(all(is.na(res$p_value)))

# No comparison: compare = FALSE, or one group.
res <- distance_decay(dm, xy, 'grp', meta, compare = FALSE, permutations = 0)
expect_null(attr(res, 'comparisons'))
expect_true(all(is.na(res$slope_se)))
expect_identical(result_parts(res), c('fits', 'pairs'))
res <- distance_decay(dm, xy, rep('x', 20), permutations = 0)
expect_null(attr(res, 'comparisons'))
expect_identical(res$group, 'x')

# A group of 2 samples has one pair, and no slope; one of 1 has none.
g   <- c(rep('a', 17), 'b', 'b', 'c')
res <- distance_decay(dm, xy, g, permutations = 9, n_draws = 20, cpus = 1)
expect_identical(res$n_pairs, c(136L, 1L, 0L))
expect_true(!is.na(res$slope[[1]]) && all(is.na(res$slope[2:3])) && all(is.na(res$p_value[2:3])))
expect_true(all(is.na(attr(res, 'comparisons')$p_value)))

# Missing groups: those samples are left out (?mieco_missing).
gna <- meta$grp
gna[[3]] <- NA
expect_warning(res <- distance_decay(dm, xy, gna, permutations = 0, compare = FALSE), class = 'mieco_na_dropped')
expect_identical(sum(res$n_samples), 19L)



#--------------------------------------------------------
# `space` in its forms, and samples matched by name.
#--------------------------------------------------------
ref <- distance_decay(dm, xy, permutations = 19, cpus = 1)
same <- function (r) expect_equal(as.data.frame(r), as.data.frame(ref), tolerance = 1e-14)
same(distance_decay(dm, dist(xy), permutations = 19, cpus = 1))
same(distance_decay(dm, as.matrix(dist(xy)), permutations = 19, cpus = 1))
same(distance_decay(dm, as.data.frame(xy), permutations = 19, cpus = 1))
same(distance_decay(dm, c('east', 'north'), data = meta, permutations = 19, cpus = 1))
same(distance_decay(dm, xy[20:1, ], permutations = 19, cpus = 1))
same(distance_decay(dm, c('east', 'north'), data = meta[20:1, ], permutations = 19, cpus = 1))

# One value per sample: a time, whose differences are the distances.
r1 <- distance_decay(dm, 't', data = meta, permutations = 0)
r2 <- distance_decay(dm, dist(meta$t), permutations = 0)
r3 <- distance_decay(dm, stats::setNames(meta$t, rownames(meta)), permutations = 0)
expect_equal(r1$slope, r2$slope, tolerance = 1e-14)
expect_equal(r3$slope, r2$slope, tolerance = 1e-14)

# Strata: permutations within blocks, as mantel()'s.
r1 <- distance_decay(dm, 'north', strata = 'blk', data = meta, permutations = 99, cpus = 1)
r2 <- distance_decay(dm, 'north', data = meta, permutations = 99, cpus = 1)
m1 <- mantel(dm, 'north', meta, strata = 'blk', alternative = 'two.sided', permutations = 99, cpus = 1)
m2 <- mantel(dm, 'north', meta, alternative = 'two.sided', permutations = 99, cpus = 1)
expect_identical(attr(r1, 'permutation'), 'within strata')
expect_identical(c(r1$p_value, r2$p_value), c(m1$p_value, m2$p_value))
expect_false(identical(r1$p_value, r2$p_value))



#--------------------------------------------------------
# Distances of 0 and similarities of 0.
#--------------------------------------------------------
xy0 <- xy
xy0[2, ] <- xy0[1, ]
res <- distance_decay(dm, xy0, permutations = 0)
expect_true(is.finite(res$slope))
expect_error(distance_decay(dm, xy0, model = 'power'), 'S1.*S2.*distance 0.*power')
expect_error(distance_decay(dm, xy0, log_space = TRUE), 'distance 0.*log_space = FALSE')

dz <- fx$dm   # one pair has nothing in common
expect_error(distance_decay(dz, fx$xy, model = 'exponential'), 'similarity 0.*fit = "glm"')
# An input error about `fit`, the setting to change, with the pair's samples.
e <- tryCatch(distance_decay(dz, fx$xy, model = 'power'), mieco_input_error = function (e) e)
expect_identical(e$arg, 'fit')
expect_identical(length(e$samples), 2L)
expect_true(grepl('least-squares fit (`fit = "ols"`) of the power model', conditionMessage(e), fixed = TRUE))
expect_true(is.finite(distance_decay(dz, fx$xy, model = 'exponential', fit = 'glm', permutations = 0)$slope))
expect_true(is.finite(distance_decay(dz, fx$xy, permutations = 0)$slope))

# Every pair at the same distance: no slope. Every similarity equal: a
# slope of 0, and no test.
eq <- stats::dist(diag(4))
expect_warning(res <- distance_decay(bray(cm[1:4, ]), eq, permutations = 9), 'same distance')
expect_true(is.na(res$slope))
res <- distance_decay(stats::as.dist(matrix(0.5, 5, 5)), xy[1:5, ], permutations = 9)
expect_identical(res$slope, 0)
expect_true(is.na(res$p_value))
expect_warning(
  res <- distance_decay(stats::as.dist(matrix(1, 5, 5)), xy[1:5, ], model = 'exponential', fit = 'glm', permutations = 9),
  'mean similarity is 0' )
expect_true(is.na(res$slope))

# A GLM whose best fit is a step: no finite slope.
ds <- stats::as.dist(matrix(1, 5, 5))
ds[1] <- 0   # samples 1 and 2, the closest, are alike; the rest share nothing
xs <- cbind(c(0, 0.1, 3, 6, 9), 0)
expect_warning(
  res <- distance_decay(ds, xs, model = 'exponential', fit = 'glm', permutations = 9),
  'did not converge.*step' )
expect_true(is.na(res$slope) && is.na(res$intercept) && is.na(res$p_value))

# The same within a group: the warning names it.
gs <- c('a', 'a', 'a', 'a', 'b', 'b', 'b')
xs <- unname(rbind(diag(4), xy[5:7, 1:2] %*% matrix(1, 2, 4)))
expect_warning(
  res <- distance_decay(bray(cm[1:7, ]), dist(xs), gs, permutations = 0, compare = FALSE),
  "In group 'a', every pair is at the same distance" )
expect_true(is.na(res$slope[[1]]) && !is.na(res$slope[[2]]))

# Every sample in a group of its own: no pairs at all.
res <- distance_decay(dm, xy, seq_len(20), permutations = 0, compare = FALSE)
expect_true(all(res$n_pairs == 0L) && all(is.na(res$slope)))
expect_identical(nrow(as.data.frame(res, part = 'pairs')), 0L)

# Unnamed samples, and many pairs of similarity 0, in messages.
d0 <- stats::as.dist(matrix(c(0, 1, 1, 0.5, 1, 0, 1, 0.5, 1, 1, 0, 0.5, 0.5, 0.5, 0.5, 0), 4))
expect_error(distance_decay(d0, unname(xy[1:4, ]), model = 'exponential'), "'1', '2' have similarity 0 \\(as do 2 other pairs\\)")
expect_error(distance_decay(d0, rbind(c(0, 0), c(0, 0), c(1, 2), c(3, 1)), model = 'power', fit = 'glm'), "'1', '2' at distance 0")



#--------------------------------------------------------
# Arguments.
#--------------------------------------------------------
expect_error(distance_decay(dm), '`space` is required')
expect_error(distance_decay(dm, xy, model = 'cubic'), '`model` must be one of')
expect_error(distance_decay(dm, xy, fit = 'nls'), '`fit` must be one of')
expect_error(distance_decay(dm, xy, fit = 'glm'), 'for the exponential and power models')
expect_error(distance_decay(dm, xy, model = 'power', log_space = TRUE), '`log_space = TRUE` is for the linear model')
expect_error(distance_decay(dm, xy, model = 'exponential', similarity = FALSE), 'use `similarity = TRUE`')
expect_error(distance_decay(dm, xy, log_space = NA), '`log_space` must be TRUE or FALSE')
expect_error(distance_decay(dm, xy, n_draws = 1), '`n_draws` must be a whole number')
expect_error(distance_decay(dm, xy, p_adjust = 'nope'), '`p_adjust` must be one of')
expect_error(distance_decay(dm * 3, xy), 'above 1')
expect_error(distance_decay(dm, 'east'), "`space` names a column, but `data` is not given")
expect_error(distance_decay(dm, c('east', 'nope'), data = meta), '`space` names columns that are not in `data`')
expect_error(distance_decay(dm, 'grp', data = meta), "is not numeric")
expect_error(distance_decay(dm, xy[1:10, ]), '`space`')
perms <- t(replicate(9, sample(20)))
expect_error(distance_decay(dm, xy, strata = meta$blk, permutations = perms), 'not both')
expect_error(distance_decay(dm, xy, meta$grp, permutations = perms), 'cannot be used with `groups`')
res <- distance_decay(bray(cm * 3), xy * 2, permutations = 0)  # 1 - d needs no change of scale
expect_equal(res$slope, distance_decay(dm, xy, permutations = 0)$slope / 2, tolerance = 1e-12)



#--------------------------------------------------------
# The result: kind, title, parts, printing, plots and the
# methods text.
#--------------------------------------------------------
res <- distance_decay(dm, xy, 'grp', meta, model = 'exponential', permutations = 19, n_draws = 20, cpus = 1)
expect_true(is_mieco(res, 'distance_decay') && is.data.frame(res))
expect_identical(names(res), c('group', 'n_samples', 'n_pairs', 'intercept', 'slope', 'p_value',
                               'r_squared', 'slope_se', 'halving_distance'))
expect_identical(attr(res, '.mieco')$title, 'Distance decay of Bray-Curtis Dissimilarity')
expect_identical(attr(res, '.mieco')$plots, 'scatter')
expect_identical(result_parts(res), c('fits', 'comparisons', 'pairs'))
fits <- as.data.frame(res)
expect_identical(class(fits), 'data.frame')
expect_identical(names(fits), names(res))
pr <- as.data.frame(res, part = 'pairs')
expect_identical(names(pr), c('item1', 'item2', 'group', 'distance', 'similarity'))
expect_identical(nrow(pr), 90L)
expect_identical(pr$item1[[1]], 'S1')
expect_identical(pr$item2[[1]], 'S3')
expect_equal(pr$distance[[1]], sqrt(sum((xy[1, ] - xy[3, ])^2)), tolerance = 1e-14)
expect_equal(pr$similarity[[1]], 1 - as.matrix(dm)[1, 3], tolerance = 1e-14)

out <- capture.output(print(res))
expect_true(any(grepl('ln S = a + b x (least squares)', out, fixed = TRUE)))
expect_true(any(grepl('Slope comparisons', out, fixed = TRUE)))
out <- capture.output(print(distance_decay(dm, xy, similarity = FALSE, log_space = TRUE, permutations = 0)))
expect_true(any(grepl('D = a + b log10(x)', out, fixed = TRUE)))
out <- capture.output(print(distance_decay(dm, xy, model = 'power', fit = 'glm', permutations = 0)))
expect_true(any(grepl('ln S = a + b ln(x) (Gaussian GLM, log link)', out, fixed = TRUE)))

# Unnamed samples are numbered.
un <- distance_decay(stats::as.dist(unname(as.matrix(dm))), unname(xy), permutations = 0)
expect_identical(as.data.frame(un, part = 'pairs')$item1[[1]], '1')

mt <- methods_text(res)
expect_true(grepl('distance decay of community similarity', mt[['text']], fixed = TRUE))
expect_true(grepl('Z_dep', mt[['text']], fixed = TRUE))
expect_true(all(c('nekola1999', 'martindevasa2022') %in% names(mt)))

grDevices::pdf(NULL)
expect_identical(plot(res), res)
expect_silent(plot_scatter(res, points = FALSE, legend = FALSE, col = c('red', 'blue')))
expect_silent(plot(distance_decay(dm, xy, model = 'power', permutations = 0)))
expect_silent(plot(distance_decay(dm, xy, log_space = TRUE, permutations = 9)))
expect_silent(plot(distance_decay(dm, xy, g, permutations = 0, compare = FALSE)))
expect_silent(plot(distance_decay(dm, xy, similarity = FALSE, permutations = 0)))
expect_error(plot_scatter(res, points = NA), '`points` must be TRUE or FALSE')
bad <- res
attr(bad, 'pairs') <- NULL
expect_error(mieco:::plot_mieco_distance_decay(bad), 'distance_decay\\(\\) result')
bad <- res
attr(bad, 'pairs')$distance[] <- NA
expect_error(mieco:::plot_mieco_distance_decay(bad), 'no pairs')
grDevices::dev.off()

# Distances that carry their units (geo_dist()'s): on the x axis, and in
# the printout; arithmetic on the distances drops them.
gd  <- geo_dist(cbind(lon = xy[, 1] / 10, lat = 40 + xy[, 2] / 10))
res <- distance_decay(dm, gd, permutations = 0)
expect_identical(attr(res, 'units'), 'km')
expect_identical(decay_xlab(res), 'Distance (km)')
expect_identical(decay_xlab(distance_decay(dm, geo_dist(cbind(xy[, 1] / 10, 40 + xy[, 2] / 10), units = 'm'),
                                           log_space = TRUE, permutations = 0)), 'Distance (m, log scale)')
expect_true(any(grepl('Distances in km', capture.output(print(res)), fixed = TRUE)))
expect_null(attr(distance_decay(dm, xy, permutations = 0), 'units'))
expect_identical(decay_xlab(distance_decay(dm, xy, log_space = TRUE, permutations = 0)), 'Distance (log scale)')
expect_identical(decay_xlab(distance_decay(dm, xy, permutations = 0)), 'Distance')
expect_null(attr(gd * 1000, 'units'))
expect_null(attr(distance_decay(dm, gd * 1000, permutations = 0), 'units'))
grDevices::pdf(NULL)
expect_identical(plot(res), res)
grDevices::dev.off()



#--------------------------------------------------------
# Results are the same for any cpus.
#--------------------------------------------------------
r1 <- distance_decay(dm, xy, 'grp', meta, model = 'exponential', fit = 'glm', permutations = 49, n_draws = 50, cpus = 1)
r2 <- distance_decay(dm, xy, 'grp', meta, model = 'exponential', fit = 'glm', permutations = 49, n_draws = 50, cpus = 2)
expect_identical(r1, r2)



# ---- validation ----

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
