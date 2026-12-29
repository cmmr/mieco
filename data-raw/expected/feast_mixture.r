# Writes tests/full/expected/feast_mixture.rds: one simulated mixture (seed 51 of
# the simulator in tests/full/validation/test-feast.r), and what
# SourceTracker2 (2.0.1-dev, BSD-3; NumPy 2.5.5) gives for it: `st2`, the
# means of its gibbs() with alpha1 = 0.001, alpha2 = 0.1, beta = 10, 5
# restarts, 50 burn-in passes and no rarefaction, over seeds 1 to 4
# (2026-12-26; standard deviations up to 0.0034).
#
#   Rscript data-raw/expected/feast_mixture.r
#
# From the root of the repository. The counts depend on the machine (the
# test says why): `st2` belongs to those that R 4.3.3 draws with the
# reference BLAS, whose sum of i * counts[i] is checked.

src  <- parse('tests/full/validation/test-feast.r')
is_sim <- vapply(src, function (e) is.call(e) && identical(e[[2L]], quote(sim)), NA)
eval(src[is_sim][[1L]])

s     <- sim(51, K = 3L, overlap = 0, unk = 0.3, depth = 3000L)
s$gamma <- NULL
s$st2 <- rbind(c(0.0522, 0.4368, 0.1622, 0.3488), c(0.2630, 0.1656, 0.5200, 0.0514), c(0.7241, 0.0609, 0.1764, 0.0386),
               c(0.5457, 0.2149, 0.1094, 0.1300), c(0.5289, 0.2004, 0.0346, 0.2361), c(0.0612, 0.3953, 0.4882, 0.0554))
stopifnot(sum(as.double(seq_along(s$counts)) * s$counts) == 18650565)
saveRDS(s, 'tests/full/expected/feast_mixture.rds', compress = 'xz', version = 2)
