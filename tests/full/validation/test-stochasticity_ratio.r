# (Validation tier. The build tier's tests/full/build/test-stochasticity_ratio.r has the rest.)

# stochasticity_ratio().
# Fixtures: data-raw/expected/stochasticity_ratio.r (NST 3.1.10's
# taxo.null(), cNST(), nst.boot() and tNST(), GPL-2, run for their outputs
# only), on a table of 12 samples in two groups.

fx <- readRDS(file.path('..', 'expected', 'stochasticity_ratio.rds'))

counts <- fx$counts
groups <- fx$groups
tabs   <- fx$null_tables


#--------------------------------------------------------
# The result.
#--------------------------------------------------------


# Plots.
pdf(NULL)
dev.off()


#--------------------------------------------------------
# Edge cases.
#--------------------------------------------------------

pdf(NULL)
dev.off()



#--------------------------------------------------------
# Many draws: tNST()'s null expectations (9,999 draws)
# within their Monte Carlo error, for 'pf' and 'pe', and
# its MST.
#--------------------------------------------------------
for (nm in c('pf', 'pe')) {
  res <- stochasticity_ratio(counts, groups, null_model = nm, n_draws = 20000, compare = FALSE, cpus = 2L)
  pr  <- attr(res, 'pairs')
  ref <- fx$tnst[[nm]]$pairs
  key <- function (a, b) paste(pmin(a, b), pmax(a, b))
  ref <- ref[match(key(pr$item1, pr$item2), key(ref$name1, ref$name2)), ]
  se  <- ref$sd * sqrt(1 / 9999 + 1 / 20000)
  z   <- (pr$null_similarity - ref$E) / se
  expect_true(max(abs(z)) < 4.5, info = nm)
  expect_true(abs(mean(z)) < 1, info = nm)
  rg <- fx$tnst[[nm]]$groups
  rg <- rg[match(res$group, rg$group), ]
  expect_equal(res$mst, rg$mst, tolerance = 0.01, info = nm)
  expect_equal(res$st, rg$st, tolerance = 0.01, info = nm)
}

# The bootstrap's spread, as nst.boot()'s (999 resamples of 40 tables).
res <- mieco:::sr_core(counts, groups, NULL, 'jaccard', 'pf', TRUE, 1L, TRUE, 999L,
                       'holm', 1L, 3L, 2L, null_tables = tabs)
bs  <- attr(res, 'bootstrap')
for (ix in c('st', 'nst', 'mst')) for (g in res$group) {
  theirs <- stats::sd(fx$boot_values[[toupper(ix)]][[g]])
  ours   <- bs$sd[bs$index == ix & bs$group == g]
  expect_true(abs(ours / theirs - 1) < 0.15, info = paste(ix, g))
}

# A larger table: cpus 1, 2 and 4, every null model.
set.seed(3)
big <- t(rmultinom(60, 400, rexp(150)^2))
dimnames(big) <- list(paste0('s', 1:60), paste0('f', 1:150))
bg  <- rep(c('a', 'b', 'c'), 20)
for (nm in c('pf', 'pe', 'ff')) {
  r1 <- stochasticity_ratio(big, bg, null_model = nm, n_draws = 200, n_bootstraps = 99, cpus = 1L)
  for (cp in c(2L, 4L))
    expect_identical(r1, stochasticity_ratio(big, bg, null_model = nm, n_draws = 200, n_bootstraps = 99, cpus = cp), info = paste(nm, cp))
}
