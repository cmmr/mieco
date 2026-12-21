# stochasticity_ratio().
# Fixtures: data-raw/expected/stochasticity_ratio.r (NST 3.1.10's
# taxo.null(), cNST(), nst.boot() and tNST(), GPL-2, run for their outputs
# only), on a table of 12 samples in two groups.

fx <- readRDS(file.path('expected', 'stochasticity_ratio.rds'))
sr <- function (...) stochasticity_ratio(..., cpus = 1L)

# The ratios as NST computes them, from observed similarities `C` and null
# similarities `R` (pairs x draws) of one group of pairs: Ning et al.'s
# Eqs. 1-15 and Liang et al.'s MST.
xi <- function (x, y) ifelse(x > y, (x - y) / x, ifelse(x < y, (y - x) / (1 - x), 0))
ref_ratios <- function (C, R, w = rep(1, length(C))) {
  E  <- rowMeans(R)
  cd <- ifelse(C >= E, 1, 0)
  m  <- min(colSums(w * xi(R, E)))
  xc <- xi(C, E)
  xd <- xi(cd, E)
  c(st  = sum(w * (1 - xc)) / sum(w),
    nst = 1 - (sum(w * xc) - m) / (sum(w * xd) - m),
    mst = sum(w * ifelse(xd > 0, 1 - xc / xd, 1)) / sum(w))
}

counts <- fx$counts
groups <- fx$groups
tabs   <- fx$null_tables
core   <- function (metric, weighted, ...)
  mieco:::sr_core(counts, groups, NULL, metric, 'pf', weighted, 1L, !is.null(list(...)$boot_draws), 1L,
                  'holm', 1L, 0L, 1L, null_tables = tabs, ...)



#--------------------------------------------------------
# Given NST's null tables, cNST()'s ratios exactly.
#--------------------------------------------------------
for (m in c('ruzicka', 'bray', 'jaccard', 'sorensen')) {
  w   <- m %in% c('ruzicka', 'bray')
  res <- core(if (m %in% c('ruzicka', 'jaccard')) 'jaccard' else 'bray', w)
  expect_identical(attr(res, 'metric'), m)
  expect_identical(attr(res, 'n_draws'), length(tabs))
  ref <- fx$cnst_groups[[m]]
  ref <- ref[match(res$group, ref$group), ]
  expect_equal(res$st,  ref$st,  tolerance = 1e-12, info = m)
  expect_equal(res$nst, ref$nst, tolerance = 1e-12, info = m)
  expect_equal(res$mst, ref$mst, tolerance = 1e-12, info = m)

  pr  <- attr(res, 'pairs')
  rp  <- fx$cnst_pairs[[m]]
  key <- function (a, b) paste(pmin(a, b), pmax(a, b))
  rp  <- rp[match(key(pr$item1, pr$item2), key(rp$name1, rp$name2)), ]
  expect_equal(pr$similarity,      rp$C,   tolerance = 1e-12, info = m)
  expect_equal(pr$null_similarity, rp$E,   tolerance = 1e-12, info = m)
  expect_equal(pr$st,              rp$st,  tolerance = 1e-12, info = m)
  expect_equal(pr$mst,             rp$mst, tolerance = 1e-12, info = m)
  expect_identical(pr$group, rp$group)
}

# The same from the formulas here, on null similarities computed in R.
ruz <- function (x) { s <- as.matrix(1 - vegan_free_ruzicka(x)); s[lower.tri(s)] }
vegan_free_ruzicka <- function (x) {
  n <- nrow(x)
  d <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) d[i, j] <- 1 - sum(pmin(x[i, ], x[j, ])) / sum(pmax(x[i, ], x[j, ]))
  d
}
res <- core('jaccard', TRUE)
for (g in unique(groups)) {
  i <- which(groups == g)
  C <- ruz(counts[i, ])
  R <- sapply(tabs, function (t) ruz(t[i, ]))
  got <- unlist(res[res$group == g, c('st', 'nst', 'mst')])
  expect_equal(unname(got), unname(ref_ratios(C, R)), tolerance = 1e-12)
}



#--------------------------------------------------------
# The bootstrap: every one of nst.boot()'s values is one
# mieco gives, over all the resamples (enumerated), and
# the p-values mieco computes from NST's values are its.
#--------------------------------------------------------
q    <- 6L
all6 <- as.matrix(expand.grid(rep(list(1:q), q)))
res  <- core('jaccard', TRUE, boot_draws = list(all6, all6))
expect_identical(attr(res, 'n_bootstraps'), nrow(all6))
bv <- attr(res, 'bootstrap_values')
for (ix in c('st', 'nst', 'mst')) {
  for (g in res$group) {
    ours <- bv[[ix]][-1, g]
    # Resamples of one sample have no pairs: NST draws them again.
    expect_identical(sum(is.na(ours)), q)
    ours <- sort(unique(round(ours[!is.na(ours)], 10)))
    theirs <- unique(round(fx$boot_values[[toupper(ix)]][[g]], 10))
    expect_true(all(theirs %in% ours), info = paste(ix, g))
  }
}
for (k in seq_len(nrow(fx$boot_p))) {
  r  <- fx$boot_p[k, ]
  v1 <- fx$boot_values[[r$index]][[r$group1]]
  v2 <- fx$boot_values[[r$index]][[r$group2]]
  expect_equal(mieco:::sr_boot_p(v1, v2, v1[[1]] - v2[[1]]), r$p, tolerance = 1e-12)
}

# Weights: a pair drawn a and b times weighs ab. The second replicate draws
# samples 1, 1, 2, 3, 3, 3 of the first group.
bd  <- rbind(1:6, c(1, 1, 2, 3, 3, 3))
res <- core('jaccard', TRUE, boot_draws = list(bd, bd))
i   <- which(groups == res$group[[1]])
C   <- ruz(counts[i, ])
R   <- sapply(tabs, function (t) ruz(t[i, ]))
pid <- function (a, b) { m <- matrix(0, 6, 6); m[lower.tri(m)] <- seq_along(C); m[max(a, b), min(a, b)] }
sel <- c(pid(1, 2), pid(1, 3), pid(2, 3))
wt  <- c(2, 6, 3)
E   <- rowMeans(R)
ref <- ref_ratios(C[sel], R[sel, , drop = FALSE], wt)
# m and E come from the full group: recompute with its E.
cd  <- ifelse(C >= E, 1, 0)
m   <- min(colSums(wt * xi(R[sel, , drop = FALSE], E[sel])))
xc  <- xi(C[sel], E[sel]); xd <- xi(cd[sel], E[sel])
ref <- c(st = sum(wt * (1 - xc)) / sum(wt), nst = 1 - (sum(wt * xc) - m) / (sum(wt * xd) - m),
         mst = sum(wt * (1 - xc / xd)) / sum(wt))
for (ix in names(ref))
  expect_equal(attr(res, 'bootstrap_values')[[ix]][3, 1], ref[[ix]], tolerance = 1e-12, check.attributes = FALSE)
# The first replicate is every sample once: the observed values again.
expect_equal(attr(res, 'bootstrap_values')$nst[2, ], res$nst, tolerance = 1e-14, check.attributes = FALSE)



#--------------------------------------------------------
# The null tables keep what each model keeps.
#--------------------------------------------------------
pa <- counts > 0
for (w in c(TRUE, FALSE)) {
  pf <- mieco:::sr_null_tables(counts, 'pf', w, 3L, seed = 1L)
  pe <- mieco:::sr_null_tables(counts, 'pe', w, 3L, seed = 1L)
  ff <- mieco:::sr_null_tables(counts, 'ff', w, 3L, seed = 1L)
  for (t in pf) expect_identical(rowSums(t > 0), unname(rowSums(pa)))
  for (t in ff) {
    expect_identical(rowSums(t > 0), unname(rowSums(pa)))
    expect_identical(colSums(t > 0), unname(colSums(pa)))
  }
  for (t in pe) expect_identical(sum(t > 0), sum(pa))
  for (t in c(pf, pe, ff)) {
    expect_true(all(t == round(t) & t >= 0))
    if (w) expect_identical(rowSums(t), unname(rowSums(counts)))
    else   expect_true(all(t <= 1))
  }
  expect_false(identical(pf[[1]], pf[[2]]))
}
# The same seed, the same tables; another, others.
expect_identical(mieco:::sr_null_tables(counts, 'pe', TRUE, 2L, 5L), mieco:::sr_null_tables(counts, 'pe', TRUE, 2L, 5L))
expect_false(identical(mieco:::sr_null_tables(counts, 'pe', TRUE, 1L, 5L), mieco:::sr_null_tables(counts, 'pe', TRUE, 1L, 6L)))
# 'pe': a feature's expected occurrence follows its observed one.
pe  <- mieco:::sr_null_tables(counts, 'pe', FALSE, 300L, seed = 2L)
occ <- Reduce(`+`, lapply(pe, function (t) colSums(t > 0))) / 300
expect_true(stats::cor(occ, colSums(pa)) > 0.95)
# More features than individuals: one of each.
few <- rbind(a = c(1, 1, 1, 0, 0, 0), b = c(0, 0, 0, 1, 1, 1), c = c(2, 0, 0, 0, 0, 0))
pe  <- mieco:::sr_null_tables(few, 'pe', TRUE, 200L, seed = 1L)
N   <- rowSums(few)
ok  <- vapply(pe, function (t) {
  S <- rowSums(t > 0)
  all(ifelse(S == 0 | S <= N, rowSums(t) == ifelse(S == 0, 0, N), apply(t, 1, function (v) all(v %in% 0:1))))
}, logical(1))
expect_true(all(ok))
expect_true(any(vapply(pe, function (t) any(rowSums(t > 0) > N), logical(1))))



#--------------------------------------------------------
# The result.
#--------------------------------------------------------
res <- sr(counts, groups, n_draws = 50, n_bootstraps = 49)
expect_true(is_mieco(res, 'stochasticity_ratio') && is.data.frame(res))
expect_identical(names(res), c('group', 'n_samples', 'n_pairs', 'st', 'nst', 'mst'))
expect_identical(res$group, c('random', 'selected'))
expect_identical(res$n_samples, c(6L, 6L))
expect_identical(res$n_pairs, c(15L, 15L))
expect_true(all(res$st > 0 & res$st <= 1 & res$mst <= 1))
# The selected group is the more deterministic.
expect_true(res$nst[[2]] < res$nst[[1]] && res$mst[[2]] < res$mst[[1]])
expect_identical(attr(res, 'metric'), 'ruzicka')
expect_identical(attr(res, 'null_model'), 'pf')
expect_true(attr(res, 'abundance_weighted'))
expect_identical(attr(res, 'n_draws'), 50L)
expect_identical(attr(res, 'n_bootstraps'), 49L)
expect_identical(attr(res, 'p_adjust'), 'holm')
expect_identical(attr(res, '.mieco')$title, 'Stochasticity Ratios')
expect_identical(attr(res, '.mieco')$plots, c('bar', 'box'))

expect_identical(result_parts(res), c('groups', 'pairs', 'bootstrap', 'comparisons'))
pr <- as.data.frame(res, part = 'pairs')
expect_identical(names(pr), c('item1', 'item2', 'group', 'similarity', 'null_similarity', 'st', 'mst'))
expect_identical(nrow(pr), 30L)
expect_true(all(pr$item1 < pr$item2))
bs <- as.data.frame(res, part = 'bootstrap')
expect_identical(names(bs), c('group', 'index', 'observed', 'mean', 'sd', 'min', 'q25', 'median', 'q75', 'max'))
expect_identical(nrow(bs), 6L)
expect_equal(bs$observed[bs$index == 'nst'], res$nst)
expect_true(all(bs$min <= bs$q25 & bs$q25 <= bs$median & bs$median <= bs$q75 & bs$q75 <= bs$max))
cp <- as.data.frame(res, part = 'comparisons')
expect_identical(names(cp), c('index', 'group1', 'group2', 'difference', 'p_value', 'p_adjusted'))
expect_identical(cp$index, c('st', 'nst', 'mst'))
expect_true(all(cp$p_value >= 0 & cp$p_value <= 1))
expect_equal(cp$difference[[2]], res$nst[[1]] - res$nst[[2]])
gd <- as.data.frame(res)
expect_identical(class(gd), 'data.frame')
expect_identical(names(attributes(gd)), c('names', 'row.names', 'class'))
bvals <- attr(res, 'bootstrap_values')
expect_identical(names(bvals), c('st', 'nst', 'mst'))
expect_identical(dim(bvals$nst), c(50L, 2L))
expect_equal(bvals$nst[1, ], res$nst, check.attributes = FALSE)

out <- capture.output(print(res))
expect_true(any(grepl('Similarity: Ruzicka; null model PF; 50 null tables', out, fixed = TRUE)))
expect_true(any(grepl('Comparisons (49 bootstrap resamples, p-values adjusted by holm)', out, fixed = TRUE)))
expect_false(any(grepl('bootstrap_values', out, fixed = TRUE)))

mt <- paste(methods_text(res), collapse = ' ')
expect_true(grepl('normalized and modified stochasticity ratios', mt, fixed = TRUE))
expect_true(grepl('bootstrap comparisons', mt, fixed = TRUE))
expect_true(grepl('Ning', mt, fixed = TRUE) && grepl('Liang', mt, fixed = TRUE))
expect_false(any(grepl('bootstrap', methods_text(sr(counts, groups, n_draws = 5, compare = FALSE)), fixed = TRUE)))

# Without compare: no bootstrap, no box plot.
r0 <- sr(counts, groups, n_draws = 50, compare = FALSE)
expect_equal(r0$nst, res$nst)
expect_null(attr(r0, 'bootstrap'))
expect_null(attr(r0, 'comparisons'))
expect_null(attr(r0, 'n_bootstraps'))
expect_null(attr(r0, 'p_adjust'))
expect_identical(attr(r0, '.mieco')$plots, 'bar')
expect_identical(result_parts(r0), c('groups', 'pairs'))
expect_false(any(grepl('Comparisons', capture.output(print(r0)))))

# Without groups: one group of all the samples; a bootstrap but no
# comparisons.
r1 <- sr(counts, n_draws = 20, n_bootstraps = 9)
expect_identical(nrow(r1), 1L)
expect_true(is.na(r1$group))
expect_identical(r1$n_pairs, 66L)
expect_null(attr(r1, 'comparisons'))
expect_identical(nrow(attr(r1, 'bootstrap')), 3L)
expect_true(all(is.na(attr(r1, 'pairs')$group)))

# Unnamed samples are numbered.
un <- counts
dimnames(un) <- NULL
r2 <- sr(un, groups, n_draws = 20, compare = FALSE)
expect_identical(attr(r2, 'pairs')$item1[1:2], c('7', '7'))

# Plots.
pdf(NULL)
expect_identical(plot(res), res)
expect_silent(plot_bar(res, index = 'mst'))
expect_silent(plot_bar(res, index = 'st', main = 'ST'))
expect_silent(plot_box(res))
expect_silent(plot_box(res, index = 'mst', p_max = 1))
expect_error(plot_box(res, p_max = 2), '`p_max` must be a number from 0 to 1')
expect_silent(plot(r1))
expect_silent(plot_box(r1, index = 'st'))
expect_error(plot_box(r0), 'cannot draw')
expect_error(mieco:::plot_mieco_stochasticity_ratio(r0, type = 'box'), 'no bootstrap values')
expect_error(mieco:::plot_mieco_stochasticity_ratio(data.frame(a = 1)), 'stochasticity_ratio\\(\\) result')
dev.off()



#--------------------------------------------------------
# Edge cases.
#--------------------------------------------------------

# A group of two samples: one pair, and a bootstrap that can only redraw
# the two.
two <- sr(counts[c(1, 2, 7, 8), ], groups[c(1, 2, 7, 8)], n_draws = 20, n_bootstraps = 9)
expect_identical(two$n_pairs, c(1L, 1L))
expect_true(all(abs(attr(two, 'bootstrap_values')$st - rep(two$st, each = 10)) < 1e-15))

# Identical samples are similar beyond chance: C = 1.
id <- rbind(counts, D1 = counts[1, ], D2 = counts[1, ])
ri <- sr(id, c(groups, 'dup', 'dup'), n_draws = 20, compare = FALSE)
p  <- attr(ri, 'pairs')
expect_equal(p$similarity[p$group == 'dup'], 1)
expect_equal(p$st[p$group == 'dup'], p$null_similarity[p$group == 'dup'])
expect_equal(p$mst[p$group == 'dup'], 0)

# Samples with no features in common: C = 0, less similar than chance, so
# ST = 1 - E and MST = 0.
dj <- rbind(a = c(5, 5, 0, 0, 0, 0), b = c(0, 0, 5, 5, 0, 0), c = c(0, 0, 0, 0, 5, 5))
rd <- sr(dj, n_draws = 10, compare = FALSE)
pd <- attr(rd, 'pairs')
expect_equal(pd$similarity, c(0, 0, 0))
expect_true(all(pd$null_similarity > 0))
expect_equal(pd$st, 1 - pd$null_similarity)
expect_equal(pd$mst, c(0, 0, 0))
expect_equal(rd$nst, 0)

# A group of one sample: NA, with a warning.
expect_warning(
  r1s <- sr(counts[1:7, ], c(rep('a', 6), 'b'), n_draws = 10, n_bootstraps = 9),
  "Group 'b' has one sample, so no pairs" )
expect_true(all(is.na(unlist(r1s[2, c('st', 'nst', 'mst')]))))
expect_identical(r1s$n_pairs, c(15L, 0L))
expect_true(all(is.na(attr(r1s, 'comparisons')$p_value)))
expect_true(all(is.na(attr(r1s, 'bootstrap')$mean[attr(r1s, 'bootstrap')$group == 'b'])))
expect_true(all(is.na(attr(r1s, 'bootstrap')$sd[attr(r1s, 'bootstrap')$group == 'b'])))

# Presence and absence: whole numbers aren't needed.
rp <- sr(counts / 7, groups, n_draws = 20, abundance_weighted = FALSE, compare = FALSE)
expect_equal(no_mieco(rp), no_mieco(sr(counts > 0, groups, n_draws = 20, abundance_weighted = FALSE, compare = FALSE)))

# Samples with a missing group are left out, with a warning.
gm <- groups
gm[[3]] <- NA
expect_warning(rm <- sr(counts, gm, n_draws = 20, compare = FALSE), 'missing')
expect_identical(rm$n_samples, c(6L, 5L))

# Groups from `data`, and samples as columns.
meta <- data.frame(trt = groups, row.names = rownames(counts))
ra   <- sr(counts, 'trt', meta, n_draws = 20, compare = FALSE)
expect_equal(no_mieco(ra), no_mieco(sr(counts, groups, n_draws = 20, compare = FALSE)))
expect_equal(no_mieco(sr(t(counts), groups, n_draws = 20, compare = FALSE, margin = 2L)), no_mieco(ra))

# Sparse tables, the same.
if (requireNamespace('Matrix', quietly = TRUE)) {
  sp <- Matrix::Matrix(counts, sparse = TRUE)
  expect_equal(no_mieco(sr(sp, groups, n_draws = 20, compare = FALSE)), no_mieco(ra))
}

if (requireNamespace('slam', quietly = TRUE)) {
  st <- slam::as.simple_triplet_matrix(counts)
  expect_equal(no_mieco(sr(st, groups, n_draws = 20, compare = FALSE)), no_mieco(ra))
}

# Unnamed empty samples are numbered; two groups of one sample.
ue <- counts; dimnames(ue) <- NULL; ue[3, ] <- 0
expect_error(sr(ue, groups), "Sample '3' has no counts")
expect_warning(
  r2s <- sr(counts[1:8, ], c(rep('a', 6), 'b', 'c'), n_draws = 10, compare = FALSE),
  "Groups 'b', 'c' have one sample" )
expect_identical(r2s$n_pairs, c(15L, 0L, 0L))
# Supplied resamples with a group of one sample.
expect_warning(r3s <- mieco:::sr_core(
  counts[1:7, ], c(rep('z', 6), 'b'), NULL, 'jaccard', 'pf', TRUE, 10L, TRUE, 2L, 'holm', 1L, 0L, 1L,
  boot_draws = list(matrix(1L, 2, 1), rbind(1:6, c(1, 1, 1, 2, 2, 2)))), 'one sample')
bv3 <- attr(r3s, 'bootstrap_values')$st
expect_identical(dim(bv3), c(3L, 2L))
expect_true(all(is.na(bv3[, 1])))
expect_equal(unname(bv3[2, 2]), r3s$st[[2]])  # every sample once
p3 <- attr(r3s, 'pairs')
expect_equal(unname(bv3[3, 2]), p3$st[p3$item1 == 'S01' & p3$item2 == 'S02'])  # samples 1 and 2 only
expect_null(mieco:::sr_method_line(data.frame()))
pdf(NULL)
nab <- res
bv0 <- attr(nab, 'bootstrap_values'); bv0$nst[] <- NA; attr(nab, 'bootstrap_values') <- bv0
expect_error(plot_box(nab), 'every value is NA')
dev.off()

# The seed: the same results, or others.
expect_identical(sr(counts, groups, n_draws = 20, n_bootstraps = 9, seed = 4),
                 sr(counts, groups, n_draws = 20, n_bootstraps = 9, seed = 4))
expect_false(identical(sr(counts, groups, n_draws = 20, compare = FALSE, seed = 4)$nst,
                       sr(counts, groups, n_draws = 20, compare = FALSE, seed = 5)$nst))

# Every null model and metric runs.
for (nm in c('pf', 'pe', 'ff')) for (m in c('jaccard', 'bray')) for (w in c(TRUE, FALSE)) {
  r <- sr(counts, groups, metric = m, null_model = nm, abundance_weighted = w, n_draws = 20, n_bootstraps = 9)
  expect_true(all(is.finite(c(r$st, r$nst, r$mst))), info = paste(nm, m, w))
}
expect_identical(attr(sr(counts, groups, metric = 'bray', abundance_weighted = FALSE, n_draws = 5, compare = FALSE), 'metric'), 'sorensen')

# p_adjust.
r3 <- sr(counts, rep(c('a', 'b', 'c'), 4), n_draws = 20, n_bootstraps = 19, p_adjust = 'none')
cp <- attr(r3, 'comparisons')
expect_identical(nrow(cp), 9L)
expect_identical(cp$p_adjusted, cp$p_value)
r4 <- sr(counts, rep(c('a', 'b', 'c'), 4), n_draws = 20, n_bootstraps = 19, p_adjust = 'bonferroni')
expect_equal(attr(r4, 'comparisons')$p_adjusted, pmin(1, 3 * cp$p_value))

# The bootstrap p-value.
bp <- mieco:::sr_boot_p
expect_equal(bp(c(2, 1, 3), c(1, 0, 2), 1), 2 * 3 / 9)  # pairs a <= b: (1,1), (1,2), (2,2)
expect_equal(bp(c(1, 2, 0), c(2, 3, 1), -1), 2 * 3 / 9)  # pairs a >= b: (1,1), (2,2), (2,1)
expect_equal(bp(1:3, 1:3, 0), 1)
expect_equal(bp(c(1, 9), c(5, 0), 1), 0.5)  # (1, 5)
expect_true(is.na(bp(1, 2, NA)))
expect_equal(bp(c(NA, NA), 1, 1), 1)



#--------------------------------------------------------
# Arguments.
#--------------------------------------------------------
expect_error(sr(counts, groups, metric = 'euclidean'), "`metric` must be one of 'jaccard', 'bray'")
expect_error(sr(counts, groups, null_model = 'ee'), "`null_model` must be one of 'pf', 'pe', 'ff'")
expect_error(sr(counts, groups, abundance_weighted = NA), '`abundance_weighted` must be TRUE or FALSE')
expect_error(sr(counts, groups, compare = 'yes'), '`compare` must be TRUE or FALSE')
expect_error(sr(counts, groups, p_adjust = 'tukey'), '`p_adjust` must be one of')
expect_error(sr(counts, groups, n_draws = 0), '`n_draws` must be a whole number from 1 to 1e5')
expect_error(sr(counts, groups, n_draws = 1e5 + 1), 'from 1 to 1e5')
expect_error(sr(counts, groups, n_bootstraps = 0), '`n_bootstraps` must be a whole number from 1 to 1e5')
expect_error(sr(counts, groups, n_bootstraps = 2.5), '`n_bootstraps` must be a whole number')
expect_error(sr(counts / 7, groups), 'must be whole numbers')
neg <- counts; neg[1, 1] <- -1
expect_error(sr(neg, groups), 'negative')
nas <- counts; nas[1, 1] <- NA
expect_error(sr(nas, groups), 'NA')
chr <- counts; storage.mode(chr) <- 'character'
expect_error(sr(chr, groups), 'numeric')
emp <- counts; emp[2, ] <- 0; emp[5, ] <- 0
expect_error(sr(emp, groups), "Samples 'S02', 'S05' have no counts")
expect_error(sr(emp[c(1, 2, 3), ], groups[1:3]), "Sample 'S02' has no counts: remove it first")
expect_error(sr(counts[1, , drop = FALSE]), 'at least two samples')
expect_error(sr(counts[1:3, ], c('a', 'b', 'c')), 'No group has two or more samples')
expect_error(sr(counts, groups[-1]), 'groups')



#--------------------------------------------------------
# Threads.
#--------------------------------------------------------
expect_identical(sr(counts, groups, n_draws = 30, n_bootstraps = 29),
                 stochasticity_ratio(counts, groups, n_draws = 30, n_bootstraps = 29, cpus = 2L))


# Draws in rounds (made twice): the same as in one round.
for (nm in c('pf', 'ff')) {
  one <- mieco:::sr_core(counts, groups, NULL, 'jaccard', nm, TRUE, 50L, TRUE, 19L, 'holm', 1L, 0L, 2L)
  rnd <- mieco:::sr_core(counts, groups, NULL, 'jaccard', nm, TRUE, 50L, TRUE, 19L, 'holm', 1L, 0L, 2L, round_size = 7L)
  expect_identical(rnd, one, info = nm)
}


# ---- validation ----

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
