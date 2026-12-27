# (Build tier. The validation tier's tests/full/validation/test-shared_features.r has the rest.)

# shared_features(): the features each group has, and their exclusive
# intersections.
#
# References (data-raw/expected/shared_features.r and .py, folded into
# expected/shared_features.rds), on the membership lists that the fixture
# script decides by the rule written out (not by mieco), for 2 to 5 groups
# of unequal sizes and 6 rules:
#   * UpSetR 1.4.1 (MIT): Counter()'s exclusive frequencies;
#   * ComplexHeatmap 2.18.0 (MIT): comb_size() in modes "distinct"
#     (exclusive) and "intersect" (inclusive);
#   * VennDiagram 1.8.2 and ggVennDiagram 1.5.7 (GPL, outputs only): the
#     regions' sizes (VennDiagram's are inclusive for 2 sets);
#   * UpSetPlot 0.9.0 (BSD-3): query()'s subset sizes, and its orders by
#     degree and by cardinality.
# and on the counts themselves:
#   * MicEco 0.10.0 ps_venn() (GPL >= 3, outputs only): regions and weights;
#   * ampvis2 2.8.11 amp_venn() (AGPL-3, outputs only): each OTU's region.

E <- readRDS(file.path('..', 'expected', 'shared_features.rds'))

A   <- function (x, nm) attr(x, nm, exact = TRUE)

# Each column's mean in each group's rows, summed over the groups where
# `presence` (columns x groups) is TRUE, over the number of groups.
group_abundance <- function (v, grp, presence) {
  s <- rowsum(v, grp)[colnames(presence), , drop = FALSE]
  s <- s / as.vector(table(grp)[rownames(s)])
  colSums(s * t(presence)) / nrow(s)
}

# The fixtures' rules are written as shared_features() read them until
# 2026-12-17: a feature is in a group when it is strictly above `detection`
# (a relative abundance, or for the rule whose `norm` is "none" a count;
# shared_features() had a `norm` argument then) in at least a fraction
# `prevalence` of the group's samples, and in at least one (`prevalence = 0`
# is one sample, `1` every sample). The same rule now, which reads both as
# filter_features() does (item 136): the next double above a share, the
# next whole number above a count; one sample for 0, and for every sample
# of groups of unequal sizes a fraction just below 1.
next_above <- function (d) {
  hi <- d + d * .Machine$double.eps
  repeat {
    mid <- d + (hi - d) / 2
    if (mid <= d || mid >= hi) break
    hi <- mid
  }
  hi
}
strict_det <- function (d, norm = 'percent')
  if (d == 0) 0 else if (norm == 'none') floor(d) + 1 else next_above(d)
old_prev <- function (p) if (p == 0) 1 else if (p == 1) 1 - 1e-9 else p

#--------------------------------------------------
# MicEco's ps_venn(), on the counts: its regions' members at each fraction
# (as prevalence; MicEco has no detection limit), and its weighted regions:
# with relative = TRUE, their values are mean_abundance; with relative =
# FALSE (means of counts, which shared_features() no longer reports since
# its `norm` went, 2026-12-17), only which regions are non-empty.
#--------------------------------------------------
expect_true(length(E$miceco) == 20L)
expect_null(E$miceco[['k2_f1']]$members)   # ps_venn() errors there


#--------------------------------------------------
# ampvis2's amp_venn(), on the counts: each OTU's region at cut_a (%) and
# cut_f (%) is ours at detection = cut_a / 100 (strictly above: the next
# double) and prevalence = cut_f / 100 (100%: a fraction just below 1).
# ("Core" is in every group; amp_load() drops OTUs with no reads.)
#--------------------------------------------------
expect_true(length(E$ampvis2) == 32L)
for (nm in names(E$ampvis2)) {
  M   <- E$ampvis2[[nm]]
  grp <- E$groupings[[as.character(M$k)]]
  res <- suppressWarnings(shared_features(
    E$counts, grp, detection = strict_det(M$cut_a / 100), prevalence = old_prev(M$cut_f / 100) ))
  pr  <- A(res, 'presence')[names(M$shared), , drop = FALSE]
  lab <- apply(pr, 1, function (r) {
    if (!any(r)) 'Non-core' else if (all(r)) 'Core' else paste(colnames(pr)[r], collapse = '_')
  })
  expect_identical(lab, M$shared, info = nm)
}


# The examples used for the rest.
counts <- E$counts
grp3   <- E$groupings[['3']]
grp5   <- E$groupings[['5']]
res3   <- shared_features(counts, grp3)
res5   <- shared_features(counts, grp5, prevalence = 0.5)


#--------------------------------------------------
# Direct formulas.
#--------------------------------------------------


# The same presence as core_features() finds per group.
cf <- core_features(counts, grp5, prevalence = 0.5, detection = 0.01)
sf <- shared_features(counts, grp5, prevalence = 0.5, detection = 0.01)
for (g in unique(grp5))
  expect_identical(
    sort(rownames(A(sf, 'presence'))[A(sf, 'presence')[, g]]),
    sort(cf$feature[cf$group == g & cf$core]), info = g )

# detection = 5 is at least 5 reads; mean_abundance is still of relative
# abundances (the kernel's second pass).
sn <- shared_features(counts, grp3, detection = 5)
expect_identical(A(sn, 'presence'), t(rowsum((counts >= 5) * 1, grp3) >= 1))
# A share is a share of each sample's total.
expect_identical(A(shared_features(counts, grp3, detection = 0.01), 'presence'),
                 t(rowsum((counts / rowSums(counts) >= 0.01) * 1, grp3) >= 1))
# A number of samples of each group; 0, every feature in every group.
expect_identical(A(shared_features(counts, grp3, prevalence = 3), 'presence'), t(rowsum((counts > 0) * 1, grp3) >= 3))
cnt0 <- cbind(counts, Z = 0L)
r0p  <- shared_features(cnt0, grp3, prevalence = 0)
expect_true(all(A(r0p, 'presence')))
expect_identical(r0p$groups, 'A & B & C')
expect_identical(r0p$n_features, ncol(cnt0))
expect_identical(A(r0p, 'n_absent'), 0L)
expect_equal(sn$mean_abundance, vapply(A(sn, 'members'), function (f) sum(group_abundance(counts / rowSums(counts), grp3, A(sn, 'presence'))[f]), 0, USE.NAMES = FALSE), tolerance = 1e-14)
# `norm` is gone (2026-12-17): the abundances are always relative.
expect_false('norm' %in% names(formals(shared_features)))
expect_error(shared_features(counts, grp3, norm = 'none'), 'unused argument')
expect_error(shared_features(counts, grp3, norm = 'percent'), 'unused argument')


#--------------------------------------------------
# Threads, table types, margin.
#--------------------------------------------------
ref <- shared_features(counts, grp5, detection = 0.01, prevalence = 0.3, cpus = 1L)
expect_identical(shared_features(counts, grp5, detection = 0.01, prevalence = 0.3, cpus = 2L), ref)
expect_identical(shared_features(counts, grp5, detection = 0.01, prevalence = 0.3, cpus = 4L), ref)
expect_identical(no_mieco(shared_features(t(counts), grp5, detection = 0.01, prevalence = 0.3, margin = 2L)), no_mieco(ref))
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(shared_features(slam::as.simple_triplet_matrix(counts), grp5, detection = 0.01, prevalence = 0.3), ref)
expect_identical(shared_features(counts / rowSums(counts), grp5, detection = 0.01, prevalence = 0.3)$n_features, ref$n_features)


#--------------------------------------------------
# Attributes, groups and data.
#--------------------------------------------------
expect_identical(class(res3), c('mieco', 'data.frame'))
expect_identical(A(res3, '.mieco')$kind, 'shared_features')
expect_identical(A(res3, '.mieco')$fn, 'shared_features')
expect_identical(A(res3, '.mieco')$plots, c('venn', 'upset'))
expect_identical(A(res3, '.mieco')$norm, 'percent')
expect_identical(A(shared_features(counts, grp5), '.mieco')$plots, c('upset', 'venn'))
expect_identical(A(shared_features(counts, rep(sprintf('G%02d', 1:6), length.out = 30)), '.mieco')$plots, 'upset')
expect_identical(A(shared_features(counts, grp3, prevalence = 0.5), '.mieco')$history[[1]]$args, list(prevalence = 0.5))
expect_identical(A(res3, 'method'), 'shared_features')
expect_identical(A(res3, '.mieco')$title, 'Shared features')
expect_identical(A(res3, 'detection'), 0)
expect_identical(A(res3, 'prevalence'), 1)
expect_null(A(res3, 'norm'))
expect_identical(A(res3, 'n_left_out'), 0L)
expect_identical(names(res3), c(
  'groups', 'degree', 'n_features', 'share_features', 'n_inclusive',
  'mean_abundance', 'share_abundance' ))

# Groups from data, by name; a factor's levels set the order.
meta <- data.frame(site = grp3, row.names = rownames(counts))
expect_identical(no_mieco(shared_features(counts, 'site', meta)), no_mieco(res3))
fct  <- factor(grp3, levels = c('C', 'A', 'B'))
rf   <- shared_features(counts, fct)
expect_identical(colnames(A(rf, 'presence')), c('C', 'A', 'B'))
expect_identical(sort(rf$n_features), sort(res3$n_features))
expect_identical(names(A(rf, 'set_sizes')), c('C', 'A', 'B'))

# NA groups are left out; so are samples with no counts (with a warning).
g_na <- grp3
g_na[1:2] <- NA
rn <- shared_features(counts, g_na)
expect_identical(A(rn, 'n_left_out'), 2L)
expect_identical(A(rn, 'n_samples'), A(shared_features(counts[-(1:2), ], grp3[-(1:2)]), 'n_samples'))
z <- counts
z[3, ] <- 0L
expect_warning(rz <- shared_features(z, grp3), 'whose values are all 0')
expect_identical(A(rz, 'n_left_out'), 1L)
expect_identical(sum(A(rz, 'n_samples')), 29L)


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------
m <- matrix(c(
  1, 1, 0, 0,
  1, 0, 1, 0,
  1, 1, 0, 0,
  0, 1, 1, 1 ), 4, byrow = TRUE, dimnames = list(paste0('s', 1:4), c('a', 'b', 'c', 'd')))

# Disjoint groups; a feature in every group; a group all of whose features
# are shared.
rd <- shared_features(m, c('x', 'x', 'y', 'z'))
expect_identical(A(rd, 'set_sizes'), c(x = 3L, y = 2L, z = 3L))
expect_identical(A(rd, 'members')[['x & y & z']], 'b')
expect_identical(A(rd, 'members')[['x & y']], 'a')
dis <- shared_features(diag(3) + 0, c('p', 'q', 'r'))
expect_identical(dis$groups, c('p', 'q', 'r'))
expect_identical(dis$n_inclusive, c(1L, 1L, 1L))
expect_identical(dis$degree, rep(1L, 3))
all_in <- shared_features(matrix(1, 4, 3), c(1, 1, 2, 2))
expect_identical(all_in$groups, '1 & 2')
expect_identical(all_in$n_features, 3L)
expect_identical(A(all_in, 'members')[[1]], c('1', '2', '3'))

# A one-sample group at prevalence 0.5 needs its one sample; every sample
# of each group is a fraction just below 1; prevalence = 1 is one sample.
r1 <- shared_features(m, c('x', 'x', 'x', 'y'), prevalence = 0.5)
expect_identical(A(r1, 'presence')[, 'y'], c(a = FALSE, b = TRUE, c = TRUE, d = TRUE))
expect_identical(A(r1, 'presence')[, 'x'], c(a = TRUE, b = TRUE, c = FALSE, d = FALSE))
r1 <- shared_features(m, c('x', 'x', 'x', 'y'), prevalence = Inf)
expect_identical(A(r1, 'presence')[, 'x'], c(a = TRUE, b = FALSE, c = FALSE, d = FALSE))
expect_identical(A(r1, 'presence')[, 'y'], c(a = FALSE, b = TRUE, c = TRUE, d = TRUE))
r1 <- shared_features(m, c('x', 'x', 'x', 'y'), prevalence = 1)
expect_identical(A(r1, 'presence')[, 'x'], c(a = TRUE, b = TRUE, c = TRUE, d = FALSE))
expect_identical(A(r1, 'presence'), A(shared_features(m, c('x', 'x', 'x', 'y')), 'presence'))
r1 <- shared_features(m, c('x', 'x', 'x', 'y'), prevalence = 2)
expect_identical(A(r1, 'presence')[, 'x'], c(a = TRUE, b = TRUE, c = FALSE, d = FALSE))
expect_identical(A(r1, 'presence')[, 'y'], c(a = FALSE, b = FALSE, c = FALSE, d = FALSE))

# Nothing present: an empty table, with a warning (as filter_features()),
# and the hint for a count given to proportions.
expect_warning(re <- shared_features(counts, grp3, detection = 0.999), 'No feature is in any group')
expect_warning(shared_features(counts / rowSums(counts), grp3, detection = 2), 'in the table\'s units')
expect_identical(nrow(re), 0L)
expect_identical(names(re), names(res3))
expect_identical(A(re, 'n_absent'), ncol(counts))
expect_identical(A(re, 'members'), stats::setNames(list(), character(0)))
expect_identical(dim(A(re, 'patterns')), c(0L, 3L))
expect_identical(A(re, 'set_sizes'), c(A = 0L, B = 0L, C = 0L))
expect_true(any(grepl('0 features in any group, 0 in all', utils::capture.output(print(re)))))

# Groups needed.
expect_error(shared_features(counts), '`groups` is required')
expect_error(shared_features(counts, NULL), '`groups` is required')
expect_error(shared_features(counts, rep('A', 30)), "needs at least 2 groups with samples; `groups` has only 'A'")
# A group whose samples are all empty has no features.
z2 <- counts
z2[grp3 == 'A', ] <- 0L
expect_warning(r2 <- shared_features(z2, grp3), 'whose values are all 0')
expect_identical(A(r2, 'n_samples')[['A']], 0L)
expect_identical(A(r2, 'set_sizes')[['A']], 0L)
expect_false(any(A(r2, 'patterns')[, 'A']))
z2[grp3 == 'B', ] <- 0L
expect_error(
  suppressWarnings(shared_features(z2, grp3)),
  "needs at least 2 groups with samples; `groups` has 1 \\('C'\\)" )
expect_error(shared_features(counts, rep(NA, 30)), 'Every sample has a missing value')
expect_error(shared_features(counts, grp3, prevalence = 2.5), '`prevalence` must be')
expect_error(shared_features(counts, grp3, prevalence = -1), '`prevalence` must be')
expect_error(shared_features(counts, grp3, detection = -1), '`detection` must be')
expect_error(shared_features(counts, grp3, detection = c(0, 1)), '`detection` must be')

# More than 52 groups: patterns as strings.
set.seed(1)
big <- matrix(stats::rbinom(60 * 8, 1, 0.5), 60, 8)
big[, 8] <- 1
rb <- shared_features(big, sprintf('g%02d', 1:60))
expect_identical(sum(rb$n_features), 8L)
expect_identical(sort(rb$degree), sort(as.integer(colSums(big))))
expect_identical(rb$n_inclusive[rb$degree == 60L], 1L)
pb <- t(big == 1)
dimnames(pb) <- list(as.character(1:8), sprintf('g%02d', 1:60))
expect_identical(A(rb, 'presence'), pb)
rb52 <- shared_features(big[1:52, ], sprintf('g%02d', 1:52))
expect_identical(sum(rb52$n_features), 8L)

# The two ways of counting inclusive sizes agree.
for (res in list(res3, res5, rd, shared_features(counts, grp5))) {
  pm <- A(res, 'patterns')
  expect_identical(shared_inclusive(pm, res$n_features, zeta = TRUE), res$n_inclusive)
  expect_identical(shared_inclusive(pm, res$n_features, zeta = FALSE), res$n_inclusive)
}
expect_identical(shared_inclusive(matrix(TRUE, 0, 3), integer(0)), integer(0))


#--------------------------------------------------
# Printing.
#--------------------------------------------------
out <- utils::capture.output(print(res3))
expect_true(any(grepl(sprintf(
  'Shared features of 3 groups: %d features in any group, %d in all',
  sum(res3$n_features), sum(res3$n_features[res3$degree == 3])), out)))
expect_true(any(grepl('Present in a group: > 0 in >= 1 sample', out, fixed = TRUE)))
out <- utils::capture.output(print(shared_features(counts, grp3, detection = 0.01, prevalence = 0.5)))
expect_true(any(grepl("Present in a group: >= 1% of the sample in >= 50% of samples", out, fixed = TRUE)))
r0 <- res3
attr(r0, '.mieco')$title <- 'My sets'
expect_identical(shared_features_label(r0)[[1]], sprintf(
  'My sets of 3 groups: %d features in any group, %d in all',
  sum(res3$n_features), sum(res3$n_features[res3$degree == 3])))
expect_identical(shared_features_label(res3[1:2, ]), shared_features_label(res3))
attr(r0, 'presence') <- NULL
expect_identical(shared_features_label(r0), 'My sets')
attr(r0, 'presence') <- A(res3, 'presence')
expect_identical(shared_rule(5, 1), '>= 5 in >= 1 sample')
expect_identical(shared_rule(0, 0), 'none (prevalence = 0)')
source('../figure_parts.r', local = TRUE)
source('../sets_parts.r', local = TRUE)
expect_identical(figure_marks(figure_of(sets_of(c(0, 456, 9544)), 'venn'), 'shares')[[1L]]$label, c('0%', '4.6%', '95%'))
expect_identical(figure_marks(figure_of(sets_of(c(0, 0, 7)), 'venn'), 'shares')[[1L]]$label, c('0%', '0%', '100%'))
expect_identical(figure_marks(figure_of(sets_of(c(123, 877, 0)), 'venn'), 'shares')[[1L]]$label, c('12%', '88%', '0%'))


#--------------------------------------------------
# Plots.
#--------------------------------------------------
titles <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  opar <- graphics::par(c('mai', 'mfrow', 'oma', 'cex'))
  v <- withVisible(plot(x, ...))
  expect_identical(v$value, x)
  expect_false(v$visible)
  expect_identical(graphics::par(c('mai', 'mfrow', 'oma', 'cex')), opar)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  gsub('\n', ' ', unique(unlist(txt)))
}

res2 <- shared_features(counts, E$groupings[['2']])
res4 <- shared_features(counts, E$groupings[['4']])
res12 <- shared_features(counts, rep(sprintf('G%02d', 1:12), length.out = 30))

# Venn diagrams of 2 to 5 groups; UpSet plots from 4.
for (res in list(res2, res3)) {
  tt <- titles(res)
  expect_true('Shared features' %in% tt)
  expect_true(all(colnames(A(res, 'presence')) %in% tt))
  expect_true(any(grepl('In no group: ', tt)))
  expect_true(any(grepl(sprintf('%% of %d features', sum(res$n_features)), tt)))
}
tt <- titles(res4, 'venn')
expect_true(all(c('A', 'B', 'C', 'D', 'Shared features') %in% tt))
expect_true(all(as.character(res4$n_features) %in% tt))
tt <- titles(res5, 'venn')
expect_true(all(c('A', 'B', 'C', 'D', 'E') %in% tt))
expect_true(any(grepl("Present in a group: > 0 in >= 50% of samples", tt, fixed = TRUE)))
expect_true(any(grepl('% of mean abundance', titles(res3, weighted = TRUE), fixed = TRUE)))
expect_true('My sets' %in% titles(r0))
expect_true('x' %in% titles(res3, main = 'x', col = 'red'))

tt <- titles(res4)
expect_identical(titles(res4), titles(res4, 'upset'))
expect_identical(titles(res3), titles(res3, 'venn'))
expect_true(all(c('Shared features', 'Set size', 'Features in exactly these groups') %in% tt))
expect_true(all(c('A', 'B', 'C', 'D') %in% tt))
expect_true('Share of mean abundance (%)' %in% titles(res5, 'upset', weighted = TRUE, order_by = 'degree'))
tt <- titles(res12, n_intersections = 5)
expect_true(any(grepl(sprintf('the 5 largest of %d intersections', nrow(res12)), tt)))
expect_true(all(sprintf('G%02d', 1:12) %in% tt))
expect_true(all(c('x', 'y') %in% titles(res12, main = 'x', sub = 'y', col = 'navy')))
# The rule and what was left out are a caption, which the user can replace
# or drop.
expect_false(any(grepl('largest of', titles(res12, n_intersections = 5, caption = NULL))))
expect_true('My caption' %in% titles(res12, caption = 'My caption'))
expect_true('My caption' %in% titles(res3, caption = 'My caption'))
expect_false(any(grepl('Present in', titles(res3, caption = NULL))))
expect_true('Set size' %in% titles(res2, 'upset', n_intersections = TRUE))
expect_true(length(titles(res3, 'upset', main = NULL, sub = NULL)) > 0)
expect_true('Shared features' %in% titles(rn))
expect_true(any(grepl('2 samples left out', titles(rn))))

# The UpSet bars' order.
some <- sets_of(c(5, 3, 3, 0, 0, 0, 1))   # A, B, A & B, ..., A & B & C
expect_identical(upset_bars(some, n_intersections = 3), list(size = c(5, 3, 3), degree = c(1L, 1L, 2L)))
some <- sets_of(c(5, 0, 3, 3, 0, 0, 1))
expect_identical(upset_bars(some, n_intersections = 3), list(size = c(5, 3, 3), degree = c(1L, 2L, 1L)))
expect_identical(upset_bars(some, n_intersections = 3, order_by = 'degree'), list(size = c(5, 3, 3), degree = c(1L, 1L, 2L)))
expect_identical(upset_bars(some, n_intersections = 4, order_by = 'degree'), list(size = c(5, 3, 3, 1), degree = c(1L, 1L, 2L, 3L)))

grDevices::pdf(NULL)
expect_error(plot(res3[1:2, ]), 'must be a whole shared_features\\(\\) result')
r00 <- res3
attr(r00, 'set_sizes') <- NULL
expect_error(plot(r00), 'must be a whole')
expect_error(plot(re), 'no features in any group to plot')
expect_error(plot_venn(res12), 'cannot draw')
expect_error(figure_of(res12, 'venn'), 'A Venn diagram draws 2 to 5 groups, and `x` has 12')
expect_error(plot(res3, 'bars'))
expect_error(plot(res3, weighted = NA), '`weighted` must be TRUE or FALSE')
expect_error(plot(res3, order_by = 'name'), '`order_by` must be "size" or "degree"')
expect_error(plot(res3, n_intersections = 0), '`n_intersections` must be at least 1')
grDevices::dev.off()
