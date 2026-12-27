# (Validation tier. The build tier's tests/full/build/test-shared_features.r has the rest.)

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

source('../figure_parts.r', local = TRUE)
source('../sets_parts.r', local = TRUE)
E <- readRDS(file.path('..', 'expected', 'shared_features.rds'))

A   <- function (x, nm) attr(x, nm, exact = TRUE)

# Each column's mean in each group's rows, summed over the groups where
# `presence` (columns x groups) is TRUE, over the number of groups.
group_abundance <- function (v, grp, presence) {
  s <- rowsum(v, grp)[colnames(presence), , drop = FALSE]
  s <- s / as.vector(table(grp)[rownames(s)])
  colSums(s * t(presence)) / nrow(s)
}
pat <- function (res) {
  p <- A(res, 'patterns')
  if (nrow(p) == 0) return (character(0))
  apply(p, 1L, function (r) paste(as.integer(r), collapse = ''))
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

# The reference's counts of the patterns it has (those > 0), against ours.
same_counts <- function (ref, ours, info) {
  ref <- ref[ref > 0]
  expect_identical(sort(names(ref)), sort(names(ours)), info = info)
  expect_identical(unname(ours[names(ref)]), unname(ref), info = info)
}


#--------------------------------------------------
# The references.
#--------------------------------------------------
for (cs in names(E$cases)) {
  C   <- E$cases[[cs]]
  r   <- E$rules[C$rule, ]
  grp <- E$groupings[[as.character(C$k)]]
  res <- shared_features(
    E$counts, grp, detection = strict_det(r$detection, r$norm),
    prevalence = old_prev(r$prevalence), cpus = 2L )

  # Which groups each feature is in: the rule as the fixture writes it out.
  expect_identical(A(res, 'presence'), C$presence, info = cs)

  ex  <- stats::setNames(res$n_features, pat(res))
  inc <- stats::setNames(res$n_inclusive, pat(res))
  for (nm in c('upsetr', 'distinct', 'venndiagram', 'ggvenn', 'upsetplot'))
    if (!is.null(C[[nm]])) same_counts(C[[nm]], ex, info = paste(cs, nm))

  # Inclusive intersections: ComplexHeatmap's "intersect" mode, for the
  # patterns of the table; for 2 sets, VennDiagram's.
  expect_identical(unname(C[['intersect']][names(inc)]), unname(inc), info = cs)
  vi <- C[['venndiagram_inclusive']]
  if (!is.null(vi)) {
    ss <- stats::setNames(A(res, 'set_sizes'), c('10', '01'))
    both <- if ('11' %in% names(inc)) inc[['11']] else 0L
    for (p in names(vi))
      expect_identical(vi[[p]], if (p == '11') both else ss[[p]], info = paste(cs, p))
  }

  # UpSetPlot's orders: by cardinality, the same sizes in turn; by degree,
  # the same degrees in turn (ties are broken differently: UpSetPlot by the
  # groups, mieco by size, then the groups).
  rows_s <- upset_bars(res, n_intersections = Inf)
  rows_d <- upset_bars(res, n_intersections = Inf, order_by = 'degree')
  expect_equal(rows_s$size, unname(ex[C$upsetplot_cardinality]), info = cs)
  deg <- function (p) vapply(strsplit(p, ''), function (b) sum(b == '1'), 0L)
  expect_identical(rows_d$degree, deg(C$upsetplot_degree), info = cs)
  expect_equal(rows_s$size, res$n_features, info = cs)
}


#--------------------------------------------------
# MicEco's ps_venn(), on the counts: its regions' members at each fraction
# (as prevalence; MicEco has no detection limit), and its weighted regions:
# with relative = TRUE, their values are mean_abundance; with relative =
# FALSE (means of counts, which shared_features() no longer reports since
# its `norm` went, 2026-12-17), only which regions are non-empty.
#--------------------------------------------------

for (nm in names(E$miceco)) {
  M   <- E$miceco[[nm]]
  grp <- E$groupings[[as.character(M$k)]]
  res <- shared_features(E$counts, grp, prevalence = old_prev(M$fraction))
  mem <- A(res, 'members')
  names(mem) <- gsub(' & ', '__', names(mem), fixed = TRUE)
  if (!is.null(M$members)) {
    expect_identical(sort(names(M$members)), sort(names(mem)), info = nm)
    for (r in names(M$members))
      expect_identical(sort(M$members[[r]]), sort(mem[[r]]), info = paste(nm, r))
  }
  for (w in c('weight_relative', 'weight_counts')) {
    ref <- M[[w]]
    if (is.null(ref)) next
    ref <- ref[ref > 0]
    names(ref) <- gsub('&', ' & ', names(ref), fixed = TRUE)
    expect_identical(sort(names(ref)), sort(res$groups), info = paste(nm, w))
    if (w == 'weight_relative')
      expect_equal(unname(ref[res$groups]), res$mean_abundance, tolerance = 1e-13, info = paste(nm, w))
  }
}


#--------------------------------------------------
# ampvis2's amp_venn(), on the counts: each OTU's region at cut_a (%) and
# cut_f (%) is ours at detection = cut_a / 100 (strictly above: the next
# double) and prevalence = cut_f / 100 (100%: a fraction just below 1).
# ("Core" is in every group; amp_load() drops OTUs with no reads.)
#--------------------------------------------------



# The examples used for the rest.
counts <- E$counts
grp3   <- E$groupings[['3']]
grp5   <- E$groupings[['5']]
res3   <- shared_features(counts, grp3)
res5   <- shared_features(counts, grp5, prevalence = 0.5)


#--------------------------------------------------
# Direct formulas.
#--------------------------------------------------
for (res in list(res3, res5)) {
  pr  <- A(res, 'presence')
  lev <- colnames(pr)
  grp <- if (ncol(pr) == 3) grp3 else grp5
  pv  <- A(res, 'prevalence')
  k   <- rowsum((counts > 0) * 1, grp)[lev, , drop = FALSE]
  ng  <- as.vector(table(grp)[lev])
  need <- if (pv >= 1) rep(pv, length(ng)) else pmax(1, ceiling(pv * ng - 1e-9 * ng))
  expect_identical(pr, t(k >= need))
  expect_identical(A(res, 'n_samples'), stats::setNames(as.integer(ng), lev))

  # Every present feature in exactly one row; set sizes from the rows.
  expect_identical(sum(res$n_features), sum(rowSums(pr) > 0))
  expect_identical(A(res, 'n_absent'), sum(rowSums(pr) == 0))
  pm <- A(res, 'patterns')
  expect_identical(A(res, 'set_sizes'), stats::setNames(as.integer(colSums(pm * res$n_features)), lev))
  expect_identical(A(res, 'set_sizes'), stats::setNames(as.integer(colSums(pr)), lev))
  expect_identical(res$degree, as.integer(rowSums(pm)))
  expect_identical(res$groups, apply(pm, 1, function (r) paste(lev[r], collapse = ' & ')))
  expect_equal(sum(res$share_features), 1, tolerance = 1e-14)
  expect_equal(sum(res$share_abundance), 1, tolerance = 1e-14)

  # Members: each row's features have exactly its pattern.
  mem <- A(res, 'members')
  expect_identical(names(mem), res$groups)
  expect_identical(lengths(mem, use.names = FALSE), res$n_features)
  for (i in seq_len(nrow(res)))
    expect_true(all(apply(pr[mem[[i]], , drop = FALSE], 1, identical, pm[i, ])), info = i)

  # Inclusive sizes: features in all of the row's groups.
  expect_identical(res$n_inclusive, vapply(seq_len(nrow(res)), function (i)
    sum(rowSums(pr[, pm[i, ], drop = FALSE]) == sum(pm[i, ])), 0L))

  # Mean abundance: each feature's mean relative abundance in each group it
  # is in, summed, over the number of groups.
  P  <- counts / rowSums(counts)
  mf <- group_abundance(P, grp, pr)
  expect_equal(res$mean_abundance, vapply(mem, function (f) sum(mf[f]), 0, USE.NAMES = FALSE), tolerance = 1e-14)
  expect_equal(res$share_abundance, res$mean_abundance / sum(mf), tolerance = 1e-14)

  # Rows: by size, then degree, then groups' order.
  o <- do.call(order, c(list(-res$n_features, res$degree), lapply(seq_along(lev), function (g) !pm[, g])))
  expect_identical(o, seq_len(nrow(res)))
}


#--------------------------------------------------
# Threads, table types, margin.
#--------------------------------------------------
ref <- shared_features(counts, grp5, detection = 0.01, prevalence = 0.3, cpus = 1L)
dg <- Matrix::Matrix(counts * 1, sparse = TRUE)
expect_identical(shared_features(dg, grp5, detection = 0.01, prevalence = 0.3, cpus = 3L), ref)
expect_identical(shared_features(methods::as(dg, 'TsparseMatrix'), grp5, detection = 0.01, prevalence = 0.3), ref)
expect_identical(no_mieco(shared_features(Matrix::t(dg), grp5, detection = 0.01, prevalence = 0.3, margin = 2L)), no_mieco(ref))
