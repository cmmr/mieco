# (Validation tier. The build tier's tests/full/build/test-feature_rule.r has the rest.)

# One rule for `detection` and `prevalence` (R/feature_rule.r) in
# filter_features(), core_features(), core_abundance() and
# shared_features() (item 136): for the same thresholds, the features the
# filter keeps are those the core calls core and those shared_features()
# puts in a group, without groups and within each group.


ex <- readRDS(file.path('..', 'expected', 'filter_features.rds'))
x  <- ex$counts                         # 30 samples x 87 features, none empty
present <- colSums(x) > 0

groups <- rep(c('A', 'B', 'C'), c(6, 10, 14))
lev    <- c('A', 'B', 'C')

# Detections: 0; shares, with ties in the table (25 and 250 of 2,500 reads);
# counts, with ties (5 and 26 reads). Prevalences: 0; fractions; numbers of
# samples; every sample of each group (just below 1).
detections  <- c(0, 0.001, 0.01, 0.1, 1, 5, 26)
prevalences <- c(0, 0.1, 0.5, 0.9999, 1, 3, 6, Inf)

# Without the warning that no feature passes.
ff <- function (...) suppressWarnings(filter_features(...))

core_set <- function (res, g = NULL) {
  in_g <- if (is.null(g)) TRUE else res$group == g
  sort(as.character(res$feature[in_g & res$core]))
}

for (d in detections) for (p in prevalences) {
  lab <- sprintf('detection = %g, prevalence = %g', d, p)

  # Without groups: the filter and the core.
  keep <- ff(x, detection = d, prevalence = p, value = 'logical')
  if (p > 0) expect_false(any(keep[!present]), info = lab)
  cf <- core_features(x, detection = d, prevalence = p)
  expect_identical(sort(names(keep)[keep & present]), core_set(cf), info = lab)

  # The same on relative abundances, for a share or 0.
  if (d < 1) {
    pr <- x / rowSums(x)
    expect_identical(ff(pr, detection = d, prevalence = p, value = 'logical'), keep, info = lab)
    expect_identical(core_set(core_features(pr, detection = d, prevalence = p)), core_set(cf), info = lab)
  }

  # core_abundance(): the core's share of each sample.
  ca <- core_abundance(x, detection = d, prevalence = p)
  k  <- names(keep)[keep & present]
  expect_equal(as.vector(ca), unname(rowSums(x[, k, drop = FALSE]) / rowSums(x)), tolerance = 1e-12, info = lab)

  # Within groups: the filter of each group's samples, the core per group,
  # and shared_features()' presence.
  cg <- core_features(x, groups, detection = d, prevalence = p)
  sf <- suppressWarnings(shared_features(x, groups, detection = d, prevalence = p))
  pr <- attr(sf, 'presence')
  for (g in lev) {
    xg <- x[groups == g, , drop = FALSE]
    kg <- ff(xg, detection = d, prevalence = p, value = 'logical')
    expect_identical(pr[, g], kg, info = paste(lab, g))
    expect_identical(sort(names(kg)[kg & colSums(xg) > 0]), core_set(cg, g), info = paste(lab, g))
  }

  # The features in at least one group: the documented idiom.
  any_g <- Reduce(`|`, lapply(lev, function (g)
    ff(x[groups == g, ], detection = d, prevalence = p, value = 'logical') ))
  expect_identical(rowSums(pr) > 0, any_g, info = lab)
}
