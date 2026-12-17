# One rule for `detection` and `prevalence` (R/feature_rule.r) in
# filter_features(), core_features(), core_abundance() and
# shared_features() (item 136): for the same thresholds, the features the
# filter keeps are those the core calls core and those shared_features()
# puts in a group, without groups and within each group.


ex <- readRDS(file.path('expected', 'filter_features.rds'))
x  <- ex$counts                         # 30 samples x 87 features, none empty
stopifnot(all(rowSums(x) > 0))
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

# The rule's words are the same in the three.
expect_identical(attr(filter_features(x, detection = 0.01, prevalence = 0.5), 'rule'),
                 '>= 1% of the sample in >= 50% of samples (15 of 30)')
expect_true(any(grepl('>= 1% of the sample in >= 50% of samples (15 of 30)',
                      capture.output(print(core_features(x, detection = 0.01))), fixed = TRUE)))
expect_true(any(grepl('Present in a group: >= 1% of the sample in >= 50% of samples',
                      capture.output(print(shared_features(x, groups, detection = 0.01, prevalence = 0.5))), fixed = TRUE)))

# The one documented difference: a sample whose values are all 0 counts in
# the filter's number of samples, and is left out of the core's and the
# groups'.
x0 <- rbind(x, S31 = 0)
expect_identical(nrow(x0), 31L)
f0 <- filter_features(x0, prevalence = 0.5, value = 'logical')     # 16 of 31
c0 <- suppressWarnings(core_features(x0, prevalence = 0.5))          # 15 of 30
expect_identical(f0, colSums(x > 0) >= 16)
expect_identical(core_set(c0), sort(colnames(x)[colSums(x > 0) >= 15]))
expect_warning(core_features(x0), 'whose values are all 0')
expect_warning(shared_features(x0, c(groups, 'C')), 'whose values are all 0')
# With a count of samples, the two agree.
expect_identical(sort(names(which(filter_features(x0, prevalence = 15, value = 'logical')))),
                 core_set(suppressWarnings(core_features(x0, prevalence = 15))))

# The defaults: the filter and shared_features() keep anything observed
# (one sample), the core asks for half of the samples.
expect_identical(formals(filter_features)$prevalence, 1)
expect_identical(formals(shared_features)$prevalence, 1)
expect_identical(formals(core_features)$prevalence, 0.5)
expect_identical(formals(core_abundance)$prevalence, 0.5)
for (fn in list(filter_features, core_features, core_abundance, shared_features))
  expect_identical(formals(fn)$detection, 0)

# The shared arguments come in one order.
shared_order <- function (fn) {
  a <- names(formals(fn))
  a[a %in% c('counts', 'groups', 'data', 'detection', 'prevalence', 'margin', 'cpus')]
}
expect_identical(shared_order(filter_features), c('counts', 'detection', 'prevalence', 'margin', 'cpus'))
for (fn in list(core_features, core_abundance, shared_features))
  expect_identical(shared_order(fn), c('counts', 'groups', 'data', 'detection', 'prevalence', 'margin', 'cpus'))
