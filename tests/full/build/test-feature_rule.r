# (Build tier. The validation tier's tests/full/validation/test-feature_rule.r has the rest.)

# One rule for `detection` and `prevalence` (R/feature_rule.r) in
# filter_features(), core_features(), core_abundance() and
# shared_features() (item 136): for the same thresholds, the features the
# filter keeps are those the core calls core and those shared_features()
# puts in a group, without groups and within each group.


ex <- readRDS(file.path('..', 'expected', 'filter_features.rds'))
x  <- ex$counts                         # 30 samples x 87 features, none empty

groups <- rep(c('A', 'B', 'C'), c(6, 10, 14))

core_set <- function (res, g = NULL) {
  in_g <- if (is.null(g)) TRUE else res$group == g
  sort(as.character(res$feature[in_g & res$core]))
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
