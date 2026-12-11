# abundance_classes(): abundant, rare, and conditionally rare or abundant
# taxa.
#
# References (data-raw/expected/abundance_classes.r, written to
# expected/abundance_classes.rds): the six classes as Dai et al. (2016)
# and Chen et al. (2019) state them, applied literally, sample by sample,
# to a crafted table with every class and values exactly on both
# thresholds, and to a random table; with Dai et al.'s rare threshold
# (0.1%), the regional rule (the mean), and within groups.

E <- readRDS(file.path('expected', 'abundance_classes.rds'))
A <- function (x, nm) attr(x, nm, exact = TRUE)

# The result's columns as a plain data frame.
cols <- function (x) {
  x <- no_mieco(x)
  attributes(x) <- attributes(x)[c('names', 'row.names')]
  class(x) <- 'data.frame'
  x
}

# The result against an expected data frame: classes, counts and min / max
# exactly; the mean to rounding (R sums in long double, mieco in sample
# order).
expect_classes <- function (res, ref, info) {
  res <- cols(res)
  expect_identical(names(res), names(ref), info = info)
  for (nm in setdiff(names(ref), 'mean'))
    expect_identical(res[[nm]], ref[[nm]], info = paste(info, nm))
  expect_equal(res$mean, ref$mean, tolerance = 1e-13, info = info)
}

crafted <- E$crafted
random  <- E$random


#--------------------------------------------------
# The published rules.
#--------------------------------------------------
expect_classes(abundance_classes(crafted), E$crafted_all, 'crafted')
expect_classes(abundance_classes(crafted, rare = 0.001), E$crafted_dai, 'crafted, Dai')
expect_classes(abundance_classes(crafted, rule = 'mean'), E$crafted_mean, 'crafted, mean')
expect_classes(abundance_classes(crafted, E$crafted_groups), E$crafted_groups_all, 'crafted, groups')
expect_classes(abundance_classes(crafted, E$crafted_groups, rule = 'mean'), E$crafted_groups_mean, 'crafted, groups, mean')
expect_classes(abundance_classes(random), E$random_all, 'random')
expect_classes(abundance_classes(random, rare = 0.001), E$random_dai, 'random, Dai')
expect_classes(abundance_classes(random, rule = 'm'), E$random_mean, 'random, mean')
expect_classes(abundance_classes(random, E$random_groups), E$random_groups_all, 'random, groups')

# The boundaries: exactly 1% is abundant, exactly 0.01% is not rare.
res <- abundance_classes(crafted)
expect_identical(as.character(res$class), c('AAT', 'AAT', 'ART', 'ART', 'MT', 'MT', 'CRT', 'CAT', 'CRAT', NA, 'CRAT', 'CAT', 'AAT'))
expect_identical(res$n_abundant[[1]], 6L)   # F01: 1000 of 100000 reads
expect_identical(res$n_rare[[5]], 0L)       # F05: 10 of 100000 reads
expect_identical(as.character(res$pooled), c('abundant', 'abundant', 'rare', 'rare', 'moderate', 'moderate', 'rare', 'abundant', 'abundant', NA, 'abundant', 'abundant', 'abundant'))
expect_identical(levels(res$class), c('AAT', 'ART', 'MT', 'CRT', 'CAT', 'CRAT'))
expect_identical(res$feature, colnames(crafted))
expect_identical(res$min[[10]], 0)
expect_identical(res$max[[10]], 0)

# On the thresholds of the mean, where the mean is exact: relative
# abundances that are powers of 2.
xm <- cbind(a = c(64L, 64L, 64L, 64L), r = 1L, m = 2L, f = c(957L, 957L, 957L, 957L))   # 1024 reads
rm <- abundance_classes(xm, abundant = 0.0625, rare = 1 / 1024, rule = 'mean')
expect_identical(as.character(rm$pooled), c('abundant', 'moderate', 'moderate', 'abundant'))
rm <- abundance_classes(xm, abundant = 0.0625 + 1e-12, rare = 1 / 1024 + 1e-12, rule = 'mean')
expect_identical(as.character(rm$pooled), c('moderate', 'rare', 'moderate', 'abundant'))
expect_false('class' %in% names(rm))

# The largest double below a threshold: what makes the kernel's strict
# detection limits inclusive.
for (v in c(1e-4, 1e-3, 0.01, 0.0625, 0.5, 1 / 3, 2^-1000, .Machine$double.xmin)) {
  b <- mieco:::ac_below(v)
  expect_true(b < v, info = v)
  expect_true((b + (v - b) / 2) %in% c(b, v), info = v)
}
expect_identical(mieco:::ac_below(0.5), 0.5 - 2^-54)
expect_identical(mieco:::ac_below(0.75), 0.75 - 2^-53)


#--------------------------------------------------
# The result.
#--------------------------------------------------
expect_true(is_mieco(res, 'abundance_classes'))
expect_true(is_mieco(res, 'features'))
expect_true(is.data.frame(res))
expect_identical(A(res, 'method'), 'abundance_classes')
expect_identical(A(res, 'abundant'), 0.01)
expect_identical(A(res, 'rare'), 1e-4)
expect_identical(A(res, 'rule'), 'all_samples')
expect_identical(A(res, 'n_samples'), 6L)
expect_identical(A(res, 'n_left_out'), 0L)
expect_identical(A(res, '.mieco')$plots, c('occurrence', 'scatter'))
expect_identical(A(res, '.mieco')$title, 'Abundance Classes')
expect_identical(A(res, '.mieco')$norm, 'percent')
rg <- abundance_classes(crafted, E$crafted_groups)
expect_identical(A(rg, 'n_samples'), c(A = 3L, B = 3L))
expect_identical(levels(rg$group), c('A', 'B'))
expect_identical(names(rg)[1:2], c('group', 'feature'))
expect_identical(abundance_classes(crafted, 1:6 > 3)$group, factor(rep(c('FALSE', 'TRUE'), each = 13)))

# Printing: the thresholds and the count of each class.
out <- utils::capture.output(print(res))
expect_true(any(grepl('Abundance Classes: abundant at least 1%, rare below 0.01%, in each sample', out, fixed = TRUE)))
expect_true(any(grepl('abundant 7 (AAT 3, CAT 2, CRAT 2); moderate 2 (MT 2); rare 3 (CRT 1, ART 2); absent 1', out, fixed = TRUE)))
out <- utils::capture.output(print(abundance_classes(crafted, E$crafted_groups, rule = 'mean')))
expect_true(any(grepl('by mean relative abundance', out, fixed = TRUE)))
expect_true(any(grepl('  B: abundant [0-9]+; moderate [0-9]+; rare [0-9]+; absent 2$', out)))
expect_true(length(utils::capture.output(print(res[1:3, ]))) > 0)


#--------------------------------------------------
# Identical for any cpus, dense or sparse, either margin; relative
# abundances as input.
#--------------------------------------------------
ref <- abundance_classes(random, E$random_groups, cpus = 1L)
for (cpus in c(2L, 4L))
  expect_identical(abundance_classes(random, E$random_groups, cpus = cpus), ref, info = cpus)
expect_identical(no_mieco(abundance_classes(t(random), E$random_groups, margin = 2L, cpus = 2L)), no_mieco(ref))
if (requireNamespace('Matrix', quietly = TRUE)) {
  for (sp in list(
      Matrix::Matrix(random, sparse = TRUE),
      methods::as(Matrix::Matrix(random, sparse = TRUE), 'TsparseMatrix'),
      Matrix::t(Matrix::Matrix(random, sparse = TRUE)) )) {
    mg <- if (nrow(sp) == 40) 1L else 2L
    expect_identical(no_mieco(abundance_classes(sp, E$random_groups, margin = mg, cpus = 2L)), no_mieco(ref), info = class(sp)[[1]])
  }
}
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(no_mieco(abundance_classes(slam::as.simple_triplet_matrix(random), E$random_groups, cpus = 2L)), no_mieco(ref))
expect_identical(
  as.character(abundance_classes(crafted / 100000)$class),
  as.character(res$class) )


#--------------------------------------------------
# Groups, metadata, empty samples, NA.
#--------------------------------------------------
meta <- data.frame(row.names = rev(rownames(crafted)), hab = rev(E$crafted_groups), stringsAsFactors = FALSE)
expect_identical(no_mieco(abundance_classes(crafted, 'hab', meta)), no_mieco(rg))
g_na <- c('A', 'A', NA, 'B', 'B', 'B')
expect_warning(r_na <- abundance_classes(crafted, g_na), class = 'mieco_na_dropped')
expect_identical(A(r_na, 'n_samples'), c(A = 2L, B = 3L))
expect_identical(A(r_na, 'n_left_out'), 1L)

xz <- crafted
xz[2, ] <- 0L
expect_warning(rz <- abundance_classes(xz), "Left out 1 sample whose values are all 0: 'S2'.", fixed = TRUE)
expect_identical(cols(rz), cols(abundance_classes(crafted[-2, ])))
expect_identical(A(rz, 'n_left_out'), 1L)
expect_identical(A(rz, 'n_samples'), 5L)

# A group whose samples are all empty: no samples, no classes.
xz[1, ] <- 0L
xz[3, ] <- 0L
expect_warning(rz <- abundance_classes(xz, E$crafted_groups), 'Left out 3 samples')
expect_identical(A(rz, 'n_samples'), c(A = 0L, B = 3L))
expect_true(all(is.na(rz$class[rz$group == 'A'])))
expect_true(all(is.na(rz$mean[rz$group == 'A'])))
expect_identical(rz$n_present[rz$group == 'A'], rep(0L, 13))
expect_identical(cols(rz[rz$group == 'B', -1])[, 'class'], E$crafted_groups_all$class[14:26])

# One sample: every feature is always something.
r1 <- abundance_classes(crafted[1, , drop = FALSE])
expect_true(all(r1$class %in% c('AAT', 'ART', 'MT', NA)))


#--------------------------------------------------
# Invalid arguments.
#--------------------------------------------------
expect_error(abundance_classes(crafted, abundant = 0), '`abundant` must be a single number between 0 and 1')
expect_error(abundance_classes(crafted, abundant = 1), '`abundant` must be a single number between 0 and 1')
expect_error(abundance_classes(crafted, abundant = c(0.01, 0.02)), '`abundant` must be')
expect_error(abundance_classes(crafted, abundant = NA), '`abundant` must be')
expect_error(abundance_classes(crafted, abundant = '1%'), '`abundant` must be')
expect_error(abundance_classes(crafted, rare = 0), '`rare` must be a single number between 0 and 1')
expect_error(abundance_classes(crafted, rare = 1e-320), '`rare` must be')
expect_error(abundance_classes(crafted, rare = 0.01), '`rare` (0.01) must be below `abundant` (0.01).', fixed = TRUE)
expect_error(abundance_classes(crafted, rare = 0.1), 'must be below `abundant`')
expect_error(abundance_classes(crafted, rule = 'median'), '`rule` must be "all_samples" or "mean"')
expect_error(abundance_classes(crafted, rule = c('mean', 'all_samples')), '`rule` must be')
expect_error(abundance_classes(crafted, rule = NA), '`rule` must be')
expect_error(abundance_classes(-crafted), 'negative')
expect_error(abundance_classes(crafted * 0L), 'Every sample in `counts` is empty')
expect_error(abundance_classes(crafted, 1:2), '`groups`')
expect_error(abundance_classes(crafted, cpus = 0), '`cpus`')


#--------------------------------------------------
# Plots.
#--------------------------------------------------
titles <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  v <- withVisible(plot(x, ...))
  expect_identical(v$value, x)
  expect_false(v$visible)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  gsub('\n', ' ', unique(unlist(txt)))
}

rr  <- abundance_classes(random)
rrg <- abundance_classes(random, E$random_groups)
rrm <- abundance_classes(random, rule = 'mean')
t1  <- titles(rr)
expect_true('Abundance Classes' %in% t1)
expect_true('Mean relative abundance' %in% t1)
expect_true('Occurrence (share of samples)' %in% t1)
expect_true(any(grepl('^CRT \\(78\\)$', t1)))
expect_true(any(grepl('2 absent features not drawn', t1)))
expect_true(any(grepl('dashed lines: 0.01% and 1%', t1)))
t2 <- titles(rr, 'scatter')
expect_true('Smallest relative abundance' %in% t2)
expect_true('Largest relative abundance' %in% t2)
expect_true('0' %in% t2)                      # the floor for zeros
expect_true(any(c('1%', '10%') %in% t2))      # percent ticks
expect_true(any(grepl('^Abundant \\(36\\)$', titles(rrm))))
expect_true(any(grepl('group g2', titles(rrg, group = 'g2'))))
expect_true(any(grepl('group g2', titles(rrg, 'scatter', group = 2))))
expect_true(any(grepl('1 sample left out', titles(suppressWarnings(abundance_classes(xz[-(1:2), ]))))))
expect_false(any(grepl('^ART', titles(rr, legend = NULL))))
expect_true('x' %in% titles(rr, main = 'x'))
expect_true(length(titles(abundance_classes(crafted[, -4]), 'scatter')) > 0)   # no zeros
expect_true(length(titles(rr, xaxt = 'n', yaxt = 'n', 'scatter')) > 0)

grDevices::pdf(NULL)
expect_identical(plot_occurrence(rr), rr)
expect_identical(plot_scatter(rrg), rrg)
rx <- rr
attr(rx, 'n_samples') <- NULL
expect_error(plot(rx), 'lost the attributes')
expect_error(plot(rr, group = 'g1'), 'only for a result made with `groups`')
expect_error(plot(rrg, group = 'g3'), '`group` must name one group')
expect_error(plot(rrg, group = 1.5), '`group` must name one group')
expect_error(plot(rr, legend = 'middle'), '`legend` must be "right", "bottom"')
expect_error(plot(rz, group = 'A'), "no features to plot in group 'A'")
expect_error(plot_volcano(rr), 'cannot draw')
grDevices::dev.off()


#--------------------------------------------------
# The methods paragraph.
#--------------------------------------------------
mt <- methods_text(abundance_classes(crafted, rare = 0.001))
expect_true(grepl('always or conditionally abundant or rare', mt[['text']]))
expect_true(grepl('Dai', mt[['text']]))
expect_true(all(c('chen2019', 'dai2016') %in% names(mt)))
expect_true(grepl('mean relative abundance', methods_text(rrm)[['text']]))
