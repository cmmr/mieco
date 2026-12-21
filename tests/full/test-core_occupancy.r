# core_occupancy(): abundance-occupancy core prioritization (Shade &
# Stopnisek 2019).
#
# References (data-raw/expected/core_occupancy.r, written to
# expected/core_occupancy.rds): ShadeLab's Core_prioritizing_script.R run
# as it stands on its switchgrass example (43 samples rarefied to 1000
# reads, grouped by sampling date; and ranked by occupancy alone), and on
# ex_counts rarefied to 345 reads up to rank 5. The generator also checks
# the script's mimulus and bean examples against mieco (not stored).

E <- readRDS(file.path('expected', 'core_occupancy.rds'))
A <- function (x, nm) attr(x, nm, exact = TRUE)

# The result against one of the script's: rankings, occupancies, indices
# and cut-offs exactly; mean abundances and the curve to rounding (R's
# mean() sums in long double with a second pass).
expect_script <- function (res, ref, info, index_scale = 1) {
  k <- length(ref$ranked)
  expect_identical(res$feature[seq_len(k)], ref$ranked, info = info)
  j <- match(names(ref$occupancy), res$feature)
  expect_identical(res$occupancy[j], unname(ref$occupancy), info = info)
  expect_equal(res$mean_abundance[j], unname(ref$mean_abundance), tolerance = 1e-13, info = info)
  if (!is.null(ref$index) && 'index' %in% names(res))
    expect_identical(res$index[seq_len(k)], ref$index / index_scale, info = info)
  cr <- A(res, 'curve')
  expect_identical(cr$rank, seq_along(ref$mean_bc), info = info)
  expect_equal(cr$mean_bc, ref$mean_bc, tolerance = 1e-13, info = info)
  expect_equal(cr$proportion_bc, ref$proportion_bc, tolerance = 1e-13, info = info)
  expect_equal(cr$increase[-1], ref$increase[-1], tolerance = 1e-13, info = info)
  n <- nrow(cr)
  expect_equal(cr$fo_diff[-n], ref$fo_diff[-n], tolerance = 1e-12, info = info)
  expect_true(is.na(cr$increase[[1]]) && is.na(cr$fo_diff[[n]]), info = info)
  expect_equal(A(res, 'total_bc'), ref$full_bc, tolerance = 1e-14, info = info)
  expect_identical(A(res, 'elbow'), unname(ref$elbow), info = info)
  expect_identical(A(res, 'last_increase'), as.integer(ref$last_increase), info = info)
}

sw <- E$switchgrass


#--------------------------------------------------
# The script's results.
#--------------------------------------------------
res <- core_occupancy(sw$counts, sw$groups)
# The script's time example divides its index by the number of groups,
# mieco by twice that.
expect_script(res, sw$ref, 'switchgrass, time', index_scale = 2)
expect_identical(sum(res$core), 34L)   # Shade & Stopnisek's 34 core OTUs
expect_identical(A(res, 'elbow'), 3L)
expect_script(core_occupancy(sw$counts), E$switchgrass_occ$ref, 'switchgrass, occupancy')
expect_script(core_occupancy(E$ex$counts, max_rank = 5), E$ex$ref, 'ex_counts')


#--------------------------------------------------
# The result.
#--------------------------------------------------
expect_true(is_mieco(res, 'core_occupancy') && is_mieco(res, 'features') && is.data.frame(res))
expect_identical(names(res), c('feature', 'occupancy', 'mean_abundance', 'index', 'rank', 'core'))
expect_identical(res$rank, seq_len(ncol(sw$counts)))
expect_identical(res$core, res$rank <= 34L)
expect_identical(A(res, 'method'), 'core_occupancy')
expect_identical(A(res, 'rule'), 'last_increase')
expect_identical(A(res, 'increase'), 1.02)
expect_identical(A(res, 'depth'), 1000)
expect_identical(A(res, 'n_samples'), c(table(sw$groups)))
expect_identical(A(res, 'n_left_out'), 0L)
expect_identical(nrow(A(res, 'curve')), 500L)
expect_identical(names(A(res, 'curve')), c('rank', 'mean_bc', 'proportion_bc', 'increase', 'fo_diff'))
expect_identical(result_parts(res), c('features', 'curve'))
expect_identical(as.data.frame(res, part = 'curve'), A(res, 'curve'))
df <- as.data.frame(res)
expect_identical(class(df), 'data.frame')
expect_identical(names(df), names(res))
expect_identical(rownames(df), as.character(seq_len(nrow(df))))
expect_identical(A(res, '.mieco')$plots, c('occurrence', 'curve'))
expect_identical(A(res, '.mieco')$title, 'Abundance-Occupancy Core')
expect_true(all(res$index >= 0 & res$index <= 1))
# Without groups, no index.
r0 <- core_occupancy(sw$counts)
expect_false('index' %in% names(r0))
expect_identical(A(r0, 'n_samples'), 43L)

# The rule of the elbow, and another increase.
re <- core_occupancy(sw$counts, sw$groups, rule = 'elb')
expect_identical(A(re, 'rule'), 'elbow')
expect_identical(sum(re$core), 3L)
expect_identical(A(re, 'curve'), A(res, 'curve'))
r5 <- core_occupancy(sw$counts, sw$groups, increase = 1.05)
inc <- A(r5, 'curve')$increase
expect_identical(A(r5, 'last_increase'), max(which(inc >= 1.05)))
expect_true(A(r5, 'last_increase') <= 34L)

# The groups from a column of `data`, matched by sample name.
meta <- data.frame(time = sw$groups, row.names = rownames(sw$counts))
rd <- core_occupancy(sw$counts, 'time', meta[rev(seq_len(nrow(meta))), , drop = FALSE])
expect_identical(no_mieco(rd)[names(res)], no_mieco(res)[names(res)])


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------
# Groups of one sample each: F_g is 0 or 1, so the index is the occupancy.
x <- E$ex$counts
r1 <- core_occupancy(x, rownames(x))
expect_identical(r1$index, r1$occupancy)
expect_identical(r1$feature, core_occupancy(x)$feature)

# Ties in occupancy keep the table's order.
xt <- cbind(b = c(5L, 5L, 0L), a = c(1L, 3L, 0L), c = c(4L, 2L, 10L))
rt <- core_occupancy(xt)
expect_identical(rt$feature, c('c', 'b', 'a'))
expect_identical(core_occupancy(xt[, c(2, 1, 3)])$feature, c('c', 'a', 'b'))

# max_rank above the number of features: all of them, and the curve ends at
# the table's mean Bray-Curtis dissimilarity, as computed here directly.
ra <- core_occupancy(x, max_rank = Inf)
cr <- A(ra, 'curve')
expect_identical(nrow(cr), ncol(x))
expect_identical(no_mieco(core_occupancy(x, max_rank = 100)), no_mieco(ra))
pr <- combn(nrow(x), 2)
bc <- mean(apply(pr, 2, function (p) sum(abs(x[p[1], ] - x[p[2], ])) / (2 * 345)))
expect_equal(cr$mean_bc[[ncol(x)]], bc, tolerance = 1e-15)
expect_equal(A(ra, 'total_bc'), bc, tolerance = 1e-15)
expect_identical(cr$proportion_bc[[ncol(x)]], 1)

# No increase of 2% after rank 1: the core is the top feature (the
# script's lastCall would be missing). One feature makes almost all the
# difference; 100 rarer ones each add 1%.
xn <- rbind(c(1L, rep(1L, 100)), c(101L, rep(0L, 100)))
rn <- core_occupancy(xn)
expect_identical(A(rn, 'last_increase'), 1L)
expect_identical(sum(rn$core), 1L)
expect_equal(A(rn, 'curve')$increase[[2]], 1.01, tolerance = 1e-14)
expect_true(all(A(rn, 'curve')$increase[-1] < 1.02))

# One rank: the elbow is that rank.
r1r <- core_occupancy(x, max_rank = 1)
expect_identical(c(A(r1r, 'elbow'), A(r1r, 'last_increase')), c(1L, 1L))
expect_identical(nrow(A(r1r, 'curve')), 1L)

# Unequal depths: relative abundances, with a warning; then a sample's
# counts doubled change nothing but the depth.
xu <- x
xu[1, ] <- 2L * xu[1, ]
expect_warning(ru <- core_occupancy(xu), 'assumes equal depths')
expect_true(is.na(A(ru, 'depth')))
expect_identical(ru$feature, ra$feature)
expect_equal(A(ru, 'curve'), A(core_occupancy(x), 'curve'), tolerance = 1e-14)
# Relative abundances whose totals differ by rounding alone: no warning.
xp <- x / rowSums(x)
expect_silent(rp <- core_occupancy(xp))
expect_equal(A(rp, 'curve'), A(core_occupancy(x), 'curve'), tolerance = 1e-14)

# Samples left out: an empty sample (with a warning), and NA groups.
xe <- rbind(x, Empty = 0L)
expect_warning(rem <- core_occupancy(xe), 'whose values are all 0')
expect_identical(no_mieco(rem)[names(ra)], no_mieco(core_occupancy(x))[names(ra)])
expect_identical(A(rem, 'n_left_out'), 1L)
g  <- c('a', 'a', 'b', 'b', 'c')
expect_warning(rg <- core_occupancy(xe, g), 'whose values are all 0')
expect_identical(rg$index, core_occupancy(x, g[1:4])$index)   # c has no samples left
expect_identical(A(rg, 'n_samples'), c(a = 2L, b = 2L, c = 0L))
expect_warning(rna <- core_occupancy(x, c('a', 'a', NA, 'b')), 'missing')
expect_identical(A(rna, 'n_left_out'), 1L)
expect_identical(A(rna, 'n_samples'), c(a = 2L, b = 1L))

# A feature absent everywhere is ranked last.
xz <- cbind(x, Absent = 0L)
rz <- core_occupancy(xz, max_rank = Inf)
expect_identical(rz$feature[[ncol(xz)]], 'Absent')
expect_identical(rz$occupancy[[ncol(xz)]], 0)
expect_identical(A(rz, 'curve')$increase[[ncol(xz)]], 1)


#--------------------------------------------------
# Input checks.
#--------------------------------------------------
expect_error(core_occupancy(x, max_rank = 0), '`max_rank` must be a whole number of 1 or more')
expect_error(core_occupancy(x, max_rank = 2.5), '`max_rank` must be')
expect_error(core_occupancy(x, max_rank = c(1, 2)), '`max_rank` must be')
expect_error(core_occupancy(x, max_rank = NA), '`max_rank` must be')
expect_error(core_occupancy(x, max_rank = '5'), '`max_rank` must be')
expect_error(core_occupancy(x, rule = 'knee'), '`rule` must be "last_increase" or "elbow"')
expect_error(core_occupancy(x, rule = NA), '`rule` must be')
expect_error(core_occupancy(x, rule = c('elbow', 'last')), '`rule` must be')
expect_error(core_occupancy(x, increase = 0.98), '`increase` must be a single number of 1 or more')
expect_error(core_occupancy(x, increase = NA), '`increase` must be')
expect_error(core_occupancy(x, increase = Inf), '`increase` must be')
expect_error(core_occupancy(x[1, , drop = FALSE]), 'needs at least 2 samples, but there is 1')
expect_error(suppressWarnings(core_occupancy(x, c('a', NA, NA, NA))), 'needs at least 2 samples')
expect_error(core_occupancy(-x), 'negative')
expect_error(core_occupancy(x * 0L), 'Every sample in `counts` is empty')
expect_error(core_occupancy(x, 1:2), '`groups`')
expect_error(core_occupancy(x, cpus = 0), '`cpus`')


#--------------------------------------------------
# Printing, plots and the methods paragraph.
#--------------------------------------------------
out <- capture.output(print(res))
expect_true(any(grepl('Abundance-Occupancy Core: 34 of 706 features (last 2% increase); elbow at 3', out, fixed = TRUE)))
expect_true(any(grepl('ranked by index over 6 groups of 43 samples', out, fixed = TRUE)))
expect_true(any(grepl('3 of 706 features (elbow); last increase at 34', capture.output(print(re)), fixed = TRUE)))
expect_true(any(grepl('ranked by occupancy in 43 samples', capture.output(print(r0)), fixed = TRUE)))
rx <- res
attr(rx, 'last_increase') <- NULL
expect_identical(mieco:::core_occupancy_label(rx), 'Abundance-Occupancy Core')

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

nm <- neutral_model(sw$counts)
t1 <- titles(res)
expect_true(all(c('Abundance-Occupancy Core', 'Mean relative abundance', 'Occupancy (share of samples)',
                  'Core (34)', 'Other (672)') %in% t1))
expect_true('Core: 34 features (last 2% increase)' %in% t1)
t2 <- titles(res, neutral = nm)
expect_true('Neutral model' %in% t2)
expect_true(any(grepl('^Core, above \\([0-9]+\\)$', t2)))
expect_true(any(grepl('neutral model: m = ', t2)))
t3 <- titles(res, 'curve')
expect_true(all(c('Features added, by rank', 'Share of Bray-Curtis dissimilarity',
                  'Last 2% increase (34)', 'Elbow (3)') %in% t3))
expect_true(any(grepl('the top 500 of 706 features', t3)))
expect_true(any(grepl('1 absent feature not drawn', titles(rz))))
expect_true(any(grepl('2 absent features not drawn', titles(core_occupancy(cbind(xz, Absent2 = 0L))))))
# A core feature that the neutral model did not fit (here, left out of it).
expect_true('Core, not fitted (1)' %in% titles(ra, neutral = suppressWarnings(neutral_model(x[, -match(ra$feature[[1]], colnames(x))]))))
expect_false(any(grepl('^Core \\(', titles(res, legend = NULL))))
expect_false('Neutral model' %in% titles(res, neutral = nm, legend = NULL))
expect_true(length(titles(r1r, 'curve')) > 0)   # one point

grDevices::pdf(NULL)
expect_identical(plot_occurrence(res), res)
expect_identical(plot_curve(res, xlim = c(1, 100)), res)
attr(rx, 'curve') <- NULL
expect_error(plot(rx), 'lost the attributes')
expect_error(plot(res, neutral = res), '`neutral` must be a neutral_model\\(\\) result')
expect_error(plot(res, neutral = suppressWarnings(neutral_model(sw$counts, sw$groups))), 'made without `groups`')
expect_error(plot(res, legend = 'middle'), '`legend` must be')
expect_error(plot_volcano(res), 'cannot draw')
grDevices::dev.off()

mt <- methods_text(res)
expect_true(grepl('occupancy within and across groups', mt[['text']]))
expect_true(grepl('last increase', mt[['text']]))
expect_true(all(c('shade2019', 'stopnisek2021') %in% names(mt)))
expect_true(grepl('elbow', methods_text(re)[['text']]))
expect_true(grepl('by their occupancy and', methods_text(r0)[['text']]))


#--------------------------------------------------
# Identical for any cpus, dense or sparse, either margin.
#--------------------------------------------------
ref <- core_occupancy(sw$counts, sw$groups, cpus = 1L)
expect_identical(core_occupancy(sw$counts, sw$groups, cpus = 2L), ref)
expect_identical(no_mieco(core_occupancy(t(sw$counts), sw$groups, margin = 2L, cpus = 2L)), no_mieco(ref))
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(no_mieco(core_occupancy(Matrix::Matrix(sw$counts, sparse = TRUE), sw$groups)), no_mieco(ref))



# ---- validation ----

# cpus 1, 2 and 4, and every sparse form, on a larger random table of
# uneven depths (relative abundances).
set.seed(1)
p   <- rgamma(3000, 0.2); p <- p / sum(p)
big <- t(replicate(120, as.vector(rmultinom(1, sample(5000:20000, 1), rgamma(3000, 30 * p)))))
dimnames(big) <- list(sprintf('S%03d', 1:120), sprintf('F%04d', 1:3000))
bg  <- rep(sprintf('g%d', 1:6), each = 20)
ref <- suppressWarnings(core_occupancy(big, bg, max_rank = Inf, cpus = 1L))
for (cpus in c(2L, 4L))
  expect_identical(suppressWarnings(core_occupancy(big, bg, max_rank = Inf, cpus = cpus)), ref, info = cpus)
if (requireNamespace('Matrix', quietly = TRUE)) {
  for (sp in list(
      Matrix::Matrix(big, sparse = TRUE),
      methods::as(Matrix::Matrix(big, sparse = TRUE), 'TsparseMatrix') ))
    expect_identical(no_mieco(suppressWarnings(core_occupancy(sp, bg, max_rank = Inf, cpus = 2L))), no_mieco(ref),
                     info = class(sp)[[1]])
  expect_identical(no_mieco(suppressWarnings(core_occupancy(Matrix::t(Matrix::Matrix(big, sparse = TRUE)), bg,
                                                            max_rank = Inf, margin = 2L, cpus = 2L))), no_mieco(ref))
}
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(no_mieco(suppressWarnings(core_occupancy(slam::as.simple_triplet_matrix(big), bg, max_rank = Inf))),
                   no_mieco(ref))

# The curve against the script's definition, pair by pair, on relative
# abundances (the first 40 ranks; the last, the whole table).
rel <- big / rowSums(big)
pr  <- combn(nrow(big), 2)
top <- match(ref$feature[1:40], colnames(big))
pair_bc <- function (cols) mean(apply(pr, 2, function (q) sum(abs(rel[q[1], cols] - rel[q[2], cols])) / 2))
cr  <- A(ref, 'curve')
for (k in c(1, 2, 10, 40))
  expect_equal(cr$mean_bc[[k]], pair_bc(top[seq_len(k)]), tolerance = 1e-13, info = k)
expect_equal(cr$mean_bc[[3000]], pair_bc(seq_len(3000)), tolerance = 1e-13)
expect_equal(A(ref, 'total_bc'), pair_bc(seq_len(3000)), tolerance = 1e-13)
# The index, as the script computes it per group.
Fg  <- sapply(split(seq_len(120), bg), function (i) colSums(big[i, ] > 0) / length(i))
idx <- (rowSums(Fg) + rowSums(Fg == 1)) / (2 * 6)
expect_identical(ref$index, unname(idx[ref$feature]))
expect_identical(ref$feature, names(idx)[order(-idx, method = 'radix')])
