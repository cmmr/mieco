# (Validation tier. The build tier's tests/full/build/test-core_occupancy.r has the rest.)

# core_occupancy(): abundance-occupancy core prioritization (Shade &
# Stopnisek 2019).
#
# References (data-raw/expected/core_occupancy.r, written to
# expected/core_occupancy.rds): ShadeLab's Core_prioritizing_script.R run
# as it stands on its switchgrass example (43 samples rarefied to 1000
# reads, grouped by sampling date; and ranked by occupancy alone), and on
# ex_counts rarefied to 345 reads up to rank 5. The generator also checks
# the script's mimulus and bean examples against mieco (not stored).

A <- function (x, nm) attr(x, nm, exact = TRUE)


#--------------------------------------------------
# Edge cases.
#--------------------------------------------------


# Ties in occupancy keep the table's order.
xt <- cbind(b = c(5L, 5L, 0L), a = c(1L, 3L, 0L), c = c(4L, 2L, 10L))
rt <- core_occupancy(xt)
expect_identical(rt$feature, c('c', 'b', 'a'))


#--------------------------------------------------
# Printing, plots and the methods paragraph.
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

grDevices::pdf(NULL)
grDevices::dev.off()


#--------------------------------------------------
# Identical for any cpus, dense or sparse, either margin.
#--------------------------------------------------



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
# (R's rowSums() of the shares are rounded otherwise where it has no long doubles, as on
# Arm, and so tie others: the mean of a group's is what the rank goes by, within rounding.)
Fg  <- sapply(split(seq_len(120), bg), function (i) colSums(big[i, ] > 0) / length(i))
idx <- (rowSums(Fg) + rowSums(Fg == 1)) / (2 * 6)
expect_equal(ref$index, unname(idx[ref$feature]), tolerance = 1e-15)
expect_true(all(diff(ref$index) <= 0) && all(diff(idx[ref$feature]) <= 1e-15))
expect_true(all(diff(match(ref$feature, colnames(big)))[diff(ref$index) == 0] > 0))
