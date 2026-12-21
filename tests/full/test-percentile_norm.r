# percentile_norm(): percentile normalization of cases against the controls
# of their own batch (Gibbons et al. 2018), a port of q2-perc-norm. Against
# q2-perc-norm's own percentile_normalize(), given the same uniforms for the
# zeros (data-raw/expected/percentile_norm.r and .py), the percentiles are
# identical; with its own generator, those of the non-zero values are.

exit_if_not(requireNamespace("Matrix", quietly = TRUE))

fx <- readRDS(file.path('expected', 'percentile_norm.rds'))

arg_of <- function (expr) tryCatch({ expr; NA_character_ }, mieco_input_error = function (e) e$arg)
plain  <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }

# The C kernel through the internal hook, with q2-perc-norm's uniforms; the
# features kept in any batch, as the result has them.
run_case <- function (cs, draws) {
  counts <- fx$counts; margin <- 1L; cpus <- 1L
  info <- batch_input()
  b    <- if (cs$batch) factor(fx$meta$batch) else factor(rep('all', nrow(fx$meta)))
  r    <- pn_core(info, as.integer(b) - 1L, fx$meta$status == 'control', nlevels(b),
                  cs$min_prevalence, 0L, 1L, draws)
  out  <- r$adjusted
  dimnames(out) <- dimnames(fx$counts)
  out[, rowSums(r$kept) > 0, drop = FALSE]
}

for (nm in setdiff(names(fx$cases), 'rng')) {
  q2  <- fx$results[[nm]]
  res <- run_case(fx$cases[[nm]], fx$draws)
  expect_identical(sort(colnames(res)), sort(colnames(q2)), info = nm)
  expect_identical(res, q2[rownames(res), colnames(res)], info = nm)
}

# q2-perc-norm's own generator: the non-zero values' percentiles are the
# same; a zero's is below every non-zero value's of its batch.
q2  <- fx$results$rng
res <- percentile_norm(fx$counts, 'batch', 'status', 'control', fx$meta)
expect_identical(colnames(res), sort(colnames(q2)))
q2  <- q2[rownames(res), colnames(res)]
nz  <- fx$counts[, colnames(res)] != 0
expect_identical(plain(res)[nz], q2[nz])
expect_identical(is.na(plain(res)), is.na(q2))
ctl <- fx$meta$status == 'control'
for (b in unique(fx$meta$batch)) {
  i <- fx$meta$batch == b
  for (j in colnames(res)) {
    if (is.na(res[which(i)[1], j])) next
    z  <- i & fx$counts[, j] == 0
    zc <- sum(z & ctl)
    expect_true(all(res[z, j] <= 100 * zc / sum(i & ctl) + 1e-9), info = paste(b, j))
  }
}

# The result: every sample, the features kept anywhere, NA elsewhere.
expect_true(is_mieco(res, 'batch'))
expect_identical(class(res), c('mieco', 'matrix', 'array'))
expect_identical(attr(res, '.mieco')$plots, 'means')
expect_identical(rownames(res), rownames(fx$counts))
expect_identical(attr(res, 'method'), 'percentile_norm')
expect_identical(attr(res, 'control'), 'control')
expect_identical(attr(res, 'groups'), stats::setNames(fx$meta$status, rownames(fx$meta)))
expect_identical(attr(res, 'batch'), stats::setNames(factor(fx$meta$batch), rownames(fx$meta)))
kept <- attr(res, 'kept')
expect_identical(dimnames(kept), list(colnames(fx$counts), c('b1', 'b2', 'b3')))
expect_identical(colnames(res), colnames(fx$counts)[rowSums(kept) > 0])
expect_false(any(kept['F25', ]))                           # zero everywhere: left out
expect_identical(unname(kept['F23', ]), c(TRUE, FALSE, FALSE))
expect_true(all(is.na(res[fx$meta$batch != 'b1', 'F23'])))
expect_identical(unname(attr(res, 'adjusted')), rep(TRUE, ncol(res)))
expect_true(all(res >= 0 & res <= 100, na.rm = TRUE))
# F24 is absent from b2's controls, common in its cases: kept by the cases,
# whose non-zero values are above every control.
b2x <- fx$meta$batch == 'b2' & !ctl
expect_true(kept['F24', 'b2'])
expect_true(all(res[b2x & fx$counts[, 'F24'] > 0, 'F24'] == 100))
# Each batch's controls average 50, ties or not.
for (b in c('b1', 'b2', 'b3')) {
  i <- fx$meta$batch == b & ctl
  m <- colMeans(plain(res)[i, kept[colnames(res), b], drop = FALSE])
  expect_equal(unname(m), rep(50, length(m)), tolerance = 1e-12, info = b)
}
# The means for plot_means().
m1 <- attr(res, 'batch_means_adjusted')
expect_identical(dim(m1), c(ncol(res), 3L))
expect_equal(m1['F01', 'b2'], mean(res[fx$meta$batch == 'b2', 'F01']), tolerance = 1e-12)
expect_true(is.na(m1['F23', 'b2']))
m0 <- attr(res, 'batch_means')
expect_true(all(m0 >= 0 & m0 <= 100, na.rm = TRUE))
expect_identical(is.na(m0), is.na(m1))
expect_true(all(is.finite(attr(res, 'overall_means'))))

# Ties among the controls, kind = "mean", by hand. Five controls with
# proportions .1, .2, .2, .2, .3 of feature A; cases .2 and .5.
x <- cbind(A = c(1, 2, 2, 2, 3, 2, 5), B = c(9, 8, 8, 8, 7, 8, 5))
g <- c(rep('c', 5), 'x', 'x')
r <- percentile_norm(x, NULL, g, 'c', min_controls = 5)
expect_identical(unname(plain(r)[, 'A']), c(10, 50, 50, 50, 90, 50, 100))
expect_identical(unname(plain(r)[, 'B']), c(90, 50, 50, 50, 10, 50, 0))
expect_identical(colnames(attr(r, 'kept')), 'all')
# One batch given, or none: the same.
expect_identical(plain(percentile_norm(x, rep('s', 7), g, 'c', min_controls = 5)), plain(r))
expect_identical(plain(percentile_norm(x, groups = g, control = 'c', min_controls = 5)), plain(r))
# A logical `groups`, and a factor `control`.
expect_identical(plain(percentile_norm(x, NULL, g == 'c', TRUE, min_controls = 5)), plain(r))
expect_identical(attr(percentile_norm(x, NULL, factor(g), factor('c'), min_controls = 5), 'control'), 'c')
# Zeros: noise below every non-zero value, in random order; `seed` moves
# only them.
z <- rbind(x, c(0, 4), c(0, 4))
g <- c(g, 'c', 'c')
r1 <- percentile_norm(z, NULL, g, 'c', min_controls = 5, seed = 1L)
r2 <- percentile_norm(z, NULL, g, 'c', min_controls = 5, seed = 2L)
expect_true(all(r1[8:9, 'A'] < 100 * 2 / 7))
expect_equal(sort(unname(r1[8:9, 'A'])), c(100 / 14, 300 / 14), tolerance = 1e-14)
expect_identical(plain(r1)[1:7, ], plain(r2)[1:7, ])
expect_identical(plain(percentile_norm(z, NULL, g, 'c', min_controls = 5, seed = 1L)), plain(r1))
# A batch without cases is normalized by its controls alone.
bb <- c(rep('p', 7), 'q', 'q')
r3 <- percentile_norm(rbind(z, z[1:3, ] + 1), c(bb, 'q', 'q', 'q'), c(g, 'c', 'c', 'c'), 'c', min_controls = 2)
expect_identical(dim(r3), c(12L, 2L))
# A batch all of zeros, with min_prevalence = 0.
r4 <- percentile_norm(rbind(x, matrix(0, 3, 2)), c(rep('p', 7), rep('q', 3)), c(g[1:7], 'c', 'c', 'x'), 'c',
                      min_controls = 2, min_prevalence = 0)
expect_true(all(r4[8:10, ] >= 0 & r4[8:10, ] <= 100))

# Scaling a sample changes nothing: only relative abundances matter; so
# do margin = 2, sparse tables and whole-number doubles.
k   <- c(2, 7, 1, 3, 5)[seq_len(nrow(fx$counts)) %% 5 + 1]
res2 <- percentile_norm(fx$counts * k, 'batch', 'status', 'control', fx$meta)
expect_identical(plain(res2), plain(res))
res3 <- percentile_norm(t(fx$counts), 'batch', 'status', 'control', fx$meta, margin = 2L)
expect_identical(plain(res3), t(plain(res)))
expect_identical(attr(res3, 'kept'), kept)
res4 <- percentile_norm(Matrix::Matrix(fx$counts, sparse = TRUE), 'batch', 'status', 'control', fx$meta)
expect_identical(plain(res4), plain(res))
# Without names.
res5 <- percentile_norm(unname(fx$counts), fx$meta$batch, fx$meta$status, 'control')
expect_identical(unname(plain(res5)), unname(plain(res)))
expect_null(rownames(attr(res5, 'kept')))

# cpus 1 and 2.
expect_identical(percentile_norm(fx$counts, 'batch', 'status', 'control', fx$meta, cpus = 2L), res)

# The wrapper, aliases and registry.
expect_identical(
  plain(batch_correct(fx$counts, 'percentile_norm', 'batch', groups = 'status', control = 'control', data = fx$meta)),
  plain(res) )
expect_identical(match_batch_correction('percnorm')$id, 'percentile_norm')
expect_identical(match_batch_correction('Percentile normalization')$id, 'percentile_norm')
expect_identical(match_batch_correction('percentile')$id, 'percentile_norm')
bc <- list_batch_corrections()
expect_identical(bc$means[bc$id == 'percentile_norm'], 'percentile')
expect_true(bc$seed[bc$id == 'percentile_norm'])
expect_identical(bc$input[bc$id == 'percentile_norm'], 'proportions')
expect_error(batch_correct(fx$counts, 'percentile_norm', 'batch', ~ status, fx$meta,
                           groups = 'status', control = 'control'),
             '`formula` is not used by Percentile Normalization', class = 'mieco_input_error')
expect_identical(dim(batch_correct(x, 'percentile_norm', groups = g[1:7], control = 'c', min_controls = 5)), c(7L, 2L))

# Arguments.
cn <- fx$counts; md <- fx$meta
expect_identical(arg_of(percentile_norm(cn, 'batch', control = 'control', data = md)), 'groups')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', data = md)), 'control')
expect_error(percentile_norm(cn, 'batch', 'status', 'healthy', md),
             "`control` must be one of the values of `groups`: 'case', 'control'.", fixed = TRUE)
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', c('case', 'control'), md)), 'control')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', NA, md)), 'control')
expect_error(percentile_norm(cn, 'batch', rep('control', nrow(cn)), 'control', md),
             'Every sample is a control')
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md, min_controls = 11),
             "Each batch needs at least 11 controls (`min_controls`); this one has fewer: 'b3' (10).", fixed = TRUE)
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md, min_controls = 13),
             "these have fewer: 'b2', 'b3' (12, 10)", fixed = TRUE)
expect_identical(arg_of(percentile_norm(x, NULL, g[1:7], 'c')), 'groups')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', md, min_prevalence = 1.5)), 'min_prevalence')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', md, min_prevalence = NA)), 'min_prevalence')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', md, min_controls = 0)), 'min_controls')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', md, min_controls = 2.5)), 'min_controls')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', md, seed = 'a')), 'seed')
expect_identical(arg_of(percentile_norm(-cn, 'batch', 'status', 'control', md)), 'counts')
expect_identical(arg_of(percentile_norm(cn, 'batch', 'status', 'control', 'md')), 'data')
expect_identical(arg_of(percentile_norm(cn, NULL, 'status', 'control', 'md')), 'data')
# `data` without row names: matched by position.
md2 <- md; rownames(md2) <- NULL
expect_identical(plain(percentile_norm(cn, 'batch', 'status', 'control', md2)), plain(res))
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md2[-1, ]), class = 'mieco_input_error')
md2 <- md; md2$status[3:4] <- NA
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md2),
             "for 2 samples: 'S03', 'S04'", fixed = TRUE, class = 'mieco_na_error')
md2 <- md; md2$status[3] <- NA
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md2),
             "`groups` has missing values (NA) for 1 sample: 'S03'", fixed = TRUE, class = 'mieco_na_error')
md2 <- md; md2$batch[3:4] <- NA
expect_error(percentile_norm(cn, 'batch', 'status', 'control', md2), class = 'mieco_na_error')
expect_error(percentile_norm(unname(cn), NULL, replace(md$status, 2, NA), 'control', min_controls = 2),
             'for 1 sample: \'2\'', class = 'mieco_na_error')
# Kept by the controls (b), not by half the cases (a, below 0.6).
expect_identical(colnames(percentile_norm(cbind(a = c(0, 0, 1, 0), b = c(1, 1, 0, 1)), NULL, c('c', 'c', 'x', 'x'), 'c',
                                          min_controls = 2, min_prevalence = 0.6)), 'b')
expect_error(percentile_norm(cbind(a = c(1, 0, 0, 0, 0), b = c(0, 1, 0, 0, 0)), NULL, c('c', 'c', 'c', 'x', 'x'), 'c',
                             min_controls = 2, min_prevalence = 0.5),
             'No feature is kept', class = 'mieco_input_error')

# Printing, plotting, the methods text.
out <- capture.output(print(res))
expect_true(any(grepl('Batch-corrected (Percentile Normalization)', out, fixed = TRUE)))
grDevices::pdf(NULL)
expect_identical(plot(res), res)
expect_identical(plot_means(res, legend = NULL), res)
expect_error(plot(res, type = 'shrinkage'), 'cannot draw', class = 'mieco_input_error')
grDevices::dev.off()
txt <- methods_text(res)
expect_true(grepl('Batch effects were removed by Percentile Normalization', txt[[1]]))
expect_true(any(grepl('Gibbons', txt)))


# ---- validation ----

# Larger tables: cpus 1, 2 and 4 identical, and dense and sparse.
set.seed(2)
n <- 600; p <- 400
big <- matrix(stats::rnbinom(n * p, mu = 20, size = 0.3), n, p)
bb  <- sample(c('s1', 's2', 's3'), n, replace = TRUE)
gg  <- sample(c('ctl', 'cd', 'uc'), n, replace = TRUE)
r1  <- percentile_norm(big, bb, gg, 'ctl', cpus = 1L)
for (cpus in c(2L, 4L))
  expect_identical(percentile_norm(big, bb, gg, 'ctl', cpus = cpus), r1, info = cpus)
expect_identical(plain(percentile_norm(Matrix::Matrix(big, sparse = TRUE), bb, gg, 'ctl', cpus = 3L)), plain(r1))
expect_identical(plain(percentile_norm(t(big), bb, gg, 'ctl', margin = 2L, cpus = 2L)), t(plain(r1)))
