# Expected results for tests/full/{build,validation}/test-percentile_norm.r, from q2-perc-norm
# (github.com/cduvallet/q2-perc-norm, commit f8492bc of 2025-08-22, BSD-3:
# the port's source), run by data-raw/expected/percentile_norm.py on the
# table and metadata this script writes, with SciPy 1.18.1, pandas 3.1.2,
# NumPy 2.5.5 and biom-format 2.1.18.
#
# Run from the package root, with mieco installed:
#
#     Rscript data-raw/expected/percentile_norm.r    # writes the inputs
#     python3 data-raw/expected/percentile_norm.py   # writes q2's outputs
#     Rscript data-raw/expected/percentile_norm.r    # writes the fixture
#
# The inputs: 74 samples of three batches (b1: 15 controls, 12 cases, every
# sample resampled to 500 reads, so that relative abundances tie; b2: 12
# controls, 15 cases; b3: 10 controls, 10 cases) and 25 features of every
# sparsity: F24 is absent from b2's controls but common in its cases, F25
# is zero everywhere, F23 is common only in b1. `draws` is a 74 x 25 matrix
# of uniforms that both q2-perc-norm (its np.random.uniform() replaced) and
# mieco (an internal hook) use for the zeros, so their percentiles can be
# compared exactly.

out_dir <- 'data-raw/expected/percentile_norm'
dir.create(out_dir, showWarnings = FALSE)

set.seed(114)
sizes <- list(b1 = c(15, 12), b2 = c(12, 15), b3 = c(10, 10))
meta  <- do.call(rbind, lapply(names(sizes), function (b) data.frame(
  batch  = b,
  status = rep(c('control', 'case'), sizes[[b]]),
  stringsAsFactors = FALSE )))
n <- nrow(meta); p <- 25L
rownames(meta) <- sprintf('S%02d', seq_len(n))

# Each feature's mean and share of zeros; batch b2 reads features 1 to 6
# five times higher, and the cases have more of features 7 and 8.
mu    <- exp(seq(log(200), log(2), length.out = p))
zero  <- seq(0, 0.85, length.out = p)
x     <- matrix(0, n, p, dimnames = list(rownames(meta), sprintf('F%02d', seq_len(p))))
for (j in seq_len(p)) {
  m <- mu[[j]] * ifelse(meta$batch == 'b2' & j <= 6, 5, 1) *
       ifelse(meta$status == 'case' & j %in% 7:8, 4, 1)
  x[, j] <- stats::rnbinom(n, mu = m, size = 0.8) * (stats::runif(n) > zero[[j]])
}
b2c <- meta$batch == 'b2' & meta$status == 'control'
b2x <- meta$batch == 'b2' & meta$status == 'case'
x[b2c, 24] <- 0
x[b2x, 24] <- stats::rpois(sum(b2x), 20)
x[, 25]    <- 0
x[meta$batch != 'b1', 23] <- 0
x[meta$batch == 'b1', 23] <- stats::rpois(sum(meta$batch == 'b1'), 3)
# Batch b1 resampled to 500 reads per sample.
for (i in which(meta$batch == 'b1'))
  x[i, ] <- stats::rmultinom(1L, 500L, x[i, ])
storage.mode(x) <- 'integer'
draws <- matrix(stats::runif(n * p), n, p, dimnames = dimnames(x))

files <- file.path(out_dir, c('counts.tsv', 'meta.tsv', 'draws.tsv'))
if (!file.exists(file.path(out_dir, 'q2_draws.tsv'))) {
  utils::write.table(x, files[[1]], sep = '\t', quote = FALSE)
  utils::write.table(meta, files[[2]], sep = '\t', quote = FALSE)
  utils::write.table(format(draws, digits = 17), files[[3]], sep = '\t', quote = FALSE)
  message('Wrote the inputs; now run data-raw/expected/percentile_norm.py, then this script again.')
  quit(save = 'no')
}
stopifnot(identical(unname(as.matrix(utils::read.delim(files[[1]], row.names = 1))), unname(x)))
stopifnot(identical(unname(as.matrix(utils::read.delim(files[[3]], row.names = 1))), unname(draws)))

# q2-perc-norm's tables: features x samples, NaN where a batch didn't keep
# a feature; as samples x features here, in q2's order.
q2 <- function (case) {
  r <- as.matrix(utils::read.delim(file.path(out_dir, paste0('q2_', case, '.tsv')), row.names = 1, check.names = FALSE))
  t(r)
}

fx <- list(
  counts  = x,
  meta    = meta,
  draws   = draws,
  # q2-perc-norm's arguments: otu_thresh, n_control_thresh, whether by batch.
  cases   = list(
    draws  = list(min_prevalence = 0.3, min_controls = 10L, batch = TRUE),
    zero   = list(min_prevalence = 0,   min_controls = 10L, batch = TRUE),
    strict = list(min_prevalence = 0.6, min_controls = 10L, batch = TRUE),
    single = list(min_prevalence = 0.3, min_controls = 10L, batch = FALSE),
    rng    = list(min_prevalence = 0.3, min_controls = 10L, batch = TRUE) ),
  results = list(
    draws = q2('draws'), zero = q2('zero'), strict = q2('strict'),
    single = q2('single'), rng = q2('rng') ) )

saveRDS(fx, 'tests/full/expected/percentile_norm.rds', version = 2)
