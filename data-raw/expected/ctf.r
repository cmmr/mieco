# Expected results for tests/full/{build,validation}/test-ctf.r, from
# gemelli 0.0.13's ctf(). Run from the package root:
#
#     Rscript data-raw/expected/ctf.r
#
# Converts the text files in data-raw/expected/ctf/, written by
# data-raw/expected/ctf.py, into tests/full/expected/ctf.rds: a list with
# one element per case, and `mt`, the first 1,000 values of numpy's
# RandomState(42).random_sample(). There is no Python where the package is
# developed, so the committed text files are the reference; this script
# only reads them.
#
# Each text file is a series of blocks: "@ name nrow ncol" and one line per
# row of space-separated numbers, or "$ name" and one line of
# space-separated labels. Each case holds:
#
#   name; args (k, max_iters, max_power_iters, n_starts, min_sample_count,
#   min_feature_count, min_feature_frequency); counts (samples x features,
#   with names); subject, state (per sample).
#
#   subject_order, feature_order, state_order: gemelli's orders (the
#   tensor's rows).
#
#   rtpm_lambda, rtpm_A, rtpm_B, rtpm_C: the robust tensor power method's
#   eigenvalues and factors, components in the order found.
#
#   lambda (decreasing), A, B, C: tenals()'s factorization, factors' columns
#   in increasing order of eigenvalue (gemelli's), rows in gemelli's
#   orders; error, its relative error.
#
#   gem: gemelli's outputs as they are: samples (the subject biplot, rows
#   named as gemelli names them), features, eigvals, prop, state_loadings
#   (rows named by state), traj (rows named by sample), ftraj (with
#   ftraj_features and ftraj_states), dist (a matrix named by sample).
#
#   fix_u, fix_s, fix_v: the subject biplot with mieco's corrections, rows
#   in gemelli's orders.

read_case <- function (path) {

  lines <- readLines(path)
  lines <- lines[!startsWith(lines, '#')]
  b <- list()
  for (h in which(startsWith(lines, '@ '))) {
    p  <- strsplit(lines[h], ' ', fixed = TRUE)[[1]]
    nr <- as.integer(p[3])
    nc <- as.integer(p[4])
    v  <- as.numeric(unlist(strsplit(lines[h + seq_len(nr)], ' ', fixed = TRUE)))
    stopifnot(length(v) == nr * nc)
    b[[p[2]]] <- matrix(v, nr, nc, byrow = TRUE)
  }
  for (h in which(startsWith(lines, '$ ')))
    b[[paste0('lab_', substring(lines[h], 3))]] <- strsplit(lines[h + 1L], ' ', fixed = TRUE)[[1]]
  b
}

case <- function (name) {

  b <- read_case(file.path('data-raw/expected/ctf', paste0(name, '.txt')))
  counts <- b$counts
  dimnames(counts) <- list(b$lab_sample_ids, b$lab_feature_ids)
  storage.mode(counts) <- 'integer'
  a <- b$args[1, ]

  dist <- b$gem_dist
  dimnames(dist) <- list(b$lab_gem_dist_ids, b$lab_gem_dist_ids)

  named <- function (x, rows) { rownames(x) <- rows; x }

  list(
    name    = name,
    args    = list(n_axes = a[[1]], max_iters = a[[2]], max_power_iters = a[[3]],
                   n_starts = a[[4]], min_sample_count = a[[5]],
                   min_feature_count = a[[6]], min_feature_frequency = a[[7]]),
    counts  = counts,
    subject = b$lab_sample_subject,
    state   = b$sample_state[1, ],
    subject_order = b$lab_subject_order,
    feature_order = b$lab_feature_order,
    state_order   = b$state_order[1, ],
    rtpm_lambda = b$rtpm_lambda[1, ],
    rtpm_A = b$rtpm_A, rtpm_B = b$rtpm_B, rtpm_C = b$rtpm_C,
    lambda = b$lambda[1, ],
    A = b$A, B = b$B, C = b$C,
    error = b$error[[1]],
    gem = list(
      samples  = named(b$gem_samples, b$lab_gem_subjects),
      features = named(b$gem_features, b$lab_gem_features),
      eigvals  = b$gem_eigvals[1, ],
      prop     = b$gem_prop[1, ],
      state_loadings = named(b$gem_state_loadings, b$gem_states[1, ]),
      traj     = named(b$gem_traj, b$lab_gem_traj_ids),
      ftraj    = b$gem_ftraj,
      ftraj_features = b$lab_gem_ftraj_features,
      ftraj_states   = b$gem_ftraj_states[1, ],
      dist     = dist ),
    fix_u = b$fix_u, fix_s = b$fix_s[1, ], fix_v = b$fix_v )
}

out <- lapply(c('basic', 'filter', 'rank2', 'options', 'large', 'repeats', 'cut'), case)
names(out) <- vapply(out, `[[`, '', 'name')
out$mt <- read_case('data-raw/expected/ctf/mt19937.txt')$mt[1, ]

saveRDS(out, 'tests/full/expected/ctf.rds', version = 2)
