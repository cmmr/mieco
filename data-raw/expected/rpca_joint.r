# Expected results for tests/full/{build,validation}/test-rpca_joint.r, from
# gemelli 0.0.13's joint_rpca() and rpca_with_cv(). Run from the package
# root:
#
#     Rscript data-raw/expected/rpca_joint.r
#
# Converts the text files in data-raw/expected/rpca_joint/, written by
# data-raw/expected/rpca_joint.py, into tests/full/expected/rpca_joint.rds:
# a list with one element per case. There is no Python where the package is
# developed, so the committed text files are the reference; this script only
# reads them.
#
# Each text file is a series of blocks: a line "@ name nrow ncol", then one
# line per row of space-separated values. Each element of the list holds:
#
#   name; tables: a named list (T1, T2, ...) of count matrices with sample
#   names S<i> and feature names T<t>F<j>; k, iters, filters
#   (min_sample_count, min_feature_count, min_feature_frequency); pre (1 if
#   gemelli was given the robust clr values rather than the counts); test:
#   the test samples' names.
#
#   samples (names of the rows of u, gemelli's order: training samples,
#   then the projected test samples), features (names of the rows of v),
#   u, v, eig (gemelli's singular values), prop, cv (a matrix: mean_CV,
#   std_CV per iteration), dist (between `samples`, in the order of a dist
#   object).
#
#   train (the training samples' names in gemelli's order), u0, v0 (the
#   initial factors, rows in that order and the tables' features stacked),
#   s0 (the first S), sv0 (svds()'s singular values, smallest first).
#
#   For "two": auto_test (gemelli's own test samples, 5 of them), and
#   auto_pc1 and auto_pc1_samples (the first table's samples along the
#   first axis of its rpca).

read_blocks <- function (path) {
  lines <- readLines(path)
  lines <- lines[!startsWith(lines, '#')]
  out   <- list()
  for (h in which(startsWith(lines, '@ '))) {
    p  <- strsplit(lines[h], ' ', fixed = TRUE)[[1]]
    nr <- as.integer(p[3])
    nc <- as.integer(p[4])
    v  <- as.numeric(unlist(strsplit(lines[h + seq_len(nr)], ' ', fixed = TRUE)))
    stopifnot(length(v) == nr * nc)
    out[[p[2]]] <- matrix(v, nr, nc, byrow = TRUE)
  }
  out
}

read_case <- function (path) {

  b  <- read_blocks(path)
  nt <- b$n_tables[[1]]
  s  <- function (i) paste0('S', i)
  f  <- function (tj) paste0('T', tj[, 1], 'F', tj[, 2])

  tables <- lapply(seq_len(nt), function (t) {
    x <- b[[paste0('counts', t)]]
    dimnames(x) <- list(s(b[[paste0('samples', t)]][1, ]), paste0('T', t, 'F', seq_len(ncol(x))))
    x })
  names(tables) <- paste0('T', seq_len(nt))

  out <- list(
    name     = sub('\\.txt$', '', basename(path)),
    tables   = tables,
    k        = as.integer(b$k[[1]]),
    iters    = as.integer(b$iters[[1]]),
    filters  = as.vector(b$filters),
    pre      = isTRUE(b$pre[[1]] == 1),
    test     = s(b$test[1, ]),
    samples  = s(b$e2e_samples[1, ]),
    features = f(b$e2e_features),
    u        = b$e2e_u,
    v        = b$e2e_v,
    eig      = as.vector(b$e2e_eig),
    prop     = as.vector(b$e2e_prop),
    cv       = b$e2e_cv,
    dist     = as.vector(b$e2e_dist),
    train    = s(b$train[1, ]),
    u0       = b$u0,
    v0       = b$v0,
    s0       = b$s0,
    sv0      = as.vector(b$sv0) )

  if (!is.null(b$auto_test)) {
    out$auto_test        <- s(b$auto_test[1, ])
    out$auto_pc1         <- as.vector(b$auto_pc1)
    out$auto_pc1_samples <- s(b$auto_pc1_samples[1, ])
  }
  out
}

names    <- c('two', 'three', 'one', 'filter', 'none')
expected <- lapply(names, function (nm) read_case(file.path('data-raw/expected/rpca_joint', paste0(nm, '.txt'))))
names(expected) <- names

saveRDS(expected, 'tests/full/expected/rpca_joint.rds', version = 2)
