# (Validation tier. The build tier's tests/full/build/test-native_embed.r has the
# arguments, errors and awkward inputs.)

# The embeddings of distances by name in the C core against the R functions, over random
# distances and arguments: 3,500 calls. Each must give the same object to the last bit, or
# the same error, and the same warnings and messages.
set.seed(20261230)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p

random_call <- function (fn) {
  n <- pick(c(1:4, 5:60, 20:60, 90L))
  x <- matrix(rnorm(3L * n), n) + pick(c(0, 0, 4, 40)) * rep(pick(1:3), length.out = n) + (if (maybe(0.3)) pick(c(3, 30)) * (seq_len(n) %% 2) else 0)
  if (maybe(0.2)) x <- round(x)
  if (maybe(0.7)) rownames(x) <- paste0('s', sample(n))
  dm <- stats::dist(x) * pick(c(1, 1, 1, 1e-90, 1e50))
  if (maybe(0.3)) dm <- as.matrix(dm)
  if (length(dm) && maybe(0.03)) dm[[pick(seq_along(dm))]] <- pick(c(NA, -1, Inf))
  args <- list(fn, dm = dm, cpus = 1L)
  add  <- function (p, name, values) if (name %in% names(formals(fn)) && maybe(p)) args[[name]] <<- pick(values)[[1L]]
  add(0.5, 'n_axes', c(1:5, 60L))
  add(0.4, 'seed',   c(1L, 7, -3))
  add(0.4, 'n_neighbors', list(1L, 2, 5, 10, 40, 'auto'))
  add(0.4, 'perplexity',  list(1, 2.5, 8, 30, 'auto'))
  add(0.4, 'learning_rate', list(0.1, 5, 60, if (fn == 'tsne') 'auto' else 1))
  add(0.6, 'init',        if (fn == 'umap') c('spectral', 'pcoa', 'random') else c('pcoa', 'random'))
  if ('init' %in% names(formals(fn)) && maybe(0.15)) args$init <- matrix(rnorm(n * 2L), n, 2L)
  switch(
    fn,
    tsne     = { args$max_iters <- pick(c(5L, 60, 350)); add(0.3, 'theta', c(0, 0.2, 1)); add(0.4, 'gradient', c('exact', 'barnes_hut')); add(0.3, 'early_exaggeration', c(1, 4, 20)) },
    umap     = { args$n_epochs <- pick(c(0L, 10L, 40)); add(0.3, 'min_dist', c(0, 0.5)); add(0.3, 'spread', c(0.5, 3)); add(0.3, 'negative_sample_rate', c(1, 3.5)); add(0.3, 'repulsion_strength', c(0, 4)); add(0.3, 'set_op_mix_ratio', c(0, 0.4)); add(0.3, 'local_connectivity', c(1.5, 3)); add(0.3, 'bandwidth', c(0.5, 2)) },
    largevis = { args$n_epochs <- pick(list(0L, 10L, 40))[[1L]]; if (n < 12L && maybe(0.5)) args$n_epochs <- 'auto'; add(0.3, 'negative_sample_rate', c(1, 3.5)); add(0.3, 'repulsion_strength', c(0, 1)) },
    pacmap   = { args$n_iters <- pick(list(0, 40L, c(5, 5, 30), c(0, 20, 0)))[[1L]]; if (identical(args$n_neighbors, 'auto')) args$n_neighbors <- NULL; add(0.3, 'mn_ratio', c(0, 1, 2.5)); add(0.3, 'fp_ratio', c(0.2, 1, 5)) },
    phate    = { add(0.4, 'decay', c(1, 10, 100)); add(0.4, 't', list(1, 5L, 60, 'auto')); add(0.5, 'gamma', c(-1, 0, 0.5, 0.993)) },
    diffusion_map = { add(0.5, 'kernel', c('gaussian', 'adaptive', 'umap', 'g')); if (!isTRUE(args$kernel %in% c('adaptive', 'umap')) || maybe(0.1)) add(0.3, 'epsilon', list(0.5, 10, 'bgh')); add(0.4, 'alpha', c(0, 0.3, 1)); add(0.4, 't', c(0, 2, 0.7, 5)) },
    isomap   = if (maybe(0.3)) { args$n_neighbors <- NULL; add(1, 'radius', c(0, 1, 3, 20, Inf)) } )
  if (maybe(0.15) && n > 5L) { args$data <- data.frame(g = pick(c('a', 'b', NA), n, replace = TRUE, prob = c(5, 5, 1)), row.names = rownames(x)); args$split <- 'g' }
  args
}

for (fn in c('tsne', 'umap', 'largevis', 'pacmap', 'phate', 'diffusion_map', 'isomap')) {
  ok <- 0L
  for (batch in 1:5) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > 40L, info = paste(fn, ok, 'results of 100'))
}
