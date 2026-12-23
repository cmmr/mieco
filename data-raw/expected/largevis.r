# Generates tests/full/expected/largevis.rds: uwot::lvish()'s results for
# test-largevis.r, so that the tests don't need uwot.
#
# Run from the package root:  Rscript data-raw/expected/largevis.r
#
# Needs uwot, Matrix and mieco (for bray()). uwot's R package is GPL-3: its
# outputs are recorded here, and its R and src/ files were not read (only
# its BSD-2 headers; see plans/largevis.md). Recorded: the input weights
# (P), layouts by the batch mode (batch = TRUE, which largevis() always
# uses) from given starting coordinates and seeds, the default number of
# epochs, and quality measures of uwot's own default optimizer.
# In batch mode, uwot draws two 32-bit seeds per vertex per epoch from R's
# RNG, each as static_cast<uint32_t>(runif(1) * UINT32_MAX); the tests
# regenerate them from the seed recorded here.

library(uwot)

stopifnot(requireNamespace('Matrix'), requireNamespace('mieco'))

# A plain matrix, without dimnames or scale()'s attributes.
strip <- function (x) matrix(as.double(x), nrow(x))

# lvish()'s weights, as 0-based offsets, indices and values.
weights <- function (d, perplexity, n_neighbors) {
  u <- lvish(d, perplexity = perplexity, n_neighbors = n_neighbors, n_epochs = 0,
             ret_extra = 'P', verbose = FALSE)
  V <- methods::as(u$P, 'CsparseMatrix')
  list(p = as.integer(V@p), i = as.integer(V@i), x = V@x)
}

# Large graphs are recorded by fingerprints rather than in full, to keep
# this file small: the same function is in test-largevis.r.
fingerprint <- function (x) {
  x <- as.double(x)
  c(length(x), sum(x), sum(x * x), sum(x * cos(seq_along(x))))
}

# Layout quality (the same functions are in test-largevis.r): the fraction
# of each sample's m nearest neighbours in `d` that are among its m nearest
# in the layout `x`, and trustworthiness (Venna & Kaski 2001).
nn_preservation <- function (d, x, m = 15) {
  dm <- as.matrix(d)
  de <- as.matrix(dist(x))
  mean(sapply(seq_len(nrow(dm)), function (i)
    length(intersect(order(dm[, i])[2:(m + 1)], order(de[, i])[2:(m + 1)])) / m ))
}
trustworthiness <- function (d, x, m = 15) {
  dm <- as.matrix(d)
  de <- as.matrix(dist(x))
  n  <- nrow(dm)
  s  <- sum(sapply(seq_len(n), function (i) {
    rk <- integer(n)
    rk[order(dm[, i])] <- 0:(n - 1)          # 0 = self
    nn <- order(de[, i])[2:(m + 1)]
    sum(pmax(rk[nn] - m, 0))
  }))
  1 - 2 * s / (n * m * (2 * n - 3 * m - 1))
}


#--------------------------------------------------
# 100 samples in three overlapping clusters.
#--------------------------------------------------
set.seed(1)
n <- 100
X <- rbind(
  matrix(rnorm(40 * 5),             ncol = 5),
  matrix(rnorm(30 * 5, mean = 1.5), ncol = 5),
  matrix(rnorm(30 * 5, mean = 3),   ncol = 5) )
d <- dist(X)
attr(d, 'call') <- NULL

# Layouts from a given start and seed: 5 and 200 epochs.
set.seed(2)
init <- matrix(rnorm(n * 2), n)
layout <- function (seed, ...) {
  set.seed(seed)
  strip(lvish(d, ..., batch = TRUE, n_sgd_threads = 0, verbose = FALSE))
}
sgd <- list(init = init, seed = 3)
for (ep in c(5, 200))
  sgd[[paste0('epochs', ep)]] <- layout(perplexity = 10, init = init, seed = 3, n_epochs = ep)

# Other settings, 3 dimensions.
set.seed(4)
init3 <- matrix(rnorm(n * 3, sd = 0.01), n)
args3 <- list(perplexity = 8, n_neighbors = 40, learning_rate = 0.5,
              negative_sample_rate = 3, repulsion_strength = 2, n_epochs = 60)
sgd3  <- list(init = init3, seed = 5, args = args3,
              embedding = do.call(layout, c(list(n_components = 3, init = init3, seed = 5), args3)))

# The default number of epochs, from the first call of `epoch_callback`,
# which then stops the run.
default_epochs <- function (d, perplexity) {
  res <- NA
  try(silent = TRUE, lvish(
    d, perplexity = perplexity, verbose = FALSE,
    epoch_callback = function (epoch, n_epochs, coords) { res <<- n_epochs; stop('enough') } ))
  res
}


#--------------------------------------------------
# Bray-Curtis distances between 300 samples of
# overdispersed counts; at the default perplexity, and
# at others.
#--------------------------------------------------
set.seed(8)
mu     <- rlnorm(20, 1, 1)
counts <- matrix(rnbinom(300 * 20, mu = rep(mu, each = 300), size = 0.5), 300, 20)
counts[rowSums(counts) == 0, 1] <- 1L
storage.mode(counts) <- 'integer'
db     <- mieco::bray(counts)

graph_fp <- function (perplexity, n_neighbors) {
  g <- weights(db, perplexity, n_neighbors)
  list(perplexity = perplexity, n_neighbors = n_neighbors,
       p = fingerprint(g$p), i = fingerprint(g$i), x = fingerprint(g$x))
}
graphs <- list(graph_fp(50, 150), graph_fp(5, 15), graph_fp(33.3, 99), graph_fp(30, 60), graph_fp(80, 300))


#--------------------------------------------------
# Quality: uwot's default optimizer, one edge at a
# time, for the 5000 epochs its help page recommends,
# from the PCoA start.
#--------------------------------------------------
quality <- function (d, perplexity) {
  set.seed(6)
  x <- lvish(d, perplexity = perplexity, init = 'spca', n_epochs = 5000, verbose = FALSE)
  c(perplexity = perplexity, preservation = nn_preservation(d, x), trustworthiness = trustworthiness(d, x))
}
quality <- rbind(clusters = quality(d, 33), bray = quality(db, 50))
print(quality)


expected <- list(
  d              = d,
  weights        = weights(d, 10, 30),
  sgd            = sgd,
  sgd3           = sgd3,
  default_epochs = c(perp10 = default_epochs(d, 10), perp20 = default_epochs(d, 20)),
  counts         = counts,
  graphs         = graphs,
  quality        = quality,
  versions       = list(
    uwot   = as.character(packageVersion('uwot')),
    Matrix = as.character(packageVersion('Matrix')),
    R      = R.version.string ))

saveRDS(expected, 'tests/full/expected/largevis.rds', version = 2)

cat('Wrote tests/full/expected/largevis.rds:',
    file.size('tests/full/expected/largevis.rds'), 'bytes\n')
