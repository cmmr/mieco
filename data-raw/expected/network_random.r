# Writes tests/full/expected/network_random.rds: reference outputs for
# assoc_network_random() (plans/network_null_models.md, item 112).
#
# References:
#
#   * NetworkX 3.7 (BSD-3; the port's source), through
#     data-raw/expected/network_random.py: over 1,000 random networks of
#     each model (random_reference() with niter = 10, without and with
#     connectivity, and gnm_random_graph()), the mean and sd of each
#     property. Its text outputs are in data-raw/expected/network_random/.
#   * igraph (GPL; outputs only): the observed networks' transitivity, mean
#     local transitivity, mean distance and fast-greedy modularity.
#
# The networks are assoc_network()s of simulated counts: `one`, connected;
# `two`, of several components.
#
# Run from the package root, with mieco and igraph installed, and NetworkX
# in the Python on the path:
#
#     Rscript data-raw/expected/network_random.r
#     python data-raw/expected/network_random.py
#     Rscript data-raw/expected/network_random.r

library(mieco)
dir <- 'data-raw/expected/network_random'

make_net <- function (seed, n_taxa, groups, threshold) {
  set.seed(seed)
  basis <- matrix(rnorm(60 * n_taxa), 60, n_taxa)
  for (g in groups) basis[, g] <- basis[, g] + rnorm(60)
  counts <- matrix(
    rpois(60 * n_taxa, exp(basis + 3)), 60, n_taxa,
    dimnames = list(NULL, paste0('OTU', seq_len(n_taxa))) )
  suppressMessages(assoc_network(assoc_pearson(counts, norm = 'log'), threshold = threshold))
}

nets <- list(
  one = make_net(1, 30, list(1:8, 9:16, 17:24), 0.4),
  two = make_net(2, 40, list(1:6, 11:18, 25:30), 0.5) )

ref <- list()
for (nm in names(nets)) {
  net   <- nets[[nm]]
  feats <- net$nodes$feature
  keep  <- feats[feats %in% c(net$edges$from, net$edges$to)]
  ed    <- cbind(match(net$edges$from, keep), match(net$edges$to, keep))
  utils::write.table(ed - 1L, file.path(dir, paste0(nm, '_edges.txt')),
                     row.names = FALSE, col.names = FALSE)

  g <- igraph::graph_from_edgelist(ed, directed = FALSE)
  ref[[nm]] <- list(
    edges = ed, n = length(keep),
    igraph = c(
      modularity             = igraph::modularity(igraph::cluster_fast_greedy(g)),
      clustering_coefficient = igraph::transitivity(g, 'average'),
      transitivity           = igraph::transitivity(g, 'global'),
      average_path_length    = igraph::mean_distance(g) ),
    n_components = igraph::components(g)$no )

  f <- file.path(dir, paste0(nm, '_networkx.txt'))
  if (file.exists(f)) ref[[nm]]$networkx <- utils::read.table(f, header = TRUE, stringsAsFactors = FALSE)
}

if (all(vapply(ref, function (r) !is.null(r$networkx), logical(1)))) {
  ref$igraph   <- as.character(utils::packageVersion('igraph'))
  ref$networkx <- readLines(file.path(dir, 'networkx_version.txt'))
  saveRDS(ref, 'tests/full/expected/network_random.rds', version = 2, compress = 'xz')
}
