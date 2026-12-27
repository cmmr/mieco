# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written from the published algorithms (clean room): PAM from Kaufman &
# Rousseeuw (1990), silhouettes from Rousseeuw (1987), and the
# Calinski-Harabasz index from Calinski & Harabasz (1974). cluster::pam(),
# cluster::silhouette() and clusterSim::index.G1() (all GPL) were only run, to
# compare outputs. See src/core/pam.c.
#
# From R/enterotype.r, for the tests alone: README.md, here.

# PAM (src/core/pam.c) with `k` medoids on the packed distances `dm` of `n`
# samples: list(medoids, clustering, objective, n_swaps). Medoids are
# 1-based and ascending; clusters are numbered in the medoids' order.
pam_fit <- function (dm, n, k, cpus = 1L) {
  res <- .Call(C_pam, dm, as.integer(n), as.integer(k), as.integer(cpus))
  names(res) <- c('medoids', 'clustering', 'objective', 'n_swaps')
  res
}
