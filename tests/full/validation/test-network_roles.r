# (Validation tier. The build tier's tests/full/build/test-network_roles.r has the rest.)

#test_that("network roles", {

  # Zi-Pi roles and natural connectivity in assoc_network(), and
  # assoc_network_vulnerability(), assoc_network_robustness() and
  # assoc_cohesion(): against the references' outputs (data-raw/expected/
  # network_roles.r: NetCoMi, igraph, ggClusterNet, Yuan et al.'s script,
  # the cohesion script, bctpy, NetworkX), against base-R implementations
  # of the formulas, and their edge cases, determinism and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'network_roles.rds'))

  # Zi and Pi by hand (Guimera & Amaral 2005), with each cluster-0 node a
  # module of its own and sd() (divisor m - 1).
  zipi <- function (net, weighted = FALSE) {
    nd <- net$nodes
    n  <- nrow(nd)
    W  <- matrix(0, n, n)
    ij <- cbind(match(net$edges$from, nd$feature), match(net$edges$to, nd$feature))
    W[ij] <- W[ij[, 2:1]] <- if (weighted) net$edges$similarity else 1
    mod <- ifelse(nd$cluster > 0, nd$cluster, max(nd$cluster) + seq_len(n))
    k   <- rowSums(W)
    kap <- sapply(seq_len(n), function (i) sum(W[i, mod == mod[i]]))
    z   <- sapply(seq_len(n), function (i) {
      v <- kap[mod == mod[i]]
      s <- if (length(v) > 1) sd(v) else 0
      if (s > 1e-12 * max(abs(v))) (kap[i] - mean(v)) / s else 0
    })
    p <- sapply(seq_len(n), function (i) {
      if (k[i] == 0) return (0)
      1 - sum(tapply(W[i, ], mod, sum)^2) / k[i]^2
    })
    list(z = z, p = p)
  }


  #----------------------------------------------------------------
  # Zi-Pi and natural connectivity against bctpy, NetCoMi, by hand.
  #----------------------------------------------------------------
  for (i in seq_along(ref$networks)) {
    r   <- ref$networks[[i]]
    net <- do.call(assoc_network, c(list(r$A), r$args))
    nd  <- net$nodes
    expect_identical(nd$cluster, r$cluster, info = paste('clusters', i))

    # bctpy's Zi has divisor m (numpy's std); mieco's m - 1.
    mod   <- ifelse(nd$cluster > 0, nd$cluster, max(nd$cluster) + seq_along(nd$cluster))
    msz   <- tabulate(mod)[mod]
    scale <- ifelse(msz > 1, sqrt((msz - 1) / msz), 1)
    wd    <- r$args$weighted_degree
    zb    <- if (wd) r$bct$z_weighted else r$bct$z_binary
    pb    <- if (wd) r$bct$p_weighted else r$bct$p_binary
    expect_equal(nd$within_module, zb * scale, tolerance = 1e-12, info = paste('Zi', i))
    expect_equal(nd$participation, pb, tolerance = 1e-12, info = paste('Pi', i))
    h <- zipi(net, wd)
    expect_equal(nd$within_module, h$z, tolerance = 1e-12, info = paste('Zi by hand', i))
    expect_equal(nd$participation, h$p, tolerance = 1e-12, info = paste('Pi by hand', i))

    # Natural connectivity: NetCoMi's, and eigen() of I + W.
    expect_equal(net$global[['natural_connectivity']], r$natconn[['normalised']],
                 tolerance = 1e-10, info = paste('natconn', i))
    W <- matrix(0, nrow(nd), nrow(nd))
    ij <- cbind(match(net$edges$from, nd$feature), match(net$edges$to, nd$feature))
    W[ij] <- W[ij[, 2:1]] <- net$edges$similarity
    N  <- nrow(W)
    ev <- eigen(W + diag(N), symmetric = TRUE, only.values = TRUE)$values
    expect_equal(log(mean(exp(ev))), r$natconn[['raw']], tolerance = 1e-10)
    expect_equal(net$global[['natural_connectivity']], log(mean(exp(ev))) / (N - log(N)), tolerance = 1e-10)

    # Efficiency and vulnerability: igraph, ggClusterNet, NetworkX.
    v  <- assoc_network_vulnerability(net)
    vd <- assoc_network_vulnerability(net, lengths = 'distance')
    li <- match(r$linked, nd$feature)
    expect_equal(attr(v,  'efficiency'), r$efficiency[['hops']],     tolerance = 1e-12)
    expect_equal(attr(v,  'efficiency'), r$networkx_efficiency,       tolerance = 1e-12)
    expect_equal(attr(vd, 'efficiency'), r$efficiency[['distance']], tolerance = 1e-12)
    expect_equal(v$vulnerability[li],  r$vulnerability_hops,     tolerance = 1e-10, info = paste('vul', i))
    expect_equal(vd$vulnerability[li], r$vulnerability_distance, tolerance = 1e-10, info = paste('vul d', i))
    expect_true(all(is.na(v$vulnerability[-li])))
    expect_identical(attr(v, 'vulnerability'), max(v$vulnerability, na.rm = TRUE))
  }

  # C_network_natconn() against eigen(), weighted and binary, on a graph
  # of several components.
  set.seed(1)
  e  <- unique(t(apply(matrix(sample(40, 120, TRUE), ncol = 2), 1, sort)))
  e  <- e[e[, 1] != e[, 2], ]
  w  <- runif(nrow(e))
  W  <- matrix(0, 40, 40); W[e] <- W[e[, 2:1]] <- w
  for (bin in c(FALSE, TRUE)) {
    v  <- .Call(C_network_natconn, 40L, e[, 1] - 1L, e[, 2] - 1L, w, bin)
    ev <- eigen(if (bin) (W > 0) + diag(40) else W + diag(40), symmetric = TRUE, only.values = TRUE)$values
    expect_equal(v[[1]], log(mean(exp(ev))), tolerance = 1e-12)
    expect_equal(v[[2]], log(mean(exp(ev))) / (40 - log(40)), tolerance = 1e-12)
  }


  #----------------------------------------------------------------
  # Vulnerability: paths, stars, complete graphs.
  #----------------------------------------------------------------


  # Threads.
  net <- do.call(assoc_network, c(list(ref$networks[[6]]$A), ref$networks[[6]]$args))
  vd1 <- assoc_network_vulnerability(net, 'distance', cpus = 1)
  expect_identical(assoc_network_vulnerability(net, 'distance', cpus = 4), vd1)


  #----------------------------------------------------------------
  # Robustness: Yuan et al.'s and ggClusterNet's rand.remov.once() and
  # nc() on the same removals.
  #----------------------------------------------------------------
  for (k in seq_along(ref$robustness)) {
    rb  <- ref$robustness[[k]]
    net <- assoc_network(rb$A, threshold = rb$threshold)
    li  <- match(rb$linked, net$nodes$feature)
    N   <- length(li)
    for (u in rb$runs) {
      ord <- li[c(u$removed, setdiff(seq_len(N), u$removed))]
      res <- network_robustness_core(
        net, rb$counts, fractions = length(u$removed) / N, weighted = u$weighted,
        orders = matrix(ord, ncol = 1L) )
      lab <- sprintf('robustness %d seed %d f %s w %s', k, u$seed, u$fraction, u$weighted)
      expect_identical(res$n_removed, length(u$removed), info = lab)
      expect_equal(res$surviving, u$yuan, tolerance = 1e-14, info = lab)
      expect_equal(res$surviving, u$ggc,  tolerance = 1e-14, info = lab)
      expect_equal(res$natural_connectivity, u$nc, tolerance = 1e-10, info = lab)
    }
  }

  # By hand: the extinction rule, the largest component, and natural
  # connectivity, for several given orders.
  rb  <- ref$robustness[[2]]
  lk  <- rb$linked
  N   <- length(lk)
  set.seed(3)
  ords <- replicate(5, sample(N))

  # Random removal: monotone draws, identical for any cpus and run.
  net <- do.call(assoc_network, c(list(ref$networks[[5]]$A), ref$networks[[5]]$args))
  cnt <- matrix(rpois(20 * 30, 10), 20, 30, dimnames = list(NULL, net$nodes$feature))
  ra  <- assoc_network_robustness(net, cnt, n_draws = 30, cpus = 1)
  expect_identical(assoc_network_robustness(net, cnt, n_draws = 30, cpus = 4), ra)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(cnt, sparse = TRUE)
    expect_identical(assoc_network_robustness(net, sp, n_draws = 30), ra)
  }


  #----------------------------------------------------------------
  # Cohesion: the script's custom route (exact) and null models (in
  # distribution); base R with the C code's own permutations (exact).
  #----------------------------------------------------------------


  # The null models by hand, with the C code's permutations.
  cs   <- ref$cohesion[[1]]

  # Threads, seeds, and table forms.
  c1 <- assoc_cohesion(cs$counts, n_draws = 25, null_model = 'row_shuffle', cpus = 1)
  expect_identical(assoc_cohesion(cs$counts, n_draws = 25, null_model = 'row_shuffle', cpus = 4), c1)
  c1 <- assoc_cohesion(cs$counts, n_draws = 25, cpus = 1)
  expect_identical(assoc_cohesion(cs$counts, n_draws = 25, cpus = 4), c1)

#})
