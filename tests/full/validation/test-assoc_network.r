# (Validation tier. The build tier's tests/full/build/test-assoc_network.r has the rest.)

#test_that("assoc_network", {

  # assoc_network(), assoc_network_compare() and assoc_network_diff()
  # against NetCoMi 1.2.0 and igraph outputs (data-raw/expected/
  # assoc_network.r), against base-R implementations of the formulas, and
  # their edge cases, determinism and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'assoc_network.rds'))

  same_partition <- function (a, b) {
    t <- table(a, b)
    all(rowSums(t > 0) == 1) && all(colSums(t > 0) == 1)
  }

  check_ref <- function (net, r, label, hubs = TRUE, degree = TRUE) {
    nd <- net$nodes
    if (degree) expect_equal(nd$degree, r$degree, tolerance = 1e-10, info = label)
    expect_equal(nd$betweenness, r$betweenness, tolerance = 1e-10, info = label)
    expect_equal(nd$closeness,   r$closeness,   tolerance = 1e-10, info = label)
    expect_equal(nd$eigenvector, r$eigenvector, tolerance = 1e-10, info = label)
    expect_true(same_partition(nd$cluster, r$cluster), info = label)
    expect_identical(nd$cluster == 0L, r$cluster == 0, info = label)
    if (hubs) expect_identical(sort(nd$feature[nd$hub]), sort(r$hubs), info = label)
    g <- net$global
    for (p in names(r$global))
      expect_equal(g[[p]], r$global[[p]], tolerance = 1e-10, info = paste(label, p))
  }


  #----------------------------------------------------------------
  # NetCoMi: 12 pairs of networks with varied settings.
  #----------------------------------------------------------------
  for (i in seq_along(ref$networks)) {
    cs <- ref$networks[[i]]
    nx <- do.call(assoc_network, c(list(cs$A1), cs$args))
    ny <- do.call(assoc_network, c(list(cs$A2), cs$args))
    check_ref(nx, cs$ref1, paste('network', i, 'x'))
    check_ref(ny, cs$ref2, paste('network', i, 'y'))

    cmp <- assoc_network_compare(nx, ny, permutations = 0L)
    j   <- cs$jaccard
    expect_equal(cmp$jaccard$jaccard,   unname(j[, 'jacc']),      tolerance = 1e-12, info = paste('jaccard', i))
    expect_equal(cmp$jaccard$p_less,    unname(j[, 'p.less']),    tolerance = 1e-12, info = paste('p_less', i))
    expect_equal(cmp$jaccard$p_greater, unname(j[, 'p.greater']), tolerance = 1e-12, info = paste('p_greater', i))
    expect_equal(cmp$ari[['value']], cs$ari, tolerance = 1e-12, info = paste('ari', i))
    expect_true(is.na(cmp$ari[['p_value']]))
  }

  # NetCoMi's Jaccard probabilities, for sets of every size up to 6.
  g <- ref$jacc_grid
  for (r in seq_len(nrow(g))) {
    a <- seq_len(30) <= g[r, 'a']
    b <- seq_len(30) > 30 - g[r, 'b'] + g[r, 'k'] | seq_len(30) <= g[r, 'k']
    jr <- network_jaccard(a, b)
    expect_equal(c(jr$jaccard, jr$p_greater, jr$p_less), unname(g[r, 4:6]), tolerance = 1e-12)
  }


  #----------------------------------------------------------------
  # Base-R references: Floyd-Warshall paths, brute-force betweenness,
  # eigen(), Barrat's formula, Newman's modularity.
  #----------------------------------------------------------------
  base_network <- function (A, threshold) {
    n  <- nrow(A)
    E  <- abs(A) >= threshold & row(A) != col(A)
    D  <- ifelse(E, sqrt(0.5 * (1 - A)), Inf); diag(D) <- 0
    S  <- ifelse(E, 1 - sqrt(0.5 * (1 - A)), 0)
    for (k in 1:n) D <- pmin(D, outer(D[, k], D[k, ], '+'))
    comp <- apply(is.finite(D), 1, function (r) min(which(r)))
    lcc  <- comp == as.integer(names(which.max(table(factor(comp, unique(comp))))))
    k    <- sum(lcc)
    avl  <- (sum(ifelse(E, sqrt(0.5 * (1 - A)), 1)[lcc, lcc][upper.tri(diag(k))])) / (k * (k - 1) / 2)
    # Betweenness by counting shortest paths (no ties in random data).
    np <- matrix(0, n, n)
    for (s in 1:n) for (t in 1:n) np[s, t] <- if (s == t) 1 else NA
    bet <- numeric(n)
    L <- which(lcc)
    for (s in L) for (t in L) if (s < t) for (v in L) if (v != s && v != t)
      if (abs(D[s, v] + D[v, t] - D[s, t]) < 1e-12) bet[v] <- bet[v] + 1
    harm <- rowSums(ifelse(is.finite(D) & D > 0, 1 / D, 0))
    ev   <- abs(eigen(S[lcc, lcc], symmetric = TRUE)$vectors[, 1])
    eig  <- numeric(n); eig[lcc] <- ev / max(ev)
    list(
      degree      = ifelse(lcc, rowSums(E) / (n - 1), 0),
      betweenness = ifelse(lcc, bet * 2 / ((k - 1) * (k - 2)), 0),
      closeness   = ifelse(lcc, avl * harm / (k - 1), 0),
      eigenvector = eig,
      barrat      = vapply(1:n, function (i) {
        nb <- which(E[i, ]); if (length(nb) < 2) return (NaN)
        tot <- 0
        for (j in nb) for (h in nb) if (j != h && E[j, h]) tot <- tot + (S[i, j] + S[i, h]) / 2
        tot / (sum(S[i, ]) * (length(nb) - 1))
      }, numeric(1)),
      E = E )
  }

  set.seed(2)
  for (rep in 1:3) {
    b <- matrix(rnorm(40 * 14), 40, 14)
    b[, 2:4] <- b[, 2:4] + b[, 1]
    b[, 8:9] <- b[, 8:9] - b[, 7]
    A <- cor(b)
    net <- assoc_network(A, threshold = 0.25, clusters = 'greedy')
    br  <- base_network(A, 0.25)
    expect_equal(net$nodes$degree,      br$degree,      tolerance = 1e-12)
    expect_equal(net$nodes$betweenness, br$betweenness, tolerance = 1e-12)
    expect_equal(net$nodes$closeness,   br$closeness,   tolerance = 1e-12)
    expect_equal(net$nodes$eigenvector, br$eigenvector, tolerance = 1e-10)
    cc <- br$barrat
    expect_equal(net$global[['clustering_coefficient']], mean(cc[!is.nan(cc)]), tolerance = 1e-12)
    # Newman's modularity (unweighted) of the clusters found.
    E  <- br$E; m <- sum(E) / 2; kd <- rowSums(E)
    cl <- ifelse(net$nodes$cluster > 0, net$nodes$cluster, -seq_len(nrow(A)))
    Q  <- sum((E - outer(kd, kd) / (2 * m)) * outer(cl, cl, '==')) / (2 * m)
    expect_equal(net$global[['modularity']], Q, tolerance = 1e-12)
    # Greedy merges never leave a better neighbouring merge... at least the
    # clusters are connected and the modularity is positive.
    expect_true(Q > 0)
    # Edges.
    ex <- net$edges
    expect_identical(nrow(ex), as.integer(sum(br$E) / 2))
    expect_identical(ex$association, A[cbind(as.integer(ex$from), as.integer(ex$to))])
    expect_equal(ex$distance, sqrt(0.5 * (1 - ex$association)), tolerance = 1e-15)
    expect_equal(ex$similarity, 1 - ex$distance, tolerance = 1e-15)
    expect_identical(ex$sign, ifelse(ex$association > 0, 1L, -1L))
  }

  # Unsigned and positive lengths.
  A   <- cor(matrix(rnorm(300), 30, 10)) * 3; diag(A) <- 1; A <- pmin(pmax(A, -1), 1)


  #----------------------------------------------------------------
  # Results from sparcc() and rho_p(): attributes, titles, clustering.
  #----------------------------------------------------------------
  set.seed(1)
  basis <- matrix(rnorm(50 * 12), 50, 12)
  basis[, 2:4] <- basis[, 2:4] + basis[, 1]
  counts <- matrix(rpois(600, exp(basis + 4)), 50, 12, dimnames = list(NULL, paste0('f', 1:12)))


  #----------------------------------------------------------------
  # Determinism: identical for any cpus.
  #----------------------------------------------------------------
  set.seed(3)
  big <- cor(matrix(rnorm(80 * 150), 80) %*% diag(150) + rnorm(80) %o% rnorm(150) * 0.4)


  #----------------------------------------------------------------
  # assoc_network_compare().
  #----------------------------------------------------------------


  # Group-permutation tests, checked against the networks rebuilt by hand
  # for the same permutations.
  set.seed(4)
  mk <- function (linked) {
    b <- matrix(rnorm(30 * 8), 30, 8)
    b[, linked] <- b[, linked] + b[, linked[1]]
    matrix(rpois(240, exp(b + 3)), 30, 8)
  }
  cnt <- rbind(mk(1:3), mk(5:7))
  colnames(cnt) <- paste0('t', 1:8)
  grp <- rep(c('ctl', 'trt'), each = 30)
  ax  <- function (k) rho_p(cnt[k, ], pseudocount = 1)
  gx  <- assoc_network(ax(grp == 'ctl'), threshold = 0.4)
  gy  <- assoc_network(ax(grp == 'trt'), threshold = 0.4)
  gr <- assoc_network_compare(
    gx, gy, permutations = 19L, counts = cnt, groups = grp,
    assoc_args = list(pseudocount = 1), network_args = list(threshold = 0.4), seed = 5L )
  # Groups by column name, a factor, and identical for any cpus.
  meta <- data.frame(g = factor(grp))
  for (cpus in c(1L, 3L))
    expect_identical(
      no_mieco(assoc_network_compare(
        gx, gy, permutations = 19L, counts = cnt, groups = 'g', data = meta,
        assoc_args = list(pseudocount = 1), network_args = list(threshold = 0.4),
        seed = 5L, cpus = cpus )),
      no_mieco(gr) )

#})
