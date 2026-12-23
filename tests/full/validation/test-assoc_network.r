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


  set.seed(2)


  #----------------------------------------------------------------
  # Results from sparcc() and rho_p(): attributes, titles, clustering.
  #----------------------------------------------------------------
  set.seed(1)


  #----------------------------------------------------------------
  # Determinism: identical for any cpus.
  #----------------------------------------------------------------
  set.seed(3)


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
