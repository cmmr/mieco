# (Validation tier. The build tier's tests/full/build/test-rpca_phylo.r has the rest.)

#test_that("rpca_phylo", {

  # Threads for cpus arguments: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- 4L

  # Largest absolute difference relative to the largest value of `y`, after
  # matching each column's sign.
  rel <- function (x, y) {
    x <- unname(as.matrix(x)); y <- unname(as.matrix(y))
    attributes(x) <- list(dim = dim(x))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # rpca_phylo()'s C function, with its intermediate results.
  # The counts get a column for each of the tree's tips, in its order, as
  # validate_tree() gives them.
  run <- function (counts, tree, k = 3L, filters = c(0, 0, 0), min_depth = 0L,
                   nc = TRUE, cpus = 1L) {
    full <- matrix(0, nrow(counts), length(tree$tip.label),
                   dimnames = list(rownames(counts), tree$tip.label))
    full[, colnames(counts)] <- counts
    root <- tree$root.edge
    .Call(C_rpca_phylo, full, 1L, tree$edge, tree$edge.length,
          as.integer(tree$Nnode), if (is.null(root)) 0 else root,
          as.integer(k), 5L, 1e-5, filters[1], filters[2], filters[3],
          as.integer(min_depth), TRUE, nc, TRUE, 1e4, as.integer(cpus))
  }

  # A CSR list (pos, idx 0-based, val) as a dense matrix, `fill` elsewhere.
  dense <- function (pos, idx, val, n, K, fill = 0) {
    m <- matrix(fill, n, K)
    m[cbind(rep.int(seq_len(n), diff(pos)), idx + 1L)] <- val
    m
  }

  # The Newick root length, which read_tree() discards (ape keeps it).
  with_root <- function (newick) {
    tr <- read_tree(newick)
    rl <- regmatches(newick, regexpr(':[-0-9.eE+]+;$', newick))
    if (length(rl)) tr$root.edge <- as.numeric(sub(';', '', sub(':', '', rl)))
    tr
  }

  # Tables with planted groups, and a random tree.
  set.seed(1)
  group_counts <- function (sizes, p, depth = 2000, dropout = 0) {
    base <- rnorm(p, 0, 1.5)
    do.call(rbind, lapply(seq_along(sizes), function (g) {
      mu <- base + rnorm(p, 0, 1.5)
      t(replicate(sizes[g], {
        x <- rpois(p, depth * exp(rnorm(1, 0, 0.5)) * exp(mu + rnorm(p, 0, 0.5)) / sum(exp(mu)))
        x * (runif(p) >= dropout)
      }))
    }))
  }
  rand_newick <- function (tips) {
    build <- function (ts) {
      if (length(ts) == 1) return (paste0(ts, ':', round(runif(1, 0.05, 1), 3)))
      nc  <- if (length(ts) >= 3 && runif(1) < 0.3) 3L else 2L
      cut <- sort(sample(seq_len(length(ts) - 1), nc - 1))
      grp <- split(ts, findInterval(seq_along(ts), cut + 1))
      paste0('(', paste(vapply(grp, build, ''), collapse = ','), '):', round(runif(1, 0, 1), 3))
    }
    paste0(sub(':[0-9.]+$', '', build(tips)), ';')
  }
  tree <- read_tree(rand_newick(paste0('t', sample(40))))



  # ====================================================================
  # gemelli 0.0.13 reference results (see data-raw/expected/rpca_phylo.r):
  # the node table (names, tree, lengths, counts, robust clr), then the
  # ordination, at 1e-10 (as rpca()'s; see test-rpca.r).
  # ====================================================================


  TOL      <- 1e-10
  expected <- readRDS('../expected/rpca_phylo.rds')

  for (fx in expected) {

    name <- fx$name
    k    <- fx$k[1]
    tr   <- with_root(fx$newick)
    res  <- run(fx$counts, tr, k, fx$filters, fx$min_depth[1])
    n    <- length(res$samples)
    K    <- length(fx$fids)

    # Kept samples; the node table's columns, names, tree and lengths.
    expect_identical(rownames(fx$counts)[res$samples], fx$samples, info = name)
    expect_identical(length(res$node_tip), K, info = name)
    nodes <- ifelse(res$node_tip > 0, tr$tip.label[pmax(res$node_tip, 1L)],
                    paste0('n', seq_len(K) - 1L))
    expect_identical(nodes, fx$fids, info = name)
    expect_identical(res$node_par, as.integer(fx$parent), info = name)
    expect_equal(res$node_len, c(fx$lengths), tolerance = 1e-15, info = name)

    # Node counts (exact), and the robust clr values.
    nc <- dense(res$nc_pos, res$nc_idx, res$nc_val, n, K)
    expect_identical(nc, unname(fx$node_counts) + 0, info = name)
    rc  <- dense(res$rclr_pos, res$rclr_idx, res$rclr, n, K, fill = NA)
    ref <- unname(fx$rclr)
    ref[!is.finite(ref) | ref == 0] <- NA  # gemelli's missing values
    expect_identical(is.na(rc), is.na(ref), info = name)
    expect_true(max(abs(rc - ref), na.rm = TRUE) < TOL * max(abs(ref), na.rm = TRUE), info = name)
    expect_identical(which(rowSums(!is.na(rc)) == 0), which(fx$flat == 1), info = name)

    # The ordination. gemelli's sample loadings are u and its eigenvalues
    # s; the C code's scores are u * s and its eig s^2.
    expect_identical(res$k, as.integer(k), info = name)
    u <- sweep(res$scores, 2, sqrt(res$eig), '/')
    expect_true(rel(u, fx$u) < TOL, info = name)
    expect_true(rel(res$loadings, fx$v) < TOL, info = name)
    expect_equal(sqrt(res$eig), c(fx$eig), tolerance = TOL, info = name)
    expect_equal(res$eig / sum(res$eig), c(fx$prop), tolerance = TOL, info = name)
    expect_equal(res$dist, c(fx$dist), tolerance = TOL, info = name)

    # Through rpca_phylo() itself.
    ord <- rpca_phylo(
      fx$counts, tr, n_axes = k, min_sample_count = fx$filters[1],
      min_feature_count = fx$filters[2], min_feature_frequency = fx$filters[3],
      min_depth = fx$min_depth[1], distances = TRUE, node_counts = TRUE, cpus = 1 )
    expect_identical(rownames(ord), fx$samples, info = name)
    expect_identical(rownames(attr(ord, 'loadings')), fx$fids, info = name)
    expect_true(rel(ord, fx$u %*% diag(c(fx$eig), k)) < TOL, info = name)
    expect_true(rel(attr(ord, 'loadings'), fx$v) < TOL, info = name)
    expect_equal(sqrt(attr(ord, 'eig') * (n - 1)), c(fx$eig), tolerance = TOL, info = name)
    expect_equal(attr(ord, 'prop'), c(fx$prop), tolerance = TOL, info = name)
    expect_equal(c(attr(ord, 'dm')), c(fx$dist), tolerance = TOL, info = name)
    expect_identical(unname(as.matrix(attr(ord, 'node_counts'))), unname(fx$node_counts) + 0, info = name)
    expect_identical(dimnames(attr(ord, 'node_counts')), list(fx$samples, fx$fids), info = name)

    # The tree it used: the nodes named as the loadings, each with
    # gemelli's parent and length.
    phy <- attr(ord, 'tree')
    expect_true(inherits(phy, 'phylo'), info = name)
    lab <- c(phy$tip.label, phy$node.label)
    expect_identical(sort(lab), sort(fx$fids), info = name)
    col <- match(lab, fx$fids)
    par <- integer(length(lab))
    par[phy$edge[, 2]] <- col[phy$edge[, 1]]
    expect_identical(par[order(col)], as.integer(fx$parent), info = name)
    bl <- numeric(length(lab))
    bl[phy$edge[, 2]] <- phy$edge.length
    root <- length(phy$tip.label) + 1L
    bl[root] <- if (is.null(phy$root.edge)) 0 else phy$root.edge
    expect_equal(bl[order(col)], c(fx$lengths), tolerance = 1e-15, info = name)
    expect_identical(phy$node.label[1], fx$fids[K], info = name)

    # Through count_ord(), and with threads and sparse input.
    expect_identical(
      count_ord(fx$counts, 'rpca_phylo', tree = tr, n_axes = k,
                min_sample_count = fx$filters[1], min_feature_count = fx$filters[2],
                min_feature_frequency = fx$filters[3], min_depth = fx$min_depth[1],
                distances = TRUE, node_counts = TRUE, cpus = 1),
      ord, info = name )
    for (cpus in 2:max_cpus)
      expect_identical(
        rpca_phylo(fx$counts, tr, n_axes = k, min_sample_count = fx$filters[1],
                   min_feature_count = fx$filters[2], min_feature_frequency = fx$filters[3],
                   min_depth = fx$min_depth[1], distances = TRUE, node_counts = TRUE,
                   cpus = cpus),
        ord, info = name )
    if (requireNamespace('Matrix', quietly = TRUE))
      expect_identical(
        rpca_phylo(Matrix::Matrix(fx$counts, sparse = TRUE), tr, n_axes = k,
                   min_sample_count = fx$filters[1], min_feature_count = fx$filters[2],
                   min_feature_frequency = fx$filters[3], min_depth = fx$min_depth[1],
                   distances = TRUE, node_counts = TRUE, cpus = max_cpus),
        ord, info = name )
  }



  # ====================================================================
  # Identical for any cpus, and for every input class.
  # ====================================================================

  big  <- group_counts(c(30, 30, 30), 120, depth = 5000, dropout = 0.5)
  dimnames(big) <- list(paste0('S', 1:90), paste0('t', 1:120))
  btr  <- read_tree(rand_newick(paste0('t', sample(150))))
  ref  <- rpca_phylo(big, btr, min_depth = 2, distances = TRUE, node_counts = TRUE, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(rpca_phylo(big, btr, min_depth = 2, distances = TRUE, node_counts = TRUE, cpus = cpus), ref)


  # Malformed trees. ====

  x3  <- matrix(c(5, 3, 1, 2, 4, 6, 1, 1, 8), 3, dimnames = list(paste0('s', 1:3), c('a', 'b', 'c')))
  phy <- function (edge, Nnode) structure(
    list(edge = edge, edge.length = rep(1, nrow(edge)), tip.label = c('a', 'b', 'c'), Nnode = Nnode),
    class = 'phylo' )
  expect_error(
    rpca_phylo(x3, phy(cbind(c(4L, 4L, 4L, 4L), c(1L, 2L, 3L, 5L)), 2L)),
    'an internal node has no children' )
  expect_error(
    rpca_phylo(x3, phy(cbind(c(4L, 4L, 4L, 5L, 6L), c(1L, 2L, 3L, 6L, 5L)), 3L)),
    'not every node descends from the root' )

#})
