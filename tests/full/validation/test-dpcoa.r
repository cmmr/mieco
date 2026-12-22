# (Validation tier. The build tier's tests/full/build/test-dpcoa.r has the rest.)

#test_that("dpcoa", {

  # Threads compared for identical results.
  max_cpus <- 4L

  # Largest absolute difference relative to the largest value of `y`, after
  # matching each column's sign.
  rel <- function (x, y) {
    x <- unname(as.matrix(x)); y <- unname(as.matrix(y))
    attributes(x) <- list(dim = dim(x))
    attributes(y) <- list(dim = dim(y))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }
  relv <- function (x, y) max(abs(unname(x) - unname(y))) / max(abs(y))

  # Patristic distances between the tips of a phylo list, in plain R: each
  # tip's ancestors with their distances from it, then, for each pair, the
  # nearest common ancestor.
  patristic <- function (tr) {
    ntip <- length(tr$tip.label)
    par  <- integer(ntip + tr$Nnode); len <- numeric(ntip + tr$Nnode)
    par[tr$edge[, 2]] <- tr$edge[, 1]; len[tr$edge[, 2]] <- tr$edge.length
    up <- lapply(seq_len(ntip), function (t) {
      nodes <- t; dist <- 0
      while (par[nodes[length(nodes)]] > 0) {
        v <- nodes[length(nodes)]
        nodes <- c(nodes, par[v]); dist <- c(dist, dist[length(dist)] + len[v])
      }
      list(nodes = nodes, dist = dist)
    })
    d <- matrix(0, ntip, ntip, dimnames = list(tr$tip.label, tr$tip.label))
    for (i in seq_len(ntip)) for (j in seq_len(ntip)) {
      a <- match(up[[i]]$nodes, up[[j]]$nodes)
      f <- which(!is.na(a))[1]
      d[i, j] <- up[[i]]$dist[f] + up[[j]]$dist[a[f]]
    }
    d
  }

  # DPCoA in plain R, from the taxa dissimilarities `delta` (a matrix in
  # the order of counts' columns): eigen() of the samples' weighted Gram
  # matrix. Returns li, dls, eig, rao, trace.
  dpcoa_r <- function (counts, delta, k) {
    X <- as.matrix(counts)
    w <- rowSums(X) / sum(X); P <- X / rowSums(X); pbar <- colSums(X) / sum(X)
    A <- delta^2
    Q <- t(sweep(P, 2, pbar))                     # taxa x samples
    J <- diag(ncol(X)) - outer(rep(1, ncol(X)), pbar)
    B <- J %*% (-A / 2) %*% t(J)                  # taxa Gram, centred by pbar
    G <- sqrt(w) * t(sqrt(w) * (t(Q) %*% (-A / 2) %*% Q))
    e <- eigen(G, symmetric = TRUE)
    U <- e$vectors[, seq_len(k), drop = FALSE]
    s <- sqrt(e$values[seq_len(k)])
    list(
      li    = sweep(U, 2, s, '*') / sqrt(w),
      dls   = B %*% t(P) %*% (sqrt(w) * U) %*% diag(1 / s, k),
      eig   = e$values[seq_len(k)],
      rao   = rowSums((P %*% A) * P) / 2,
      trace = sum(e$values[e$values > 0]) )
  }


  # ade4 and phyloseq: the stored results (data-raw/expected/dpcoa.r). ====


  cases <- readRDS('../expected/dpcoa.rds')

  for (nm in names(cases)) {

    cs <- cases[[nm]]
    o  <- if (is.null(cs$tree)) dpcoa(cs$counts, taxa_dm = cs$taxa_dm, n_axes = 4, cpus = 1)
          else                  dpcoa(cs$counts, cs$tree, n_axes = 4, cpus = 1)
    k  <- ncol(o)
    u  <- match(cs$used, colnames(cs$counts))

    expect_identical(k, min(4L, nrow(cs$counts) - 1L), info = nm)
    expect_identical(colnames(o), paste0('DPCoA', seq_len(k)), info = nm)
    expect_identical(rownames(o), rownames(cs$counts), info = nm)
    expect_true(rel(o, cs$li[, 1:k]) < 1e-12, info = nm)
    expect_true(rel(attr(o, 'taxa')[u, ], cs$dls[, 1:k]) < 1e-12, info = nm)
    expect_true(relv(attr(o, 'eig'), cs$eig[1:k]) < 1e-12, info = nm)
    expect_true(relv(attr(o, 'rao'), cs$rao) < 1e-12, info = nm)
    expect_equal(attr(o, 'trace'), cs$between, tolerance = 1e-12, info = nm)
    expect_equal(attr(o, 'prop'), cs$eig[1:k] / sum(cs$eig), tolerance = 1e-12, info = nm)
    expect_identical(rownames(attr(o, 'taxa')), colnames(cs$counts), info = nm)
    expect_identical(names(attr(o, 'rao')), rownames(cs$counts), info = nm)

    if (!is.null(cs$phyloseq)) {
      ps <- cs$phyloseq
      expect_true(rel(o, ps$li[, 1:k]) < 1e-12, info = nm)
      expect_true(rel(attr(o, 'taxa'), ps$dls[, 1:k]) < 1e-12, info = nm)
      expect_true(relv(attr(o, 'eig'), ps$eig[1:k]) < 1e-12, info = nm)
      expect_true(relv(attr(o, 'rao'), ps$rao) < 1e-12, info = nm)
    }

    # The tree cases again through taxa_dm, from plain-R patristic
    # distances; and against plain R.
    if (!is.null(cs$tree)) {
      pd    <- patristic(cs$tree)[colnames(cs$counts), colnames(cs$counts)]
      od    <- dpcoa(cs$counts, taxa_dm = sqrt(pd), n_axes = 4, cpus = 1)
      expect_true(rel(od, o) < 1e-12, info = nm)
      expect_true(rel(attr(od, 'taxa'), attr(o, 'taxa')) < 1e-12, info = nm)
      expect_true(relv(attr(od, 'rao'), attr(o, 'rao')) < 1e-12, info = nm)
      expect_equal(attr(od, 'trace'), attr(o, 'trace'), tolerance = 1e-12, info = nm)

      r <- dpcoa_r(cs$counts, sqrt(pd), k)
      expect_true(rel(o, r$li) < 1e-10, info = nm)
      expect_true(rel(attr(o, 'taxa'), r$dls) < 1e-10, info = nm)
      expect_true(relv(attr(o, 'eig'), r$eig) < 1e-10, info = nm)
      expect_true(relv(attr(o, 'rao'), r$rao) < 1e-12, info = nm)
      expect_equal(attr(o, 'trace'), r$trace, tolerance = 1e-10, info = nm)
    }
  }


  # Data for the rest. ====

  set.seed(3)
  newick <- function (tips) {
    build <- function (ts) {
      if (length(ts) == 1) return (paste0(ts, ':', round(runif(1, 0.05, 1), 3)))
      nc  <- if (length(ts) >= 3 && runif(1) < 0.25) 3L else 2L
      cut <- sort(sample(seq_len(length(ts) - 1), nc - 1))
      grp <- split(ts, findInterval(seq_along(ts), cut + 1))
      paste0('(', paste(vapply(grp, build, ''), collapse = ','), '):', round(runif(1, 0, 0.5), 3))
    }
    paste0(sub(':[0-9.]+$', '', build(tips)), ';')
  }
  D   <- 400
  tr  <- read_tree(newick(paste0('T', 1:D)))
  big <- matrix(rpois(300 * D, 2) * rbinom(300 * D, 1, 0.1), 300, D,
                dimnames = list(paste0('S', 1:300), sample(paste0('T', 1:D))))
  big[, 1] <- big[, 1] + 1L


  # Threads, sparse input, margin, and count_ord(). ====

  o1 <- dpcoa(big, tr, n_axes = 5, cpus = 1)

  pd_big <- patristic(tr)[colnames(big), colnames(big)]
  d1 <- dpcoa(big, taxa_dm = sqrt(pd_big), n_axes = 5, cpus = 1)
  for (cpus in 2:max_cpus)
    expect_identical(dpcoa(big, taxa_dm = sqrt(pd_big), n_axes = 5, cpus = cpus), d1, info = cpus)
  expect_true(rel(d1, o1) < 1e-10)
  expect_true(rel(attr(d1, 'taxa'), attr(o1, 'taxa')) < 1e-10)
  expect_true(relv(attr(d1, 'rao'), attr(o1, 'rao')) < 1e-12)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    dg <- methods::as(methods::as(big, 'CsparseMatrix'), 'generalMatrix')
    os <- dpcoa(dg, tr, n_axes = 5, cpus = 1)
    expect_true(rel(os, o1) < 1e-12)
    expect_true(rel(attr(os, 'taxa'), attr(o1, 'taxa')) < 1e-12)
    expect_true(relv(attr(os, 'rao'), attr(o1, 'rao')) < 1e-12)
  }


  # Errors. ====

  expect_error(dpcoa(big, taxa_dm = pd_big), '`taxa_dm` is not Euclidean')

#})
