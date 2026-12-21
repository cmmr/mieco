# (Build tier. The validation tier's tests/full/validation/test-spiec_easi.r has the rest.)

#test_that("spiec_easi", {

  # spiec_easi_mb() and spiec_easi_glasso(): the solvers against
  # scikit-learn 1.9.1 (data-raw/expected/spiec_easi.py), the pipeline and
  # StARS against SpiecEasi 1.1.2 (GPL; its outputs only, with pulsar's
  # subsamples recorded: data-raw/expected/spiec_easi_refs.r), optimality
  # conditions, the StARS rule, threading, input types and argument checks.

  ref    <- readRDS(file.path('..', 'expected', 'spiec_easi.rds'))
  plain  <- function (d) as.vector(unclass(d))
  maxabs <- function (a, b) max(abs(a - b))
  low    <- function (D) lower.tri(diag(D))


  #--------------------------------------------------------------------
  # The graphical lasso against scikit-learn's graphical_lasso() (no
  # penalty on the diagonal), iteration for iteration: same tolerances and
  # iteration caps.
  #--------------------------------------------------------------------
  for (g in ref$glasso) {
    S    <- ref$cors[[g$table]]
    got  <- .Call(C_se_glasso, S, g$alpha, 0L, g$max_iter, g$tol, g$tol, NULL)
    info <- paste(g$table, g$alpha, g$tol)
    expect_identical(got[[3]], 0L, info = info)
    # scikit-learn's run at alpha = 0.3, tol = 1e-4 on d20 doesn't converge:
    # it cycles for 100 iterations, which accumulates rounding.
    tl <- if (g$n_iter == g$max_iter) 1e-6 else 1e-10
    expect_identical(got[[4]], as.integer(g$n_iter == g$max_iter), info = info)
    expect_true(maxabs(got[[2]], g$prec) <= tl * max(abs(g$prec)), info = info)
    if (!is.null(g$cov))
      expect_true(maxabs(got[[1]], g$cov) <= tl * max(abs(g$cov)), info = info)
  }

  # lambda = 0: the inverse of S (n > D). A clr correlation matrix is
  # singular (the clr sums to 0), so this takes another one.
  S0  <- cor(matrix(sin(1:400) + cos((1:400)^2), 50, 8))
  got <- .Call(C_se_glasso, S0, 0, 1L, 100L, 1e-4, 1e-4, NULL)
  expect_identical(got[[3]], 0L)
  expect_true(maxabs(got[[2]], solve(S0)) <= 1e-10 * max(abs(solve(S0))))

  # A singular S at lambda = 0 fails: 45 features of 40 samples.
  expect_identical(.Call(C_se_glasso, ref$cors$d45, 0, 1L, 100L, 1e-4, 1e-4, NULL)[[3]], 1L)


  #--------------------------------------------------------------------
  # Optimality (KKT) at every lambda of a path, on the full data.
  #--------------------------------------------------------------------
  x <- ref$tables$d20
  S <- cor(.Call(C_spiec_easi_clr, x, 1L, 1, 1L))
  for (m in c('mb', 'glasso')) {
    d <- spiec_easi_details(
      x, m, tol = 1e-12, max_iters = 5000L, n_subsamples = 2L,
      lambda_min_ratio = if (m == 'mb') 1e-3 else 0.02, cpus = 1L )
    for (k in seq_along(d$lambda)) {
      lam  <- d$lambda[k]
      info <- paste(m, k)
      if (m == 'mb') {
        B <- d$path[, , k]
        for (i in 1:20) {
          o  <- setdiff(1:20, i)
          b  <- B[o, i]
          gr <- S[o, i] - S[o, o] %*% b
          nz <- b != 0
          expect_true(all(abs(gr[!nz]) <= lam + 1e-8), info = info)
          expect_true(all(abs(gr[nz] - lam * sign(b[nz])) <= 1e-8), info = info)
        }
      }
      else {
        P  <- d$path[, , k]
        W  <- solve(P)
        G  <- W - S
        nz <- P != 0
        expect_true(all(abs(G[!nz]) <= lam + 1e-8), info = info)
        expect_true(all(abs(G[nz] - lam * sign(P[nz])) <= 1e-8), info = info)
      }
    }
    # At lambda_max the network is empty, and beyond it.
    expect_true(all(d$path[, , 1][low(20)] == 0), info = m)
  }
  expect_warning(
    r <- spiec_easi_glasso(x, lambda = c(2, 1.5), n_subsamples = 2L, cpus = 1L),
    'smallest lambda' )
  expect_true(all(r == 0))
  expect_identical(attr(r, 'stability'), rep(0, 190))


  #--------------------------------------------------------------------
  # The StARS rule.
  #--------------------------------------------------------------------
  expect_identical(stars_select(c(0, 0.01, 0.04, 0.06, 0.2), 0.05), 3L)
  expect_identical(stars_select(c(0, 0.01, 0.05, 0.06), 0.05), 3L)     # at the cap
  expect_identical(stars_select(c(0.1, 0.2, 0.3), 0.05), 1L)           # never under
  expect_identical(stars_select(c(0, 0.01, 0.02), 0.05), 3L)           # end of path
  # Monotonization: a dip after the cap is passed doesn't count.
  inst <- stars_instability(cbind(c(0, 0, 0), c(10, 0, 0), c(20, 20, 20)), 20, 3)
  expect_equal(inst$raw, c(0, 4 * 0.25 / 3, 0))
  expect_equal(inst$monotone, c(0, 1 / 3, 1 / 3))
  expect_identical(stars_select(c(0, 0.06, 0.06, 0.06), 0.05), 1L)


  #--------------------------------------------------------------------
  # The result.
  #--------------------------------------------------------------------
  set.seed(1)
  n <- 60; D <- 12
  basis <- matrix(rnorm(n * D), n, D)
  basis[, 2] <- basis[, 1] + rnorm(n, sd = 0.4)
  basis[, 4] <- -basis[, 3] + rnorm(n, sd = 0.4)
  counts <- matrix(
    rpois(n * D, exp(basis + 3)), n, D,
    dimnames = list(paste0('s', 1:n), paste0('f', 1:D)) )

  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {

    r <- fn(counts, cpus = 1L)
    m <- attr(r, 'method')
    expect_true(is_mieco(r, 'dist') && inherits(r, 'dist'), info = m)
    expect_identical(attr(r, '.mieco')$fn, m, info = m)
    expect_identical(attr(r, '.mieco')$plots, c('heatmap', 'curve'), info = m)
    expect_identical(
      setdiff(names(attributes(r)), c('Size', 'Labels', 'Diag', 'Upper', 'class')),
      c('method', 'n_samples', 'lambda_selected', 'max_instability', 'lambda',
        'instability', 'stability', '.mieco'), info = m )
    expect_identical(attr(r, 'Labels'), colnames(counts), info = m)
    expect_identical(attr(r, 'n_samples'), 60L, info = m)
    expect_identical(attr(r, 'max_instability'), 0.05, info = m)
    expect_identical(length(attr(r, 'lambda')), 20L, info = m)
    expect_true(all(diff(attr(r, 'lambda')) < 0), info = m)
    expect_true(all(diff(stats::na.omit(attr(r, 'instability'))) >= 0), info = m)
    expect_true(attr(r, 'lambda_selected') %in% attr(r, 'lambda'), info = m)
    expect_true(all(abs(r) <= 1), info = m)
    st <- attr(r, 'stability')
    expect_identical(length(st), length(r), info = m)
    expect_true(all(st >= 0 & st <= 1 & (st * 20) %% 1 == 0), info = m)
    expect_true(all(st[plain(r) != 0] > 0), info = m)

    # The planted dependencies are found, with the right signs.
    M <- as.matrix(r)
    expect_true(M['f1', 'f2'] > 0 && M['f3', 'f4'] < 0, info = m)

    # Titles.
    expect_identical(
      mieco_title(r),
      if (m == 'spiec_easi_mb') 'SPIEC-EASI (neighbourhood selection)'
      else 'SPIEC-EASI (graphical lasso)', info = m )

    # cpus, seed.
    for (cp in c(2L, 4L))
      expect_identical(fn(counts, cpus = cp), r, info = paste(m, cp))
    r1 <- fn(counts, seed = 1L, cpus = 2L)
    expect_identical(fn(counts, seed = 1L, cpus = 3L), r1, info = m)
    expect_false(identical(attr(r1, 'instability'), attr(r, 'instability')), info = m)

    # Sparse and dense input, and margin = 2.
    expect_identical(fn(Matrix::Matrix(counts, sparse = TRUE), cpus = 2L), r, info = m)
    expect_identical(fn(slam::as.simple_triplet_matrix(counts), cpus = 2L), r, info = m)
    expect_identical(no_mieco(fn(t(counts), margin = 2L, cpus = 2L)), no_mieco(r), info = m)

    # feature_assoc().
    expect_identical(feature_assoc(counts, m, cpus = 1L), r, info = m)

    # A network of the non-zero entries.
    net <- assoc_network(r)
    expect_identical(nrow(net$edges), sum(r != 0), info = m)
    expect_identical(attr(net, 'threshold'), 0, info = m)
    ap <- assoc_pairs(r)
    expect_identical(nrow(ap), sum(r != 0), info = m)
    expect_identical(names(ap), c('from', 'to', 'association', 'stability'), info = m)
    expect_identical(ap$stability, st[match(ap$association, plain(r))], info = m)
    expect_identical(nrow(assoc_pairs(r, threshold = 0)), length(r), info = m)

    # clust: the stability is reordered with the triangle.
    rc <- fn(counts, clust = 'average', cpus = 2L)
    o  <- attr(rc, 'order')
    expect_identical(as.matrix(rc), as.matrix(r)[o, o], info = m)
    S1 <- as.matrix(structure(attr(r, 'stability'), Size = D, class = 'dist'))
    S2 <- as.matrix(structure(attr(rc, 'stability'), Size = D, class = 'dist'))
    expect_equal(unname(S2), unname(S1[o, o]), info = m)

    # Plots.
    pdf(NULL)
    expect_identical(plot(r), r, info = m)
    expect_identical(plot(r, type = 'curve'), r, info = m)
    expect_identical(plot(r, type = 'curve', main = 'x'), r, info = m)
    expect_identical(plot_curve(r), r, info = m)
    dev.off()
  }

  expect_identical(match_feature_assoc('glasso')$id, 'spiec_easi_glasso')
  expect_identical(match_feature_assoc('neighbourhood selection')$id, 'spiec_easi_mb')
  expect_identical(match_feature_assoc('spiec_easi_mb')$sparse, TRUE)
  expect_error(match_feature_assoc('spiec_easi'), 'matches multiple')
  pdf(NULL)
  expect_error(plot_curve(bray(counts)), 'cannot draw')
  dev.off()


  #--------------------------------------------------------------------
  # Warnings and edge cases.
  #--------------------------------------------------------------------

  # A feature with zero variance after the clr: an isolated node.
  cz <- counts * 1.0
  cz[, 12] <- exp(rowMeans(log(cz[, 1:11] + 1))) - 1
  # Two such features; unnamed features are numbered.
  cz2 <- counts * 1.0
  cz2[, 11] <- cz2[, 12] <- exp(rowMeans(log(cz2[, 1:10] + 1))) - 1
  expect_warning(spiec_easi_mb(cz2, cpus = 1L), '2 features with zero variance after the clr [(]f11, f12[)] have no edges')
  expect_warning(spiec_easi_mb(unname(cz), cpus = 1L), 'zero variance after the clr [(]12[)] has no edges')
  expect_warning(
    r <- spiec_easi_mb(counts, lambda = c(0.05, 0.01), max_instability = 1e-9, cpus = 1L),
    'above `max_instability`' )

  # The graphical lasso's failure with more features than samples.
  x60 <- ref$tables$d60
  expect_error(spiec_easi_glasso(x60, lambda = 0, cpus = 1L), 'graphical lasso failed at lambda = 0')

#})
