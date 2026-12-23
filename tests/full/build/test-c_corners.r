# The C code's small branches that no method's own file runs: malformed
# sparse tables and trees, options, ties, and extreme means.

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()
parent.env(fx) <- environment()

quiet <- function (expr) suppressMessages(suppressWarnings(expr))
bare  <- function (x) { attr(x, '.mieco') <- NULL; x }

local(envir = fx, {

  # Sparse tables whose parts don't agree: errors, not reads out of bounds. ====

  if (requireNamespace('Matrix', quietly = TRUE)) {
    cm  <- methods::as(Matrix::Matrix(cz * 1, sparse = TRUE), 'CsparseMatrix')
    bad <- cm; bad@i[1] <- 100L
    expect_error(shannon(bad, cpus = 1L), 'Sparse matrix has an index out of range')
    bad <- cm; bad@i <- bad@i[-1]
    expect_error(shannon(bad, cpus = 1L), 'must be an integer vector as long as its values')
    bad <- cm; bad@p <- bad@p[-1]
    expect_error(shannon(bad, cpus = 1L), 'invalid column pointers')
    bad <- cm; bad@p[2:3] <- bad@p[3:2]
    expect_error(shannon(bad, cpus = 1L), 'invalid column pointers')
    dg <- Matrix::Matrix(t(counts) * 1, sparse = FALSE)
    expect_equal(as.matrix(quiet(rarefy(dg, 50, margin = 2L))), as.matrix(quiet(rarefy(t(counts), 50, margin = 2L))), check.attributes = FALSE)
  }


  # Trees that aren't trees. ====

  bt <- function (e, n = 4L) structure(list(edge = matrix(as.integer(e), ncol = 2), tip.label = letters[1:n],
                                            Nnode = as.integer(max(e)) - n, edge.length = rep(1, length(e) / 2)), class = 'phylo')
  tc <- counts[, 1:4]; colnames(tc) <- letters[1:4]
  ok <- c(5, 6, 6, 5, 7, 7, 6, 1, 2, 7, 3, 4)
  expect_true(is_mieco(quiet(philr(tc, bt(ok), cpus = 1L))))
  tl <- bt(ok); tl$edge.length <- 1
  expect_error(philr(tc, tl, cpus = 1L), 'it has 6 edges but 1 edge lengths')
  expect_error(philr(tc, bt(c(5, 6, 6, 5, 7, 7, 6, 1, 1, 7, 3, 4)), cpus = 1L), 'malformed edge matrix')
  expect_error(philr(tc, bt(c(5, 5, 5, 5, 5, 5, 1, 2, 3, 4, 6, 7)), cpus = 1L), 'internal node 6 has no children')
  loop <- bt(c(5, 5, 5, 5, 6, 7, 1, 2, 3, 4, 7, 6))
  expect_error(philr(tc, loop, cpus = 1L), 'not every node descends from the root')
  expect_error(quiet(rpca_phylo(tc, loop, cpus = 1L)), 'not every node descends from the root')
  expect_error(quiet(rpca_phylo(tc, bt(c(5, 5, 5, 5, 5, 5, 1, 2, 3, 4, 6, 7)), cpus = 1L)), 'an internal node has no children')


  # Options. ====

  sp <- cbind(1:8, 0)
  expect_identical(ncol(dbmem(sp, autocor = 'non-null')), ncol(dbmem(sp, autocor = 'positive')) + ncol(dbmem(sp, autocor = 'negative')))
  d0 <- diffusion_map(dm, alpha = 0, cpus = 1L)
  expect_false(isTRUE(all.equal(abs(unclass(d0)[, 1]), abs(unclass(diffusion_map(dm, alpha = 1, cpus = 1L))[, 1]))))
  for (m in c('r00', 'r0', 'r1', 'r2', 'c0'))
    expect_identical(nodf_test(ec, null_model = m, n_draws = 5L, cpus = 1L)$n_perm, 5L, info = m)
  pa <- species_pool_accumulation(counts, permutations = 5L, min_sites = 1L, cpus = 1L)
  expect_true(is_mieco(pa))


  # Ties. ====

  # Kendall's tau of 4,950 different distances against tied ones: the sort,
  # not the counting tree, and x's tie groups of several pairs.
  set.seed(2)
  z  <- matrix(stats::runif(200), 100)
  tx <- round(stats::dist(z), 1); ty <- stats::dist(z[, 2:1] + 0.3 * stats::runif(200))
  kt <- mantel(tx, ty, method = 'kendall', permutations = 3, cpus = 1L)
  expect_equal(unname(kt$statistic), stats::cor(as.vector(tx), as.vector(ty), method = 'kendall'), tolerance = 1e-12)

  # nmds()'s passes and tie groups by several threads, and with checks for
  # interrupts, at sizes where it wouldn't bother: the same as by one.
  zz  <- round(stats::dist(matrix(stats::rnorm(600), 300)), 1)
  ini <- bare(quiet(pcoa(zz, n_axes = 2, cpus = 1L)))
  run <- function (cpus, check, par_min) .Call(
    C_nmds, as.double(zz), 300L, 2L, matrix(as.vector(ini), 300),
    as.integer(c(1L, 0L, 5L, cpus, 0L, TRUE, 1024L, 1L, FALSE, check, par_min)), c(1e-7, 1))
  expect_identical(run(3L, 1000, 1000), run(1L, 2^26, 2^18))


  # edgeR's unit deviance: its mean and variance, with the table of them,
  # beyond the table, over a wide distribution, and for a Poisson. ====

  mom <- function (m, phi, table = FALSE) .Call(C_edger_moments, as.double(m), phi, table)
  m   <- c(0.5, 3, 40, 900)
  expect_equal(mom(m, 0.2, TRUE), mom(m, 0.2), tolerance = 1e-6)
  expect_equal(mom(c(1e-12, 1), 0.2, TRUE)[1, ], mom(1e-12, 0.2)[1, ], tolerance = 1e-6)
  expect_equal(mom(m, 0), mom(m, 1e-16), tolerance = 1e-8)
  w <- mom(1e5, 0.9)[1, ]
  expect_true(all(is.finite(w)) && w[1] > 0.9 && w[1] < 1.3)

  # The trend of prior variances, at features without a variance too.
  set.seed(4)
  v  <- stats::rchisq(60, 5) / 5; df <- rep(5, 60); v[seq(3, 57, 6)] <- NaN; cv <- as.numeric(1:60)
  sq <- quiet(ebayes_squeeze(v, df, cv, method = 'unequal'))
  expect_true(all(is.finite(sq$var_prior)))
  expect_true(all(diff(sq$var_prior[1:9]) * (sq$var_prior[9] - sq$var_prior[1]) > 0))


  # Features a group or a model can't be fit for. ====

  cl <- counts; cl[, 1] <- 0L
  li <- quiet(limma(cl, ~ grp, meta, norm = 'rclr', cpus = 1L))
  expect_identical(is.nan(li$p_value), rep(c(TRUE, FALSE), c(1, 11)))
  ca <- counts; ca[meta$g3 %in% c('a', 'd'), 1] <- 0L
  an <- quiet(ancombc2(ca, ~ g3, meta, cpus = 1L))
  expect_true(is_mieco(an))
  # A bias table with no feature in both groups: no bias to estimate.
  nb <- cbind(u = c(1:10, rep(0, 10)), v = c(rep(0, 10), 1:10), w = c(2:11, rep(0, 10)))
  rownames(nb) <- rownames(counts)
  expect_error(quiet(ancombc2(counts, ~ grp, meta, bias_counts = nb, cpus = 1L)), 'No estimable features remain')


  # SparCC's exclusions at a threshold of 0: until a system is singular. ====

  set.seed(3)
  L <- lapply(1:3, function (d) matrix(stats::rnorm(45), 9, 5))
  sd <- quiet(sparcc_details(matrix(1L, 9, 5), log_fractions = L, exclusion_threshold = 0, cpus = 1L))
  expect_true('singular' %in% sd$stop)


  # OptSpace's penalty on long rows, from a step size small enough to have them.
  rp <- .Call(C_rpca, xd, 1L, 2L, 5L, 1e-5, 0, 0, 0, FALSE, FALSE, 1, 1L)
  expect_true(is.list(rp))


  # The zero-sum lasso with more than 32 features in play. ====

  set.seed(6)
  xl <- matrix(stats::rlnorm(60 * 60), 60); yl <- rowSums(log(xl[, 1:20])) - rowSums(log(xl[, 21:40]))
  cf <- quiet(coda_lasso(xl, yl, lambda = 0.01, n_folds = 0, cpus = 1L))
  expect_true(sum(cf$selected) > 32 && abs(sum(cf$coefficient)) < 1e-8)

})
