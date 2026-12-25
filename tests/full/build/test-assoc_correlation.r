#test_that("assoc_spearman and assoc_pearson", {

  # assoc_spearman(), assoc_pearson(): plain correlations between the
  # features of one table, with p-values, against the output-only references
  # stored by data-raw/expected/assoc_correlation.r (Hmisc, psych, WGCNA,
  # cor.test()), and against cross_assoc(x, x), whose kernel they share.

  f   <- readRDS(file.path('..', 'expected', 'assoc_correlation.rds'))
  cnt <- f$counts
  q   <- function (expr) suppressWarnings(expr)
  low <- function (m) m[lower.tri(m)]
  pv  <- function (r) attr(r, 'p_value', exact = TRUE)


  #--------------------------------------------------
  # The references: values at 1e-12, p-values at 1e-10.
  #--------------------------------------------------
  rs <- q(assoc_spearman(cnt))
  rp <- q(assoc_pearson(cnt, pseudocount = 1))
  v  <- function (r) as.vector(unclass(r))

  for (m in c('spearman', 'pearson')) {
    r  <- if (m == 'spearman') rs else rp
    mp <- paste0(m, '_p')
    expect_identical(is.na(v(r)), is.na(f$hmisc[[m]]), info = m)
    # Taxon 25 is all zero: constant as relative abundances, but not after
    # clr (whose values for a sample depend on its other taxa).
    expect_identical(sum(is.na(v(r))), if (m == 'spearman') 24L else 0L, info = m)
    expect_identical(is.na(pv(r)), is.na(v(r)), info = m)
    expect_equal(v(r), f$hmisc[[m]],   tolerance = 1e-12, info = m)
    expect_equal(v(r), f$psych[[m]],   tolerance = 1e-12, info = m)
    expect_equal(v(r), f$cortest[[m]], tolerance = 1e-12, info = m)
    expect_equal(pv(r), f$cortest[[mp]], tolerance = 1e-10, info = m)
    expect_equal(pv(r), f$psych[[mp]],   tolerance = 1e-10, info = m)
    # Hmisc's P is one minus a probability: exact to 1e-10 where it is not
    # small, and to about 1e-16 absolutely where it is.
    big <- !is.na(pv(r)) & pv(r) > 1e-6
    expect_true(sum(big) > 100L, info = m)
    expect_equal(pv(r)[big], f$hmisc[[mp]][big], tolerance = 1e-10, info = m)
    expect_true(max(abs(pv(r) - f$hmisc[[mp]]), na.rm = TRUE) < 1e-14, info = m)
    # Strong pairs were simulated: 1 and 2 (positive), 4 and 3 (negative).
    expect_true(v(r)[[1]] > 0.6 && pv(r)[[1]] < 1e-6, info = m)
    expect_true(v(r)[[48]] < -0.6 && pv(r)[[48]] < 1e-6, info = m)   # (4, 3)
  }
  expect_equal(v(rp), f$wgcna$pearson,   tolerance = 1e-12)
  expect_equal(pv(rp), f$wgcna$pearson_p, tolerance = 1e-10)
  # psych's adjusted p-values: BH over all the pairs, as the networks adjust.
  expect_equal(stats::p.adjust(pv(rp), 'BH'), f$psych$pearson_p_bh, tolerance = 1e-10)


  #--------------------------------------------------
  # The result.
  #--------------------------------------------------
  expect_identical(class(rs), c('mieco', 'dist'))
  expect_identical(attr(rs, 'Size'), 25L)
  expect_identical(attr(rs, 'Labels'), colnames(cnt))
  expect_identical(attr(rs, 'method'), 'assoc_spearman')
  expect_identical(attr(rp, 'method'), 'assoc_pearson')
  expect_identical(attr(rs, 'n_samples'), 40L)
  expect_null(attr(rs, 'n_perm'))
  expect_identical(attr(rs, '.mieco')$kind, 'dist')
  expect_identical(attr(rs, '.mieco')$fn, 'assoc_spearman')
  expect_identical(attr(rs, '.mieco')$title, 'Spearman Correlation')
  expect_identical(attr(rp, '.mieco')$title, 'Pearson Correlation')
  expect_identical(attr(rs, '.mieco')$norm, 'percent')
  expect_identical(attr(rp, '.mieco')$norm, 'clr')
  expect_null(attr(q(assoc_spearman(cnt, norm = 'none')), '.mieco')$norm)
  expect_true(is_similarity(rs))
  expect_identical(dist_plot_name(rs)$unit, 'features')
  expect_true(any(grepl('Spearman Correlation', utils::capture.output(print(rs)))))
  # The title of a titled input follows "of".
  tc <- set_mieco(cnt, title = 'Gut Samples')
  expect_identical(attr(q(assoc_spearman(tc)), '.mieco')$title, 'Spearman Correlation of Gut Samples')

  # The warning for a constant feature.
  expect_warning(assoc_spearman(cnt), '1 feature is NA|correlations of 1 feature are NA')
  expect_warning(assoc_spearman(cnt[, c(1:3, 25)]), 'constant over the samples')
  expect_silent(assoc_spearman(cnt[, 1:5]))

  # clust reorders, and keeps the p-values with their pairs.
  r24 <- assoc_spearman(cnt[, 1:24])
  rc  <- assoc_spearman(cnt[, 1:24], clust = 'average')
  ord <- attr(rc, 'order')
  expect_identical(sort(ord), 1:24)
  expect_false(identical(ord, 1:24))
  pm <- function (d, v) { m <- as.matrix(d); m[] <- NA; m[lower.tri(m)] <- v; m[upper.tri(m)] <- t(m)[upper.tri(m)]; m }
  expect_identical(as.matrix(rc), as.matrix(r24)[ord, ord])
  expect_identical(pm(rc, pv(rc)), pm(r24, pv(r24))[ord, ord])
  # With a constant feature (NA pairs), clust is an error, as for every
  # dist with NAs.
  expect_error(q(assoc_spearman(cnt, clust = 'average')), 'NA')


  #--------------------------------------------------
  # The same numbers as cross_assoc(x, x)'s lower triangle, exactly.
  #--------------------------------------------------
  for (m in c('spearman', 'pearson')) {
    fn <- if (m == 'spearman') assoc_spearman else assoc_pearson
    nm <- if (m == 'spearman') 'percent' else 'clr'
    for (perm in c(0L, 49L)) {
      a  <- q(fn(cnt, norm = nm, pseudocount = 1, permutations = perm, seed = 3L, cpus = 2L))
      ca <- q(cross_assoc(cnt, cnt, method = m, norm = nm, y_norm = nm, pseudocount = 1,
                          permutations = perm, seed = 3L, cpus = 2L))
      expect_identical(v(a), low(as.matrix(ca)), info = paste(m, perm))
      expect_identical(pv(a), low(as.matrix(ca, 'p_value')), info = paste(m, perm))
    }
  }
  st <- rep(1:4, 10)
  expect_identical(
    pv(q(assoc_spearman(cnt, permutations = 49L, strata = st))),
    low(as.matrix(q(cross_assoc(cnt, cnt, y_norm = 'percent', permutations = 49L, strata = st)), 'p_value')) )


  #--------------------------------------------------
  # Permutations: the second feature of each pair permuted, p = (b + 1) /
  # (B + 1).
  #--------------------------------------------------
  set.seed(5)
  x5 <- cnt[, 1:5]
  P  <- t(replicate(30, sample(40)))
  ap <- assoc_spearman(x5, permutations = P)
  expect_identical(attr(ap, 'n_perm'), 30L)
  rel5 <- x5 / rowSums(x5)
  k <- 0L
  for (j in 1:4) for (i in (j + 1):5) {
    k  <- k + 1L
    r0 <- cor(rel5[, i], rel5[, j], method = 'spearman')
    rb <- apply(P, 1L, function (pp) cor(rel5[, i], rel5[pp, j], method = 'spearman'))
    expect_equal(v(ap)[[k]], r0, tolerance = 1e-12)
    expect_equal(pv(ap)[[k]], (sum(abs(rb) >= abs(r0) - sqrt(.Machine$double.eps)) + 1) / 31)
  }


  #--------------------------------------------------
  # Networks and pairs: the edges are the pairs with |r| >= threshold and a
  # BH-adjusted p-value <= alpha, from the references' p-values.
  #--------------------------------------------------
  for (m in c('spearman', 'pearson')) {
    r    <- if (m == 'spearman') rs else rp
    padj <- stats::p.adjust(f$cortest[[paste0(m, '_p')]], 'BH')
    keep <- which(!is.na(padj) & abs(f$cortest[[m]]) >= 0.3 & padj <= 0.05)
    expect_true(length(keep) >= 2L, info = m)
    net <- assoc_network(r, threshold = 0.3, alpha = 0.05, cpus = 1L)
    pr  <- which(lower.tri(diag(25)), arr.ind = TRUE)
    pr  <- pr[order(pr[, 2], pr[, 1]), , drop = FALSE]
    want <- sort(paste(colnames(cnt)[pr[keep, 2]], colnames(cnt)[pr[keep, 1]]))
    expect_identical(sort(paste(net$edges$from, net$edges$to)), want, info = m)
    expect_equal(sort(net$edges$p_adjusted), sort(padj[keep]), tolerance = 1e-10, info = m)
    expect_identical(attr(net, 'method'), paste0('assoc_', m))
    ap2 <- assoc_pairs(r, threshold = 0.3, alpha = 0.05)
    expect_identical(nrow(ap2), length(keep), info = m)
  }
  # Without p-values, the message names these functions.
  expect_error(assoc_network(rho_p(cnt + 1L), alpha = 0.05), 'assoc_spearman')
  expect_error(assoc_pairs(rho_p(cnt + 1L), alpha = 0.05), 'assoc_spearman')

  # Fisher's z: both are accepted by assoc_network_diff().
  g1 <- q(assoc_pearson(cnt[1:20, 1:6], pseudocount = 1))
  g2 <- q(assoc_pearson(cnt[21:40, 1:6], pseudocount = 1))
  dd <- assoc_network_diff(g1, g2)
  expect_identical(nrow(dd), 15L)
  expect_equal(dd$z, (atanh(v(g1)) - atanh(v(g2))) / sqrt(2 / 17), tolerance = 1e-12)
  expect_identical(nrow(assoc_network_diff(q(assoc_spearman(cnt[1:20, 1:6])), q(assoc_spearman(cnt[21:40, 1:6])))), 15L)


  #--------------------------------------------------
  # Threads: identical for any number.
  #--------------------------------------------------
  for (perm in c(0L, 99L)) {
    r1 <- q(assoc_spearman(cnt, permutations = perm, cpus = 1L))
    for (cp in c(2L, 4L))
      expect_identical(q(assoc_spearman(cnt, permutations = perm, cpus = cp)), r1, info = paste(perm, cp))
    r1 <- q(assoc_pearson(cnt, pseudocount = 1, permutations = perm, cpus = 1L))
    for (cp in c(2L, 4L))
      expect_identical(q(assoc_pearson(cnt, pseudocount = 1, permutations = perm, cpus = cp)), r1, info = paste(perm, cp))
  }
  # A larger table, so that the threads share the work.
  set.seed(2)
  big <- matrix(rpois(60 * 300, 5), 60, 300)
  b1  <- assoc_spearman(big, permutations = 9L, cpus = 1L)
  expect_identical(assoc_spearman(big, permutations = 9L, cpus = 4L), b1)
  expect_identical(length(b1), 44850L)


  #--------------------------------------------------
  # Input types and orientation.
  #--------------------------------------------------
  x10 <- cnt[, 1:10]
  r10 <- assoc_spearman(x10)
  expect_identical(no_mieco(assoc_spearman(t(x10), margin = 2L)), no_mieco(r10))
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(v(assoc_spearman(Matrix::Matrix(x10, sparse = TRUE))), v(r10))
    expect_identical(pv(assoc_spearman(Matrix::Matrix(x10, sparse = TRUE))), pv(r10))
  }
  expect_identical(v(assoc_spearman(as.data.frame(x10))), v(r10))
  # Spearman ignores transformations of one feature at a time.
  expect_equal(v(assoc_spearman(x10, norm = 'none')), v(assoc_spearman(log1p(x10), norm = 'none')), tolerance = 1e-14)


  #--------------------------------------------------
  # Edge cases.
  #--------------------------------------------------
  # Three samples: r = +-1 gives p = 0; t with 1 degree of freedom.
  x3 <- matrix(c(1, 2, 3,  2, 4, 9,  3, 1, 2), 3, 3)
  r3 <- assoc_spearman(x3, norm = 'none')
  expect_equal(v(r3), c(1, -0.5, -0.5))
  expect_equal(pv(r3), c(0, 2 * pt(-0.5 * sqrt(1 / 0.75), 1), 2 * pt(-0.5 * sqrt(1 / 0.75), 1)))
  # Two features: one pair.
  r2 <- assoc_pearson(cnt[, 1:2], norm = 'none')
  expect_identical(attr(r2, 'Size'), 2L)
  expect_equal(v(r2), cor(cnt[, 1], cnt[, 2]), tolerance = 1e-12)
  expect_equal(pv(r2), cor.test(cnt[, 1], cnt[, 2])$p.value, tolerance = 1e-10)
  # Ties: average ranks, as cor().
  xt <- matrix(c(1, 1, 2, 2, 3, 3, 1, 2, 2, 3, 3, 3), 6, 2)
  expect_equal(v(assoc_spearman(xt, norm = 'none')), cor(xt, method = 'spearman')[2, 1], tolerance = 1e-14)
  # A feature of all zeros among others.
  xz <- cbind(cnt[, 1:3], 0)
  rz <- q(assoc_pearson(xz, norm = 'none'))
  expect_identical(which(is.na(v(rz))), c(3L, 5L, 6L))
  expect_identical(which(is.na(pv(rz))), c(3L, 5L, 6L))

  # Strata with missing values: those samples are left out, with a warning.
  st2 <- rep(c('a', 'b'), 20); st2[c(3, 8)] <- NA
  expect_warning(rn <- assoc_spearman(x10, permutations = 9L, strata = st2), class = 'mieco_na_dropped')
  expect_identical(attr(rn, 'n_samples'), 38L)
  expect_identical(v(rn), v(assoc_spearman(x10[-c(3, 8), ])))

  # Errors.
  xna <- x10; xna[2, 3] <- NA
  expect_error(assoc_spearman(xna), '`counts` must not contain NA')
  expect_error(assoc_spearman(cnt[1:2, ]), 'at least 3 samples')
  expect_error(assoc_spearman(cnt[, 1, drop = FALSE]), 'at least 2 features')
  expect_error(assoc_spearman(x10, strata = rep(NA, 40)), class = 'mieco_na_error')
  expect_error(assoc_spearman(x10, permutations = -1), 'permutations')
  expect_error(assoc_spearman(x10, norm = 'bogus'), '`norm` must be one of')
  expect_error(assoc_spearman(x10, cpus = 0), 'cpus')
  expect_error(assoc_spearman(x10, seed = 'a'), 'seed')
  expect_error(assoc_spearman(x10, clust = 'bogus'), 'clust')
  expect_error(assoc_spearman(matrix(letters[1:9], 3, 3)), '`counts`')


  #--------------------------------------------------
  # feature_assoc() and the registry.
  #--------------------------------------------------
  expect_identical(feature_assoc(x10, 'assoc_spearman'), assoc_spearman(x10))
  expect_identical(no_mieco(feature_assoc(x10, 'spearman', seed = 2L)), no_mieco(assoc_spearman(x10)))
  expect_identical(feature_assoc(x10, 'pearson', pseudocount = 1), assoc_pearson(x10, pseudocount = 1))
  expect_identical(match_feature_assoc('rcorr')$id, 'assoc_spearman')
  expect_identical(match_feature_assoc('Hmisc')$id, 'assoc_spearman')
  expect_identical(match_feature_assoc('Pearson')$id, 'assoc_pearson')
  expect_identical(match_feature_assoc('SECOM (Spearman)')$id, 'secom_spearman')
  info <- match_feature_assoc('assoc_spearman')
  expect_identical(info$kind, 'similarity')
  expect_true(info$fisher_z && match_feature_assoc('assoc_pearson')$fisher_z)
  expect_false(info$sparse || info$strict)
  expect_true(info$seed)
  la <- list_feature_assocs()
  expect_identical(la$tier[la$id == 'assoc_spearman'], 'standard')
  expect_identical(la$tier[la$id == 'assoc_pearson'], 'specialist')
  expect_identical(la$input[la$id %in% c('assoc_spearman', 'assoc_pearson')], c('proportions', 'proportions'))
  # No other registry has the new names, except that 'spearman' and
  # 'pearson' are also alpha_cor()'s aliases in ALPHA_TESTS (the user's
  # decision, 2026-12-08: each wrapper looks in its own registry).
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'DA_TESTS', 'ALPHA_TESTS'))
    expect_identical(
      grep('^(spearman|pearson|rcorr|hmisc|assocspearman|assocpearson|spearmancorrelation|pearsoncorrelation)$',
           names(exact_names(reg)), value = TRUE),
      if (reg == 'ALPHA_TESTS') c('spearman', 'pearson') else character(0), info = reg )
  expect_identical(match_alpha_test('spearman')$id, 'alpha_cor')

  # The methods text names the method and its reference.
  mt <- methods_text(rs)
  expect_true(any(grepl('Spearman', mt)))

#})
