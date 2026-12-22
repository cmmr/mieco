# (Validation tier. The build tier's tests/full/build/test-normalization_factors.r has the rest.)

#test_that("normalization factors", {

  # size_factors() and the norms 'css', 'tmm', 'rle', 'rle_poscounts' and
  # 'gmpr'. Fixtures: data-raw/expected/normalization_factors.r
  # (metagenomeSeq 1.43.0, edgeR 4.0.16, DESeq2 1.42.1, GUniFrac 1.9, and
  # PyDESeq2 0.7.0). The fixture tables have features in rows, as the
  # references; mieco gets them transposed (samples in rows).

  fx <- readRDS(file.path('..', 'expected', 'normalization_factors.rds'))

  # Equal within `tol`, relative (absolute for zeros).
  same <- function (a, b, tol = 1e-12) {
    a <- as.vector(a); b <- as.vector(b)
    length(a) == length(b) && !anyNA(a) && !anyNA(b) &&
      isTRUE(all(abs(a - b) <= tol * abs(b) + (b == 0) * tol))
  }
  gm1 <- function (v) v / exp(mean(log(v)))



  # The references, every fixture table. ====

  for (tab in names(fx$tables)) {
    x   <- fx$tables[[tab]]
    tx  <- t(x)
    ref <- fx$ref[[tab]]
    inf <- function (what) paste(tab, what)

    # CSS (cumNormStatFast()): the percentile exactly. metagenomeSeq's
    # factors for values below about 1e-15 are negative: an error here.
    if (!is.null(ref[["css_p"]]) && any(ref[["css_nf"]] <= 0))
      expect_error(size_factors(tx, 'css'), 'too small for CSS', info = inf('css'))
    else if (!is.null(ref[["css_p"]])) {
      s <- size_factors(tx, 'css', cpus = 1)
      expect_identical(attr(s, 'quantile'), unname(ref[["css_p"]]), info = inf('css p'))
      expect_true(same(attr(s, 'norm_factors'), ref[["css_nf"]]), info = inf('css nf'))
      expect_true(same(s, ref[["css_nf"]] / 1000), info = inf('css sf'))
      expect_true(same(normalize(tx, 'css', cpus = 1), t(ref[["css_table"]])), info = inf('css table'))
    }

    # CSS with cumNormStat()'s percentile (maaslin2()'s hook).
    if (!is.null(ref[["css_stat_p"]]) && all(ref[["css_stat_nf"]] > 0)) {
      s <- css_size_factors_stat(tx, cpus = 1)
      expect_identical(attr(s, 'quantile'), unname(ref[["css_stat_p"]]), info = inf('css stat p'))
      expect_true(same(attr(s, 'norm_factors'), ref[["css_stat_nf"]]), info = inf('css stat nf'))
    }

    # TMM
    s <- size_factors(tx, 'tmm', cpus = 1)
    expect_true(same(attr(s, 'norm_factors'), ref[["tmm_f"]]), info = inf('tmm f'))
    expect_true(same(s * 1e6, colSums(x) * ref[["tmm_f"]]), info = inf('tmm libsize'))
    # colSums() sums in long double, as size_factors() does; R built without
    # one (R-hub's nold) can differ in the last bit on fractional counts.
    if (isTRUE(capabilities('long.double')))
      expect_identical(unname(attr(s, 'lib_size')), as.vector(colSums(x)) + 0, info = inf('tmm N'))
    else
      expect_equal(unname(attr(s, 'lib_size')), as.vector(colSums(x)), tolerance = 1e-15, info = inf('tmm N'))
    expect_true(same(normalize(tx, 'tmm', cpus = 1), t(ref[["tmm_cpm"]])), info = inf('tmm cpm'))

    # RLE
    if (!is.null(ref[["rle"]])) {
      expect_true(same(size_factors(tx, 'rle', cpus = 1), ref[["rle"]]), info = inf('rle'))
      if (!is.null(ref[["rle_table"]])) {
        expect_true(same(ref[["rle_dds"]], ref[["rle"]]), info = inf('rle dds'))
        expect_true(same(normalize(tx, 'rle', cpus = 1), t(ref[["rle_table"]])), info = inf('rle table'))
      }
    }
    else if (all(colSums(x) > 0))
      expect_error(size_factors(tx, 'rle'), 'No feature is non-zero in every sample', info = inf('rle'))

    # RLE, poscounts: as estimateSizeFactors(dds); the matrix function
    # doesn't scale to a geometric mean of 1.
    if (!is.null(ref[["rle_pos"]])) {
      expect_true(same(size_factors(tx, 'rle_poscounts', cpus = 1), ref[["rle_pos"]]), info = inf('pos'))
      expect_true(same(normalize(tx, 'rle_poscounts', cpus = 1), t(ref[["rle_pos_table"]])), info = inf('pos table'))
    }
    if (!is.null(ref[["rle_pos_matrix"]]) && all(colSums(x) > 0))
      expect_true(
        same(size_factors(tx, 'rle_poscounts', cpus = 1), gm1(ref[["rle_pos_matrix"]])),
        info = inf('pos matrix') )

    # GMPR: GMPR() gives NA for a sample with no qualifying pair (mieco:
    # an error) and for a factor of exactly 1 (mieco: 1).
    if (!is.null(ref[["gmpr"]])) {
      g <- ref[["gmpr"]]
      s <- tryCatch(size_factors(tx, 'gmpr', cpus = 1), error = function (e) e)
      if (inherits(s, 'error')) {
        expect_true(grepl('shares fewer than 4 features', conditionMessage(s)), info = inf('gmpr'))
        expect_true(anyNA(g), info = inf('gmpr'))
      }
      else {
        ok <- !is.na(g)
        expect_true(same(s[ok], g[ok]), info = inf('gmpr'))
        expect_true(all(s[!ok] == 1), info = inf('gmpr NA'))
        expect_true(same(normalize(tx, 'gmpr', cpus = 1), tx / s), info = inf('gmpr table'))
      }
    }
  }



  # The result. ====

  set.seed(3)
  x <- matrix(rpois(24 * 30, 6) * rbinom(24 * 30, 1, 0.7), 24, 30,
              dimnames = list(paste0('S', 1:24), paste0('F', 1:30)))
  x[, 1:3] <- x[, 1:3] + 1L   # features positive everywhere (RLE)
  meta <- data.frame(row.names = rownames(x), grp = rep(c('a', 'b', 'c'), 8),
                     v = seq(0, 1, length.out = 24), w = sin(1:24))
  norms <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(css_size_factors_stat(Matrix::Matrix(x, sparse = TRUE)), css_size_factors_stat(x))

  # The same for any number of threads (run_parallel() threads from 100
  # tasks: 150 samples).
  set.seed(4)
  big <- matrix(rpois(150 * 120, 4) * rbinom(150 * 120, 1, 0.5), 150, 120)
  big[, 1:2] <- big[, 1:2] + 1L
  for (nm in norms) {
    s1 <- size_factors(big, nm, cpus = 1)
    z1 <- normalize(big, nm, cpus = 1)
    for (cp in c(2L, 4L)) {
      expect_identical(size_factors(big, nm, cpus = cp), s1, info = nm)
      expect_identical(normalize(big, nm, cpus = cp), z1, info = nm)
    }
  }



  # Through every function with `norm`. ====

  for (nm in norms) {
    xn <- normalize(x, nm)
    expect_equal(no_mieco(bray(x, norm = nm)), no_mieco(bray(xn)), info = nm)
    expect_equal(no_mieco(euclidean(x, norm = nm, pairs = 1:5)), no_mieco(euclidean(xn, pairs = 1:5)), info = nm)
    expect_equal(no_mieco(pca(x, norm = nm, n_axes = 2)), no_mieco(pca(xn, n_axes = 2)),
                 check.attributes = FALSE, info = nm)
    expect_identical(attr(pca(x, norm = nm, n_axes = 2), 'norm'), nm)
    expect_equal(no_mieco(rda(x, data = meta, formula = ~ v, norm = nm)), no_mieco(rda(xn, data = meta, formula = ~ v)),
                 check.attributes = FALSE, info = nm)
    x12 <- x[, 1:12]
    n12 <- normalize(x12, nm)
    expect_equal(no_mieco(lda(x12, 'grp', meta, norm = nm)), no_mieco(lda(n12, 'grp', meta)),
                 check.attributes = FALSE, info = nm)
    expect_equal(no_mieco(plsda(x, 'grp', meta, norm = nm)), no_mieco(plsda(xn, 'grp', meta)),
                 check.attributes = FALSE, info = nm)
    expect_equal(no_mieco(oplsda(x, rep(c('a', 'b'), 12), norm = nm)),
                 no_mieco(oplsda(xn, rep(c('a', 'b'), 12))), check.attributes = FALSE, info = nm)
    expect_equal(simper(x, 'grp', meta, norm = nm, permutations = 0)$table,
                 simper(xn, 'grp', meta, permutations = 0)$table, info = nm)
    expect_equal(varpart(x, ~ v, ~ w, data = meta, norm = nm)$fractions,
                 varpart(xn, ~ v, ~ w, data = meta)$fractions, info = nm)
    expect_equal(no_mieco(bray_balanced(x, norm = nm)), no_mieco(bray_balanced(xn)), info = nm)
    expect_equal(da_wilcoxon(x, 'grp', meta, norm = nm)$p_value,
                 da_wilcoxon(xn, 'grp', meta, norm = 'none')$p_value, info = nm)
    expect_identical(attr(da_wilcoxon(x, 'grp', meta, norm = nm), 'norm'), nm)
    expect_equal(cross_assoc(x12, meta[, c('v', 'w')], norm = nm)$estimate,
                 cross_assoc(n12, meta[, c('v', 'w')], norm = 'none')$estimate, info = nm)
  }

#})
