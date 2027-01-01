#test_that("smoke", {

  # The CRAN suite: the only tests in the package tarball, so the only ones
  # CRAN runs (see tests/tinytest.r). Every exported function runs on small
  # inputs and returns results of the right shape, class and attributes,
  # with finite values. Nothing here compares numbers with stored results or
  # with references computed by R (whose BLAS/LAPACK and math library vary
  # between machines); those tests are in the full suite, tests/full/, which
  # runs from a source checkout and on GitHub CI.

  cpus <- 2L

  set.seed(1)
  counts <- matrix(rpois(20 * 12, 5) + 1L, 20, 12,
    dimnames = list(paste0('S', 1:20), paste0('F', 1:12)) )
  meta <- data.frame(
    row.names = rownames(counts),
    grp       = rep(c('a', 'b'), each = 10),
    x         = seq(0, 1, length.out = 20),
    stringsAsFactors = FALSE )   # R < 4.0 makes factors
  dm <- bray(counts, cpus = cpus)

  # Draws `x` with plot_<type>(), which `x` lists among its plots, and
  # gives it back invisibly.
  drawn_by <- function (type, x, ...) {
    v <- withVisible(get(paste0('plot_', type))(x, ...))
    type %in% attr(x, '.mieco')$plots && identical(v$value, x) && !v$visible
  }



  # mieco results. ====

  # The class mieco ahead of the base class, and the `.mieco` list (?mieco).
  expect_true(is_mieco(dm) && is_mieco(dm, 'dist') && !is_mieco(dm, 'ord'))
  expect_false(is_mieco(counts) || is_mieco(meta, 'dist'))
  expect_identical(class(dm), c('mieco', 'dist'))
  expect_identical(attr(dm, '.mieco')$fn, 'bray')
  expect_identical(attr(dm, '.mieco')$kind, 'dist')
  expect_identical(attr(dm, '.mieco')$plots, 'heatmap')
  expect_true(is.list(attr(dm, '.mieco')$history))
  expect_false(any(grepl('.mieco', capture.output(print(dm)), fixed = TRUE)))

  # The wrappers, their methods and their results' kinds.
  w <- list_wrappers()
  expect_true(is.data.frame(w) && all(c('wrapper', 'result') %in% names(w)))
  expect_true(is_mieco(dm, w$result[w$wrapper == 'beta_div']))
  expect_true(is.data.frame(list_methods('dist_ord')) && 'pcoa' %in% list_methods('dist_ord')$id)



  # Diversity metrics. ====

  # Each metric by its own function (alpha_div() and beta_div() run them
  # by name).
  for (m in list_metrics('alpha', 'id')) {
    a <- if (m %in% list_metrics('alpha', 'id', phylo = TRUE)) get(m)(mieco::ex_counts, tree = mieco::ex_tree, cpus = cpus) else get(m)(counts, cpus = cpus)
    expect_true(is.numeric(a) && length(a) > 0 && all(is.finite(a)), info = m)
    expect_true(is_mieco(a, 'alpha'), info = m)
  }
  a <- alpha_div(counts, 'shannon', cpus = cpus)
  expect_true(is_mieco(a, 'alpha') && identical(names(a), rownames(counts)))
  expect_identical(attr(a, '.mieco')$fn, 'shannon')
  expect_true(is_mieco(alpha_div(mieco::ex_counts, 'faith', tree = mieco::ex_tree, cpus = cpus), 'alpha'))

  # The alpha metrics ported from scikit-bio.
  expect_true(all(is.finite(dominance(counts, cpus = cpus))))
  expect_true(all(is.finite(gini(counts, cpus = cpus))))
  expect_true(all(is.finite(goods_coverage(counts, cpus = cpus))))
  expect_true(all(is.finite(heip(counts, cpus = cpus))))
  expect_true(all(is.finite(hill(counts, q = 1, cpus = cpus))))
  expect_true(all(is.finite(mcintosh_evenness(counts, cpus = cpus))))
  expect_true(all(is.finite(pielou(counts, cpus = cpus))))
  expect_true(all(is.finite(renyi(counts, q = Inf, cpus = cpus))))
  expect_true(all(is.finite(simpson_evenness(counts, cpus = cpus))))
  expect_true(all(is.finite(strong(counts, cpus = cpus))))
  expect_true(all(is.finite(tsallis(counts, q = 0.5, cpus = cpus))))

  for (m in list_metrics('beta', 'id')) {
    b <- if (m %in% list_metrics('beta', 'id', phylo = TRUE))
      get(m)(mieco::ex_counts, tree = mieco::ex_tree) else get(m)(counts, cpus = cpus)
    expect_inherits(b, 'dist', info = m)
    expect_true(is_mieco(b, 'dist'), info = m)
    expect_true(all(is.finite(b)), info = m)  # morisita can be < 0
  }
  b <- beta_div(counts, 'bray', cpus = cpus)
  expect_true(is_mieco(b, 'dist') && identical(class(b), c('mieco', 'dist')) && attr(b, 'Size') == 20L)
  expect_identical(attr(b, '.mieco')$fn, 'bray')
  expect_true(is_mieco(beta_div(mieco::ex_counts, 'unweighted_unifrac', tree = mieco::ex_tree), 'dist'))

  expect_identical(match_metric('bray')$id, 'bray')

  # The vegdist() metrics.
  for (f in c('kulczynski', 'mountford', 'raup_crick', 'binomial_deviance', 'chao_jaccard',
              'cao', 'alt_gower', 'chisq_distance', 'mahalanobis_distance')) {
    d <- do.call(f, list(counts, cpus = cpus))
    expect_true(is_mieco(d, 'dist') && length(d) == 190L && all(is.finite(d)), info = f)
  }
  expect_true(all(is.finite(normalize(counts, 'chisq'))))

  # Partition of beta diversity.
  bpt <- beta_partition(counts, 'bray', cpus = cpus)
  expect_true(is_mieco(bpt, 'beta_partition'))
  expect_true(all(vapply(bpt, function (d) inherits(d, 'dist') && all(is.finite(d)), TRUE)))
  bpm <- beta_partition_multi(counts, 'sorensen', n_sites = 5, n_draws = 20, cpus = cpus)
  expect_true(is_mieco(bpm, 'beta_partition_multi'))
  expect_true(all(is.finite(bpm$value)) && identical(dim(bpm$draws), c(20L, 3L)))

  r <- rarefy(counts, depth = 40, cpus = cpus)
  expect_equal(unname(rowSums(r)), rep(40, 20))
  r <- rarefy(counts, depth = 31:50, cpus = cpus)
  expect_equal(unname(rowSums(r)), 31:50)

  # Features summed into groups.
  r <- count_rollup(counts, rep(c('b', 'a', NA), 4), cpus = cpus)
  expect_true(is.matrix(r) && identical(colnames(r), c('a', 'b', 'Unassigned')))
  expect_equal(rowSums(r), rowSums(counts))

  # Features filtered by abundance and prevalence.
  r <- filter_features(counts, detection = 0.1, prevalence = 3, other = TRUE, cpus = cpus)
  expect_true(is.matrix(r) && nrow(r) == 20L && colnames(r)[ncol(r)] == 'Other')
  expect_equal(rowSums(r), rowSums(counts))
  expect_true(is.logical(filter_features(counts, prevalence = 0.5, value = 'logical', cpus = cpus)))
  expect_true(is.matrix(filter_features(counts, total = 0.01, prevalence = 2, cpus = cpus)))

  # Diversity over repeated rarefactions.
  z <- beta_div_rarefied(counts, 'bray', depth = 40, times = 3, cpus = cpus)
  expect_true(is_mieco(z, 'dist') && attr(z, 'Size') == 20L && all(is.finite(z)))
  z <- alpha_div_rarefied(counts, 'shannon', depth = 40, times = 3, cpus = cpus)
  expect_true(is.numeric(z) && length(z) == 20L && all(is.finite(z)))
  z <- alpha_div_rarefied(counts, 'hill', q = 1, depth = 40, times = 3, cpus = cpus)
  expect_true(is.numeric(z) && length(z) == 20L && all(is.finite(z)))

  # Rarefaction curves, and rarefying to equal coverage.
  z <- rarefaction_curve(counts, c('observed', 'shannon'), n_depths = 5, times = 2, cpus = cpus)
  expect_true(is_mieco(z, 'rarefaction_curve') && all(is.finite(as.matrix(z[, 3:6]))))
  r <- rarefy(counts, coverage = 0.9, cpus = cpus)
  expect_true(is.matrix(r) && ncol(r) == 12L && all(rowSums(r) <= rowSums(counts)[rownames(r)]))

  # Interpolated and extrapolated Hill numbers.
  z <- hill_extrapolation(counts, n_depths = 6, n_bootstraps = 2, cpus = cpus)
  expect_true(is_mieco(z, 'hill_extrapolation') && all(is.finite(z$size$estimate)) && nrow(z$asymptotic) == 60L)
  z <- hill_standardize(counts, n_bootstraps = 2, cpus = cpus)
  expect_true(is.matrix(z) && identical(dim(z), c(20L, 3L)) && all(is.finite(z)) && is.matrix(attr(z, 'lower')))
  z <- hill_extrapolation(counts, incidence = TRUE, groups = 'grp', data = meta, n_depths = 6, n_bootstraps = 2, cpus = cpus)
  expect_true(is_mieco(z, 'hill_extrapolation') && nrow(z$info) == 2L && nrow(z$asymptotic) == 6L)
  z <- hill_standardize(counts, incidence = TRUE, groups = 'grp', data = meta, n_bootstraps = 2, cpus = cpus)
  expect_true(is.matrix(z) && identical(dim(z), c(2L, 3L)))

  # Species accumulation and pool estimates.
  z <- species_accumulation(counts, 'random', permutations = 9, cpus = cpus)
  expect_true(is_mieco(z, 'species_accumulation') && nrow(z) == 20L && all(is.finite(z$richness)))
  z <- species_pool(counts, groups = 'grp', data = meta, cpus = cpus)
  expect_true(is_mieco(z, 'species_pool') && nrow(z) == 2L && all(is.finite(z$chao2)))
  z <- species_pool_accumulation(counts, permutations = 9, cpus = cpus)
  expect_true(is_mieco(z, 'species_pool_accumulation') && nrow(z) == 6L * 18L && all(is.finite(z$mean)))

  # Absolute abundance.
  load <- seq(1, 2, length.out = 20) * 1e9
  z <- qmp_scale(counts, load, cpus = cpus)
  expect_identical(dim(z), dim(counts))
  expect_true(all(is.finite(z)) && all(z >= 0))
  z <- qmp_rarefy(counts, load, cpus = cpus)
  expect_identical(dim(z), dim(counts))
  expect_true(all(is.finite(z)) && all(z >= 0))
  expect_identical(length(attr(z, 'target')), 20L)
  expect_identical(length(attr(z, 'sampling_depth')), 20L)

  for (nm in c('percent', 'chord', 'binary', 'clr', 'rclr', 'css', 'gmpr')) {
    z <- normalize(counts, nm, cpus = cpus)
    expect_identical(dim(z), dim(counts), info = nm)
    expect_true(all(is.finite(as.matrix(z))), info = nm)
  }

  # Size factors.
  for (nm in c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')) {
    sf <- size_factors(counts, nm, cpus = cpus)
    expect_true(is.numeric(sf) && length(sf) == 20L && all(is.finite(sf) & sf > 0), info = nm)
    expect_identical(names(sf), rownames(counts), info = nm)
  }
  d <- bray(counts, norm = 'tmm', cpus = cpus)
  expect_true(is_mieco(d, 'dist') && length(d) == 190L && all(is.finite(d)))

  # Log-ratio transforms.
  z <- alr(counts, denominator = 'F1', cpus = cpus)
  expect_identical(dim(z), c(20L, 11L))
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'alr'))
  sbp <- t(vapply(1:11, function (j) c(rep(0, j - 1), 1, rep(-1, 12 - j)), numeric(12)))
  for (b in list(NULL, sbp)) {
    z <- ilr(counts, basis = b, cpus = cpus)
    expect_identical(dim(z), c(20L, 11L))
    expect_true(all(is.finite(z)) && identical(dim(attr(z, 'basis')), c(11L, 12L)))
  }
  z <- philr(mieco::ex_counts, mieco::ex_tree, pseudocount = 1,
             part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt', cpus = cpus)
  expect_identical(dim(z), c(4L, 5L))
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'philr'))
  z <- philr_distance(mieco::ex_counts, mieco::ex_tree, pseudocount = 1, cpus = cpus)
  expect_true(inherits(z, 'dist') && attr(z, 'Size') == 4L && all(is.finite(z)))

  # Log ratios.
  z <- log_ratio(counts, c('F1', 'F2'), 3:5)
  expect_true(is.numeric(z) && length(z) == 20 && all(is.finite(z)))
  expect_identical(names(z), rownames(counts))
  z <- balance(counts, c('F1', 'F2'), 3:5)
  expect_true(is.numeric(z) && length(z) == 20 && all(is.finite(z)))
  expect_identical(attr(z, 'method'), 'balance')
  expect_true(is_mieco(z, 'log_ratio') && !is_mieco(z[1:2]))
  z <- log_ratio_features(pca(counts, cpus = cpus), n = 2)
  expect_true(is.character(z$numerator) && length(z$numerator) == 2 && length(z$denominator) == 2)

  # Proportionality.
  for (f in c('vlr', 'rho_p', 'phi_s')) {
    z <- get(f)(counts, cpus = cpus)
    expect_true(inherits(z, 'dist') && attr(z, 'Size') == 12L && length(z) == 66L, info = f)
    expect_true(all(is.finite(z)) && identical(attr(z, 'method'), f), info = f)
    expect_identical(attr(z, 'Labels'), colnames(counts), info = f)
  }
  z <- rho_p(counts, denominator = 'F1', cpus = cpus)
  expect_true(attr(z, 'Size') == 11L && all(is.finite(z)) && all(abs(z) <= 1))

  # Compositional diagnostics.
  z <- variation_array(counts, cpus = cpus)
  expect_true(is_mieco(z, 'variation_array') && identical(dim(z), c(12L, 12L)) &&
              all(is.finite(z[upper.tri(z)])) && all(is.na(diag(z))) &&
              abs(sum(attr(z, 'clr_var')) - attr(z, 'total_var')) < 1e-10)
  z <- zero_pattern(counts - 1L)
  expect_true(is_mieco(z, 'zero_pattern') && length(z) == 20L &&
              sum(attr(z, 'n_samples')) == 20L && ncol(attr(z, 'patterns')) == 12L)

  # Associations between two tables.
  z <- cross_assoc(counts[1:10, 1:5], data.frame(a = 1:10, b = (1:10)^2, c = c(5:1, 1:5)), cpus = cpus)
  expect_true(is_mieco(z, 'cross_assoc') && nrow(z) == 15L && all(abs(z$association) <= 1) && all(z$p_value >= 0 & z$p_value <= 1))
  z <- halla(counts[, 1:5], counts[, 6:10] + counts[, 1:5], cpus = cpus)
  expect_true(is_mieco(z, 'halla') && nrow(attr(z, 'associations')) == 25L && all(z$n_x >= 1L & z$n_y >= 1L) &&
              all(z$fraction_significant >= 0.8) && all(z$best_q >= 0 & z$best_q <= 0.05))

  # Contaminant identification.
  dc_conc <- exp(seq(0, 3, length.out = 20))
  dc_neg  <- rep(c(FALSE, TRUE), c(16, 4))
  dc <- decontam(counts, dc_conc, dc_neg, cpus = cpus)
  expect_true(is_mieco(dc, 'decontam') && nrow(dc) == 12L && is.logical(dc$contaminant))
  expect_true(all(dc$p >= 0 & dc$p <= 1) && identical(attr(dc, 'test'), 'combined'))
  z <- decontam_not(counts, dc_neg, cpus = cpus)
  expect_true(is_mieco(z, 'decontam_not') && nrow(z) == 12L && is.logical(z$not_contaminant))

  # Sloan's neutral community model: a sparse table of equal depths (the
  # last feature tops each sample up), with no random numbers.
  nc <- outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L + j %/% 3L)
  nc[outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L) < (30:1) %/% 3L] <- 0L
  nc[, 30] <- nc[, 30] + (max(rowSums(nc)) - rowSums(nc)) + 5L
  dimnames(nc) <- list(rownames(counts), paste0('F', 1:30))
  nmod <- neutral_model(nc, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(nmod, 'neutral_model') && nrow(nmod) == 60L && is.factor(nmod$partition))
  expect_true(all(is.finite(attr(nmod, 'm'))) && all(attr(nmod, 'm') > 0) && identical(names(attr(nmod, 'm')), c('a', 'b')))

  # Niche breadth, generalists and specialists, community breadth.
  nbr <- niche_breadth(counts, index = c('levins', 'levins_std', 'shannon'), cpus = cpus)
  expect_true(is_mieco(nbr, 'niche_breadth') && nrow(nbr) == 12L && all(is.finite(nbr$levins_std)))
  nbt <- niche_breadth_test(counts, groups = 'grp', data = meta, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(nbt, 'niche_breadth_test') && nrow(nbt) == 12L && is.factor(nbt$class))
  nbc <- niche_breadth_community(counts, cpus = cpus)
  expect_true(is.numeric(nbc) && length(nbc) == 20L && all(is.finite(nbc)))

  # Nestedness.
  nod <- nodf(counts)
  expect_true(is_mieco(nod, 'nodf') && length(nod) == 3L && all(is.finite(nod)))
  wnod <- weighted_nodf(counts)
  expect_true(is_mieco(wnod, 'nodf') && length(wnod) == 3L && all(is.finite(wnod)))
  ndt <- nodf_test(mieco::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(ndt, 'nodf_test') && ndt$n_perm == 9L && ndt$p_value > 0 && ndt$p_value <= 1)

  # The core microbiome.
  cf <- core_features(counts, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(cf, 'core_features') && nrow(cf) == 24L && is.logical(cf$core))
  cf1 <- core_features(mieco::ex_counts, cpus = cpus)
  expect_true(is_mieco(cf1, 'core_features') && nrow(cf1) == 6L && is.matrix(attr(cf1, 'core_sizes')))
  ca <- core_abundance(counts, detection = 0.05, cpus = cpus)
  expect_true(is.numeric(ca) && length(ca) == 20L && all(ca >= 0 & ca <= 1 + 1e-12))

  # Abundant and rare taxa.
  acl <- abundance_classes(counts, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(acl, 'abundance_classes') && nrow(acl) == 24L && is.factor(acl$class))

  # The abundance-occupancy core.
  cocc <- suppressWarnings(core_occupancy(counts, 'grp', meta, cpus = cpus))
  expect_true(is_mieco(cocc, 'core_occupancy') && nrow(cocc) == ncol(counts) && is.logical(cocc$core) && any(cocc$core))
  expect_true(is.data.frame(attr(cocc, 'curve')) && all(is.finite(attr(cocc, 'curve')$mean_bc)))

  # Shared features of groups.
  sf <- shared_features(mieco::ex_counts, c('oral', 'oral', 'skin', 'gut'), cpus = cpus)
  expect_true(is_mieco(sf, 'shared_features') && nrow(sf) == 3L && sum(sf$n_features) == 6L)
  sf5 <- shared_features(counts, rep(c('a', 'b', 'c', 'd', 'e'), 4), cpus = cpus)
  expect_true(is_mieco(sf5, 'shared_features') && is.matrix(attr(sf5, 'patterns')))

  # Phylogenetic structure: MPD, MNTD, NRI, NTI.
  for (f in list(mpd, mntd, weighted_mpd, weighted_mntd)) {
    v <- f(mieco::ex_counts, mieco::ex_tree, cpus = cpus)
    expect_true(is.numeric(v) && length(v) == 4L && all(is.finite(v)) && all(v > 0))
  }
  expect_true(is.numeric(v <- hill_phylo(mieco::ex_counts, mieco::ex_tree, q = 1, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  expect_true(is.numeric(v <- shannon_phylo(mieco::ex_counts, mieco::ex_tree, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  expect_true(is.numeric(v <- bwpd(mieco::ex_counts, mieco::ex_tree, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  nri <- mpd_ses(mieco::ex_counts, mieco::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(nri, 'mpd_ses') && nrow(nri) == 4L && all(is.finite(nri$obs)) && all(nri$p_value > 0 & nri$p_value <= 1))
  nti <- mntd_ses(mieco::ex_counts, mieco::ex_tree, weighted = TRUE, null_model = 'independent_swap', n_draws = 9L, n_swaps = 50L, cpus = cpus)
  expect_true(is_mieco(nti, 'mntd_ses') && nrow(nti) == 4L && all(is.finite(nti$obs)) && identical(attr(nti, 'n_swaps'), 50L))
  nre <- mpd_ses(mieco::ex_counts, mieco::ex_tree, null_model = 'exact')
  expect_true(all(is.finite(nre$null_mean)) && all(nre$null_sd >= 0) && all(is.na(nre$p_value)))

  # Community assembly: beta MPD / MNTD, beta NTI, Raup-Crick, QPEN.
  for (f in list(beta_mpd, beta_mntd, weighted_beta_mpd, weighted_beta_mntd)) {
    v <- f(mieco::ex_counts, mieco::ex_tree, cpus = cpus)
    expect_true(is_mieco(v, 'dist') && length(v) == 6L && all(is.finite(v)) && all(v >= 0))
  }
  bnt <- beta_nti(mieco::ex_counts, mieco::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(bnt, 'dist') && length(bnt) == 6L && all(is.finite(attr(bnt, 'null_mean'))))
  rcb <- raup_crick_bray(mieco::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(rcb, 'dist') && all(rcb >= -1 & rcb <= 1))
  rcn <- raup_crick_null(mieco::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(rcn, 'dist') && all(rcn > 0 & rcn <= 1))
  asm <- assembly_processes(mieco::ex_counts, mieco::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(asm, 'assembly') && nrow(asm) == 6L && is.factor(asm$process))
  nst <- stochasticity_ratio(counts, rep(c('a', 'b'), each = 10), n_draws = 9L, n_bootstraps = 9L, cpus = cpus)
  expect_true(is_mieco(nst, 'stochasticity_ratio') && nrow(nst) == 2L && all(is.finite(nst$mst)))
  icp <- icamp(mieco::ex_counts, mieco::ex_tree, min_bin_size = 2L, n_draws = 9L, cpus = cpus)
  expect_true(is_mieco(icp, 'icamp') && nrow(icp$pairs) == 6L)
  expect_true(all(abs(rowSums(icp$pairs[, 3:7]) - 1) < 1e-9))

  # Longitudinal: 5 subjects at 4 states.
  lm_meta <- data.frame(
    row.names = rownames(counts), subj = rep(sprintf('m%d', 1:5), each = 4),
    day = rep(c(0, 3, 7, 14), 5), grp = rep(c('a', 'b'), each = 10) )
  shan <- shannon(counts)
  fdi <- first_differences(shan, 'subj', 'day', lm_meta)
  expect_true(is_mieco(fdi, 'first_differences') && nrow(fdi) == 15L && all(is.finite(fdi$difference)))
  fdt <- first_distances(dm, 'subj', 'day', lm_meta, baseline = 0)
  expect_true(is_mieco(fdt, 'first_distances') && nrow(fdt) == 15L && all(fdt$distance >= 0))
  sus <- subject_summary(shan, 'subj', 'day', lm_meta, measure = 'auc')
  # (Named for the values' metric, not for the variable holding them.)
  expect_true(is.data.frame(sus) && nrow(sus) == 5L && all(is.finite(sus$shannon)) && identical(names(sus), c('subj', 'n_samples', 'shannon')))
  vol <- volatility(shan, 'subj', 'day', 'grp', lm_meta, n_bootstraps = 50L)
  expect_true(is_mieco(vol, 'volatility') && nrow(vol$means) == 8L && all(is.finite(vol$global)))
  fvo <- feature_volatility(counts, 'subj', 'day', 'grp', lm_meta, n_trees = 10L, n_bootstraps = 50L, cpus = cpus)
  expect_true(is_mieco(fvo, 'feature_volatility') && nrow(fvo$predictions) == 4L &&
              all(is.finite(fvo$features$importance)) && nrow(fvo$means) == 8L * nrow(fvo$features))
  dys <- dysbiosis_score(dm, 'grp', 'a', lm_meta, subjects = 'subj')
  expect_true(is_mieco(dys, 'alpha') && length(dys) == 20L && all(dys >= 0, na.rm = TRUE) && is.logical(attr(dys, 'dysbiotic')))
  cz <- counts; cz[cz < 3] <- 0
  ct <- ctf(cz, 'subj', 'day', lm_meta, cpus = cpus)
  expect_true(is_mieco(ct, 'ord') && nrow(ct) == 5L && all(is.finite(ct)) &&
              nrow(attr(ct, 'trajectories')) == 20L && drawn_by('curve', ct))
  nm <- nmit(counts, 'subj', lm_meta, cpus = cpus)
  expect_true(is_mieco(nm, 'dist') && attr(nm, 'Size') == 5L && all(is.finite(nm)) && all(nm >= 0))

  # Batch correction: MMUPHin, ComBat, ComBat-seq, ConQuR, the wrapper.
  bm <- mmuphin(counts, 'grp', ~ x, meta, cpus = cpus)
  expect_true(is_mieco(bm, 'batch') && identical(dim(bm), dim(counts)) && all(is.finite(bm)))
  expect_true(identical(dimnames(bm), dimnames(counts)) && all(bm == round(bm)) && nrow(attr(bm, 'batch_effects')) == 24L)
  bc <- combat(counts, 'grp', ~ x, meta, norm = 'clr', cpus = cpus)
  expect_true(is_mieco(bc, 'batch') && identical(dim(bc), dim(counts)) && all(is.finite(bc)))
  z <- combat(counts, 'grp', data = meta, norm = 'log', parametric = FALSE, cpus = cpus)
  expect_true(is_mieco(z, 'batch') && all(is.finite(z)) && is.logical(attr(z, 'adjusted')))
  bs <- combat_seq(counts, 'grp', ~ x, meta, cpus = cpus)
  expect_true(is_mieco(bs, 'batch') && identical(dim(bs), dim(counts)) && all(bs == round(bs)))
  z <- combat_seq(counts, 'grp', data = meta, shrink = TRUE, n_shrink_features = 5L, cpus = cpus)
  expect_true(is_mieco(z, 'batch') && nrow(attr(z, 'batch_effects')) == 24L)
  bq <- conqur(counts, 'grp', ~ x, meta, taus = seq(0.1, 0.9, by = 0.1), cpus = cpus)
  expect_true(is_mieco(bq, 'batch') && identical(dim(bq), dim(counts)) && all(bq == round(bq)))
  z <- conqur(counts, 'grp', data = meta, quantile_type = 'composite', logistic_lasso = TRUE, taus = c(0.25, 0.5, 0.75), cpus = cpus)
  expect_true(is_mieco(z, 'batch') && all(z >= 0) && is.logical(attr(z, 'adjusted')))
  z <- conqur_tune(counts, 'grp', data = meta, prevalence = c(0, 1), quantile_type = 'standard', taus = c(0.25, 0.5, 0.75), cpus = cpus)
  expect_true(is_mieco(z, 'batch') && is.data.frame(attr(z, 'strategies')))
  expect_identical(batch_correct(counts, 'combat_seq', 'grp', ~ x, meta, cpus = cpus), bs)
  expect_true(all(c('mmuphin', 'combat', 'combat_seq', 'conqur') %in% list_batch_corrections('id')))
  expect_identical(match_batch_correction('ConQuR')$id, 'conqur')
  pn <- percentile_norm(counts, 'grp', rep(c('h', 'd'), 10), 'h', meta, min_controls = 5L, cpus = cpus)
  expect_true(is_mieco(pn, 'batch') && identical(dimnames(pn), dimnames(counts)) && all(pn >= 0 & pn <= 100))

  # Associations: SparCC.
  z <- sparcc(counts[, 1:10], n_draws = 5L, permutations = 9L, cpus = cpus)
  expect_true(is_mieco(z, 'dist') && attr(z, 'Size') == 10L && length(z) == 45L)
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'sparcc'))
  expect_identical(attr(z, 'Labels'), colnames(counts)[1:10])
  expect_identical(names(attr(z, 'variances')), colnames(counts)[1:10])
  expect_true(length(attr(z, 'p_value')) == 45L && all(attr(z, 'p_value') > 0 & attr(z, 'p_value') <= 1))
  a <- assoc_pairs(z, threshold = 0, alpha = 1)
  expect_true(is_mieco(a, 'assoc_pairs') && nrow(a) == 45L)
  expect_identical(names(a), c('from', 'to', 'association', 'p_value', 'p_adjusted'))
  expect_true(all(a$from %in% colnames(counts)) && all(is.finite(a$association)))

  # Associations: SPIEC-EASI.
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    se <- fn(counts, n_lambdas = 6L, n_subsamples = 4L, cpus = cpus)
    expect_true(is_mieco(se, 'dist') && attr(se, 'Size') == 12L && all(is.finite(se)))
    expect_true(all(abs(se) <= 1) && attr(se, 'lambda_selected') %in% attr(se, 'lambda'))
    expect_identical(attr(se, 'Labels'), colnames(counts))
    expect_true(length(attr(se, 'stability')) == 66L && all(attr(se, 'stability') >= 0 & attr(se, 'stability') <= 1))
    expect_identical(nrow(assoc_pairs(se)), sum(se != 0))
    expect_identical(nrow(assoc_network(se, cpus = cpus)$edges), sum(se != 0))
  }

  # Associations: SECOM (12 features give a warning: the biases need more).
  for (id in c('secom_pearson', 'secom_spearman', 'secom_dcor')) {
    sc <- suppressWarnings(
      if (id == 'secom_dcor') secom_dcor(counts, permutations = 9L, cpus = cpus)
      else feature_assoc(counts, id, n_splits = 2L, cpus = cpus) )
    expect_true(is_mieco(sc, 'dist') && attr(sc, 'Size') == 12L && length(sc) == 66L, info = id)
    expect_true(all(is.finite(sc)) && all(abs(sc) <= 1) && identical(attr(sc, 'method'), id), info = id)
    expect_identical(attr(sc, 'Labels'), colnames(counts), info = id)
    expect_true(length(attr(sc, 'p_value')) == 66L && all(attr(sc, 'p_value') >= 0 & attr(sc, 'p_value') <= 1), info = id)
    expect_true(identical(attr(sc, 'n_pairs'), rep(20L, 66L)) && identical(names(attr(sc, 'bias')), rownames(counts)), info = id)
    expect_true(id == 'secom_dcor' || (is.finite(attr(sc, 'threshold')) && length(attr(sc, 'cv_error')) == 100L), info = id)
  }

  # Associations: plain correlations, with p-values.
  for (fn in list(assoc_spearman, assoc_pearson)) {
    ac <- fn(counts, pseudocount = 1, permutations = 9L, cpus = cpus)
    expect_true(is_mieco(ac, 'dist') && attr(ac, 'Size') == 12L && all(is.finite(ac)) && all(abs(ac) <= 1))
    expect_true(length(attr(ac, 'p_value')) == 66L && all(attr(ac, 'p_value') > 0 & attr(ac, 'p_value') <= 1))
    expect_true(is_mieco(assoc_network(ac, threshold = 0, alpha = 0.5, cpus = cpus), 'network'))
  }

  # Associations by name, and networks.
  expect_identical(feature_assoc(counts, 'rho_p', cpus = cpus), rho_p(counts, cpus = cpus))
  expect_identical(list_feature_assocs('id'), c('vlr', 'rho_p', 'phi_s', 'sparcc', 'spiec_easi_mb', 'spiec_easi_glasso', 'secom_pearson', 'secom_spearman', 'secom_dcor', 'assoc_spearman', 'assoc_pearson'))
  expect_identical(match_feature_assoc('FastSpar')$id, 'sparcc')
  an <- assoc_network(z, threshold = 0.2, cpus = cpus)
  expect_true(is_mieco(an, 'network') && nrow(an$nodes) == 10L)
  expect_identical(an$nodes$feature, colnames(counts)[1:10])
  expect_true(all(is.finite(an$global[c('n_nodes', 'n_edges', 'density', 'modularity')])))
  expect_true(all(is.finite(as.matrix(an$nodes[2:5]))) && is.logical(an$nodes$hub))
  expect_true(is.factor(an$nodes$role) && is.numeric(an$nodes$within_module) && is.numeric(an$nodes$participation))
  expect_true(is.finite(an$global[['natural_connectivity']]))
  rm <- suppressWarnings(assoc_rmt(assoc_spearman(counts, cpus = cpus), thresholds = c(0.1, 0.2), cpus = cpus))
  expect_true(is_mieco(rm, 'assoc_rmt') && nrow(rm) == 2L && all(rm$n_nodes <= 12L))
  rn <- assoc_network_random(an, n_random = 5L, n_swaps = 2L, cpus = cpus)
  expect_true(is_mieco(rn, 'network_random') && nrow(rn) == 4L && all(rn$p_value > 0 & rn$p_value <= 1))
  av <- assoc_network_vulnerability(an, cpus = cpus)
  expect_true(is_mieco(av, 'network_vulnerability') && nrow(av) == 10L)
  expect_identical(names(av), c('feature', 'vulnerability'))
  ar <- assoc_network_robustness(an, counts, fractions = c(0.2, 0.5), n_draws = 5L, cpus = cpus)
  expect_true(is_mieco(ar, 'network_robustness') && nrow(ar) == 2L)
  expect_true(all(ar$surviving >= 0 & ar$surviving <= 1) && is.finite(attr(ar, 'robustness')))
  ah <- assoc_cohesion(counts, n_draws = 5L, cpus = cpus)
  expect_true(is_mieco(ah, 'cohesion') && nrow(ah) == 20L)
  expect_identical(names(ah), c('sample', 'positive', 'negative'))
  expect_true(all(ah$positive >= 0) && all(ah$negative <= 0))
  z2 <- sparcc(counts[, 1:10], n_draws = 5L, seed = 1L, cpus = cpus)
  ac <- assoc_network_compare(an, assoc_network(z2, threshold = 0.2), permutations = 9L, cpus = cpus)
  expect_true(is_mieco(ac, 'network_compare') && nrow(ac$jaccard) == 5L)
  expect_true(nrow(ac$nodes) == 40L && all(ac$jaccard$p_less >= 0 & ac$jaccard$p_less <= 1))
  ad <- assoc_network_diff(z, z2)
  expect_true(is_mieco(ad, 'network_diff') && nrow(ad) == 45L)
  expect_true(is.logical(ad$reject) && all(ad$p_value[!is.na(ad$p_value)] <= 1))

  # Differential abundance.
  z <- ancom(counts, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(z, 'ancom') && nrow(z) == 12L)
  expect_identical(z$feature, colnames(counts))
  expect_true(is.integer(z$W) && all(z$W >= 0L & z$W <= 11L) && is.logical(z$reject))
  z <- ancom(counts, meta$grp, sig_test = 'kruskal', p_adjust = 'BH', cpus = cpus)
  expect_true(nrow(z) == 12L && !anyNA(z$reject))
  z <- dirmult_ttest(counts, 'grp', meta, n_draws = 8L, cpus = cpus)
  expect_true(is_mieco(z, 'dirmult_ttest') && nrow(z) == 12L)
  expect_identical(z$feature, colnames(counts))
  expect_true(all(is.finite(as.matrix(z[, 2:7]))) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(all(z$ci_lower <= z$log2_fc & z$log2_fc <= z$ci_upper))
  z <- dirmult_lm(counts, ~ grp + x, meta, n_draws = 8L, cpus = cpus)
  expect_true(is_mieco(z, 'dirmult_lm') && nrow(z) == 36L && all(is.finite(z$estimate)) && !anyNA(z$reject))
  z <- ancombc(counts, ~ grp + x, meta, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc') && nrow(z) == 36L)
  expect_identical(z$feature, rep(colnames(counts), each = 3L))
  expect_identical(unique(z$covariate), c('(Intercept)', 'grpb', 'x'))
  expect_true(all(is.finite(as.matrix(z[, 3:7]))) && is.logical(z$reject) && !anyNA(z$reject))

  # Source tracking.
  st <- sourcetracker(counts, ifelse(meta$x < 0.8, meta$grp, NA), depth = 20L, n_restarts = 1L, n_burnin = 5L, cpus = cpus)
  expect_true(is_mieco(st, 'source') && identical(dim(st), c(4L, 3L)) && all(is.finite(st)))
  expect_true(all(abs(rowSums(st) - 1) < 1e-12) && identical(colnames(st), c('a', 'b', 'Unknown')))
  fe <- feast(counts, ifelse(meta$x < 0.8, meta$grp, NA), environments = TRUE, cpus = cpus)
  expect_true(is_mieco(fe, 'source') && identical(dim(fe), c(4L, 3L)) && all(is.finite(fe)) && all(abs(rowSums(fe) - 1) < 1e-12))
  cz <- counts; cz[cz < 3] <- 0L
  z <- ancombc2(cz, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc') && nrow(z) == 24L && identical(attr(z, 'method'), 'ancombc2'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  expect_true(length(attr(z, 'sample_fractions')) == 20L && all(is.finite(attr(z, 'sample_fractions'))))
  gs <- t(rowsum(t(counts), rep(c('g1', 'g2', 'g3', 'g4'), 3)))
  z <- ancombc2(gs, 'grp', meta, bias_counts = counts, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc') && nrow(z) == 8L && all(z$p_value >= 0 & z$p_value <= 1))
  expect_identical(attr(z, 'sample_fractions'), attr(ancombc2(counts, 'grp', meta, sensitivity = FALSE, cpus = cpus), 'sample_fractions'))
  meta$g3 <- rep(c('a', 'b', 'c', 'd'), 5)
  fit <- ancombc2(counts, ~ g3 + x, meta, term = 'g3', cpus = cpus)
  z <- ancombc2(counts, ~ g3 + x, meta, term = 'g3', sensitivity = c(0.5, 1), cpus = cpus)
  expect_true(is.logical(z$passed_ss) && identical(z$reject_robust, z$reject & z$passed_ss))
  z <- ancombc_global(fit, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc_global') && nrow(z) == 12L && all(z$p_value >= 0 & z$p_value <= 1))
  z <- ancombc_pairwise(fit, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc_pairwise') && nrow(z) == 72L && !anyNA(z$reject))
  z <- ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc_dunnett') && nrow(z) == 36L && !anyNA(z$reject))
  z <- ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)
  expect_true(is_mieco(z, 'ancombc_trend') && nrow(z) == 12L && all(is.finite(z$w)))
  z <- structural_zeros(cz, 'grp', meta)
  expect_true(is.logical(z) && identical(dim(z), c(12L, 2L)))
  z <- da_wilcoxon(cz, 'grp', meta, pseudocount = 1, cpus = cpus)
  expect_true(is_mieco(z, 'da_wilcoxon') && nrow(z) == 12L && identical(attr(z, 'method'), 'da_wilcoxon'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && is.logical(z$reject) && !anyNA(z$reject))
  z <- da_ttest(cz, 'grp', meta, norm = 'percent', cpus = cpus)
  expect_true(is_mieco(z, 'da_ttest') && nrow(z) == 12L && all(is.finite(as.matrix(z[, 2:10]))))
  expect_true(all(z$ci_lower <= z$diff & z$diff <= z$ci_upper))
  z <- da_wilcoxon(cz, 'grp', meta, strata = rep(1:2, 10), pseudocount = 1, cpus = cpus)
  expect_true(nrow(z) == 12L && all(z$p_value >= 0 & z$p_value <= 1) && all(is.finite(z$gfc)))
  z <- da_ttest(cz, 'grp', meta, subjects = rep(1:10, 2), norm = 'percent', cpus = cpus)
  expect_true(nrow(z) == 12L && isTRUE(attr(z, 'paired')) && all(z$sd_diff >= 0))
  z <- da_lm(cz, ~ grp + x, meta, norm = 'rclr', cpus = cpus)
  expect_true(is_mieco(z, 'da_lm') && nrow(z) == 36L && !anyNA(z$reject))
  expect_identical(unique(z$covariate), c('(Intercept)', 'grpb', 'x'))
  z <- da_lm(cz, ~ grp + x, meta, by = 'margin', norm = 'rclr', cpus = cpus)
  expect_true(identical(unique(z$term), c('grp', 'x')) && all(is.finite(z$f)))
  z <- suppressWarnings(da_lm(cz, ~ grp + (1 | subj), cbind(meta, subj = rep(1:10, 2)), by = 'random', reml = FALSE, cpus = cpus))
  expect_true(nrow(z) == 12L && all(z$p_value <= 1) && length(attr(z, 'log_lik')) == 12L)
  z <- suppressWarnings(da_lm(cz, ~ grp + x + (1 | subj), cbind(meta, subj = rep(1:10, 2)), by = 'margin', statistic = 'wald', reml = FALSE, cpus = cpus))
  expect_true(nrow(z) == 24L && all(z$chisq >= 0) && all(z$p_value <= 1))
  z <- da_lm(cz, ~ grp + x, meta, term = 'grp', pairwise = TRUE, pseudocount = 1, cpus = cpus)
  expect_true(nrow(attr(z, 'pairwise')) == 12L && nrow(attr(z, 'means')) == 24L && is.logical(attr(z, 'pairwise')$reject))
  z <- lefse(cz, 'grp', meta, n_bootstraps = 5L, cpus = cpus)
  expect_true(is_mieco(z, 'lefse') && nrow(z) == 12L && identical(attr(z, 'method'), 'lefse'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(all(is.nan(z$lda_score) | z$lda_score >= 0))
  tax <- cbind(Phylum = rep(c('P1', 'P2'), each = 6), Genus = paste0('G', 1:12))
  zt  <- lefse(cz, 'grp', meta, taxonomy = tax, n_bootstraps = 5L, cpus = cpus)
  expect_true(is_mieco(zt, 'lefse') && nrow(zt) == 14L && inherits(attr(zt, 'tree'), 'phylo'))
  z <- da_test(counts, 'da_lm', 'grp', meta, cpus = cpus)
  expect_true(is_mieco(z, 'da_lm') && nrow(z) == 24L)
  z <- suppressWarnings(linda(cz, ~ grp + x, meta, cpus = cpus))
  expect_true(is_mieco(z, 'linda') && nrow(z) == 24L && !anyNA(z$reject))
  z <- suppressWarnings(linda(cz, ~ x, meta, split = 'grp', cpus = cpus))
  expect_true(is_mieco(z, 'split') && identical(names(z)[1:2], c('grp', 'feature')) && nrow(split_level(z, 'a')) <= 12L)
  expect_true(all(is.finite(z$log2_fc)) && all(z$p_value >= 0 & z$p_value <= 1))
  z <- indicator_species(cz, 'grp', meta, permutations = 19, cpus = cpus)
  expect_true(is_mieco(z, 'indicator_species') && nrow(z) == 12L && identical(attr(z, 'method'), 'indicator_species'))
  expect_true(all(is.na(z$p_value) | (z$p_value > 0 & z$p_value <= 1)) && is.logical(z$reject) && !anyNA(z$reject))
  z <- linda(counts, ~ grp + x + (1 | subj), data.frame(meta, subj = rep(sprintf('s%d', 1:5), 4)), cpus = cpus)
  expect_true(is_mieco(z, 'linda') && nrow(z) == 24L && all(z$dof > 0) && !anyNA(z$reject))
  z <- maaslin3(cz, ~ grp + x, meta, n_draws = 200L, cpus = cpus)
  expect_true(is_mieco(z, 'maaslin3') && nrow(z) == 24L && !anyNA(z$reject) && identical(attr(z, 'method'), 'maaslin3'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && any(is.finite(z$coef_abundance)))
  mu <- exp(seq(2, 6, length.out = 30))   # overdispersed, without the RNG
  xd <- matrix(round(rep(mu, each = 12) * exp(0.6 * sin(1:360 * 1.7))), 12, 30)
  xd[7:12, 1:3] <- xd[7:12, 1:3] * 4
  z <- deseq2(xd, groups = rep(c('a', 'b'), each = 6), fit_type = 'mean', shrink = 'apeglm', cpus = cpus)
  expect_true(is_mieco(z, 'deseq2') && nrow(z) == 30L && identical(attr(z, 'method'), 'deseq2'))
  expect_true(all(is.finite(z$log2_fc_shrunk)) && all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  z <- deseq2_lrt(xd, groups = rep(c('a', 'b'), each = 6), fit_type = 'mean', cpus = cpus)
  expect_true(is_mieco(z, 'deseq2') && nrow(z) == 30L && identical(attr(z, 'method'), 'deseq2_lrt'))
  z <- limma_voom(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'limma_voom') && nrow(z) == 30L && identical(attr(z, 'method'), 'limma_voom'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- limma(xd, groups = rep(c('a', 'b'), each = 6), trend = TRUE, cpus = cpus)
  expect_true(is_mieco(z, 'limma') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  z <- edger(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'edger') && nrow(z) == 30L && identical(attr(z, 'method'), 'edger'))
  z <- edger(xd * 3, groups = rep(c('a', 'b'), each = 6), robust = TRUE, cpus = cpus)
  expect_true(is_mieco(z, 'edger') && isTRUE(attr(z, 'robust')))
  z <- edger_lrt(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'edger_lrt') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE))
  z <- edger_exact(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'edger_exact') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE))
  xm <- xd; xm[xm < 20] <- 0
  z <- metagenomeseq(xm, rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'metagenomeseq') && nrow(z) == 30L && identical(attr(z, 'method'), 'metagenomeseq'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- metagenomeseq_zig(xm, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(is_mieco(z, 'metagenomeseq_zig') && nrow(z) == 30L && identical(attr(z, 'method'), 'metagenomeseq_zig'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- corncob(xd, groups = rep(c('a', 'b'), each = 6), variability = TRUE, cpus = cpus)
  expect_true(is_mieco(z, 'corncob') && nrow(z) == 30L && identical(attr(z, 'method'), 'corncob'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject) && !anyNA(z$phi_reject))
  z <- rademu(xd, groups = rep(c('a', 'b'), each = 6), score_tests = FALSE, cpus = cpus)
  expect_true(is_mieco(z, 'rademu') && nrow(z) == 30L && identical(attr(z, 'method'), 'rademu'))
  expect_true(all(is.finite(z$estimate) & z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  z <- maaslin2(cz, ~ grp + x, meta, min_prevalence = 0, cpus = cpus)
  expect_true(is_mieco(z, 'maaslin2') && nrow(z) == 24L && !anyNA(z$reject) && identical(attr(z, 'method'), 'maaslin2'))
  for (nm in c('css', 'tmm')) {
    z <- maaslin2(cz, ~ grp + x, meta, norm = nm, min_prevalence = 0, cpus = cpus)
    expect_true(is_mieco(z, 'maaslin2') && nrow(z) == 24L && !anyNA(z$reject), info = nm)
  }
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && any(is.finite(z$coef)))
  z <- suppressWarnings(fastancom(cz, ~ grp + x, meta, term = 'grp', cpus = cpus))
  expect_true(is_mieco(z, 'fastancom') && nrow(z) == 12L && identical(attr(z, 'method'), 'fastancom'))
  expect_true(all(is.finite(z$log2_fc)) && all(z$w >= 0L & z$w <= 11L) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(is.data.frame(list_da_tests()) && 'da_ttest' %in% list_da_tests('id'))
  expect_true(is.data.frame(list_norms()) && identical(match_norm('TSS')$id, 'percent'))
  expect_true(identical(names(da_table(da_test(counts, 'da_ttest', 'grp', meta, cpus = cpus))), c('feature', 'covariate', 'effect', 'p_value', 'p_adjusted', 'reject')))
  expect_identical(match_da_test('Mann-Whitney')$id, 'da_wilcoxon')
  z <- da_sensitivity(counts, 'da_ttest', 'grp', meta, cpus = cpus)
  expect_true(is_mieco(z, 'da_sensitivity') && nrow(z) == 108L && identical(sort(unique(z$run)), 0:8))
  expect_true(is.data.frame(attr(z, 'summary')) && nrow(attr(z, 'summary')) == 12L && is.logical(attr(z, 'summary')$passed))

  # Alpha diversity tests.
  adiv <- cbind(shannon = alpha_div(counts, 'shannon', cpus = cpus), simpson = alpha_div(counts, 'simpson', cpus = cpus))
  ameta <- data.frame(
    row.names = rownames(counts), grp = meta$grp, x = meta$x,
    a3 = rep(c('u', 'v', 'w', 'u'), 5), subj = rep(sprintf('s%d', 1:5), 4) )
  z <- alpha_test(adiv, 'alpha_kruskal', 'a3', ameta, pairwise = TRUE, cpus = cpus)
  expect_true(is_mieco(z, 'alpha_kruskal') && nrow(z) == 2L && nrow(attr(z, 'pairwise')) == 6L)
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && all(attr(z, 'pairwise')$p_adjusted <= 1))
  expect_true(is.data.frame(list_alpha_tests()) && 'alpha_cor' %in% list_alpha_tests('id'))
  expect_identical(match_alpha_test('Kruskal-Wallis')$id, 'alpha_kruskal')
  z <- alpha_wilcoxon(adiv, 'grp', meta, cpus = cpus)
  expect_true(is_mieco(z, 'alpha_wilcoxon') && nrow(z) == 2L && all(z$ci_lower <= z$location_shift & z$location_shift <= z$ci_upper))
  z <- alpha_ttest(adiv, 'a3', ameta, pairwise = TRUE, cpus = cpus)
  expect_true(is_mieco(z, 'alpha_ttest') && nrow(z) == 6L && all(is.finite(z$t)) && all(z$p_adjusted >= z$p_value))
  z <- alpha_wilcoxon(adiv, 'grp', meta, subjects = rep(1:10, 2), cpus = cpus)
  expect_true(identical(z$n_pairs, c(10L, 10L)) && all(z$ci_lower <= z$pseudo_median & z$pseudo_median <= z$ci_upper))
  z <- alpha_kruskal(adiv, 'a3', ameta, cpus = cpus)
  expect_true(is_mieco(z, 'alpha_kruskal') && all(z$h >= 0) && all(z$dof == 2))
  z <- alpha_lm(adiv, ~ grp + x, meta, by = 'onedf', cpus = cpus)
  expect_true(is_mieco(z, 'alpha_lm') && nrow(z) == 6L && all(is.finite(z$se)))
  z <- suppressWarnings(alpha_lm(adiv, ~ a3 + x + (1 | subj), ameta, term = 'a3', pairwise = TRUE, cpus = cpus))
  expect_true(is_mieco(z, 'alpha_lm') && nrow(z) == 4L && all(z$den_df > 0) && nrow(attr(z, 'pairwise')) == 6L)
  z <- alpha_lm(adiv, ~ grp * x, meta, term = 'grp', pairwise = TRUE, at = c(0, 1), trend = 'x', mu = 0.1, alternative = 'less', cpus = cpus)
  expect_true(nrow(attr(z, 'means')) == 8L && nrow(attr(z, 'pairwise')) == 4L && all(is.finite(attr(z, 'pairwise')$cohen_d)))
  z <- suppressWarnings(alpha_lm(adiv, ~ grp + x + (x | subj), ameta, by = 'margin', cpus = cpus))
  expect_true(nrow(z) == 4L && all(z$den_df > 0) && nrow(attr(z, 'random_effects')) == 6L)
  z <- suppressWarnings(alpha_lm(adiv, ~ a3 + x + (1 | subj), ameta, by = 'random', reml = FALSE, cpus = cpus))
  expect_true(nrow(z) == 4L && all(z$p_value[z$term != '<none>'] <= 1) && all(is.finite(attr(z, 'bic'))))
  z <- suppressWarnings(alpha_lm(adiv, ~ a3 + x + (1 | subj), ameta, by = 'margin', statistic = 'lrt', reml = FALSE, cpus = cpus))
  expect_true(nrow(z) == 6L && all(z$lrt[z$term != '<none>'] >= 0) && identical(attr(z, 'statistic'), 'lrt'))
  z <- alpha_lm(adiv, ~ a3 + x, ameta, by = 'onedf', statistic = 'wald', cpus = cpus)
  expect_true(all(is.finite(z$z)) && is.null(z$dof))
  z <- alpha_clme(adiv, ~ a3 + x + (1 | subj), transform(ameta, a3 = factor(a3)), n_bootstraps = 50, cpus = cpus)
  expect_true(is_mieco(z, 'alpha_clme') && nrow(z) == 2L && all(z$w >= 0) && all(z$p_value >= 0 & z$p_value <= 1) &&
              nrow(attr(z, 'means')) == 6L && all(is.finite(attr(z, 'means')$se)) && nrow(attr(z, 'constraints')) == 4L)
  if (requireNamespace('mgcv', quietly = TRUE)) {
    z <- alpha_gam(adiv, ~ grp + s(x, k = 4) + (1 | subj), ameta, term = 'grp', pairwise = TRUE)
    expect_true(is_mieco(z, 'alpha_gam') && nrow(z) == 4L && all(is.finite(z$se)) &&
                nrow(attr(z, 'smooths')) == 4L && nrow(attr(z, 'curves')) == 400L &&
                nrow(attr(z, 'pairwise')) == 2L)
  }
  z <- suppressWarnings(backward_select(adiv, ~ grp + x + (1 | subj), ameta, alpha = 0.5, cpus = cpus))
  expect_true(is_mieco(z, 'backward_select') && identical(unique(z$metric), colnames(adiv)))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && length(attr(z, 'final')) == ncol(adiv))
  z <- alpha_cor(adiv, 'x', meta, method = 'pearson', cpus = cpus)
  expect_true(is_mieco(z, 'alpha_cor') && all(abs(z$estimate) <= 1) && all(z$ci_lower <= z$estimate))
  at <- alpha_table(z)
  expect_true(is.data.frame(at) && nrow(at) == nrow(z) && identical(at$metric, as.character(z$metric)))
  z <- alpha_kruskal(adiv, 'a3', ameta, split = 'grp', cpus = cpus)
  expect_true(is_mieco(z, 'split') && identical(names(z)[1:2], c('grp', 'metric')) && all(is.finite(z$p_adjusted)))
  expect_true(is_mieco(split_level(z, 1), 'alpha_kruskal') && nrow(split_level(z, 1)) == 2L)
  z <- pcoa(dm, data = meta, split = 'grp', cpus = cpus)
  expect_true(is_mieco(z, 'ord') && is_mieco(z, 'split') && nrow(z) == nrow(meta) && is_mieco(plot_scatter(z, 'grp', meta), 'split'))
  expect_true(is_mieco(split_level(z, 1), 'ord') && is.matrix(split_level(z, 1)))
  expect_identical(names(suppressMessages(plot_composition(counts, data = meta, split = 'grp', cpus = cpus))$split)[1:2], c('by', 'column'))
  expect_identical(names(suppressMessages(plot_abundance(counts, data = meta, split = 'grp', cpus = cpus))$split)[1:2], c('by', 'column'))

  # `split` of the curves, the models of features and samples, and forests.
  z <- species_accumulation(counts, data = meta, split = 'grp', cpus = cpus)
  expect_true(is_mieco(z, 'split') && identical(names(z), c('grp', 'sites', 'richness', 'sd', 'reason')) && is_mieco(plot(z), 'split'))
  z <- first_distances(dm, rep(1:2, length.out = nrow(meta)), rep(1:4, each = 2, length.out = nrow(meta)), data = meta, replicates = 'drop', split = 'grp')
  expect_true(is_mieco(z, 'first_distances') && is_mieco(z, 'split') && all(is.finite(z$distance)))
  z <- coinertia(counts, 'x', meta, permutations = 39, split = 'grp', cpus = cpus)
  expect_true(is_mieco(z, 'split') && all(is.finite(z$p_adjusted)))
  z <- suppressMessages(random_forest(counts, 'x', meta, n_trees = 5, n_folds = 2, split = 'grp', cpus = cpus))
  expect_true(is_mieco(z, 'split') && is_mieco(plot_scatter(z), 'split') && is_mieco(split_level(z, 1), 'random_forest'))
  z <- pairwise_letters(alpha_kruskal(adiv, 'a3', ameta, pairwise = TRUE, cpus = cpus), order_by = 'mean')
  expect_true(is_mieco(z, 'pairwise_letters') && nrow(z) == 6L && all(nzchar(z$letters)))

  # Zero replacement.
  cz <- counts; cz[cz < 4] <- 0L
  for (m in list_zero_replacements('id')) {
    z <- replace_zeros(cz, m)
    expect_identical(dim(z), dim(cz), info = m)
    expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'method'), m), info = m)
  }
  z <- replace_zeros_mult(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(dimnames(z), dimnames(cz)))
  expect_true(is.finite(sum(alr(z, 'F1', cpus = cpus))))
  expect_true(all(is.finite(balance(z, 1:3, 4:6))))
  expect_true(all(is.finite(phi_s(z, cpus = cpus))))
  expect_true('mult' %in% list_zero_replacements('id'))
  expect_identical(match_zero_replacement('multRepl')$id, 'mult')
  z <- replace_zeros_czm(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'method'), 'czm'))
  z <- replace_zeros_gbm(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && max(abs(rowSums(z) - 1)) < 1e-12)
  z <- replace_zeros_sq(cz, adjust = FALSE)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'n_adjusted'), 0))
  z <- replace_zeros_bl(t(cz), margin = 2L)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(dim(z), rev(dim(cz))))
  expect_identical(match_zero_replacement('cmultRepl')$id, 'gbm')

  tr <- read_tree('((A:1,B:2):1,C:3);')
  expect_inherits(tr, 'phylo')
  expect_identical(sort(tr$tip.label), c('A', 'B', 'C'))
  z <- read_moxi(system.file('extdata', 'example.moxi', package = 'mieco'))
  expect_inherits(z, 'moxi')
  expect_identical(z$matrices[['16s']]$values + 0, mieco::ex_counts)
  expect_identical(rownames(z$axes$samples$fields), rownames(mieco::ex_counts))
  expect_identical(names(shannon(z, cpus = cpus)), rownames(mieco::ex_counts))
  expect_true(all(is.finite(faith(z, cpus = cpus))))
  expect_identical(dim(count_rollup(z, 'Phylum', cpus = cpus)), c(4L, 4L))
  tr <- root_midpoint(mieco::ex_tree)
  expect_inherits(tr, 'phylo')
  expect_identical(length(tr$tip.label), 6L)
  tr <- prune_tree(mieco::ex_tree, mieco::ex_counts[, 1:3])
  expect_inherits(tr, 'phylo')
  expect_identical(sort(tr$tip.label), sort(colnames(mieco::ex_counts)[1:3]))
  tt <- titan(mieco::ex_counts, seq_len(nrow(mieco::ex_counts)), min_split = 2L,
               permutations = 9L, n_bootstraps = 3L, cpus = 2)
  expect_inherits(tt, 'data.frame')
  expect_identical(nrow(tt), ncol(mieco::ex_counts))



  # Ordinations. ====

  is_ord <- function (o, prefix, n = 20L) {
    is.matrix(o) && is_mieco(o, 'ord') && identical(class(o), c('mieco', 'matrix', 'array')) && nrow(o) == n &&
      ncol(o) >= 1 && startsWith(colnames(o)[[1]], prefix) &&
      identical(names(attributes(o))[3:5], c('method', 'eig', 'prop')) &&
      all(is.finite(unclass(o)))
  }

  expect_true(is_ord(pcoa(dm, cpus = cpus), 'PCoA'))
  expect_true(is_ord(pcoa(dm, correction = 'cailliez', cpus = cpus), 'PCoA'))
  expect_true(is_ord(mds(dm, n_starts = 1, max_iters = 50, cpus = cpus), 'MDS'))
  expect_true(is_ord(nmds(dm, n_starts = 1, max_iters = 50, cpus = cpus), 'NMDS'))
  expect_true(is_ord(tsne(dm, perplexity = 5, max_iters = 50, cpus = cpus), 'TSNE'))
  expect_true(is_ord(umap(dm, n_neighbors = 5, n_epochs = 20, cpus = cpus), 'UMAP'))
  expect_true(is_ord(pacmap(dm, n_neighbors = 5, n_iters = 20, cpus = cpus), 'PaCMAP'))
  expect_true(is_ord(phate(dm, cpus = cpus), 'PHATE'))
  expect_true(is_ord(largevis(dm, n_epochs = 20, cpus = cpus), 'LargeVis'))
  expect_true(is_ord(isomap(dm, cpus = cpus), 'Isomap'))
  expect_true(is_ord(diffusion_map(dm, n_neighbors = 5, cpus = cpus), 'DC'))
  expect_true(is_ord(dbrda(dm, 'grp', meta, cpus = cpus), 'dbRDA'))
  expect_true(is_ord(capscale(dm, 'grp', meta, cpus = cpus), 'CAP'))
  expect_true(is_ord(capda(dm, 'grp', meta, permutations = 9, cpus = cpus), 'CAP'))
  expect_true(is_ord(pca(counts, cpus = cpus), 'PC'))
  expect_true(is_ord(rpca(counts, cpus = cpus), 'RPCA'))
  expect_true(is_ord(rpca_phylo(mieco::ex_counts, mieco::ex_tree, cpus = cpus), 'RPCA', n = 4L))
  rj <- rpca_joint(list(a = counts[, 1:6], b = counts[, 7:12]), n_test_samples = 3, cpus = cpus)
  expect_true(is_ord(rj, 'RPCA') && sum(attr(rj, 'test')) == 3L && nrow(attr(rj, 'cv_error')) == 5L && drawn_by('curve', rj))
  expect_true(is_ord(dpcoa(mieco::ex_counts, mieco::ex_tree, cpus = cpus), 'DPCoA', n = 4L))
  expect_true(is_ord(rda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'RDA'))
  expect_true(is_ord(cca(counts, 'grp', meta, permutations = 9, cpus = cpus), 'CCA'))
  expect_true(is_ord(ca(counts, cpus = cpus), 'CA'))
  expect_true(is_ord(dca(counts, cpus = cpus), 'DCA'))
  expect_true(is_ord(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'LD'))
  expect_true(is_ord(plsda(counts, 'grp', meta, norm = 'clr', pseudocount = 1, cpus = cpus), 'PLSDA'))
  expect_true(is_ord(oplsda(counts, 'grp', meta, norm = 'clr', pseudocount = 1, cpus = cpus), 'p1'))
  expect_true(is_ord(splsda(counts, 'grp', meta, n_features = 3, norm = 'clr', pseudocount = 1, cpus = cpus), 'sPLSDA'))
  sp_tune <- splsda_tune(counts, 'grp', meta, n_features = c(2, 4), n_axes = 2, n_folds = 2, n_repeats = 1, cpus = cpus)
  expect_identical(length(sp_tune$n_features), 2L)
  expect_true(is.factor(predict(splsda(counts, 'grp', meta, n_features = 3, cpus = cpus), counts, cpus = cpus)))
  dia <- diablo(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = 2, cpus = cpus)
  expect_true(is_mieco(dia, 'diablo'))
  expect_true(is_ord(dia$scores$a, 'DIABLO'))
  expect_true(is.factor(predict(dia, list(a = counts, b = sqrt(counts)), cpus = cpus)))
  dia_tune <- diablo_tune(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = c(1, 2), n_axes = 1, n_folds = 2, n_repeats = 1, cpus = cpus)
  expect_identical(length(dia_tune$n_features), 2L)
  grDevices::pdf(NULL)
  for (type in c('scatter', 'diablo', 'variables', 'bar', 'circos'))
    expect_true(drawn_by(type, dia), info = type)
  expect_true(drawn_by('curve', dia_tune))
  expect_true(drawn_by('curve', sp_tune))
  grDevices::dev.off()
  expect_true(is_ord(dist_ord(dm, 'pcoa', cpus = cpus), 'PCoA'))
  expect_true(all(c('pcoa', 'nmds', 'umap') %in% list_dist_ords('id')))
  expect_identical(match_dist_ord('cmdscale')$id, 'pcoa')
  expect_true(is_ord(count_ord(counts, 'pca', cpus = cpus), 'PC'))
  expect_identical(list_count_ords('id'), c('ca', 'cca', 'dca', 'dpcoa', 'lda', 'oplsda', 'pca', 'plsda', 'rda', 'rpca', 'rpca_phylo', 'splsda'))
  expect_identical(match_count_ord('prcomp')$id, 'pca')

  o  <- pcoa(dm, cpus = cpus)
  bp <- ord_biplot(o, counts, cpus = cpus)
  expect_identical(dim(bp), c(ncol(counts), ncol(o)))
  expect_true(all(is.finite(bp)))

  ef <- envfit(o, meta, permutations = 9, cpus = cpus)
  expect_inherits(ef, 'data.frame')
  expect_true(all(ef$p_value >= 0 & ef$p_value <= 1))

  # ord_surface() fits with mgcv, a suggested (recommended) package.
  if (requireNamespace('mgcv', quietly = TRUE)) {
    os <- ord_surface(o, 'x', meta, n_knots = 4L, n_grid = 11L)
    expect_inherits(os, 'data.frame')
    expect_identical(dim(attr(os, 'grid')$x$z), c(11L, 11L))
    expect_true(all(is.finite(c(os$edf, os$p_value, os$dev_explained))))
  }

  pr <- procrustes(o, pcoa(dm, n_axes = 2, cpus = cpus), cpus = cpus)
  expect_true(is_ord(pr, 'PCoA'))
  expect_true(is.finite(attr(pr, 'ss')))
  ci <- coinertia(counts, cbind(meta['x'], y = sin(1:20)), x_method = 'ca', y_method = 'pca_scaled', permutations = 9, cpus = cpus)
  expect_true(is_mieco(ci, 'coinertia') && ci$rv >= 0 && ci$rv <= 1 && is_mieco(ci$test, 'test'))
  expect_identical(dim(ci$x_scores), c(20L, 2L))

  expect_true(any(grepl('PCoA1', capture.output(print(o)))))

  sp <- simper(counts, 'grp', meta, permutations = 9, cpus = cpus)
  expect_true(is_mieco(sp, 'simper') && is.data.frame(sp))
  expect_identical(dim(sp), c(12L, 10L))
  expect_true(all(is.finite(sp$average)) && all(sp$p_value > 0 & sp$p_value <= 1))

  be <- bioenv(dm, cbind(meta, z = rep(1:4, 5)), cpus = cpus)
  expect_true(is_mieco(be, 'bioenv') && is.data.frame(be))
  expect_identical(dim(be), c(2L, 3L))
  expect_true(all(is.finite(be$correlation)) && all(abs(be$correlation) <= 1))

  mc <- mantel_correlogram(dm, cbind(meta$x, rep(1:4, 5)), permutations = 9, cpus = cpus)
  expect_true(is_mieco(mc, 'mantel_correlogram') && is.data.frame(mc))
  expect_identical(ncol(mc), 7L)
  expect_true(any(is.finite(mc$r)) && all(abs(mc$r) <= 1, na.rm = TRUE))
  expect_true(all(mc$p_adjusted >= 0 & mc$p_adjusted <= 1, na.rm = TRUE))

  dd <- distance_decay(dm, cbind(meta$x, rep(1:4, 5)), 'grp', meta, permutations = 9, n_draws = 9, cpus = cpus)
  expect_true(is_mieco(dd, 'distance_decay') && is.data.frame(dd))
  expect_identical(nrow(dd), 2L)
  expect_true(all(is.finite(dd$slope)) && all(dd$p_value > 0 & dd$p_value <= 1))

  ps <- phylo_signal(mieco::ex_counts, data.frame(row.names = rownames(mieco::ex_counts), ox = c(5, 6, 8, 1)),
                     tree = mieco::ex_tree, n_classes = 3, permutations = 9, cpus = cpus)
  expect_true(is_mieco(ps, 'phylo_signal') && is.data.frame(ps))
  expect_identical(nrow(ps), 3L)
  expect_identical(dim(attr(ps, 'optima')), c(6L, 1L))

  mr <- mantel_regression(dm ~ x + grp, data = meta, z = rep(1:4, 5), permutations = 9, cpus = cpus)
  expect_true(is_mieco(mr, 'mantel_regression'))
  expect_identical(dim(mr$coefficients), c(4L, 5L))
  expect_true(all(is.finite(mr$coefficients$estimate)) && is.finite(mr$r_squared))
  expect_true(all(mr$coefficients$p_value > 0 & mr$coefficients$p_value <= 1))

  et <- enterotype(counts, n_types = 2:3, cpus = cpus)
  expect_true(is_mieco(et, 'enterotype') && is_mieco(et, 'types') && is.data.frame(et))
  expect_identical(dim(et), c(20L, 3L))
  expect_true(is.factor(et$type) && all(is.finite(et$silhouette)))
  expect_true(all(is.finite(attr(et, 'selection')$ch)))

  vl <- valencia(round(mieco::valencia_centroids * 1000), cpus = cpus)
  expect_true(is_mieco(vl, 'valencia') && is_mieco(vl, 'types') && is.data.frame(vl))
  expect_identical(dim(vl), c(13L, 5L))
  expect_true(is.factor(vl$type) && all(vl$score > 0 & vl$score <= 1))

  dmx <- dmm(counts, n_types = 1:2, cpus = cpus)
  expect_true(is_mieco(dmx, 'dmm') && is_mieco(dmx, 'types') && is.data.frame(dmx))
  expect_identical(dim(dmx), c(20L, 3L))
  expect_true(is.factor(dmx$type) && all(dmx$probability > 0 & dmx$probability <= 1))
  expect_true(all(is.finite(as.matrix(attr(dmx, 'selection')[, c('laplace', 'aic', 'bic', 'nle')]))))

  vp <- varpart(counts, ~ grp, ~ x, data = meta, norm = 'hellinger', cpus = cpus)
  expect_true(is_mieco(vp, 'varpart') && is.data.frame(vp))
  expect_identical(dim(vp), c(4L, 5L))
  expect_true(all(is.finite(vp$adj_r_squared)))
  expect_true(any(grepl('[a]', capture.output(print(vp)), fixed = TRUE)))

  hp <- varpart_hierarchical(counts, ~ grp + x, data = meta, norm = 'hellinger', test_permutations = 9, cpus = cpus)
  expect_true(is_mieco(hp, 'varpart_hierarchical') && is.data.frame(hp))
  expect_identical(dim(hp), c(2L, 7L))
  expect_true(all(is.finite(hp$individual)) && all(hp$p_value > 0 & hp$p_value <= 1))

  fs <- forward_select(counts, ~ grp + x, meta, norm = 'hellinger', permutations = 9, alpha = 1, cpus = cpus)
  expect_true(is_mieco(fs, 'forward_select') && is.data.frame(fs))
  expect_identical(ncol(fs), 8L)
  expect_true(is.finite(attr(fs, 'global')$adj_r_squared))
  expect_true(any(grepl('Forward selection', capture.output(print(fs)), fixed = TRUE)))

  vf <- vif(rda(counts, ~ grp + x, meta, norm = 'hellinger', cpus = cpus))
  expect_true(is_mieco(vf, 'vif') && is.numeric(vf))
  expect_identical(names(vf), c('grpb', 'x'))
  expect_true(all(is.finite(vf) & vf >= 1))

  prc <- principal_response_curves(
    counts, rep(c('c', 'd1', 'd2', 'c'), 5), rep(1:5, each = 4), norm = 'hellinger',
    n_axes = 2, permutations = 9, cpus = cpus )
  expect_true(is_mieco(prc, 'prc'))
  expect_identical(dim(prc$coefficients), c(15L, 4L))
  expect_true(all(is.finite(prc$coefficients$PRC1)) && all(is.finite(prc$weights)))
  expect_true(all(prc$test$p_value > 0 & prc$test$p_value <= 1))
  expect_true(any(grepl('Principal Response Curves', capture.output(print(prc)), fixed = TRUE)))



  # Distance-based tests. ====

  tests <- list(
    permanova = permanova(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    mrpp      = mrpp(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    anosim    = anosim(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    permdisp  = permdisp(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    mantel    = mantel(dm, 'x', meta, permutations = 9, cpus = cpus),
    mantel_partial = mantel_partial(dm, 'x', rep(1:4, 5), meta, permutations = 9, cpus = cpus),
    moran_i   = moran_i('x', dm, meta, permutations = 9, cpus = cpus),
    procrustes_test = procrustes_test(o, pcoa(dm, n_axes = 2, cpus = cpus), permutations = 9, cpus = cpus),
    dist_test = dist_test(dm, 'permanova', 'grp', meta, permutations = 9, cpus = cpus),
    mirkat    = mirkat(dm, 'x', meta, p_method = 'permutation', permutations = 9, cpus = cpus),
    mirkat_binary = mirkat(list(bc = dm, euc = dist(counts)), 'grp', meta, permutations = 9, cpus = cpus) )

  for (nm in names(tests)) {
    t <- tests[[nm]]
    expect_true(is_mieco(t, 'test'), info = nm)
    expect_true(is.finite(t$statistic), info = nm)
    expect_true(t$p_value >= 0 && t$p_value <= 1, info = nm)
    expect_identical(nrow(as.data.frame(t)), 1L, info = nm)
    expect_true(length(capture.output(print(t))) > 0, info = nm)
    if (!is.null(t$pairwise)) {
      expect_inherits(t$pairwise, 'data.frame', info = nm)
      expect_identical(rownames(t$pairwise), 'a-b', info = nm)
      expect_true(all(t$pairwise$p_adjusted >= 0 & t$pairwise$p_adjusted <= 1), info = nm)
    }
  }
  for (nm in c('permanova', 'mrpp', 'anosim', 'permdisp'))
    expect_identical(tests[[nm]]$p_adjust, 'holm', info = nm)
  expect_true(all(c('permanova', 'mantel') %in% list_dist_tests()$id))
  expect_identical(match_dist_test('adonis2')$id, 'permanova')
  z <- permanova(dm, 'x', meta, permutations = 39, split = 'grp', cpus = cpus)
  expect_true(is_mieco(z, 'split') && identical(names(z)[1:2], c('grp', 'test')) && all(is.finite(z$p_adjusted)))
  mk <- mirkat(dm, 'x', meta, formula = ~ grp, cpus = cpus)
  expect_true(is_mieco(mk, 'mirkat'))
  expect_true(mk$p_value >= 0 && mk$p_value <= 1 && mk$n_perm == 0L)



  # Plots, on a null device: each returns its argument invisibly. ====

  drawn <- function (x, ...) {
    v <- withVisible(suppressMessages(plot(x, ...)))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(dm))
  expect_true(drawn(dm, 'grp', meta))
  expect_true(drawn(o))
  expect_true(drawn(o, 'grp', meta))
  expect_true(drawn(o, 'x', meta, axes = c(1, 3)))
  expect_true(drawn(rda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'grp', meta))
  expect_true(suppressWarnings(drawn(pca(counts, norm = 'clr', cpus = cpus), scaling = 'covariance', links = 1:3)))  # biplot scalings
  expect_true(drawn(rda(counts, norm = 'hellinger', cpus = cpus), scaling = 1))
  expect_true(drawn(o, 'grp', meta, ellipses = 'confidence', hulls = TRUE, spiders = TRUE))  # group overlays
  expect_true(drawn(o, 'grp', meta, ellipses = 'data_t', spiders = 'median', fill = TRUE))
  expect_true(drawn(cca(counts, cpus = cpus), 'grp', meta, ellipses = 'sd', conf_level = NULL, scaling = 1))
  expect_true(drawn(prc))
  expect_true(drawn(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus)))  # one axis
  expect_true(drawn(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), ellipses = 'prediction', hulls = TRUE))
  expect_true(drawn(capda(dm, 'grp', meta, permutations = 0, cpus = cpus), 'grp', meta))  # one axis
  expect_true(drawn(pr))
  expect_true(drawn(ef))
  expect_true(drawn(ef, add = TRUE))
  expect_true(drawn(sp))
  expect_true(drawn(be))
  expect_true(drawn(an))
  expect_true(drawn(ac))
  expect_true(drawn(ad))
  expect_true(drawn(an, type = 'scatter'))   # roles
  expect_true(drawn(av))
  expect_true(drawn(ar))
  expect_true(drawn(ah))
  expect_true(drawn(vp))
  expect_true(drawn(fs))
  expect_true(drawn(ancom(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(dirmult_ttest(counts, 'grp', meta, n_draws = 8L, cpus = cpus)))
  expect_true(drawn(dirmult_lm(counts, ~ grp + x, meta, n_draws = 8L, cpus = cpus)))
  expect_true(drawn(sparcc(counts, n_draws = 5L, cpus = cpus)))
  expect_true(drawn(se))   # spiec_easi_glasso()
  expect_true(drawn(sc))   # secom_dcor()
  expect_true(drawn(se, type = 'curve'))   # stability
  expect_true(drawn(st))   # sourcetracker()
  expect_true(drawn(fe))   # feast()
  expect_true(drawn(dc))   # decontam()
  expect_true(drawn(dc, 'scatter'))   # prevalence
  expect_true(drawn(nmod))   # neutral_model()
  expect_true(drawn(nbr))    # niche_breadth()
  expect_true(drawn(nbt))    # niche_breadth_test()
  expect_true(drawn(acl))    # abundance_classes()
  expect_true(drawn(cocc))   # core_occupancy()
  expect_true(drawn(nod))    # nodf()
  expect_true(drawn(ndt))    # nodf_test()
  expect_true(drawn(cf))     # core_features()
  expect_true(drawn(cf1))
  expect_true(drawn(sf))     # shared_features()
  expect_true(drawn(sf5))
  expect_true(drawn(sf5, 'venn'))
  expect_true(drawn(nri))    # mpd_ses()
  expect_true(drawn(nti))    # mntd_ses()
  expect_true(drawn(bnt))    # beta_nti()
  expect_true(drawn(asm))    # assembly_processes()
  expect_true(drawn(asm, type = 'scatter'))
  expect_true(drawn(icp))    # icamp()
  expect_true(drawn(icp, type = 'heatmap'))
  expect_true(drawn(fdi))    # first_differences()
  expect_true(drawn(fdt))    # first_distances()
  expect_true(drawn(dys))    # dysbiosis_score()
  expect_true(drawn(vol))    # volatility()
  expect_true(drawn(fvo))    # feature_volatility()
  expect_true(drawn(bm))   # mmuphin()
  expect_true(drawn(bc, type = 'means'))   # combat()
  expect_true(drawn(bs))   # combat_seq()
  expect_true(drawn(bq))   # conqur()
  expect_true(drawn(pn))   # percentile_norm()
  expect_true(is.data.frame(plot_frequency(counts, 'F1', dc_conc, dc_neg)))
  expect_true(drawn(fit))   # ancombc2()
  expect_true(drawn(ancombc_global(fit, cpus = cpus)))
  expect_true(drawn(ancombc_pairwise(fit, cpus = cpus)))
  expect_true(drawn(ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)))
  expect_true(drawn(ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)))
  expect_true(drawn(da_wilcoxon(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(da_ttest(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(da_lm(counts, ~ grp + x, meta, cpus = cpus)))
  expect_true(drawn(linda(counts, ~ grp + x, meta, cpus = cpus)))
  expect_true(drawn(deseq2(xd, groups = rep(c('a', 'b'), each = 6), fit_type = 'mean', cpus = cpus), type = 'dispersion'))
  expect_true(drawn(limma_voom(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'voom'))
  expect_true(drawn(limma(xd, groups = rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(edger(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'dispersion'))
  expect_true(drawn(edger_lrt(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'dispersion'))
  expect_true(drawn(edger_exact(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(metagenomeseq(xm, rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(metagenomeseq_zig(xm, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'ma'))
  expect_true(drawn(corncob(xd, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'forest'))
  expect_true(drawn(rademu(xd, groups = rep(c('a', 'b'), each = 6), score_tests = FALSE, cpus = cpus)))
  expect_true(drawn(fastancom(counts, ~ grp + x, meta, term = 'grp', cpus = cpus)))
  expect_true(drawn(fastancom(counts, 'grp', meta, cpus = cpus), type = 'volcano'))
  expect_true(drawn(maaslin3(cz, ~ grp + x, meta, n_draws = 200L, cpus = cpus)))
  expect_true(drawn(maaslin2(cz, ~ grp + x, meta, min_prevalence = 0, cpus = cpus)))
  expect_true(drawn(alpha_kruskal(adiv, 'a3', ameta, pairwise = TRUE, cpus = cpus)))
  expect_true(drawn(alpha_wilcoxon(adiv, 'grp', meta, cpus = cpus), type = 'forest'))
  expect_true(drawn(alpha_ttest(adiv, 'grp', meta, cpus = cpus)))
  expect_true(drawn(alpha_lm(adiv, ~ grp + x, meta, term = 'grp', pairwise = TRUE, cpus = cpus)))
  expect_true(drawn(alpha_cor(adiv, 'x', meta, cpus = cpus)))
  expect_true(drawn(mk))
  for (nm in names(tests)) {
    expect_true(drawn(tests[[nm]]), info = nm)
    expect_true(drawn(tests[[nm]], type = 'null'), info = nm)
  }
  z <- withVisible(plot_composition(counts, 'grp', meta, n_features = 5, heatmap = TRUE, cpus = cpus))
  expect_true(!z$visible && identical(dim(z$value$proportions), c(6L, 20L)) &&
              all(abs(colSums(z$value$proportions) - 1) < 1e-12) && all(is.finite(z$value$clr)))
  z <- withVisible(plot_ternary(counts, parts = list(1, 2, NA), groups = 'grp', data = meta,
                                center = TRUE, ellipses = 'confidence'))
  expect_true(!z$visible && nrow(z$value) == 20L && all(abs(rowSums(z$value[, 1:3]) - 1) < 1e-12) &&
              length(attr(z$value, 'ellipses')) == 2L)
  z <- plot_ternary(counts, parts = list(1, 2, NA), groups = 'grp', data = meta,
                    ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2)
  expect_true(length(attr(z, 'hulls')) == 2L && length(attr(z, 'spiders')) == 2L)
  z <- withVisible(plot_tree(mieco::ex_tree, type = 'circular'))
  expect_true(!z$visible && nrow(z$value) == 11L && all(is.finite(z$value$x)))
  z <- withVisible(coda_dendrogram(counts, groups = 'grp', data = meta, cpus = cpus))
  expect_true(!z$visible && nrow(z$value) == 22L && all(is.finite(z$value$var)) &&
              identical(dim(attr(z$value, 'sbp')), c(11L, 12L)))
  z <- withVisible(plot(zt, type = 'tree'))
  expect_true(!z$visible && nrow(z$value) == 15L)
  z <- withVisible(plot_abundance(counts, 'grp', meta, n_features = 8, cpus = cpus))
  expect_true(!z$visible && identical(dim(z$value$values), c(8L, 20L)) && all(is.finite(z$value$values)))
  expect_true(drawn(variation_array(counts, cpus = cpus)))
  expect_true(drawn(zero_pattern(counts - 1L), n_patterns = 5, n_features = 8))

  # Each plot_*() function, on a result that lists it in its plots.
  dtt <- da_ttest(counts, 'grp', meta, cpus = cpus)
  lr  <- log_ratio(counts, c('F1', 'F2'), 3:5)
  egr <- edger(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  lvm <- limma_voom(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(drawn_by('scatter', o))
  expect_true(drawn_by('scatter', bpt))     # beta_partition()
  expect_true(drawn_by('scatter', acl))     # abundance_classes()
  expect_true(drawn_by('curve', cocc))      # core_occupancy()
  expect_true(drawn_by('heatmap', dm))
  expect_true(drawn_by('bar', tests$mrpp))
  expect_true(drawn_by('dotchart', sp))     # simper()
  expect_true(drawn_by('box', fdi))         # first_differences()
  expect_true(drawn_by('curve', ar))        # assoc_network_robustness()
  expect_true(drawn_by('histogram', dc))    # decontam()
  expect_true(drawn_by('null', tests$permanova))
  for (type in c('volcano', 'effect', 'ma', 'forest', 'rank'))
    expect_true(drawn_by(type, dtt), info = type)
  expect_true(drawn_by('dispersion', egr))
  expect_true(drawn_by('voom', lvm))
  expect_true(drawn_by('log_ratio', lr))
  expect_true(drawn_by('partition', bpm))   # beta_partition_multi()
  expect_true(drawn_by('detection', cf))    # core_features()
  expect_true(drawn_by('groups', cf))
  expect_true(drawn_by('venn', sf5))        # shared_features()
  expect_true(all(plot_venn(sf, layout = 'proportional')$area >= 0))
  expect_true(drawn_by('upset', sf5))
  expect_true(drawn_by('neutral', nmod))
  expect_true(drawn_by('binomial', nmod))
  expect_true(drawn_by('breadth', nbr))
  expect_true(drawn_by('occurrence', nbt))
  expect_true(drawn_by('network', an))
  expect_true(drawn_by('envfit', ef))
  if (requireNamespace('mgcv', quietly = TRUE))
    expect_true(drawn_by('contour', os))
  expect_true(drawn_by('correlogram', mc))
  expect_true(drawn_by('prc', prc))
  expect_true(drawn_by('shrinkage', bc))    # combat()
  expect_true(drawn_by('means', bc))
  expect_true(drawn_by('volatility', vol))
  # Plain data of the right shape.
  m2 <- stats::cmdscale(stats::dist(counts))
  expect_identical(withVisible(plot_scatter(m2))[c('value', 'visible')], list(value = m2, visible = FALSE))
  expect_silent(plot_heatmap(stats::dist(counts[1:5, ])))
  expect_silent(plot_volcano(da_table(dtt)))
  expect_silent(plot_rank(da_table(dtt)))
  # And not what they can't draw.
  expect_error(plot_null(dtt), class = 'mieco_input_error')
  expect_error(plot_volcano(1:3), class = 'mieco_input_error')
  grDevices::dev.off()



  # Prediction: random forests. ====

  rf <- random_forest(counts, 'grp', meta, n_trees = 25, n_folds = 2, cpus = cpus)
  expect_true(is_mieco(rf, 'random_forest') && nrow(rf$predictions) == 20L &&
              nrow(rf$importance) == 12L && is.factor(predict(rf, counts, cpus = cpus)))
  grDevices::pdf(NULL)
  expect_true(drawn_by('roc', rf))
  expect_true(drawn_by('pr', rf))
  expect_true(drawn_by('bar', rf))       # importance
  expect_true(drawn_by('heatmap', rf))   # confusion
  grDevices::dev.off()
  rf <- random_forest(counts, 'x', meta, n_trees = 25, n_folds = 2, cpus = cpus)
  expect_true(identical(attr(rf, 'type'), 'regression') &&
              all(is.finite(predict(rf, counts, cpus = cpus))))



  # Prediction: compositional lasso. ====

  cl <- coda_lasso(counts, 'x', meta, n_folds = 3, cpus = cpus)
  expect_true(is_mieco(cl, 'coda_lasso') && nrow(cl) == 12L &&
              abs(sum(cl$coefficient)) < 1e-8 && all(is.finite(predict(cl, counts))))
  grDevices::pdf(NULL)
  for (type in c('signature', 'path', 'cv'))
    expect_true(drawn_by(type, cl), info = type)
  grDevices::dev.off()
  cl <- coda_lasso_pairwise(counts, 'x', meta, n_folds = 3, cpus = cpus)
  expect_true(is_mieco(cl, 'coda_lasso_pairwise') && nrow(cl) == 12L &&
              abs(sum(cl$coefficient)) < 1e-8 && all(is.finite(predict(cl, counts))))


  # Prediction: elastic net. ====

  en <- elastic_net(counts, 'x', meta, n_folds = 3, cpus = cpus)
  expect_true(is_mieco(en, 'elastic_net') && nrow(en) == 12L &&
              all(is.finite(predict(en, counts))))



  # Spatial: Moran's eigenvector maps. ====

  xy  <- data.frame(row.names = rownames(counts), x = meta$x, y = rep(0:1, 10))
  mem <- dbmem(xy, cpus = cpus)
  expect_true(is_mieco(mem, 'dbmem') && nrow(mem) == 20L && ncol(mem) >= 1L &&
              all(is.finite(mem)) && all(attr(mem, 'moran_i') > 0))
  grDevices::pdf(NULL)
  expect_true(drawn_by('bar', mem))
  expect_true(drawn_by('map', mem, xy))
  expect_error(plot_map(mem), 'needs `coords`')
  grDevices::dev.off()

  # Spatial: great-circle and geodesic distances between sites.
  ll  <- data.frame(row.names = rownames(counts), lon = 10 + meta$x, lat = 45 + rep(0:1, 10))
  for (method in c('haversine', 'geodesic')) {
    geo <- geo_dist(ll, method = method, cpus = cpus)
    expect_true(is_mieco(geo, 'dist') && attr(geo, 'Size') == 20L &&
                identical(attr(geo, 'Labels'), rownames(counts)) && all(is.finite(geo)))
  }



  # Power analysis. ====

  z <- permanova_power(dm, 'grp', meta, sizes = c(3, 5), n_draws = 20, permutations = 49, cpus = cpus)
  expect_true(is_mieco(z, 'power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))
  z <- alpha_power(adiv, 'grp', meta, sizes = c(3, 5), cpus = cpus)
  expect_true(is_mieco(z, 'power') && nrow(z) == 4L && all(is.finite(z$power)))
  z <- alpha_power(adiv[, 1], 'grp', meta, test = 'wilcoxon', sizes = c(3, 5), n_draws = 20, cpus = cpus)
  expect_true(is_mieco(z, 'power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))
  z <- suppressWarnings(composition_power(counts, 'grp', meta, sizes = c(3, 5), n_draws = 20, cpus = cpus))  # Poisson: theta < 0
  expect_true(is_mieco(z, 'power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))
  grDevices::pdf(NULL)
  expect_true(drawn_by('curve', z))
  grDevices::dev.off()



  # Function descriptions for other programs. ====

  sch <- mieco_schema('da_test')
  expect_true(is.list(sch) && identical(sch$fn, 'da_test') && length(sch$params) == 8L)
  expect_identical(mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'grp'), meta)$test, 'da_wilcoxon')
  expect_error(mieco_check('pcoa', list(n_axes = 0)), class = 'mieco_input_error')
  res <- mieco_resolve('da_test', list(test = 'deseq2', groups = 'grp'), list(values = 'proportions'))
  expect_true(!res$ok && identical(res$problems[[1]]$type, 'data') && is.list(res$params) && is.list(res$choices$test))
  expect_identical(mieco_data(mieco::ex_counts)$values, 'counts')
  expect_true(is.data.frame(list_references()) && identical(list_references('bray1957')$year, 1957L))
  # The command-line program: a table from a file, to a file.
  cli <- tempfile(c('counts', 'shannon'), fileext = '.tsv')
  utils::write.table(t(counts), cli[[1]], sep = '\t', quote = FALSE, col.names = NA)
  expect_identical(mieco_cli(c('shannon', '--counts', cli[[1]], '--out', cli[[2]], '--cpus', '2')), 0L)
  expect_true(identical(dim(utils::read.delim(cli[[2]])), c(20L, 2L)))
  unlink(cli)
  expect_true(is_mieco(methods_text(dm), 'methods_text') && grepl('mieco', methods_text(dm)[['text']], fixed = TRUE))



  # Input checks. ====

  bad <- dm
  bad[1] <- -1
  expect_error(pcoa(bad), 'negative')
  bad[1] <- NA
  expect_error(permanova(bad, 'grp', meta), 'NA')
  expect_error(pcoa(dm, n_axes = 0), '`n_axes`')
  expect_error(dist_ord(dm, 'no_such_method'))
  expect_error(dist_test(dm, 'no_such_test', 'grp', meta))
  expect_error(pcoa(dm, n_axes = 0), class = 'mieco_input_error')
  e <- tryCatch(permanova(dm, 'no_such_column', meta), mieco_input_error = function (e) e)
  expect_true(inherits(e, 'mieco_error') && identical(e$arg, 'groups'))

  # Missing metadata: those samples are left out, with one classed warning.
  mna <- meta
  mna$grp[1] <- NA
  expect_warning(z <- permanova(dm, 'grp', mna, permutations = 9, cpus = cpus), class = 'mieco_na_dropped')
  expect_identical(z$n_samples, nrow(meta) - 1L)

  expect_true(n_cpus() >= 1)
  expect_true(n_cpus() <= max_cpus())
  bt <- blas_threads()
  expect_true(is.integer(bt) && length(bt) == 1)

#})
