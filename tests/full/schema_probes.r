# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# One small, valid call of every function that mieco_schema() describes,
# for tests/full/test-mieco_schema.r: each is run once as it is, once for
# each fixed choice of each argument, and once just outside each limit.
# Probes are evaluated in the environment schema_fixtures() returns.

schema_fixtures <- function () {

  env <- new.env(parent = globalenv())
  local(envir = env, {

    cpus <- 1L

    set.seed(1)
    counts <- matrix(rpois(20 * 12, 5) + 1L, 20, 12,
      dimnames = list(paste0('S', 1:20), paste0('F', 1:12)) )
    meta <- data.frame(
      row.names = rownames(counts),
      grp  = rep(c('a', 'b'), each = 10),
      x    = seq(0, 1, length.out = 20),
      g3   = rep(c('a', 'b', 'c', 'd'), 5),
      subj = rep(sprintf('s%d', 1:5), each = 4),
      day  = rep(c(0, 3, 7, 14), 5),
      stringsAsFactors = FALSE )
    cz <- counts
    cz[cz < 3] <- 0L
    dm   <- bray(counts)
    ec   <- mieco::ex_counts
    tree <- mieco::ex_tree
    adiv <- cbind(shannon = shannon(counts), simpson = simpson(counts))
    shan <- shannon(counts)
    ord  <- pcoa(dm)

    mu <- exp(seq(2, 6, length.out = 30))
    xd <- matrix(round(rep(mu, each = 12) * exp(0.6 * sin(1:360 * 1.7))), 12, 30,
                 dimnames = list(paste0('S', 1:12), paste0('F', 1:30)))
    xd[7:12, 1:3] <- xd[7:12, 1:3] * 4
    g12 <- rep(c('a', 'b'), each = 6)
    xm  <- xd
    xm[xm < 20] <- 0

    conc <- exp(seq(0, 3, length.out = 20))
    neg  <- rep(c(FALSE, TRUE), c(16, 4))

    nc <- outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L + j %/% 3L)
    nc[outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L) < (30:1) %/% 3L] <- 0L
    nc[, 30] <- nc[, 30] + (max(rowSums(nc)) - rowSums(nc)) + 5L
    dimnames(nc) <- list(rownames(counts), paste0('F', 1:30))

    fit   <- ancombc2(counts, ~ g3 + x, meta, term = 'g3')
    assoc <- sparcc(counts[, 1:10], n_draws = 5L, permutations = 9L)
    assoc2 <- sparcc(counts[, 1:10], n_draws = 5L, seed = 1L)
    net   <- assoc_network(assoc, threshold = 0.2)
    net2  <- assoc_network(assoc2, threshold = 0.2)
  })
  env
}


# The probes of the functions. The plot_*() functions that draw results
# are checked with these results, and SCHEMA_PLOT_PROBES's, below.
SCHEMA_PROBES <- list(
  plot_abundance = quote(plot_abundance(counts, cpus = cpus)),
  abundance_classes = quote(abundance_classes(counts, cpus = cpus)),
  ace = quote(ace(counts, cpus = cpus)),
  aitchison = quote(aitchison(counts, cpus = cpus)),
  alpha_cor = quote(alpha_cor(adiv, 'x', meta, cpus = cpus)),
  alpha_div = quote(alpha_div(ec, 'shannon', tree = tree, cpus = cpus)),
  alpha_clme = quote(alpha_clme(adiv, ~ day + x, meta, term = 'day', n_bootstraps = 100L, cpus = cpus)),
  alpha_gam = quote(alpha_gam(adiv[, 'simpson'], ~ grp + s(x, k = 5), meta, term = 'grp', cpus = cpus)),
  alpha_div_rarefied = quote(alpha_div_rarefied(ec, 'shannon', depth = 40, tree = tree, times = 3, cpus = cpus)),
  alpha_kruskal = quote(alpha_kruskal(adiv, 'g3', meta, cpus = cpus)),
  alpha_lm = quote(alpha_lm(adiv, ~ grp + x, meta, term = 'grp', cpus = cpus)),
  alpha_power = quote(alpha_power(adiv, 'grp', meta, sizes = c(3, 5), n_draws = 10, cpus = cpus)),
  alpha_table = quote(alpha_table(alpha_kruskal(adiv, 'g3', meta, cpus = cpus))),
  alpha_test = quote(alpha_test(adiv, 'alpha_kruskal', 'g3', meta, cpus = cpus)),
  alpha_ttest = quote(alpha_ttest(adiv, 'grp', meta, cpus = cpus)),
  alpha_wilcoxon = quote(alpha_wilcoxon(adiv, 'grp', meta, cpus = cpus)),
  alr = quote(alr(counts, denominator = 'F1', cpus = cpus)),
  alt_gower = quote(alt_gower(counts, cpus = cpus)),
  ancom = quote(ancom(counts, 'grp', meta, cpus = cpus)),
  ancombc = quote(ancombc(counts, ~ grp + x, meta, cpus = cpus)),
  ancombc2 = quote(ancombc2(cz, 'grp', meta, cpus = cpus)),
  ancombc_dunnett = quote(ancombc_dunnett(fit, n_bootstraps = 10L, cpus = cpus)),
  ancombc_global = quote(ancombc_global(fit, cpus = cpus)),
  ancombc_pairwise = quote(ancombc_pairwise(fit, cpus = cpus)),
  ancombc_trend = quote(ancombc_trend(fit, n_bootstraps = 10L, cpus = cpus)),
  anosim = quote(anosim(dm, 'grp', meta, permutations = 9, cpus = cpus)),
  assembly_processes = quote(assembly_processes(ec, tree, n_draws = 9L, cpus = cpus)),
  assoc_cohesion = quote(assoc_cohesion(counts, n_draws = 5L, cpus = cpus)),
  assoc_network = quote(assoc_network(assoc, threshold = 0.2, cpus = cpus)),
  assoc_network_compare = quote(assoc_network_compare(net, net2, permutations = 9L, cpus = cpus)),
  assoc_network_diff = quote(assoc_network_diff(assoc, assoc2)),
  assoc_network_robustness = quote(assoc_network_robustness(net, counts, fractions = c(0.2, 0.5), n_draws = 5L, cpus = cpus)),
  assoc_network_vulnerability = quote(assoc_network_vulnerability(net, cpus = cpus)),
  assoc_network_random = quote(assoc_network_random(net, n_random = 5L, n_swaps = 2L, cpus = cpus)),
  assoc_rmt = quote(assoc_rmt(assoc_spearman(counts), thresholds = c(0.05, 0.1), cpus = cpus)),
  assoc_pairs = quote(assoc_pairs(assoc, threshold = 0)),
  assoc_pearson = quote(assoc_pearson(counts, pseudocount = 1, permutations = 9L, cpus = cpus)),
  assoc_spearman = quote(assoc_spearman(counts, cpus = cpus)),
  balance = quote(balance(counts, c('F1', 'F2'), 3:5)),
  batch_correct = quote(batch_correct(counts, 'combat_seq', 'grp', ~ x, meta, cpus = cpus)),
  berger = quote(berger(counts, cpus = cpus)),
  beta_div = quote(beta_div(ec, 'euclidean', tree = tree, cpus = cpus)),
  beta_div_rarefied = quote(beta_div_rarefied(ec, 'euclidean', tree = tree, depth = 40, times = 3, cpus = cpus)),
  beta_mntd = quote(beta_mntd(ec, tree, cpus = cpus)),
  beta_mpd = quote(beta_mpd(ec, tree, cpus = cpus)),
  beta_nti = quote(beta_nti(ec, tree, n_draws = 9L, cpus = cpus)),
  beta_partition = quote(beta_partition(counts, cpus = cpus)),
  beta_partition_multi = quote(beta_partition_multi(counts, cpus = cpus)),
  bhattacharyya = quote(bhattacharyya(counts, cpus = cpus)),
  binomial_deviance = quote(binomial_deviance(counts, cpus = cpus)),
  bioenv = quote(bioenv(dm, meta[, c('x', 'day')], cpus = cpus)),
  blas_threads = quote(blas_threads(counts)),
  bray = quote(bray(counts, cpus = cpus)),
  bray_balanced = quote(bray_balanced(counts, cpus = cpus)),
  bray_gradient = quote(bray_gradient(counts, cpus = cpus)),
  brillouin = quote(brillouin(counts, cpus = cpus)),
  bwpd = quote(bwpd(ec, tree, cpus = cpus)),
  ca = quote(ca(counts, cpus = cpus)),
  canberra = quote(canberra(counts, cpus = cpus)),
  cao = quote(cao(counts, cpus = cpus)),
  capda = quote(capda(dm, 'grp', meta, permutations = 9, cpus = cpus)),
  capscale = quote(capscale(dm, "grp", meta, cpus = cpus)),
  cca = quote(cca(counts, 'grp', meta, permutations = 9, cpus = cpus)),
  chao1 = quote(chao1(counts, cpus = cpus)),
  chao_jaccard = quote(chao_jaccard(counts, cpus = cpus)),
  chebyshev = quote(chebyshev(counts, cpus = cpus)),
  chisq_distance = quote(chisq_distance(counts, cpus = cpus)),
  chord = quote(chord(counts, cpus = cpus)),
  clark = quote(clark(counts, cpus = cpus)),
  coda_dendrogram = quote(coda_dendrogram(counts, cpus = cpus)),
  coda_lasso = quote(coda_lasso(counts, 'x', meta, n_folds = 3, cpus = cpus)),
  coda_lasso_pairwise = quote(coda_lasso_pairwise(counts, 'x', meta, n_folds = 3, cpus = cpus)),
  combat = quote(combat(counts, 'grp', ~ x, meta, norm = 'clr', cpus = cpus)),
  combat_seq = quote(combat_seq(counts, 'grp', ~ x, meta, cpus = cpus)),
  plot_composition = quote(plot_composition(counts, cpus = cpus)),
  composition_power = quote(suppressWarnings(composition_power(counts, 'grp', meta, sizes = c(3, 5), n_draws = 10, cpus = cpus))),
  conqur = quote(conqur(counts, 'grp', ~ x, meta, taus = seq(0.1, 0.9, by = 0.1), cpus = cpus)),
  conqur_tune = quote(conqur_tune(counts, 'grp', data = meta, prevalence = c(0, 1), quantile_type = 'standard', taus = c(0.25, 0.5, 0.75), cpus = cpus)),
  core_abundance = quote(core_abundance(counts, cpus = cpus)),
  core_features = quote(core_features(counts, cpus = cpus)),
  ctf = quote(ctf(cz, 'subj', 'day', meta, cpus = cpus)),
  core_occupancy = quote(core_occupancy(counts, cpus = cpus)),
  corncob = quote(corncob(xd, groups = g12, variability = TRUE, cpus = cpus)),
  rademu = quote(rademu(xd, groups = g12, cpus = cpus)),
  count_ord = quote(count_ord(counts, 'pca', cpus = cpus)),
  count_rollup = quote(count_rollup(counts, rep(c('a', 'b', 'c'), 4), cpus = cpus)),
  filter_features = quote(filter_features(counts, detection = 0.1, prevalence = 3, cpus = cpus)),
  cross_assoc = quote(cross_assoc(counts[1:10, 1:5], data.frame(a = 1:10, b = (1:10)^2, c = c(5:1, 1:5)), cpus = cpus)),
  halla = quote(halla(counts[, 1:5], counts[, 6:10] + counts[, 1:5], cpus = cpus)),
  da_lm = quote(da_lm(cz, ~ grp + x, meta, term = 'grp', cpus = cpus)),
  da_sensitivity = quote(da_sensitivity(counts, 'da_ttest', groups = 'grp', data = meta, pseudocount = TRUE, cpus = cpus)),
  da_table = quote(da_table(da_ttest(counts, 'grp', meta, cpus = cpus))),
  da_test = quote(da_test(counts, 'da_lm', 'grp', meta, cpus = cpus)),
  da_ttest = quote(da_ttest(dm, "grp", meta, cpus = cpus)),
  da_wilcoxon = quote(da_wilcoxon(dm, "grp", meta, cpus = cpus)),
  dbmem = quote(dbmem(counts, cpus = cpus)),
  dbrda = quote(dbrda(dm, "grp", meta, cpus = cpus)),
  dca = quote(dca(counts, cpus = cpus)),
  decontam = quote(decontam(counts, conc, neg, cpus = cpus)),
  decontam_not = quote(decontam_not(counts, neg, cpus = cpus)),
  deseq2 = quote(deseq2(xd, groups = g12, fit_type = 'mean', cpus = cpus)),
  deseq2_lrt = quote(deseq2_lrt(xd, groups = g12, fit_type = 'mean', cpus = cpus)),
  diablo = quote(diablo(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = 2, cpus = cpus)),
  diablo_tune = quote(diablo_tune(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = c(1, 2), n_axes = 1, n_folds = 2, n_repeats = 1, cpus = cpus)),
  diffusion_map = quote(diffusion_map(dm, cpus = cpus)),
  dirmult_lm = quote(dirmult_lm(counts, ~ grp + x, meta, n_draws = 8L, cpus = cpus)),
  dirmult_ttest = quote(dirmult_ttest(counts, 'grp', meta, n_draws = 8L, cpus = cpus)),
  dist_ord = quote(dist_ord(dm, 'pcoa', cpus = cpus)),
  dist_test = quote(dist_test(dm, 'permanova', 'grp', meta, permutations = 9, cpus = cpus)),
  divergence = quote(divergence(counts, cpus = cpus)),
  dmm = quote(dmm(counts, n_types = 1:2, cpus = cpus)),
  dominance = quote(dominance(counts, cpus = cpus)),
  dpcoa = quote(dpcoa(ec, tree, cpus = cpus)),
  edger = quote(edger(xd * 3, groups = g12, cpus = cpus)),
  edger_exact = quote(edger_exact(xd * 3, groups = g12, cpus = cpus)),
  edger_lrt = quote(edger_lrt(xd * 3, groups = g12, cpus = cpus)),
  elastic_net = quote(elastic_net(counts, 'x', meta, n_folds = 3, cpus = cpus)),
  enterotype = quote(enterotype(counts, n_types = 2:3, cpus = cpus)),
  envfit = quote(envfit(ord, meta[, c('x', 'grp')], permutations = 9, cpus = cpus)),
  euclidean = quote(euclidean(counts, cpus = cpus)),
  faith = quote(faith(ec, tree, cpus = cpus)),
  fastancom = quote(suppressWarnings(fastancom(cz, ~ grp + x, meta, term = 'grp', cpus = cpus))),
  feature_assoc = quote(feature_assoc(counts, 'rho_p', cpus = cpus)),
  feature_volatility = quote(feature_volatility(counts, 'subj', 'day', 'grp', meta, n_trees = 10L, n_bootstraps = 20L, cpus = cpus)),
  first_differences = quote(first_differences(shan, 'subj', 'day', meta)),
  first_distances = quote(first_distances(dm, 'subj', 'day', meta, baseline = 0)),
  dysbiosis_score = quote(dysbiosis_score(dm, 'grp', 'a', meta, subjects = 'subj')),
  fisher = quote(fisher(counts, cpus = cpus)),
  backward_select = quote(backward_select(adiv, ~ grp + x + (1 | subj), meta, cpus = cpus)),
  forward_select = quote(forward_select(counts, ~ grp + x, meta, norm = 'hellinger', permutations = 9, alpha = 1, cpus = cpus)),
  plot_frequency = quote(plot_frequency(counts, 'F1', conc, neg)),
  generalized_unifrac = quote(generalized_unifrac(ec, tree, cpus = cpus)),
  geo_dist = quote(geo_dist(cbind(c(0, 10, 20), c(0, 5, 10)), cpus = cpus)),
  gini = quote(gini(counts, cpus = cpus)),
  goods_coverage = quote(goods_coverage(counts, cpus = cpus)),
  gower = quote(gower(counts, cpus = cpus)),
  hamming = quote(hamming(counts, cpus = cpus)),
  heip = quote(heip(counts, cpus = cpus)),
  hellinger = quote(hellinger(counts, cpus = cpus)),
  hill = quote(hill(counts, cpus = cpus)),
  hill_extrapolation = quote(hill_extrapolation(counts, n_depths = 6, n_bootstraps = 2, cpus = cpus)),
  hill_phylo = quote(hill_phylo(ec, tree, cpus = cpus)),
  hill_standardize = quote(hill_standardize(counts, n_bootstraps = 2, cpus = cpus)),
  horn = quote(horn(counts, cpus = cpus)),
  ilr = quote(ilr(counts, cpus = cpus)),
  indicator_species = quote(indicator_species(cz, 'grp', meta, permutations = 29, cpus = cpus)),
  inv_simpson = quote(inv_simpson(counts, cpus = cpus)),
  is_mieco = quote(is_mieco(ord, 'ord')),
  result_parts = quote(result_parts(ord)),
  isomap = quote(isomap(dm, cpus = cpus)),
  jaccard = quote(jaccard(counts, cpus = cpus)),
  jaccard_nestedness = quote(jaccard_nestedness(counts, cpus = cpus)),
  jaccard_turnover = quote(jaccard_turnover(counts, cpus = cpus)),
  jensen = quote(jensen(counts, cpus = cpus)),
  jsd = quote(jsd(counts, cpus = cpus)),
  kulczynski = quote(kulczynski(counts, cpus = cpus)),
  largevis = quote(largevis(dm, n_epochs = 20, cpus = cpus)),
  lda = quote(lda(counts, "grp", meta, cpus = cpus)),
  lefse = quote(lefse(cz, 'grp', meta, n_bootstraps = 5L, cpus = cpus)),
  limma = quote(limma(xd, groups = g12, cpus = cpus)),
  limma_voom = quote(limma_voom(xd * 3, groups = g12, cpus = cpus)),
  linda = quote(suppressWarnings(linda(cz, ~ grp + x, meta, cpus = cpus))),
  list_alpha_tests = quote(list_alpha_tests()),
  list_batch_corrections = quote(list_batch_corrections()),
  list_count_ords = quote(list_count_ords()),
  list_da_tests = quote(list_da_tests()),
  list_dist_ords = quote(list_dist_ords()),
  list_dist_tests = quote(list_dist_tests()),
  list_feature_assocs = quote(list_feature_assocs()),
  list_methods = quote(list_methods('dist_ord')),
  list_references = quote(list_references('bray1957')),
  list_metrics = quote(list_metrics()),
  list_norms = quote(list_norms()),
  list_gradients = quote(list_gradients()),
  list_wrappers = quote(list_wrappers()),
  list_zero_replacements = quote(list_zero_replacements()),
  log_ratio = quote(log_ratio(counts, c('F1', 'F2'), 3:5)),
  methods_text = quote(methods_text(ord)),
  log_ratio_features = quote(log_ratio_features(pca(counts), n = 2)),
  lorentzian = quote(lorentzian(counts, cpus = cpus)),
  maaslin2 = quote(maaslin2(cz, ~ grp + x, meta, min_prevalence = 0, cpus = cpus)),
  maaslin3 = quote(maaslin3(cz, ~ grp + x, meta, n_draws = 50L, cpus = cpus)),
  mahalanobis_distance = quote(mahalanobis_distance(counts, cpus = cpus)),
  manhattan = quote(manhattan(counts, cpus = cpus)),
  mantel = quote(mantel(dm, 'x', meta, permutations = 9, cpus = cpus)),
  mantel_correlogram = quote(mantel_correlogram(dm, cbind(meta$x, rep(1:4, 5)), permutations = 9, cpus = cpus)),
  stochasticity_ratio = quote(stochasticity_ratio(counts, 'grp', meta, n_draws = 9, n_bootstraps = 9, cpus = cpus)),
  distance_decay = quote(distance_decay(dm, cbind(meta$x, rep(1:4, 5)), 'grp', meta, permutations = 9, n_draws = 9, cpus = cpus)),
  icamp = quote(icamp(ec, tree, min_bin_size = 2L, n_draws = 9L, cpus = cpus)),
  phylo_signal = quote(phylo_signal(ec, data.frame(row.names = rownames(ec), ox = c(5, 6, 8, 1), t = c(1, 4, 2, 3)), tree = tree, n_classes = 3, permutations = 9, cpus = cpus)),
  mantel_partial = quote(mantel_partial(dm, 'x', rep(1:4, 5), meta, permutations = 9, cpus = cpus)),
  mantel_regression = quote(mantel_regression(dm ~ x + grp, data = meta, permutations = 9, cpus = cpus)),
  margalef = quote(margalef(counts, cpus = cpus)),
  match_alpha_test = quote(match_alpha_test('kruskal')),
  match_batch_correction = quote(match_batch_correction('combat')),
  match_count_ord = quote(match_count_ord('pca')),
  match_da_test = quote(match_da_test('linda')),
  match_dist_ord = quote(match_dist_ord('pcoa')),
  match_dist_test = quote(match_dist_test('permanova')),
  match_feature_assoc = quote(match_feature_assoc('sparcc')),
  match_metric = quote(match_metric('bray')),
  match_norm = quote(match_norm('clr')),
  match_zero_replacement = quote(match_zero_replacement('mult')),
  matusita = quote(matusita(counts, cpus = cpus)),
  mcintosh = quote(mcintosh(counts, cpus = cpus)),
  mcintosh_evenness = quote(mcintosh_evenness(counts, cpus = cpus)),
  mieco_cli = quote(mieco_cli(c('schema', 'n_cpus'))),
  mieco_check = quote(mieco_check('pcoa', list(n_axes = 2))),
  mieco_resolve = quote(mieco_resolve('pcoa', list(n_axes = 2))),
  mieco_data = quote(mieco_data(counts, meta)),
  mieco_schema = quote(mieco_schema('pcoa')),
  mds = quote(mds(dm, n_starts = 1, max_iters = 50, cpus = cpus)),
  menhinick = quote(menhinick(counts, cpus = cpus)),
  metagenomeseq = quote(metagenomeseq(xm, g12, cpus = cpus)),
  metagenomeseq_zig = quote(metagenomeseq_zig(xm, groups = g12, cpus = cpus)),
  minkowski = quote(minkowski(counts, cpus = cpus)),
  mirkat = quote(mirkat(dm, 'x', meta, cpus = cpus)),
  mmuphin = quote(mmuphin(counts, 'grp', ~ x, meta, cpus = cpus)),
  mntd = quote(mntd(ec, tree, cpus = cpus)),
  mntd_ses = quote(mntd_ses(ec, tree, n_draws = 9L, cpus = cpus)),
  moran_i = quote(moran_i('x', dm, meta, permutations = 9, cpus = cpus)),
  morisita = quote(morisita(counts, cpus = cpus)),
  motyka = quote(motyka(counts, cpus = cpus)),
  mountford = quote(mountford(counts, cpus = cpus)),
  mpd = quote(mpd(ec, tree, cpus = cpus)),
  mpd_ses = quote(mpd_ses(ec, tree, n_draws = 9L, cpus = cpus)),
  mrpp = quote(mrpp(dm, 'grp', meta, permutations = 9, cpus = cpus)),
  n_cpus = quote(n_cpus()),
  neutral_model = quote(neutral_model(nc, 'grp', meta, cpus = cpus)),
  niche_breadth = quote(niche_breadth(counts, cpus = cpus)),
  niche_breadth_community = quote(niche_breadth_community(counts, cpus = cpus)),
  niche_breadth_test = quote(niche_breadth_test(counts, groups = 'grp', data = meta, n_draws = 9L, cpus = cpus)),
  nmds = quote(nmds(dm, n_starts = 1, max_iters = 50, cpus = cpus)),
  nmit = quote(nmit(dm, "grp", meta, cpus = cpus)),
  nodf = quote(nodf(counts)),
  nodf_test = quote(nodf_test(ec, n_draws = 9L, cpus = cpus)),
  normalize = quote(normalize(counts, 'percent', cpus = cpus)),
  normalized_unifrac = quote(normalized_unifrac(ec, tree, cpus = cpus)),
  observed = quote(observed(counts, cpus = cpus)),
  ochiai = quote(ochiai(counts, cpus = cpus)),
  oplsda = quote(oplsda(dm, "grp", meta, cpus = cpus)),
  pacmap = quote(pacmap(dm, n_neighbors = 5, n_iters = 20, cpus = cpus)),
  split_level = quote(split_level(alpha_kruskal(adiv, 'g3', meta, split = 'grp', cpus = cpus), 'b')),
  pairwise_letters = quote(pairwise_letters(alpha_kruskal(adiv, 'g3', meta, pairwise = TRUE, cpus = cpus))),
  pca = quote(pca(counts, cpus = cpus)),
  pcoa = quote(pcoa(dm, cpus = cpus)),
  ord_biplot = quote(ord_biplot(ord, counts, cpus = cpus)),
  ord_surface = quote(ord_surface(ord, 'F1', as.data.frame(counts), n_knots = 4L, n_grid = 11L)),
  percentile_norm = quote(percentile_norm(counts, 'grp', 'g3', 'a', meta, min_controls = 2L, cpus = cpus)),
  permanova = quote(permanova(dm, 'grp', meta, permutations = 9, cpus = cpus)),
  permanova_power = quote(permanova_power(dm, 'grp', meta, sizes = c(3, 5), n_draws = 10, permutations = 29, cpus = cpus)),
  permdisp = quote(permdisp(dm, 'grp', meta, permutations = 9, cpus = cpus)),
  phi_s = quote(phi_s(counts, cpus = cpus)),
  phate = quote(phate(dm, cpus = cpus)),
  philr = quote(philr(ec, tree, cpus = cpus)),
  philr_distance = quote(philr_distance(ec, tree, cpus = cpus)),
  pielou = quote(pielou(counts, cpus = cpus)),
  plsda = quote(plsda(dm, "grp", meta, cpus = cpus)),
  principal_response_curves = quote(principal_response_curves(counts, rep(c('c', 'd1', 'd2', 'c'), 5), rep(1:5, each = 4), norm = 'hellinger', n_axes = 2, permutations = 9, cpus = cpus)),
  procrustes = quote(procrustes(ord, pcoa(dm, n_axes = 2), cpus = cpus)),
  procrustes_test = quote(procrustes_test(ord, pcoa(dm, n_axes = 2), permutations = 9, cpus = cpus)),
  coinertia = quote(coinertia(counts, meta[c('x', 'day')] + 1, permutations = 9, cpus = cpus)),
  psym_chisq = quote(psym_chisq(counts, cpus = cpus)),
  qmp_rarefy = quote(qmp_rarefy(counts, seq(1, 2, length.out = 20) * 1e9, cpus = cpus)),
  qmp_scale = quote(qmp_scale(counts, seq(1, 2, length.out = 20) * 1e9, cpus = cpus)),
  random_forest = quote(random_forest(counts, 'grp', meta, n_trees = 25, n_folds = 2, cpus = cpus)),
  rarefaction_curve = quote(rarefaction_curve(counts, c('observed', 'shannon'), n_depths = 5, times = 2, cpus = cpus)),
  rarefy = quote(rarefy(counts, cpus = cpus)),
  raup_crick = quote(raup_crick(counts, cpus = cpus)),
  raup_crick_bray = quote(raup_crick_bray(ec, n_draws = 9L, cpus = cpus)),
  raup_crick_null = quote(raup_crick_null(ec, n_draws = 9L, cpus = cpus)),
  rda = quote(rda(counts, cpus = cpus)),
  prune_tree = quote(prune_tree(tree, ec[, 1:4])),
  titan = quote(titan(counts, 'x', meta, permutations = 9L, n_bootstraps = 3L, cpus = cpus)),
  read_biom = quote(read_biom({ file <- tempfile(); write_biom(mieco::ex_counts, file); file })),
  write_biom = quote(write_biom(mieco::ex_counts, tempfile())),
  read_result = quote(read_result({ file <- tempfile(); write_result(ord, file); file })),
  write_result = quote(write_result(ord, tempfile())),
  save_plot = quote(save_plot(ord, tempfile(fileext = '.svg'))),
  read_moxi = quote(read_moxi(system.file('extdata', 'example.moxi', package = 'mieco'))),
  read_tree = quote(read_tree('((A:1,B:2):1,C:3);')),
  renyi = quote(renyi(counts, cpus = cpus)),
  replace_zeros = quote(replace_zeros(cz, 'mult')),
  replace_zeros_bl = quote(replace_zeros_bl(counts)),
  replace_zeros_czm = quote(replace_zeros_czm(counts)),
  replace_zeros_gbm = quote(replace_zeros_gbm(counts)),
  replace_zeros_mult = quote(replace_zeros_mult(counts)),
  replace_zeros_sq = quote(replace_zeros_sq(counts)),
  rho_p = quote(rho_p(counts, cpus = cpus)),
  robust_aitchison = quote(robust_aitchison(counts, cpus = cpus)),
  root_midpoint = quote(root_midpoint(tree)),
  rpca = quote(rpca(counts, cpus = cpus)),
  rpca_joint = quote(rpca_joint(list(a = counts[, 1:6], b = counts[, 7:12]), n_test_samples = 3L, cpus = cpus)),
  rpca_phylo = quote(rpca_phylo(ec, tree, cpus = cpus)),
  secom_dcor = quote(suppressWarnings(secom_dcor(counts, permutations = 9L, cpus = cpus))),
  secom_pearson = quote(suppressWarnings(secom_pearson(counts, n_splits = 2L, cpus = cpus))),
  secom_spearman = quote(suppressWarnings(secom_spearman(counts, n_splits = 2L, cpus = cpus))),
  shannon = quote(shannon(counts, cpus = cpus)),
  shannon_phylo = quote(shannon_phylo(ec, tree, cpus = cpus)),
  shared_features = quote(shared_features(dm, "grp", meta, cpus = cpus)),
  simper = quote(simper(counts, 'grp', meta, permutations = 9, cpus = cpus)),
  simpson = quote(simpson(counts, cpus = cpus)),
  simpson_evenness = quote(simpson_evenness(counts, cpus = cpus)),
  size_factors = quote(size_factors(counts, 'css', cpus = cpus)),
  soergel = quote(soergel(counts, cpus = cpus)),
  soergel_balanced = quote(soergel_balanced(counts, cpus = cpus)),
  soergel_gradient = quote(soergel_gradient(counts, cpus = cpus)),
  sorensen = quote(sorensen(counts, cpus = cpus)),
  sorensen_nestedness = quote(sorensen_nestedness(counts, cpus = cpus)),
  sorensen_turnover = quote(sorensen_turnover(counts, cpus = cpus)),
  sourcetracker = quote(sourcetracker(counts, ifelse(meta$x < 0.8, meta$grp, NA), depth = 20L, n_restarts = 1L, n_burnin = 5L, cpus = cpus)),
  feast = quote(feast(counts, ifelse(meta$x < 0.8, meta$grp, NA), environments = TRUE, cpus = cpus)),
  sparcc = quote(sparcc(counts[, 1:10], n_draws = 5L, cpus = cpus)),
  species_accumulation = quote(species_accumulation(counts, cpus = cpus)),
  species_pool = quote(species_pool(counts, cpus = cpus)),
  species_pool_accumulation = quote(species_pool_accumulation(counts, permutations = 9, cpus = cpus)),
  spiec_easi_glasso = quote(spiec_easi_glasso(counts, n_lambdas = 6L, n_subsamples = 4L, cpus = cpus)),
  spiec_easi_mb = quote(spiec_easi_mb(counts, n_lambdas = 6L, n_subsamples = 4L, cpus = cpus)),
  splsda = quote(splsda(dm, "grp", meta, cpus = cpus)),
  splsda_tune = quote(splsda_tune(counts, 'grp', meta, n_features = c(2, 4), n_axes = 2, n_folds = 2, n_repeats = 1, cpus = cpus)),
  squared_chisq = quote(squared_chisq(counts, cpus = cpus)),
  squared_chord = quote(squared_chord(counts, cpus = cpus)),
  squared_euclidean = quote(squared_euclidean(counts, cpus = cpus)),
  squares = quote(squares(counts, cpus = cpus)),
  strong = quote(strong(counts, cpus = cpus)),
  structural_zeros = quote(structural_zeros(dm, "grp", meta)),
  subject_summary = quote(subject_summary(shan, 'subj', 'day', meta)),
  plot_ternary = quote(plot_ternary(counts, parts = list(1, 2, NA), groups = 'grp', data = meta)),
  topsoe = quote(topsoe(counts, cpus = cpus)),
  plot_tree = quote(plot_tree(counts)),
  tsallis = quote(tsallis(counts, cpus = cpus)),
  tsne = quote(tsne(dm, perplexity = 5, max_iters = 50, cpus = cpus)),
  umap = quote(umap(dm, n_neighbors = 5, n_epochs = 20, cpus = cpus)),
  unweighted_unifrac = quote(unweighted_unifrac(ec, tree, cpus = cpus)),
  valencia = quote(valencia(counts, cpus = cpus)),
  variance_adjusted_unifrac = quote(variance_adjusted_unifrac(ec, tree, cpus = cpus)),
  variation_array = quote(variation_array(counts, cpus = cpus)),
  varpart = quote(varpart(counts, ~ grp, ~ x, data = meta, norm = 'hellinger', cpus = cpus)),
  varpart_hierarchical = quote(varpart_hierarchical(counts, ~ grp + x, data = meta, norm = 'hellinger', cpus = cpus)),
  vif = quote(vif(rda(counts, ~ grp + x, data = meta, cpus = cpus))),
  vlr = quote(vlr(counts, cpus = cpus)),
  volatility = quote(volatility(shan, 'subj', 'day', 'grp', meta, n_bootstraps = 20L)),
  wave_hedges = quote(wave_hedges(counts, cpus = cpus)),
  weighted_beta_mntd = quote(weighted_beta_mntd(ec, tree, cpus = cpus)),
  weighted_beta_mpd = quote(weighted_beta_mpd(ec, tree, cpus = cpus)),
  weighted_mntd = quote(weighted_mntd(ec, tree, cpus = cpus)),
  weighted_mpd = quote(weighted_mpd(ec, tree, cpus = cpus)),
  weighted_nodf = quote(weighted_nodf(counts)),
  weighted_unifrac = quote(weighted_unifrac(ec, tree, cpus = cpus)),
  zero_pattern = quote(zero_pattern(counts))
)


# A split call (?mieco_split) of functions that take `split`: regression.r
# stores their results too, as "<function>:split". (Not alpha_gam()'s: few
# samples per level leave mgcv's smoothing to the BLAS.)
SPLIT_PROBES <- list(
  alpha_wilcoxon = quote(alpha_wilcoxon(adiv, 'grp', meta, split = 'g3', cpus = cpus)),
  alpha_ttest    = quote(alpha_ttest(adiv, 'grp', meta, split = 'g3', split_adjust = 'level', cpus = cpus)),
  alpha_kruskal  = quote(alpha_kruskal(adiv, 'g3', meta, pairwise = TRUE, split = 'grp', cpus = cpus)),
  alpha_cor      = quote(alpha_cor(adiv, 'x', meta, p_adjust = 'BH', split = 'grp', cpus = cpus)),
  alpha_lm       = quote(alpha_lm(adiv, ~ g3 + x, meta, term = 'g3', pairwise = TRUE, split = 'grp', cpus = cpus)),
  alpha_clme     = quote(alpha_clme(adiv, groups = 'day', data = meta, n_bootstraps = 100L, split = 'grp', cpus = cpus)),
  alpha_test     = quote(alpha_test(adiv, 'kruskal', 'g3', meta, split = c(rep('u', 8), rep('v', 11), 'w'), cpus = cpus)),

  # Tests of distances.
  permanova      = quote(permanova(dm, ~ grp + x, meta, by = 'terms', permutations = 99, split = rep(c('u', 'v'), 10), cpus = cpus)),
  anosim         = quote(anosim(dm, 'g3', meta, pairwise = TRUE, permutations = 9, p_adjust = 'BH', split = 'grp', cpus = cpus)),
  mrpp           = quote(mrpp(dm, 'g3', meta, permutations = 99, split = 'grp', cpus = cpus)),
  permdisp       = quote(permdisp(dm, 'g3', meta, pairwise = TRUE, permutations = 9, split = 'grp', split_adjust = 'level', cpus = cpus)),
  mirkat         = quote(mirkat(list(bray = dm, canberra = canberra(counts)), 'x', meta, permutations = 99, split = 'grp', cpus = cpus)),
  mantel         = quote(mantel(dm, 'x', meta, permutations = 99, split = 'grp', cpus = cpus)),
  mantel_partial = quote(mantel_partial(dm, 'x', 'day', meta, permutations = 99, split = 'grp', cpus = cpus)),
  dist_test      = quote(dist_test(dm, 'permanova', 'x', meta, permutations = 99, split = c(rep('u', 8), rep('v', 11), 'w'), cpus = cpus)),

  # Differential abundance: two groups, a model, and those that decide again.
  da_ttest       = quote(da_ttest(cz, 'grp', meta, split = rep(c('u', 'v'), 10), cpus = cpus)),
  da_lm          = quote(da_lm(cz, ~ grp * x, meta, term = 'grp', pairwise = TRUE, split = rep(c('u', 'v'), 10), cpus = cpus)),
  linda          = quote(linda(cz, ~ x, meta, split = 'grp', split_adjust = 'level', cpus = cpus)),
  deseq2         = quote(deseq2(xd, groups = g12, fit_type = 'mean', split = rep(c('u', 'v'), 6), cpus = cpus)),
  ancombc2       = quote(ancombc2(cz, 'grp', meta, split = rep(c('u', 'v'), 10), cpus = cpus)),
  maaslin3       = quote(maaslin3(cz, ~ x, meta, n_draws = 50L, split = 'grp', cpus = cpus)),
  dirmult_ttest  = quote(dirmult_ttest(counts, 'grp', meta, n_draws = 8L, split = rep(c('u', 'v'), 10), cpus = cpus)),
  da_test        = quote(da_test(cz, 'ancom', 'grp', meta, split = rep(c('u', 'v', 'v', 'w', 'w'), 4), cpus = cpus)),

  # Ordinations, and what is fitted to them.
  pcoa           = quote(pcoa(dm, data = meta, split = 'grp', cpus = cpus)),
  capda          = quote(capda(dm, 'grp', meta, n_pcoa_axes = 2, permutations = 99, split = rep(c('u', 'v'), 10), cpus = cpus)),
  dbrda          = quote(dbrda(dm, ~ g3 + x, meta, split = 'grp', cpus = cpus)),
  pca            = quote(pca(counts, norm = 'clr', data = meta, split = 'grp', cpus = cpus)),
  cca            = quote(cca(counts, 'g3', meta, permutations = 9, split = 'grp', cpus = cpus)),
  envfit         = quote(envfit(pcoa(dm, data = meta, split = 'grp'), meta[, c('x', 'g3')], permutations = 99, cpus = cpus)),
  ord_biplot     = quote(ord_biplot(pcoa(dm, data = meta, split = 'grp'), counts, cpus = cpus)),

  # Curves, features and samples; two configurations; forests. (A level of 'w'
  # has one sample.)
  rarefaction_curve = quote(rarefaction_curve(counts, c('observed', 'shannon'), n_depths = 4, times = 2, data = meta, split = 'grp', cpus = cpus)),
  species_accumulation = quote(species_accumulation(counts, groups = 'grp', data = meta, split = rep(c('u', 'v'), 10), cpus = cpus)),
  species_pool_accumulation = quote(species_pool_accumulation(cz, permutations = 5, split = c(rep('u', 8), rep('v', 11), 'w'), cpus = cpus)),
  hill_extrapolation = quote(hill_extrapolation(counts, q = 0, incidence = TRUE, n_bootstraps = 3, data = meta, split = 'grp', cpus = cpus)),
  permanova_power = quote(permanova_power(dm, 'grp', meta, n_draws = 5, permutations = 19, alpha = 0.1, split = rep(c('u', 'v'), 10), cpus = cpus)),
  alpha_power    = quote(alpha_power(adiv, 'grp', meta, sizes = c(5, 10), split = rep(c('u', 'v'), 10), cpus = cpus)),
  core_features  = quote(core_features(cz, data = meta, split = 'grp', cpus = cpus)),
  core_occupancy = quote(core_occupancy(cz, data = meta, split = 'grp', cpus = cpus)),
  abundance_classes = quote(abundance_classes(cz, data = meta, split = 'grp', cpus = cpus)),
  neutral_model  = quote(neutral_model(cz, data = meta, split = 'grp', cpus = cpus)),
  assoc_cohesion = quote(assoc_cohesion(counts, n_draws = 3L, data = meta, split = 'grp', cpus = cpus)),
  beta_partition = quote(beta_partition(cz, data = meta, split = 'grp', cpus = cpus)),
  beta_partition_multi = quote(beta_partition_multi(cz, n_sites = 4, n_draws = 5L, data = meta, split = 'grp', cpus = cpus)),
  distance_decay = quote(distance_decay(dm, 'x', groups = 'g3', data = meta, permutations = 9, n_draws = 20, split = 'grp', cpus = cpus)),
  stochasticity_ratio = quote(stochasticity_ratio(counts, 'g3', meta, n_draws = 5L, n_bootstraps = 9L, split = 'grp', cpus = cpus)),
  assembly_processes = quote(assembly_processes(ec, tree, n_draws = 9L, split = c('u', 'u', 'v', 'v'), cpus = cpus)),
  mantel_correlogram = quote(mantel_correlogram(dm, 'x', meta, n_classes = 4, permutations = 19, split = 'grp', cpus = cpus)),
  dysbiosis_score = quote(dysbiosis_score(dm, 'grp', 'a', meta, split = rep(c('u', 'v'), 10))),
  first_differences = quote(first_differences(shan, 'subj', 'day', meta, split = c(rep('u', 8), rep('v', 12)))),
  first_distances = quote(first_distances(dm, 'subj', 'day', meta, split = c(rep('u', 8), rep('v', 12)))),
  volatility     = quote(volatility(shan, 'subj', 'day', data = meta, n_bootstraps = 5L, split = 'grp')),
  feast          = quote(feast(counts, rep(c('p', NA), 10), data = meta, environments = TRUE, split = 'grp', cpus = cpus)),
  random_forest  = quote(random_forest(counts, 'grp', meta, n_trees = 10, n_folds = 2, split = rep(c('u', 'v'), 10), cpus = cpus)),
  coinertia      = quote(coinertia(counts, c('x', 'day'), meta, permutations = 19, split = 'grp', cpus = cpus)),
  procrustes_test = quote(procrustes_test(dm, canberra(counts), permutations = 19, data = meta, split = 'grp', cpus = cpus)) )


# Results for the plots of kinds that SCHEMA_PROBES's results don't have:
# test-mieco_schema.r draws each plot of each kind with the first result
# (of these, after SCHEMA_PROBES's) that has it.
SCHEMA_PLOT_PROBES <- list(
  core_groups   = quote(core_features(counts, 'grp', meta, cpus = cpus)),
  da_table      = quote(plot_input('volcano', da_table(da_ttest(counts, 'grp', meta, cpus = cpus)))),
  lefse_tree    = quote(lefse(cz, 'grp', meta, n_bootstraps = 5L, cpus = cpus,
                              taxonomy = paste0('k__K;p__P', rep(1:3, 4), ';g__', colnames(cz))) ),
  mirkat_null   = quote(mirkat(dm, 'x', meta, p_method = 'permutation', permutations = 9, cpus = cpus)),
  forest_reg    = quote(random_forest(counts, 'x', meta, n_trees = 25, n_folds = 2, cpus = cpus)),
  forest_tuned  = quote(random_forest(counts, 'grp', meta, n_trees = 10, n_folds = 2, max_features = c(1, 'sqrt'), cpus = cpus)),
  lasso_binom   = quote(coda_lasso(counts, 'grp', meta, n_folds = 3, cpus = cpus)),
  lasso_pw_binom = quote(coda_lasso_pairwise(counts, 'grp', meta, n_folds = 3, cpus = cpus)),
  enet_binom    = quote(elastic_net(counts, 'grp', meta, n_folds = 3, cpus = cpus)),
  accum_random  = quote(species_accumulation(counts, method = 'random', permutations = 9, cpus = cpus)),
  gam_pairs     = quote(alpha_gam(adiv[, 'simpson'], ~ grp + s(x, k = 5), meta, term = 'grp', pairwise = TRUE)),
  gam_numeric   = quote(alpha_gam(adiv[, 'simpson'], groups = 'x', data = meta))
)

# For the functions whose probe above gives them no count table, a call
# that does, to observe what values it may hold (`count_values`).
SCHEMA_VALUES_PROBES <- list(
  ctf               = quote(ctf(counts[-1, ], 'subj', 'day', meta, cpus = cpus)),   # it needs a zero or a missing sample
  assoc_network_compare = quote(assoc_network_compare(net, net2, permutations = 9L, counts = counts[, 1:10], groups = 'grp', data = meta, cpus = cpus)),
  envfit            = quote(envfit(ord, meta[, c('x', 'grp')], counts = counts, permutations = 9, cpus = cpus)),
  first_differences = quote(first_differences(counts, 'subj', 'day', meta)) )


# What values the count table of `fn` may hold (mieco_schema()'s
# `count_values`), observed from its probe, in the environment `fx` of
# schema_fixtures():
#
#   'counts'       when the table plus 0.5 (no whole numbers) is refused, or
#                  draws a warning about whole numbers;
#   'proportions'  else, when multiplying each sample of the table plus 1
#                  (no zeros, so that a pseudocount doesn't hide it) by its
#                  own factor gives the same numbers, to 1e-6;
#   'abundances'   else.
#
# A function that draws is compared on what it draws: the numbers in the
# device's display list. Returns an error message, starting "error:", when
# the probe itself fails.
schema_observe_values <- function (fn, fx, entry = mieco_schema(fn)) {

  arg <- schema_source_env()$schema_counts_arg(entry$params)
  cl  <- SCHEMA_VALUES_PROBES[[fn]]
  if (is.null(cl)) cl <- SCHEMA_PROBES[[fn]]
  if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
  cl  <- match.call(get(fn, asNamespace('mieco')), cl)

  # The table the probe passes (a few pass distances, which these
  # functions read as a table: give them the counts), or a list of tables.
  tab <- cl[[arg]]
  if (identical(tab, quote(dm))) tab <- quote(counts)
  each <- function (f) {
    if (is.call(tab) && identical(tab[[1L]], quote(list))) {
      for (i in seq_along(tab)[-1L]) tab[[i]] <- f(tab[[i]])
      tab
    } else f(tab)
  }
  with_table <- function (f) { c2 <- cl; c2[[arg]] <- each(f); c2 }

  figure <- isTRUE(entry$returns$figure)
  nums   <- function (x)
    if (is.numeric(x)) as.vector(x)
    else if (is.list(x) || is.pairlist(x)) unlist(lapply(as.list(x), nums))
  values <- function (r) {
    if (inherits(r, 'recordedplot')) return (nums(r[[1L]]))
    r <- if (is.list(r) && !is.data.frame(r)) r else list(r)
    unlist(lapply(r, function (v) {
      if (is.data.frame(v)) v <- unlist(v[vapply(v, is.numeric, logical(1))])
      if (is.numeric(v)) as.vector(unclass(v)) }))
  }

  # The result (or what was drawn) and the warnings, or the error.
  run <- function (f) {
    warns <- character(0)
    if (figure) {
      grDevices::pdf(NULL)
      dev <- grDevices::dev.cur()
      grDevices::dev.control('enable')
    }
    r <- tryCatch(withCallingHandlers({
        v <- suppressMessages(eval(with_table(f), fx))
        if (figure) grDevices::recordPlot() else v
      }, warning = function (w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart('muffleWarning')
      }),
      error   = function (e) e,
      finally = if (figure) grDevices::dev.off(dev) )
    list(r = r, warns = warns)
  }

  base <- run(function (x) x)
  if (inherits(base$r, 'error')) return (paste('error:', conditionMessage(base$r)))

  frac <- run(function (x) bquote(.(x) + 0.5))
  if (inherits(frac$r, 'error') || any(grepl('whole numbers', frac$warns, fixed = TRUE)))
    return ('counts')

  pos <- run(function (x) bquote(.(x) + 1L))
  scl <- run(function (x) bquote((.(x) + 1L) * rep_len(2:5, nrow(as.matrix(.(x))))))
  for (r in list(pos, scl))
    if (inherits(r$r, 'error')) return (paste('error:', conditionMessage(r$r)))
  a <- values(pos$r)
  b <- values(scl$r)
  if (length(a) && length(a) == length(b) && isTRUE(all.equal(a, b, tolerance = 1e-6)))
    'proportions'
  else 'abundances'
}


# Values to give an argument when testing a rule (FN_RULES) that needs it
# set, by "fn$arg", else by "arg"; and changes to a function's probe call
# before its rules are tested ("fn"), or one rule's ("fn#i"). Evaluated in
# schema_fixtures().
CATERPILLAR <- quote(read_tree(paste0(paste0('(F', 1:11, ',', collapse = ''), 'F12', strrep(')', 11), ';')))
SCHEMA_RULE_VALUES <- list(
  taxa_dm      = quote(stats::dist(stats::setNames(seq_len(ncol(ec)), colnames(ec)))),
  depth        = 40L,
  coverage     = 0.9,
  radius       = 0.9,
  n_neighbors  = 5L,
  breaks       = quote(c(0, 0.25, 0.5, 0.75, 1)),
  n_classes    = 3L,
  contrast     = c('a', 'b'),
  groups       = 'grp',
  formula      = quote(~ grp + x),
  term         = 'grp',
  given        = 'x',
  lambda       = 0.1,
  mu           = 0.5,
  col_scale    = 'sqrt',
  dm           = quote(dm),
  counts       = quote(counts),
  data         = quote(meta),
  split        = quote(rep(c('u', 'v'), 10)),
  theta        = 0.1,
  zeros        = 'mult',
  pseudocount  = 0.5,
  'principal_response_curves$strata' = quote(rep(1:4, 5)),
  'permanova$strata'                 = quote(rep(1:4, 5)),
  'permanova$plots'                  = quote(rep(1:10, each = 2)),
  'backward_select$keep'             = 'x',
  'backward_select$statistic'        = 'lrt',
  'alpha_clme$nodes'                 = 2L,
  'alpha_lm$at'                      = 0.5,
  'alpha_gam$at'                     = 0.5,
  'alpha_lm$trend'                   = 'x',
  'da_lm$at'                         = 0.5,
  'da_lm$trend'                      = 'x',
  'alpha_ttest$subjects'             = quote(rep(1:10, 2)),
  'alpha_ttest$var_equal'            = TRUE,
  'alpha_wilcoxon$subjects'          = quote(rep(1:10, 2)),
  'alpha_wilcoxon$strata'            = quote(rep(1:2, 10)),
  'da_ttest$subjects'                = quote(rep(1:10, 2)),
  'da_ttest$var_equal'               = TRUE,
  'da_wilcoxon$subjects'             = quote(rep(1:10, 2)),
  'da_wilcoxon$strata'               = quote(rep(1:2, 10)),
  'mantel_regression$...'            = quote(jaccard(counts)),
  'principal_response_curves$plots'  = quote(rep(1:4, 5)),
  'assoc_network_compare$counts'     = quote(counts[, 1:10]),
  'assoc_network_compare$groups'     = quote(meta$grp),
  'coda_dendrogram$basis'            = quote(matrix(
    unlist(lapply(1:11, function (i) c(rep(0, i - 1), 1, rep(-1, 12 - i)))), 11, 12, byrow = TRUE,
    dimnames = list(NULL, colnames(counts)) )),
  'coda_dendrogram$tree'             = CATERPILLAR,
  'composition_power$pi'             = quote(rbind(a = 1:12 / 78, b = 12:1 / 78)),
  'composition_power$depths'         = 1000L,
  'dirmult_lm$load'                  = quote(seq(1, 2, length.out = 20) * 1e9),
  'dirmult_lm$load_sd'               = 0.1,
  'hill_extrapolation$groups'        = quote(meta$grp),
  'hill_standardize$groups'          = quote(meta$grp),
  'plot_abundance$groups'            = quote(meta$grp),
  'plot_ternary$parts'               = quote(list(1, 2, NA)),
  'plot_tree$groups'                 = quote(c('a', 'a', 'b', 'b')),
  'plot_tree$data'                   = quote(data.frame(row.names = rownames(ec))),
  'envfit$counts'                    = quote(counts),
  'ancombc2$bias_counts'             = quote(counts) )

SCHEMA_RULE_SETUP <- list(
  # (More samples than the probe's four, for levels to be made of.)
  'phylo_signal#3' = list(
    counts = quote(local({ e <- as.matrix(ec)[rep(1:4, 4), ] + 0:15; rownames(e) <- paste0('r', 1:16); e })),
    data   = quote(data.frame(row.names = paste0('r', 1:16), ox = c(5, 6, 8, 1) + 1:16, t = c(1, 4, 2, 3) + 16:1, lev = rep(c('u', 'v'), each = 8))),
    split  = 'lev' ),
  'deseq2'      = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'deseq2_lrt'  = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'edger'       = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'edger_lrt'   = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'limma'       = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'limma_voom'  = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'metagenomeseq_zig' = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xm), g = g12))),
  'corncob'     = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'rademu'      = list(groups = NULL, formula = quote(~ g), data = quote(data.frame(row.names = rownames(xd), g = g12))),
  'composition_power#3' = list(counts = NULL, groups = NULL, data = NULL),
  'dist_ord'    = list(method = 'dbrda', groups = 'grp', data = quote(meta)),
  'count_ord'   = list(method = 'rda', groups = 'grp', data = quote(meta)),
  'alpha_test'  = list(test = 'alpha_lm'),
  # mantel_partial tests a numeric variable.
  'dist_test#3' = list(groups = 'day'),
  'envfit#3'    = list(counts = quote(t(counts))),
  'plot_tree'   = list(tree = quote(philr(ec, tree))),
  'largevis'    = list(perplexity = 4),
  # Mahalanobis distances need more samples than features (their rule, the
  # last of beta_norm_rules()).
  'beta_div#15' = list(counts = quote(counts), tree = NULL),
  'beta_div_rarefied#14' = list(counts = quote(counts), tree = NULL),
  # The sets as a web form gives them (mieco_check() can't give `...`).
  'varpart#2'   = list('...' = NULL, sets = quote(list(a = 'grp', b = 'x'))),
  'varpart_hierarchical#2' = list('...' = NULL, sets = quote(list(a = 'grp', b = 'x'))),
  'mantel_regression' = list(dm = quote(dm), formula = quote(~ x + grp)) )
for (f in c('deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'limma', 'limma_voom', 'metagenomeseq_zig', 'corncob', 'rademu')) {
  SCHEMA_RULE_VALUES[[paste0(f, '$groups')]]  <- quote(g12)
  SCHEMA_RULE_VALUES[[paste0(f, '$term')]]    <- 'g'
  SCHEMA_RULE_VALUES[[paste0(f, '$formula')]] <- quote(~ g)
}
rm(f)


# For rule `i` of `fn`, from the probe call `cl` (every argument named):
# `base`, the call with the rule's conditions met and the rule kept; and
# `breaks`, calls that each break the rule once, named by how. With `keep`,
# an argument whose value is being checked: when the rule asks something of
# it, `base` is the call with the rule's first condition broken instead, so
# that the rule doesn't apply.
schema_rule_calls <- function (fn, i, cl, entry, fx_env = globalenv(), keep = NULL) {

  rule  <- schema_source_env()$FN_RULES[[fn]][[i]]
  specs <- stats::setNames(entry$params, vapply(entry$params, `[[`, '', 'name'))
  fmls  <- formals(get(fn, asNamespace('mieco')))

  example <- function (nm) {
    key <- paste0(fn, '$', nm)
    if (!is.null(SCHEMA_RULE_VALUES[[key]])) return (SCHEMA_RULE_VALUES[[key]])
    if (!is.null(SCHEMA_RULE_VALUES[[nm]]))  return (SCHEMA_RULE_VALUES[[nm]])
    stop('No example value for `', nm, '` of ', fn, '() in SCHEMA_RULE_VALUES.')
  }
  # The value in the call, else the default. For `...`, the unnamed
  # arguments (match.call() names every other).
  current <- function (b, nm) {
    if (nm == '...') return (schema_call_dots(b))
    if (!is.null(b[[nm]])) b[[nm]] else if (nm %in% names(fmls)) fmls[[nm]]
  }
  choices <- function (nm) {
    s <- specs[[nm]]
    if (!is.null(s$from)) vapply(s$choices, `[[`, '', 'id') else s$choices
  }
  # A value that meets condition `c`, or (`meet = FALSE`) breaks it.
  value_for <- function (c, meet = TRUE, b = cl) {
    if (!is.null(c[['is']])) {
      if (meet) return (c[['is']][[1L]])
      if (is.logical(c[['is']])) return (!c[['is']][[1L]])
      return (setdiff(choices(c$param), c[['is']])[[1L]])
    }
    if (!is.null(c[['not']])) {
      if (!meet) return (c[['not']][[1L]])
      if (is.logical(c[['not']])) return (!c[['not']][[1L]])
      ch <- setdiff(choices(c$param), c[['not']])
      if (length(ch)) return (ch[[1L]])
      return (example(c$param))
    }
    if (isTRUE(c[['not_null']])) return (if (meet) example(c$param))
    if (isTRUE(c[['is_null']]))  return (if (!meet) example(c$param))
    # Among several values; above another argument's.
    if (!is.null(c[['some']])) return (if (meet) c[['some']][[1L]] else setdiff(choices(c$param), c[['some']])[[1L]])
    if (!is.null(c[['none']])) return (if (meet) setdiff(choices(c$param), c[['none']])[[1L]] else c[['none']][[1L]])
    if (!is.null(c[['above']])) return (as.integer(eval(current(b, c[['above']]), fx_env)) + meet)
    # So many levels, or one more.
    if (!is.null(c[['n_levels']]))
      return (bquote(rep(letters[seq_len(.(c[['n_levels']] + !meet))], length.out = nrow(counts))))
    if (!is.null(c[['max_levels']]))
      return (bquote(rep(letters[seq_len(.(c[['max_levels']] + !meet))], length.out = nrow(meta))))
    lo <- c[['min']]; hi <- c[['max']]
    if (meet) {
      if (!is.null(lo)) return (if (isTRUE(c[['exclusive_min']])) lo + 1 else lo)
      return (if (isTRUE(c[['exclusive_max']])) hi - 1 else hi)
    }
    if (!is.null(lo)) return (if (isTRUE(c[['exclusive_min']])) lo else lo - 1)
    if (isTRUE(c[['exclusive_max']])) hi else hi + 1
  }
  set_arg <- function (b, nm, v) {
    if (nm == '...') {
      keep <- c(TRUE, nzchar(names(b)[-1L]))
      b    <- b[keep]
      if (!is.null(v)) b <- as.call(c(as.list(b), list(v)))
      return (b)
    }
    b[nm] <- list(v)
    b
  }
  meet    <- function (b, x) if (is.list(x)) set_arg(b, x$param, value_for(x, b = b)) else
    if (is.null(current(b, x))) set_arg(b, x, example(x)) else b
  unmeet  <- function (b, x) if (is.list(x)) set_arg(b, x$param, value_for(x, FALSE, b)) else set_arg(b, x, NULL)

  # The base: the probe with the changes for this function and this rule,
  # the conditions met, and the rule kept.
  b <- cl
  for (key in c(fn, paste0(fn, '#', i)))
    for (nm in names(SCHEMA_RULE_SETUP[[key]])) b <- set_arg(b, nm, SCHEMA_RULE_SETUP[[key]][[nm]])
  # "auto" is not a value given (as NULL is not).
  given <- function (b, nm) {
    v <- tryCatch(eval(current(b, nm), fx_env), error = function (e) NULL)
    if (identical(v, 'auto') && !is.null(specs[[nm]]$auto)) NULL else v
  }
  holds <- function (b, x) if (is.list(x)) core_holds(x, function (nm) given(b, nm)) else
    !is.null(current(b, x)) && !(identical(current(b, x), 'auto') && !is.null(specs[[x]]$auto))
  name  <- function (x) if (is.list(x)) x$param else x
  asked <- vapply(c(as.list(rule$one_of), as.list(rule$any_of), as.list(rule$requires), as.list(rule$forbids)), name, '')
  if (!is.null(keep) && keep %in% asked && length(rule$when))
    return (list(base = unmeet(b, rule$when[[1L]]), breaks = list()))
  for (c in rule$when) if (!holds(b, c)) b <- meet(b, c)
  for (x in as.list(rule$requires)) b <- meet(b, x)
  for (x in as.list(rule$forbids))  if (is.list(x)) b <- unmeet(b, x) else if (x %in% names(b)) b[[x]] <- NULL
  for (key in c('one_of', 'any_of')) {
    el <- as.list(rule[[key]])
    if (!length(el)) next
    met <- vapply(el, function (x) holds(b, x), logical(1))
    if (key == 'one_of') {
      for (x in el[-1L]) b <- unmeet(b, x)
      b <- meet(b, el[[1L]])
    } else if (!any(met)) b <- meet(b, el[[1L]])
  }

  # The breaks.
  breaks <- list()
  for (x in as.list(rule$requires)) breaks[[paste('without', name(x))]] <- unmeet(b, x)
  for (x in as.list(rule$forbids))
    breaks[[paste('with', name(x))]] <- if (is.list(x)) meet(b, x) else set_arg(b, x, example(x))
  if (length(rule$one_of)) {
    el <- as.list(rule$one_of)
    none <- b
    for (x in el) none <- unmeet(none, x)
    breaks[['none of one_of']] <- none
    breaks[['two of one_of']]  <- meet(meet(none, el[[1L]]), el[[2L]])
  }
  if (length(rule$any_of)) {
    none <- b
    for (x in as.list(rule$any_of)) none <- unmeet(none, x)
    breaks[['none of any_of']] <- none
  }

  list(base = b, breaks = breaks)
}


# The unnamed arguments of a call made by match.call(): those of `...`, as
# a list (NULL for none).
schema_call_dots <- function (b) {
  a <- as.list(b)[-1L]
  nm <- names(a)
  if (is.null(nm)) nm <- rep('', length(a))
  a <- a[!nzchar(nm)]
  if (length(a)) a
}

# Whether the call `b` of `fn` breaks the rule `r`.
schema_rule_broken <- function (fn, r, b, fx_env) {
  fmls  <- formals(get(fn, asNamespace('mieco')))
  val   <- function (nm) {
    if (nm == '...') return (schema_call_dots(b))
    v <- if (nm %in% names(b)) b[[nm]] else fmls[[nm]]
    if (!is.null(v)) tryCatch(eval(v, fx_env), error = function (e) NULL)
  }
  holds <- function (x) if (is.list(x)) core_holds(x, val) else !is.null(val(x))
  given <- function (x) if (is.list(x)) holds(x) else x %in% names(b) && !is.null(b[[x]])
  if (!all(vapply(r$when, holds, logical(1)))) return (FALSE)
  if (length(r$one_of) && sum(vapply(as.list(r$one_of), holds, logical(1))) != 1L) return (TRUE)
  if (length(r$any_of) && !any(vapply(as.list(r$any_of), holds, logical(1)))) return (TRUE)
  !all(vapply(as.list(r$requires), holds, logical(1))) || any(vapply(as.list(r$forbids), given, logical(1)))
}

# The probe call `b` of `fn`, in which `arg` was given a value to check,
# changed to keep the rules that the value broke: the drift test checks a
# choice or limit of `arg`, not the rules.
schema_rules_keep <- function (fn, b, arg, entry, fx_env) {
  rules <- schema_source_env()$FN_RULES[[fn]]
  for (i in seq_along(rules))
    if (schema_rule_broken(fn, rules[[i]], b, fx_env))
      b <- schema_rule_calls(fn, i, b, entry, fx_env, keep = arg)$base
  b
}


# Checks a probe can't make, by "fn$arg": which (a choice in quotes,
# "unlisted", "min", "max", "below min", "above max", or "all"), and why.
#
#   context      The value is valid, but not with the probe's other
#                arguments or data (a choice that needs a tree, another
#                argument set, or a kind of result).
#   vector       The argument takes several values; one alone is invalid.
#   no probe     For "<kind>:<plot>": no probe result can draw this plot
#                without arguments that only an R caller has.
#   unread       For "plot_mieco_<kind>:<plot>$arg": the plot reads the
#                argument only for results that hold something the probe
#                result doesn't.
#   not checked  The function accepts the value although its help gives
#                the limit: a missing check, reported in plans/fn_schema.md
#                ("Found while building").
SCHEMA_PROBE_SKIP <- list(

  # context
  'dbmem:map'                     = 'no probe',
  'plot_mieco_species_pool_accumulation:curve$group' = 'unread',
  'plot_mieco_network_diff:network$curved' = 'unread',
  'plot_mieco_da_sensitivity:heatmap$covariate' = 'unread',
  'plot_mieco_da_sensitivity:curve$covariate' = 'unread',
  # The probe result varies the pseudocount only; a result has the
  # settings it varied (`choices_attr`).
  'plot_mieco_da_sensitivity:heatmap$parameter' = paste0('"', setdiff(unique(DA_SETTINGS$setting), 'pseudocount'), '"'),
  'plot_mieco_da_sensitivity:curve$parameter'   = paste0('"', setdiff(unique(DA_SETTINGS$setting), 'pseudocount'), '"'),
  'alpha_power$n_draws'           = 'below min',
  'ancombc_trend$nodes'           = 'min',
  'assoc_cohesion$persistence'    = 'max',
  'coda_lasso$family'             = '"binomial"',
  'coda_lasso_pairwise$family'    = '"binomial"',
  'elastic_net$family'            = '"binomial"',
  # The probe's variable is a count (binomial and beta take values in [0, 1]); a Duchon spline needs more than its
  # n_knots = 4 (kept small for the tensor product of 20 samples).
  'ord_surface$family'            = c('"binomial"', '"quasibinomial"', '"betar"'),
  'ord_surface$bs'                = '"ds"',
  # Only for an `ord` made with `split`, which the probe's isn't; the
  # function refuses them for another (tests/full/build/test-split_ord.r).
  'envfit$p_adjust'               = 'all',
  'envfit$split_adjust'           = 'all',
  'ord_surface$p_adjust'          = 'all',
  'ord_surface$split_adjust'      = 'all',
  'combat$max_iters'              = 'min',
  'coda_lasso_pairwise$max_iters' = 'min',
  'elastic_net$max_iters'         = 'min',
  'mmuphin$max_iters'             = 'min',
  'first_differences$pseudocount' = 'below min',
  'permanova_power$permutations'  = 'min',
  'spiec_easi_glasso$lambda'      = 'min',
  'first_differences$margin'      = 'unlisted',
  'maaslin2$min_prevalence'       = 'max',
  'match_metric$div'              = '"alpha"',
  'morisita$clust'                = '"pcoa"',
  'procrustes$n_axes'             = 'below min',
  'procrustes_test$n_axes'        = 'below min',
  # 'pcoa' is for a dist object; the probe's tables are tables.
  'coinertia$x_method'            = '"pcoa"',
  'coinertia$y_method'            = '"pcoa"',
  'random_forest$criterion'       = '"squared_error"',
  'ctf$min_feature_frequency'     = 'max',
  'rpca$min_feature_frequency'    = 'max',
  'rpca_phylo$min_feature_frequency' = 'max',
  'rpca_joint$min_feature_frequency' = 'max',
  'plot_tree$axes'                = 'below min',
  'plot_mieco_ord$scaling'        = '"contribution"',
  'plot_mieco_random_forest$importance' = '"permutation"',
  # Registry choices that the probe's data can't take (test-schema_choices.r):
  # RLE needs a feature in every sample, GMPR features shared between every
  # two samples, which ex_counts, and the distances that some probes give
  # as their table, don't have; with every count positive, presence and
  # absence leave nothing to explain; Bhattacharyya's distance is infinite
  # between samples that share no feature; edgeR's and voom's filter keeps
  # no feature of the probe's small counts; CSS needs two features in a
  # sample, and 40 of Stool's 615 observations are nearly always of the one
  # that has 611.
  'beta_div$norm'                 = '"gmpr"',
  'beta_div_rarefied$norm'        = c('"rle"', '"gmpr"', '"css"'),
  'beta_div_rarefied$metric'      = '"bhattacharyya"',
  'cross_assoc$y_norm'            = '"gmpr"',
  'halla$y_norm'                  = c('"gmpr"', '"binary"'),
  'da_ttest$norm'                 = c('"rle"', '"gmpr"'),
  'da_wilcoxon$norm'              = c('"rle"', '"gmpr"'),
  'nmit$norm'                     = c('"rle"', '"gmpr"'),
  'oplsda$norm'                   = c('"rle"', '"gmpr"'),
  'plsda$norm'                    = c('"rle"', '"gmpr"'),
  'splsda$norm'                   = c('"rle"', '"gmpr"'),
  'forward_select$norm'           = '"binary"',
  'lda$norm'                      = '"binary"',
  'halla$norm'                    = '"binary"',
  'mahalanobis_distance$norm'     = '"binary"',
  # (For the wrappers' norms with each metric: "<metric>$<choice>".)
  'beta_div$metric'               = 'mahalanobis_distance$"binary"',
  'varpart$norm'                  = '"binary"',
  'varpart_hierarchical$norm'     = '"binary"',
  'principal_response_curves$norm' = '"binary"',
  'da_test$test'                  = c('"limma_voom"', '"edger"', '"edger_lrt"', '"edger_exact"'),
  # Counts: the probe's values are a proportion.
  'alpha_gam$family'              = c('"poisson"', '"nb"'),
  # Tests of the random effects: the probes' models have none.
  'alpha_lm$by'                   = '"random"',
  'da_lm$by'                      = '"random"',

  # vector
  'conqur_tune$prevalence'        = c('min', 'max'),
  'secom_dcor$winsorize'          = c('min', 'max'),
  'secom_pearson$winsorize'       = c('min', 'max'),
  'secom_spearman$winsorize'      = c('min', 'max'),
  'plot_mieco_diablo$axes'        = 'min',
  'plot_mieco_envfit$axes'        = 'min',
  'ord_surface$axes'              = 'min',
  'plot_mieco_ord$axes'           = 'min',
  'plot_mieco_coinertia$axes'     = 'min',
  'plot_mieco_procrustes_test$axes' = 'min'
)
