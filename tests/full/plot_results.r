# For test-core_charts.r of both tiers: results with plots, of every function that
# has one (schema_probes.r) and of more groups, levels and features than its probes
# have. (plot_marks.r has the ordinations, and marks of these that are kept.)

source('../schema_probes.r', local = TRUE)
source('../core_plots.r', local = TRUE)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))

# Samples of three sites and three diets, whose counts differ by diet; repeated
# measures of 15 subjects; and coordinates.
PLOT_DATA <- local({
  set.seed(8); n <- 60
  meta <- data.frame(
    row.names = paste0('S', 1:n), site = rep(c('oral', 'gut', 'skin'), c(24, 24, 12)), diet = rep(c('b', 'a', 'c'), 20), arm = rep(c('x', 'y'), 30),
    ph = round(stats::rnorm(n, 7), 2), subj = rep(paste0('p', 1:15), 4), day = rep(1:4, each = 15), stringsAsFactors = FALSE )
  cts <- matrix(stats::rpois(n * 30, rep(c(1:30) / 2, each = n)), n, 30, dimnames = list(rownames(meta), paste0('Feature_', 1:30)))
  cts[meta$diet == 'a', 1:5] <- cts[meta$diet == 'a', 1:5] * 5L + 3L
  grad <- stats::runif(40)
  tab  <- vapply(1:12, function (j) stats::rpois(40, 1 + 8 * (if (j %% 2) grad > 0.5 else grad < 0.4) * (j < 9)), double(40))
  dimnames(tab) <- list(paste0('S', 1:40), paste0('t', 1:12))
  list2env(list(
    meta = meta, cts = cts, xy = matrix(stats::runif(2 * n), n, 2, dimnames = list(rownames(meta), c('lon', 'lat'))), bc = bray(cts),
    al = cbind(shannon = shannon(cts), observed = observed(cts), simpson = simpson(cts)), arms = rep(c('u', 'v', 'w'), c(29, 29, 2)),
    few = cts[c(1:4, 25:28, 49:50), 1:12], fewm = meta[c(1:4, 25:28, 49:50), ], conc = exp(stats::rnorm(n, 1, 0.5)), blank = rep(c(FALSE, TRUE), c(52, 8)),
    mix = local({ m <- cts; m[1:40, 21:26] <- 0L; m[13:60, 3:9] <- 0L; m[1:30, 12:15] <- 0L; m }),
    env = cbind(pH = cts[, 1] + stats::rnorm(n), temp = stats::rnorm(n), salt = cts[, 9] - cts[, 3] + stats::rnorm(n), depth = stats::rnorm(n)),
    clades = paste0('k__K;p__P', rep(1:3, 10), ';c__C', rep(1:6, 5), ';g__', colnames(cts)),
    phylo = read_tree(paste0('(', paste0('(', vapply(split(sQuote(colnames(cts), FALSE), rep(1:6, each = 5)), function (s) paste0(s, ':', c(1, 2, 1.5, 0.5, 1), collapse = ','), ''), '):', 1:6 / 2, collapse = ','), ');')),
    grad = grad, tab = tab ), parent = asNamespace('mieco'))
})
PLOT_MORE <- list(
  da_lm = quote(da_lm(cts, 'diet', meta, split = 'site')), da_ttest = quote(da_ttest(cts, 'arm', meta, split = 'site')), linda = quote(linda(cts, ~ diet + ph, meta, split = 'site')),
  limma = quote(limma(cts, 'diet', meta, split = 'site')), edger = quote(edger(cts, 'arm', meta, split = 'site')), ancombc2 = quote(ancombc2(cts, 'arm', meta, split = 'site')),
  fastancom = quote(fastancom(cts, 'arm', meta, split = 'site')), maaslin3 = quote(maaslin3(cts, 'arm', meta, split = 'site')), few = quote(da_ttest(cts, 'arm', meta, split = arms)),
  neutral_groups = quote(neutral_model(cts, 'arm', meta, split = 'site')), neutral = quote(neutral_model(cts, data = meta, split = 'site')), neutral_two = quote(neutral_model(cts, 'arm', meta)),
  classes = quote(abundance_classes(cts, data = meta, split = 'site')), classes_groups = quote(abundance_classes(cts, 'arm', meta, split = 'site')),
  occupancy = quote(core_occupancy(cts, data = meta, split = 'site')), core = quote(core_features(cts, data = meta, split = 'site')), core_groups = quote(core_features(cts, 'arm', meta, split = 'site')),
  decay = quote(distance_decay(bc, xy, data = meta, split = 'site')), decay_groups = quote(distance_decay(bc, xy, groups = 'arm', data = meta, split = 'site', permutations = 9)),
  partition = quote(beta_partition(cts, data = meta, split = 'site')), cohesion = quote(assoc_cohesion(cts, data = meta, split = 'site', n_draws = 5)),
  alpha_cor = quote(alpha_cor(al, 'ph', meta)), alpha_pearson = quote(alpha_cor(al, 'ph', meta, method = 'pearson', split = 'site')), alpha_gam = quote(alpha_gam(al, 'ph', meta, split = 'site')),
  alpha_slope = quote(alpha_lm(al, 'ph', meta)), alpha_mixed = quote(alpha_lm(al, ~ ph + (1 | subj), meta)), alpha_two = quote(alpha_lm(al, ~ ph + diet, meta)),
  # Curves.
  titan = quote(titan(tab, grad, n_bootstraps = 20, permutations = 19)), titan_plain = quote(titan(tab, grad, n_bootstraps = 0, permutations = 19)),
  rarefaction = quote(rarefaction_curve(cts, c('observed', 'shannon'), times = 2, n_depths = 9)), rarefaction_split = quote(rarefaction_curve(cts[1:24, ], data = meta[1:24, ], split = 'arm', n_depths = 9)),
  accumulation = quote(species_accumulation(cts, method = 'random', permutations = 20)), accumulation_groups = quote(species_accumulation(cts, groups = 'site', data = meta)),
  accumulation_split = quote(species_accumulation(cts, data = meta, split = 'site')), pool = quote(species_pool_accumulation(cts, permutations = 9)), pool_groups = quote(species_pool_accumulation(cts, groups = 'site', data = meta, permutations = 9)),
  gam_groups = quote(alpha_gam(al, ~ diet + s(ph, by = diet), meta)), extrapolation = quote(hill_extrapolation(cts[1:4, ], n_bootstraps = 5)),
  extrapolation_units = quote(hill_extrapolation(cts, groups = 'site', data = meta, incidence = TRUE, n_bootstraps = 5)),
  forest = quote(random_forest(cts, 'site', meta, n_trees = 30, n_folds = 3)), forest_two = quote(random_forest(cts, 'arm', meta, n_trees = 30, n_folds = 0)),
  forest_split = quote(random_forest(cts, 'arm', meta, n_trees = 30, n_folds = 2, split = 'site')), forest_grid = quote(random_forest(cts, 'site', meta, n_trees = 20, n_folds = 2, max_features = c(2, 5), min_samples_leaf = c(1, 3))),
  lasso = quote(coda_lasso(cts[, 1:6] + 1, 'arm', meta)), volatility = quote(volatility(al[, 1], state = 'day', subject = 'subj', group = 'arm', data = meta)), prc = quote(principal_response_curves(cts, 'arm', 'day', meta, permutations = 9)),
  correlogram = quote(mantel_correlogram(bc, stats::dist(xy), permutations = 9)), correlogram_split = quote(mantel_correlogram(bc, stats::dist(xy), permutations = 9, data = meta, split = 'site')),
  core_one = quote(core_features(cts)), core_sites = quote(core_features(cts, 'site', meta)), occupancy_one = quote(core_occupancy(cts)), enterotype = quote(enterotype(cts)),
  bioenv = quote(bioenv(bc, meta[, c('ph', 'day')])), forward = quote(forward_select(cts, ~ ph + diet + arm, meta, norm = 'hellinger', permutations = 9, alpha = 1)), power = quote(permanova_power(bc, 'diet', meta, sizes = c(5, 10, 20), n_draws = 20)),
  robustness = quote(assoc_network_robustness(assoc_network(sparcc(cts[, 6:30], n_draws = 3), threshold = 0.1), cts)), rmt = quote(assoc_rmt(sparcc(cts, n_draws = 3))),
  sensitivity = quote(da_sensitivity(cts, 'da_ttest', groups = 'arm', data = meta, pseudocount = c(0.1, 0.5, 1))),
  sensitivity_two = quote(da_sensitivity(cts, 'da_lm', formula = ~ diet, data = meta, norm = c('clr', 'log'), pseudocount = c(0.5, 1), crossed = TRUE)),
  # Boxes.
  kruskal = quote(alpha_kruskal(al, 'diet', meta)), kruskal_split = quote(alpha_kruskal(al, 'diet', meta, split = 'site')), wilcoxon = quote(alpha_wilcoxon(al, 'arm', meta)),
  wilcoxon_split = quote(alpha_wilcoxon(al, 'arm', meta, split = 'site')), ttest = quote(alpha_ttest(al, 'site', meta, pairwise = TRUE)), others = quote(alpha_wilcoxon(al, 'site', meta, contrast = c('gut', NA))),
  model = quote(alpha_lm(al, 'site', meta)), model_split = quote(alpha_lm(al, 'diet', meta, split = 'site')), model_two = quote(alpha_lm(al, ~ arm + diet, meta)),
  twelve = quote(alpha_kruskal(al, rep(letters[1:12], 5))), eight = quote(alpha_ttest(al, rep(paste('Group', letters[1:8]), length.out = 60), pairwise = TRUE)), missing = quote(alpha_kruskal(al, rep(c('a', 'b', NA), 20))),
  gam_boxes = quote(alpha_gam(al, ~ diet + s(ph), meta)), ordered = quote(alpha_clme(al, 'day', meta, n_bootstraps = 50)), ordered_split = quote(alpha_clme(al, 'day', meta, split = 'site', n_bootstraps = 50)),
  ratio = quote(log_ratio(cts + 1, 1:3, 4:9)), ratio_missing = quote(log_ratio(cts, 1:3, 4:9)), balance = quote(balance(cts + 1, 1:5, 6:9)), dysbiosis = quote(dysbiosis_score(bc, 'arm', control = 'x', data = meta)),
  differences = quote(first_differences(al, state = 'day', subject = 'subj', data = meta)), from_first = quote(first_differences(al, state = 'day', subject = 'subj', baseline = 1, data = meta)),
  distances = quote(first_distances(bc, state = 'day', subject = 'subj', data = meta)), stochasticity = quote(stochasticity_ratio(cts, 'diet', meta, n_draws = 20, compare = TRUE, n_bootstraps = 20)),
  stochasticity_split = quote(stochasticity_ratio(cts, data = meta, split = 'site', n_draws = 20, compare = TRUE, n_bootstraps = 20)),
  accumulation_random = quote(species_accumulation(cts, groups = 'site', data = meta, method = 'random', permutations = 9)),
  accumulation_random_split = quote(species_accumulation(cts, data = meta, split = 'site', method = 'random', permutations = 9)),
  # Bars and histograms.
  mrpp = quote(mrpp(bc, 'diet', meta, permutations = 99)), mrpp_split = quote(mrpp(bc, 'diet', meta, permutations = 99, split = 'site')),
  permdisp = quote(permdisp(bc, 'site', meta, permutations = 99)), permdisp_split = quote(permdisp(bc, 'diet', meta, permutations = 99, split = 'site')), permdisp_twelve = quote(permdisp(bc, rep(paste('Group', letters[1:12]), 5), permutations = 9)),
  mirkat = quote(mirkat(list(bray = bc, canberra = canberra(cts), euclidean = euclidean(cts)), 'ph', meta, permutations = 99)),
  mirkat_split = quote(mirkat(list(bray = bc, canberra = canberra(cts)), 'ph', meta, permutations = 99, split = 'site')), permanova = quote(permanova(bc, 'diet', meta, permutations = 199)),
  permanova_split = quote(permanova(bc, 'diet', meta, permutations = 199, split = 'site')), anosim_split = quote(anosim(bc, 'diet', meta, permutations = 99, split = arms)), mantel_split = quote(mantel(bc, 'ph', meta, permutations = 99, split = 'site')),
  procrustes_split = quote(procrustes_test(bc, canberra(cts), permutations = 99, data = meta, split = 'site')), coinertia_split = quote(coinertia(cts, 'ph', meta, permutations = 99, split = 'site')),
  nested = quote(nodf_test(mix, n_draws = 99)), decontam = quote(decontam(cts, conc, blank)), decontam_either = quote(decontam(cts, conc, blank, method = 'either')), decontam_not = quote(decontam_not(cts, blank)),
  rmt_long = quote(assoc_rmt(sparcc(cts, n_draws = 3), unfold = 'spline')), net_random = quote(assoc_network_random(assoc_network(sparcc(cts, n_draws = 3), threshold = 0.1), n_random = 30)),
  hierarchical = quote(varpart_hierarchical(cts, ~ site + diet + ph, data = meta, permutations = 9)), hierarchical_two = quote(varpart_hierarchical(cts, ~ site + diet, data = meta)),
  assembly = quote(assembly_processes(few, phylo, groups = 'site', data = fewm, n_draws = 9)), assembly_split = quote(assembly_processes(few, phylo, data = fewm, split = 'site', n_draws = 9)),
  stochastic_one = quote(stochasticity_ratio(cts, n_draws = 9)), icamp = quote(icamp(few, phylo, groups = 'site', data = fewm, n_draws = 9, min_bin_size = 4)), icamp_split = quote(icamp(few, phylo, data = fewm, split = rep(c('u', 'v'), 5), n_draws = 9, min_bin_size = 4)),
  feast = quote(feast(few, c('gut', NA, 'gut', 'soil', NA, 'sea', 'sea', NA, 'soil', NA))), feast_split = quote(feast(cts, rep(c('gut', NA, 'soil', NA, 'sea'), 12), data = meta, split = 'site')), dmm = quote(dmm(cts, n_types = 1:3)),
  partition_draws = quote(beta_partition_multi(cts, n_sites = 5, n_draws = 30)), partition_all = quote(beta_partition_multi(cts)), partition_split = quote(beta_partition_multi(cts, data = meta, split = 'site')),
  partition_split_draws = quote(beta_partition_multi(mix, n_sites = 4, n_draws = 9, data = meta, split = 'site')), dbmem = quote(dbmem(xy)),
  lefse = quote(lefse(cts, 'diet', meta, n_bootstraps = 9, lda_threshold = 1)), lefse_two = quote(lefse(cts, 'site', meta, n_bootstraps = 9, lda_threshold = 1)), lefse_clades = quote(lefse(cts, 'diet', meta, n_bootstraps = 9, lda_threshold = 1, taxonomy = clades)),
  indicators = quote(indicator_species(mix, 'site', meta, permutations = 99)),
  # Dot charts and forests.
  mpd = quote(mpd_ses(cts, phylo, n_draws = 19)), mntd = quote(mntd_ses(few, phylo, n_draws = 19)), pairs = quote(assoc_pairs(sparcc(cts, n_draws = 3), threshold = 0.05)), simper = quote(simper(cts, 'site', meta, permutations = 19)),
  vulnerable = quote(assoc_network_vulnerability(assoc_network(sparcc(cts, n_draws = 3), threshold = 0.1))), fastancom_all = quote(fastancom(cts, 'arm', meta)), ancom_all = quote(ancom(cts, 'diet', meta)),
  bc_global = quote(ancombc_global(ancombc2(cts, ~ diet, meta, term = 'diet'))), bc_pairs = quote(ancombc_pairwise(ancombc2(mix, ~ site, meta, term = 'site'))), bc_dunnett = quote(ancombc_dunnett(ancombc2(cts, ~ diet, meta, term = 'diet'), n_bootstraps = 10)), bc_trend = quote(ancombc_trend(ancombc2(cts, ~ diet, meta, term = 'diet'), n_bootstraps = 10)), da_three = quote(da_lm(cts, ~ diet + ph, meta)), wilcoxon_da = quote(da_ttest(cts, 'arm', meta)), many_da = quote(limma(mix, ~ site + ph, meta)),
  mantel_regression = quote(mantel_regression(bc ~ ph + day + diet, data = meta, permutations = 19)),
  # Heat maps, trees and diagrams.
  dist_twelve = quote(bray(few)), dist_sixty = quote(bray(cts)), variation = quote(variation_array(cts + 1)), zeros = quote(zero_pattern(mix)), nodf = quote(nodf(mix)), wnodf = quote(weighted_nodf(few)),
  cross = quote(cross_assoc(cts, env)), halla = quote(halla(cts, env, alpha = 0.5)), shared = quote(shared_features(mix, 'site', meta)), shared_five = quote(shared_features(mix, rep(letters[1:5], 12), detection = 0.03)),
  varpart = quote(varpart(cts, ~ site, ~ diet, ~ ph, data = meta)), varpart_two = quote(varpart(cts, ~ site, ~ ph, data = meta)), network = quote(assoc_network(sparcc(cts, n_draws = 3), threshold = 0.1)),
  net_compare = quote(assoc_network_compare(assoc_network(sparcc(cts[1:30, ], n_draws = 3), threshold = 0.2), assoc_network(sparcc(cts[31:60, ], n_draws = 3), threshold = 0.2))),
  net_diff = quote(assoc_network_diff(assoc_pearson(cts[1:30, ], norm = 'log'), assoc_pearson(cts[31:60, ], norm = 'log'), alpha = 0.5)) )

# Those that the core draws: list(name, x, type). `more`: with PLOT_MORE.
plot_jobs <- function (more = TRUE) {
  fx  <- schema_fixtures()
  can <- .Call(asNamespace('mieco')$C_mieco_call, '.plots', list(), 1L)
  try_all <- function (probes, env) Filter(Negate(is.null), lapply(probes, function (e) tryCatch(quiet(eval(e, env)), error = function (e) NULL)))
  invisible(utils::capture.output(   # (One prints.)
    res <- c(try_all(SCHEMA_PROBES, fx), try_all(SCHEMA_PLOT_PROBES, fx), split = try_all(SPLIT_PROBES, fx), more = if (more) try_all(PLOT_MORE, PLOT_DATA)) ))
  out <- list()
  for (nm in names(res)) {
    x <- res[[nm]]
    if (!is_mieco(x)) next
    for (type in setdiff(intersect(mieco_plots(x), unlist(can[mieco_kind(x)])), if (is_mieco(x, c('ord', 'coinertia', 'procrustes_test'))) c('scatter', 'null'))) out <- c(out, list(list(name = paste(nm, type), x = x, type = type)))
  }
  out
}
