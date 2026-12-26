// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit


/* Generated with tools::package_native_routine_registration_skeleton('.',,,FALSE) */

#include "mieco.h"


extern SEXP C_alpha_div(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_cor(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_hl(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_paired_hl(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_lm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_lmm(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lm_tests(SEXP, SEXP);
extern SEXP C_varpart(SEXP, SEXP);
extern SEXP C_alpha_lmm_slopes(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_ranks(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_alpha_clme(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancom(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_fastancom(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancombc(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancombc_global(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancombc_dunnett(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancombc_trend(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ancombc_pinv(SEXP);
extern SEXP C_ancombc_nonzero(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_anosim(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mieco_call(SEXP, SEXP, SEXP);
extern SEXP C_mieco_functions(void);
extern SEXP C_beta_div(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_beta_multi(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_beta_partition(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_balance(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_bioenv(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_blas_settable(void);
extern SEXP C_blas_threads(SEXP);
extern SEXP C_capda_trace(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cca(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dca(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_coda_lasso(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_coda_lasso_pairwise(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cpu_info(SEXP);
extern SEXP C_comp_bar_means(SEXP, SEXP, SEXP);
extern SEXP C_comp_bar_segments(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_ancombc_kappa(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_linalg(SEXP, SEXP);
extern SEXP C_core_math(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_search_as_reference(SEXP);
extern SEXP C_core_p_adjust(SEXP, SEXP, SEXP);
extern SEXP C_core_sort(SEXP);
extern SEXP C_core_fprec(SEXP, SEXP);
extern SEXP C_core_stats(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_test(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_dist(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_clust_pcoa(SEXP, SEXP, SEXP);
extern SEXP C_core_hclust(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_hclust_cut(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_core_hclust_cophenetic(SEXP, SEXP);
extern SEXP C_core_hclust_reorder(SEXP, SEXP, SEXP);
extern SEXP C_formula(SEXP, SEXP);
extern SEXP C_cord_cross(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dbrda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dpcoa(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_decontam(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_neutral_fit(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_neutral_stats(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_niche_breadth(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_niche_breadth_test(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_niche_breadth_community(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_count_null_tables(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_nodf(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_nodf_test(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_nodf_null_tables(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rng_hypergeom(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_feature_prevalence(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_occupancy_depths(SEXP, SEXP);
extern SEXP C_occupancy_bc(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_batch_combat(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rq_simplex(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_combat_seq_glm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_batch_conqur(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cqr_composite(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_batch_combat_seq(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_batch_mmuphin(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_percentile_norm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_da_tests(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_da_gfc(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_paired_tests(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_strat_tests(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_wilcox_dist(SEXP, SEXP);
extern SEXP C_signrank_dist(SEXP);
extern SEXP C_hill_ext(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rng_binom(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rng_multinom(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_indicator_species(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lefse_kw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lefse_columns(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lefse_wilcoxon(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lefse_lda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lefse_clades(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_feature_lm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_feature_lmm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dirmult_ttest(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dirmult_lm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dmm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_euler_areas(SEXP);
extern SEXP C_euler_fit(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_euler_place(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_envfit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_isomap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_helmert_basis(SEXP);
extern SEXP C_lda(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_corncob(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_corncob_separated(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_corncob_scan(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_corncob_summary(SEXP, SEXP, SEXP);
extern SEXP C_rademu_center(SEXP, SEXP);
extern SEXP C_rademu_group_sums(SEXP, SEXP, SEXP);
extern SEXP C_rademu(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_deseq2_columns(SEXP, SEXP, SEXP);
extern SEXP C_deseq2_nonzero(SEXP, SEXP, SEXP);
extern SEXP C_deseq2_shrink(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_deseq2_iterate_sf(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_deseq2_sample_totals(SEXP, SEXP);
extern SEXP C_deseq2_cr(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_deseq2_steps(SEXP, SEXP);
extern SEXP C_deseq2_fit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_deseq2_gene(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_lowess(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ebayes_squeeze(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ebayes_wlowess(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ebayes_fit_ud1(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_edger(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_edger_moments(SEXP, SEXP, SEXP);
extern SEXP C_edger_disp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_edger_locfit(SEXP, SEXP, SEXP);
extern SEXP C_ebayes_fit_fdist(SEXP, SEXP, SEXP);
extern SEXP C_ebayes_special(SEXP, SEXP);
extern SEXP C_ebayes_moderate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_limma(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_limma_voom(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_linda_prep(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_linda_fit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_linda_steps(SEXP, SEXP, SEXP);
extern SEXP C_linda_mode(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_maaslin2_fit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_maaslin3_fit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_maaslin3_median(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_metagenomeseq(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_metagenomeseq_zig(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mgs_density_mode(SEXP);
extern SEXP C_lda_loo(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_log_ratio(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_log_ratio_coords(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rmt_spacings(SEXP, SEXP);
extern SEXP C_rmt_chisq(SEXP, SEXP);
extern SEXP C_network_analyze(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_roles(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cross_assoc(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_halla_linkage(SEXP, SEXP, SEXP);
extern SEXP C_halla_pairwise(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_halla_blocks(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mantel(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mantel_classes(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_dbmem(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_diffmap_eigen(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_diffmap_kernel(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mantel_regression(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_decay_fit(SEXP, SEXP, SEXP);
extern SEXP C_decay_refit(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_coord_dist(SEXP);
extern SEXP C_ps_optima(SEXP, SEXP, SEXP);
extern SEXP C_patristic(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_icamp_bins(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_icamp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_fixed_math(SEXP, SEXP, SEXP);
extern SEXP C_geo_dist(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_gunzip(SEXP);
extern SEXP C_moran_perm(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_moran_weights(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mirkat_perm(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mirkat_qf(SEXP, SEXP);
extern SEXP C_mrpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_mult_default_delta(SEXP);
extern SEXP C_nmds(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_nmit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_normalize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_calinski(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pam(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_silhouette(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pca(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_philr_coords(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_philr_stats(SEXP, SEXP, SEXP);
extern SEXP C_philr_tree(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_phylo_structure(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_beta_phylo(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_raup_crick(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_stochasticity_ratio(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_proportionality(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_oplsda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_plsda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_splsda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_splsda_cv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_splsda_project(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_diablo(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_diablo_cv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rda(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_prc_perm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pcoa(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pcoa_correct(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pcoa_biplot(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_permanova(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_permanova_power(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_power_draws(SEXP, SEXP, SEXP);
extern SEXP C_composition_power(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_xmcupo(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_permdisp(SEXP, SEXP, SEXP);
extern SEXP C_protest(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_coinertia_rv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_permdisp_perm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_spatial_median(SEXP, SEXP);
extern SEXP C_pair_seed(SEXP, SEXP);
extern SEXP C_pthreads(void);
extern SEXP C_stop_thread_pool(void);
extern SEXP C_qmp_scale(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rarefy(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rarefaction_curve(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_coverage_depth(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rpca(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rpca_phylo(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ctf(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ctf_dist(SEXP, SEXP);
extern SEXP C_rpca_joint(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rpca_joint_split(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rpca_joint_table(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_simper(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_size_factors(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_secom_assoc(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_secom_cv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_secom_perms(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_secom_prep(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_sparcc(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_spiec_easi_clr(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_spiec_easi_stars(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_spiec_easi_fit(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_species_closed(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_species_pool(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_species_pooled(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_species_random(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_species_summary(SEXP, SEXP, SEXP);
extern SEXP C_se_glasso(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_se_lasso_gram(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_paths(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_greedy(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_barrat(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_eigen(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_natconn(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_feature_rel_stats(SEXP, SEXP, SEXP);
extern SEXP C_feature_rel_dense(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_cohesion_null(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_efficiency(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_robustness(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_assoc_rmt(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_network_random(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_perm_indices(SEXP, SEXP, SEXP, SEXP);
extern SEXP moxi_r_directory(SEXP, SEXP, SEXP);
extern SEXP moxi_r_matrix(SEXP, SEXP, SEXP);
extern SEXP moxi_r_validate(SEXP);
extern SEXP C_read_tree(SEXP, SEXP);
extern SEXP C_root_midpoint(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_root_balance(SEXP, SEXP, SEXP);
extern SEXP C_prune_tree(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_titan(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_tree_layout(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_medoid_accum(SEXP, SEXP, SEXP);
extern SEXP C_row_medians(SEXP, SEXP);
extern SEXP C_replace_zeros_mult(SEXP, SEXP, SEXP);
extern SEXP C_replace_zeros_cmult(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rng_dist(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rng_sample(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rf_grow(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rf_importance(SEXP, SEXP);
extern SEXP C_rf_permutation(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rf_predict(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rf_rng_test(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_rf_shuffle(SEXP, SEXP, SEXP);
extern SEXP C_volatility_ci(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_st_collapse(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_st_cond_prob(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_feast(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_sourcetracker(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_ternary_means(SEXP, SEXP, SEXP);
extern SEXP C_ternary_sums(SEXP, SEXP, SEXP);
extern SEXP C_tsne_p(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_tsne_run(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pacmap_layout(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_pacmap_pairs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_phate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_phate_embed(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_largevis_sgd(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_umap_ab(SEXP, SEXP);
extern SEXP C_umap_graph(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_umap_rand(SEXP, SEXP, SEXP);
extern SEXP C_umap_scale(SEXP, SEXP);
extern SEXP C_umap_sgd(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_umap_spectral(SEXP, SEXP, SEXP);
extern SEXP C_unifrac(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_valencia(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_zero_counts(SEXP, SEXP);
extern SEXP C_zero_pattern(SEXP, SEXP);

extern void init_blas_threads(void);
extern void init_cpu_info(void);


static const R_CallMethodDef CallEntries[] = {
  {"C_alpha_div", (DL_FUNC) &C_alpha_div, 6},
  {"C_alpha_cor",   (DL_FUNC) &C_alpha_cor,   4},
  {"C_alpha_hl",    (DL_FUNC) &C_alpha_hl,    4},
  {"C_paired_hl",   (DL_FUNC) &C_paired_hl,   5},
  {"C_alpha_lm",    (DL_FUNC) &C_alpha_lm,    4},
  {"C_alpha_lmm",   (DL_FUNC) &C_alpha_lmm,   5},
  {"C_lm_tests",    (DL_FUNC) &C_lm_tests,    2},
  {"C_varpart",     (DL_FUNC) &C_varpart,     2},
  {"C_alpha_lmm_slopes", (DL_FUNC) &C_alpha_lmm_slopes, 8},
  {"C_alpha_ranks", (DL_FUNC) &C_alpha_ranks, 4},
  {"C_alpha_clme",  (DL_FUNC) &C_alpha_clme,  13},
  {"C_ancom",     (DL_FUNC) &C_ancom,     11},
  {"C_fastancom", (DL_FUNC) &C_fastancom, 8},
  {"C_ancombc",   (DL_FUNC) &C_ancombc,   15},
  {"C_ancombc_global",  (DL_FUNC) &C_ancombc_global,   4},
  {"C_ancombc_dunnett", (DL_FUNC) &C_ancombc_dunnett,  6},
  {"C_ancombc_trend",   (DL_FUNC) &C_ancombc_trend,   10},
  {"C_ancombc_pinv", (DL_FUNC) &C_ancombc_pinv, 1},
  {"C_ancombc_nonzero", (DL_FUNC) &C_ancombc_nonzero,  4},
  {"C_anosim",    (DL_FUNC) &C_anosim,    6},
  {"C_beta_div",  (DL_FUNC) &C_beta_div,  8},
  {"C_beta_multi",     (DL_FUNC) &C_beta_multi,     8},
  {"C_beta_partition", (DL_FUNC) &C_beta_partition, 6},
  {"C_balance",   (DL_FUNC) &C_balance,   5},
  {"C_bioenv",    (DL_FUNC) &C_bioenv,    5},
  {"C_blas_settable", (DL_FUNC) &C_blas_settable, 0},
  {"C_blas_threads",  (DL_FUNC) &C_blas_threads,  1},
  {"C_capda_trace", (DL_FUNC) &C_capda_trace, 6},
  {"C_cca",       (DL_FUNC) &C_cca,      10},
  {"C_dca",       (DL_FUNC) &C_dca,       7},
  {"C_coda_lasso", (DL_FUNC) &C_coda_lasso, 15},
  {"C_coda_lasso_pairwise", (DL_FUNC) &C_coda_lasso_pairwise, 13},
  {"C_cpu_info",  (DL_FUNC) &C_cpu_info,  1},
  {"C_comp_bar_means",    (DL_FUNC) &C_comp_bar_means,     3},
  {"C_comp_bar_segments", (DL_FUNC) &C_comp_bar_segments, 10},
  {"C_core_ancombc_kappa", (DL_FUNC) &C_core_ancombc_kappa, 4},
  {"C_core_linalg", (DL_FUNC) &C_core_linalg, 2},
  {"C_core_math", (DL_FUNC) &C_core_math, 4},
  {"C_search_as_reference", (DL_FUNC) &C_search_as_reference, 1},
  {"C_core_p_adjust", (DL_FUNC) &C_core_p_adjust, 3},
  {"C_core_sort", (DL_FUNC) &C_core_sort, 1},
  {"C_core_fprec", (DL_FUNC) &C_core_fprec, 2},
  {"C_core_stats", (DL_FUNC) &C_core_stats, 4},
  {"C_core_test", (DL_FUNC) &C_core_test, 4},
  {"C_core_dist", (DL_FUNC) &C_core_dist, 4},
  {"C_core_clust_pcoa", (DL_FUNC) &C_core_clust_pcoa, 3},
  {"C_core_hclust", (DL_FUNC) &C_core_hclust, 4},
  {"C_core_hclust_cut", (DL_FUNC) &C_core_hclust_cut, 4},
  {"C_core_hclust_cophenetic", (DL_FUNC) &C_core_hclust_cophenetic, 2},
  {"C_core_hclust_reorder", (DL_FUNC) &C_core_hclust_reorder, 3},
  {"C_formula", (DL_FUNC) &C_formula, 2},
  {"C_cord_cross", (DL_FUNC) &C_cord_cross, 9},
  {"C_dbrda",     (DL_FUNC) &C_dbrda,     8},
  {"C_dpcoa",     (DL_FUNC) &C_dpcoa,     8},
  {"C_decontam",  (DL_FUNC) &C_decontam,  8},
  {"C_neutral_fit",   (DL_FUNC) &C_neutral_fit,   5},
  {"C_neutral_stats", (DL_FUNC) &C_neutral_stats, 5},
  {"C_niche_breadth", (DL_FUNC) &C_niche_breadth, 7},
  {"C_niche_breadth_test", (DL_FUNC) &C_niche_breadth_test, 15},
  {"C_niche_breadth_community", (DL_FUNC) &C_niche_breadth_community, 4},
  {"C_count_null_tables", (DL_FUNC) &C_count_null_tables, 5},
  {"C_nodf", (DL_FUNC) &C_nodf, 5},
  {"C_nodf_test", (DL_FUNC) &C_nodf_test, 12},
  {"C_nodf_null_tables", (DL_FUNC) &C_nodf_null_tables, 9},
  {"C_rng_hypergeom", (DL_FUNC) &C_rng_hypergeom, 5},
  {"C_feature_prevalence", (DL_FUNC) &C_feature_prevalence, 8},
  {"C_occupancy_depths", (DL_FUNC) &C_occupancy_depths, 2},
  {"C_occupancy_bc", (DL_FUNC) &C_occupancy_bc, 5},
  {"C_batch_combat",  (DL_FUNC) &C_batch_combat,  13},
  {"C_batch_combat_seq", (DL_FUNC) &C_batch_combat_seq, 14},
  {"C_rq_simplex", (DL_FUNC) &C_rq_simplex, 5},
  {"C_combat_seq_glm", (DL_FUNC) &C_combat_seq_glm, 4},
  {"C_batch_conqur", (DL_FUNC) &C_batch_conqur, 11},
  {"C_cqr_composite", (DL_FUNC) &C_cqr_composite, 4},
  {"C_batch_mmuphin", (DL_FUNC) &C_batch_mmuphin, 11},
  {"C_percentile_norm", (DL_FUNC) &C_percentile_norm, 9},
  {"C_da_tests",      (DL_FUNC) &C_da_tests,      7},
  {"C_da_gfc",        (DL_FUNC) &C_da_gfc,        4},
  {"C_paired_tests",  (DL_FUNC) &C_paired_tests,  6},
  {"C_strat_tests",   (DL_FUNC) &C_strat_tests,   5},
  {"C_wilcox_dist",   (DL_FUNC) &C_wilcox_dist,   2},
  {"C_signrank_dist", (DL_FUNC) &C_signrank_dist, 1},
  {"C_hill_ext",  (DL_FUNC) &C_hill_ext,  14},
  {"C_rng_binom", (DL_FUNC) &C_rng_binom,  4},
  {"C_rng_multinom", (DL_FUNC) &C_rng_multinom, 4},
  {"C_indicator_species", (DL_FUNC) &C_indicator_species, 13},
  {"C_lefse_kw",       (DL_FUNC) &C_lefse_kw,        6},
  {"C_lefse_columns",  (DL_FUNC) &C_lefse_columns,   5},
  {"C_lefse_wilcoxon", (DL_FUNC) &C_lefse_wilcoxon,  9},
  {"C_lefse_lda",      (DL_FUNC) &C_lefse_lda,      13},
  {"C_lefse_clades",   (DL_FUNC) &C_lefse_clades,    6},
  {"C_feature_lm",    (DL_FUNC) &C_feature_lm,    4},
  {"C_feature_lmm",   (DL_FUNC) &C_feature_lmm,   4},
  {"C_dirmult_ttest", (DL_FUNC) &C_dirmult_ttest, 11},
  {"C_dirmult_lm",    (DL_FUNC) &C_dirmult_lm, 17},
  {"C_dmm",           (DL_FUNC) &C_dmm,           11},
  {"C_euler_areas", (DL_FUNC) &C_euler_areas, 1},
  {"C_euler_fit",   (DL_FUNC) &C_euler_fit,   5},
  {"C_euler_place", (DL_FUNC) &C_euler_place, 4},
  {"C_envfit",    (DL_FUNC) &C_envfit,   12},
  {"C_isomap",    (DL_FUNC) &C_isomap,    7},
  {"C_lda",       (DL_FUNC) &C_lda,       5},
  {"C_corncob",      (DL_FUNC) &C_corncob,      12},
  {"C_corncob_separated", (DL_FUNC) &C_corncob_separated, 4},
  {"C_corncob_scan", (DL_FUNC) &C_corncob_scan,  6},
  {"C_corncob_summary", (DL_FUNC) &C_corncob_summary, 3},
  {"C_rademu",       (DL_FUNC) &C_rademu,       9},
  {"C_rademu_center", (DL_FUNC) &C_rademu_center, 2},
  {"C_rademu_group_sums", (DL_FUNC) &C_rademu_group_sums, 3},
  {"C_deseq2_columns", (DL_FUNC) &C_deseq2_columns, 3},
  {"C_deseq2_nonzero", (DL_FUNC) &C_deseq2_nonzero, 3},
  {"C_deseq2_shrink", (DL_FUNC) &C_deseq2_shrink, 10},
  {"C_deseq2_iterate_sf", (DL_FUNC) &C_deseq2_iterate_sf, 6},
  {"C_deseq2_sample_totals", (DL_FUNC) &C_deseq2_sample_totals, 2},
  {"C_deseq2_cr", (DL_FUNC) &C_deseq2_cr, 6},
  {"C_deseq2_steps", (DL_FUNC) &C_deseq2_steps, 2},
  {"C_deseq2_fit",  (DL_FUNC) &C_deseq2_fit, 12},
  {"C_deseq2_gene", (DL_FUNC) &C_deseq2_gene, 6},
  {"C_lowess",      (DL_FUNC) &C_lowess, 5},
  {"C_ebayes_squeeze",   (DL_FUNC) &C_ebayes_squeeze,   4},
  {"C_ebayes_wlowess",   (DL_FUNC) &C_ebayes_wlowess,   5},
  {"C_ebayes_fit_ud1",   (DL_FUNC) &C_ebayes_fit_ud1,   5},
  {"C_edger",            (DL_FUNC) &C_edger,            9},
  {"C_edger_moments",    (DL_FUNC) &C_edger_moments,    3},
  {"C_edger_disp",       (DL_FUNC) &C_edger_disp,       9},
  {"C_edger_locfit",     (DL_FUNC) &C_edger_locfit,     3},
  {"C_ebayes_fit_fdist", (DL_FUNC) &C_ebayes_fit_fdist, 3},
  {"C_ebayes_special",   (DL_FUNC) &C_ebayes_special,   2},
  {"C_ebayes_moderate",  (DL_FUNC) &C_ebayes_moderate,  7},
  {"C_limma",            (DL_FUNC) &C_limma,            6},
  {"C_limma_voom",       (DL_FUNC) &C_limma_voom,       8},
  {"C_linda_prep", (DL_FUNC) &C_linda_prep, 5},
  {"C_linda_fit",  (DL_FUNC) &C_linda_fit, 12},
  {"C_linda_steps", (DL_FUNC) &C_linda_steps, 3},
  {"C_linda_mode", (DL_FUNC) &C_linda_mode, 5},
  {"C_maaslin2_fit",    (DL_FUNC) &C_maaslin2_fit,    10},
  {"C_maaslin3_fit",    (DL_FUNC) &C_maaslin3_fit,    10},
  {"C_maaslin3_median", (DL_FUNC) &C_maaslin3_median,  9},
  {"C_metagenomeseq",     (DL_FUNC) &C_metagenomeseq,     9},
  {"C_metagenomeseq_zig", (DL_FUNC) &C_metagenomeseq_zig, 8},
  {"C_mgs_density_mode",  (DL_FUNC) &C_mgs_density_mode,  1},
  {"C_helmert_basis", (DL_FUNC) &C_helmert_basis, 1},
  {"C_lda_loo",   (DL_FUNC) &C_lda_loo,   5},
  {"C_log_ratio", (DL_FUNC) &C_log_ratio, 5},
  {"C_log_ratio_coords", (DL_FUNC) &C_log_ratio_coords, 6},
  {"C_rmt_spacings", (DL_FUNC) &C_rmt_spacings, 2},
  {"C_rmt_chisq", (DL_FUNC) &C_rmt_chisq, 2},
  {"C_network_analyze", (DL_FUNC) &C_network_analyze, 11},
  {"C_network_roles", (DL_FUNC) &C_network_roles, 5},
  {"C_cross_assoc", (DL_FUNC) &C_cross_assoc, 11},
  {"C_halla_linkage",  (DL_FUNC) &C_halla_linkage,  3},
  {"C_halla_pairwise", (DL_FUNC) &C_halla_pairwise, 4},
  {"C_halla_blocks",   (DL_FUNC) &C_halla_blocks,  13},
  {"C_mantel",    (DL_FUNC) &C_mantel,    7},
  {"C_mantel_classes", (DL_FUNC) &C_mantel_classes, 5},
  {"C_dbmem",         (DL_FUNC) &C_dbmem,         5},
  {"C_diffmap_eigen",  (DL_FUNC) &C_diffmap_eigen,  6},
  {"C_diffmap_kernel", (DL_FUNC) &C_diffmap_kernel, 6},
  {"C_mantel_regression", (DL_FUNC) &C_mantel_regression, 5},
  {"C_decay_fit",   (DL_FUNC) &C_decay_fit,   3},
  {"C_decay_refit", (DL_FUNC) &C_decay_refit, 5},
  {"C_coord_dist", (DL_FUNC) &C_coord_dist, 1},
  {"C_ps_optima",  (DL_FUNC) &C_ps_optima,  3},
  {"C_patristic",  (DL_FUNC) &C_patristic,  5},
  {"C_icamp_bins", (DL_FUNC) &C_icamp_bins, 5},
  {"C_icamp",      (DL_FUNC) &C_icamp,     15},
  {"C_fixed_math", (DL_FUNC) &C_fixed_math, 3},
  {"C_geo_dist",   (DL_FUNC) &C_geo_dist,   5},
  {"C_gunzip",     (DL_FUNC) &C_gunzip,     1},
  {"C_moran_perm",    (DL_FUNC) &C_moran_perm,    4},
  {"C_moran_weights", (DL_FUNC) &C_moran_weights, 4},
  {"C_mirkat_perm", (DL_FUNC) &C_mirkat_perm, 5},
  {"C_mirkat_qf",   (DL_FUNC) &C_mirkat_qf,   2},
  {"C_mrpp",      (DL_FUNC) &C_mrpp,      7},
  {"C_mult_default_delta", (DL_FUNC) &C_mult_default_delta, 1},
  {"C_nmds",      (DL_FUNC) &C_nmds,      6},
  {"C_nmit",      (DL_FUNC) &C_nmit,      9},
  {"C_normalize", (DL_FUNC) &C_normalize, 6},
  {"C_calinski",  (DL_FUNC) &C_calinski,  6},
  {"C_pam",       (DL_FUNC) &C_pam,       4},
  {"C_silhouette", (DL_FUNC) &C_silhouette, 5},
  {"C_pca",       (DL_FUNC) &C_pca,       7},
  {"C_philr_coords", (DL_FUNC) &C_philr_coords, 9},
  {"C_philr_stats",  (DL_FUNC) &C_philr_stats,  3},
  {"C_philr_tree",   (DL_FUNC) &C_philr_tree,   4},
  {"C_phylo_structure", (DL_FUNC) &C_phylo_structure, 15},
  {"C_beta_phylo",      (DL_FUNC) &C_beta_phylo,      13},
  {"C_raup_crick",      (DL_FUNC) &C_raup_crick,       8},
  {"C_stochasticity_ratio", (DL_FUNC) &C_stochasticity_ratio, 7},
  {"C_proportionality", (DL_FUNC) &C_proportionality, 8},
  {"C_oplsda",    (DL_FUNC) &C_oplsda,    8},
  {"C_plsda",     (DL_FUNC) &C_plsda,     8},
  {"C_splsda",         (DL_FUNC) &C_splsda,         10},
  {"C_splsda_cv",      (DL_FUNC) &C_splsda_cv,      11},
  {"C_splsda_project", (DL_FUNC) &C_splsda_project,  8},
  {"C_diablo",         (DL_FUNC) &C_diablo,         11},
  {"C_diablo_cv",      (DL_FUNC) &C_diablo_cv,      12},
  {"C_rda",       (DL_FUNC) &C_rda,       9},
  {"C_prc_perm",  (DL_FUNC) &C_prc_perm,  9},
  {"C_pcoa",      (DL_FUNC) &C_pcoa,      4},
  {"C_pcoa_correct", (DL_FUNC) &C_pcoa_correct, 5},
  {"C_pcoa_biplot",  (DL_FUNC) &C_pcoa_biplot,  7},
  {"C_permanova", (DL_FUNC) &C_permanova, 9},
  {"C_permanova_power",   (DL_FUNC) &C_permanova_power,   4},
  {"C_power_draws",       (DL_FUNC) &C_power_draws,       3},
  {"C_composition_power", (DL_FUNC) &C_composition_power, 6},
  {"C_xmcupo",            (DL_FUNC) &C_xmcupo,            4},
  {"C_permdisp",  (DL_FUNC) &C_permdisp,  3},
  {"C_permdisp_perm", (DL_FUNC) &C_permdisp_perm, 6},
  {"C_spatial_median", (DL_FUNC) &C_spatial_median, 2},
  {"C_protest",   (DL_FUNC) &C_protest,   5},
  {"C_coinertia_rv", (DL_FUNC) &C_coinertia_rv, 6},
  {"C_pair_seed",     (DL_FUNC) &C_pair_seed,     2},
  {"C_pthreads",  (DL_FUNC) &C_pthreads,  0},
  {"C_stop_thread_pool", (DL_FUNC) &C_stop_thread_pool, 0},
  {"C_qmp_scale", (DL_FUNC) &C_qmp_scale, 5},
  {"C_rarefy",    (DL_FUNC) &C_rarefy,    5},
  {"C_rarefaction_curve", (DL_FUNC) &C_rarefaction_curve, 5},
  {"C_coverage_depth",    (DL_FUNC) &C_coverage_depth,    4},
  {"C_moxi_r_directory", (DL_FUNC) &moxi_r_directory, 3},
  {"C_moxi_r_matrix",    (DL_FUNC) &moxi_r_matrix,    3},
  {"C_moxi_r_validate",  (DL_FUNC) &moxi_r_validate,  1},
  {"C_read_tree", (DL_FUNC) &C_read_tree, 2},
  {"C_root_midpoint", (DL_FUNC) &C_root_midpoint, 4},
  {"C_root_balance",  (DL_FUNC) &C_root_balance,  3},
  {"C_prune_tree",    (DL_FUNC) &C_prune_tree,    5},
  {"C_titan",         (DL_FUNC) &C_titan,         16},
  {"C_tree_layout",   (DL_FUNC) &C_tree_layout,   4},
  {"C_medoid_accum", (DL_FUNC) &C_medoid_accum, 3},
  {"C_row_medians",  (DL_FUNC) &C_row_medians,  2},
  {"C_replace_zeros_mult", (DL_FUNC) &C_replace_zeros_mult, 3},
  {"C_replace_zeros_cmult", (DL_FUNC) &C_replace_zeros_cmult, 6},
  {"C_rng_dist",  (DL_FUNC) &C_rng_dist,  5},
  {"C_rng_sample", (DL_FUNC) &C_rng_sample, 5},
  {"C_rf_grow",        (DL_FUNC) &C_rf_grow,        11},
  {"C_rf_importance",  (DL_FUNC) &C_rf_importance,   2},
  {"C_rf_permutation", (DL_FUNC) &C_rf_permutation,  7},
  {"C_rf_predict",     (DL_FUNC) &C_rf_predict,      5},
  {"C_rf_rng_test",    (DL_FUNC) &C_rf_rng_test,     4},
  {"C_rf_shuffle",     (DL_FUNC) &C_rf_shuffle,      3},
  {"C_volatility_ci", (DL_FUNC) &C_volatility_ci, 4},
  {"C_st_collapse",   (DL_FUNC) &C_st_collapse,   4},
  {"C_st_cond_prob",  (DL_FUNC) &C_st_cond_prob,  9},
  {"C_feast",         (DL_FUNC) &C_feast,          9},
  {"C_sourcetracker", (DL_FUNC) &C_sourcetracker, 16},
  {"C_rpca",      (DL_FUNC) &C_rpca,     12},
  {"C_rpca_phylo", (DL_FUNC) &C_rpca_phylo, 18},
  {"C_ctf", (DL_FUNC) &C_ctf, 12},
  {"C_ctf_dist", (DL_FUNC) &C_ctf_dist, 2},
  {"C_rpca_joint", (DL_FUNC) &C_rpca_joint, 8},
  {"C_rpca_joint_split", (DL_FUNC) &C_rpca_joint_split, 4},
  {"C_rpca_joint_table", (DL_FUNC) &C_rpca_joint_table, 9},
  {"C_simper",    (DL_FUNC) &C_simper,    7},
  {"C_size_factors", (DL_FUNC) &C_size_factors, 5},
  {"C_secom_assoc", (DL_FUNC) &C_secom_assoc, 5},
  {"C_secom_cv",    (DL_FUNC) &C_secom_cv,    8},
  {"C_secom_perms", (DL_FUNC) &C_secom_perms, 4},
  {"C_secom_prep",  (DL_FUNC) &C_secom_prep,  6},
  {"C_sparcc",    (DL_FUNC) &C_sparcc,   11},
  {"C_spiec_easi_clr",   (DL_FUNC) &C_spiec_easi_clr,    4},
  {"C_spiec_easi_stars", (DL_FUNC) &C_spiec_easi_stars, 17},
  {"C_spiec_easi_fit",   (DL_FUNC) &C_spiec_easi_fit,    8},
  {"C_species_closed",   (DL_FUNC) &C_species_closed,    8},
  {"C_species_pool",     (DL_FUNC) &C_species_pool,      8},
  {"C_species_pooled",   (DL_FUNC) &C_species_pooled,    4},
  {"C_species_random",   (DL_FUNC) &C_species_random,   14},
  {"C_species_summary",  (DL_FUNC) &C_species_summary,   3},
  {"C_se_glasso",        (DL_FUNC) &C_se_glasso,         7},
  {"C_se_lasso_gram",    (DL_FUNC) &C_se_lasso_gram,     6},
  {"C_network_paths",  (DL_FUNC) &C_network_paths,  5},
  {"C_network_greedy", (DL_FUNC) &C_network_greedy, 4},
  {"C_network_barrat", (DL_FUNC) &C_network_barrat, 4},
  {"C_network_eigen",  (DL_FUNC) &C_network_eigen,  5},
  {"C_network_natconn",    (DL_FUNC) &C_network_natconn,    5},
  {"C_feature_rel_stats",  (DL_FUNC) &C_feature_rel_stats,  3},
  {"C_feature_rel_dense",  (DL_FUNC) &C_feature_rel_dense,  4},
  {"C_cohesion_null",      (DL_FUNC) &C_cohesion_null,      6},
  {"C_network_efficiency", (DL_FUNC) &C_network_efficiency, 6},
  {"C_network_robustness", (DL_FUNC) &C_network_robustness, 11},
  {"C_assoc_rmt",          (DL_FUNC) &C_assoc_rmt,          4},
  {"C_network_random",     (DL_FUNC) &C_network_random,     10},
  {"C_perm_indices",   (DL_FUNC) &C_perm_indices,   4},
  {"C_ternary_means", (DL_FUNC) &C_ternary_means, 3},
  {"C_ternary_sums",  (DL_FUNC) &C_ternary_sums,  3},
  {"C_tsne_p",    (DL_FUNC) &C_tsne_p,    7},
  {"C_tsne_run",  (DL_FUNC) &C_tsne_run,  4},
  {"C_pacmap_layout", (DL_FUNC) &C_pacmap_layout, 5},
  {"C_pacmap_pairs",  (DL_FUNC) &C_pacmap_pairs,  6},
  {"C_phate",         (DL_FUNC) &C_phate,         8},
  {"C_phate_embed",   (DL_FUNC) &C_phate_embed,   4},
  {"C_largevis_sgd",  (DL_FUNC) &C_largevis_sgd,  6},
  {"C_umap_ab",       (DL_FUNC) &C_umap_ab,       2},
  {"C_umap_graph",    (DL_FUNC) &C_umap_graph,    5},
  {"C_umap_rand",     (DL_FUNC) &C_umap_rand,     3},
  {"C_umap_scale",    (DL_FUNC) &C_umap_scale,    2},
  {"C_umap_sgd",      (DL_FUNC) &C_umap_sgd,      6},
  {"C_umap_spectral", (DL_FUNC) &C_umap_spectral, 3},
  {"C_mieco_call",      (DL_FUNC) &C_mieco_call,      3},
  {"C_mieco_functions", (DL_FUNC) &C_mieco_functions, 0},
  {"C_unifrac",   (DL_FUNC) &C_unifrac,   7},
  {"C_valencia",  (DL_FUNC) &C_valencia,  6},
  {"C_zero_counts", (DL_FUNC) &C_zero_counts, 2},
  {"C_zero_pattern", (DL_FUNC) &C_zero_pattern, 2},
  {NULL, NULL, 0}
};


// # nocov start
void R_init_mieco(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  init_r_hooks();
  init_plot_hooks();
  init_blas_threads();
  init_cpu_info();
}
// # nocov end
