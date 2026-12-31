# Package index

## Data Preparation

Get a count table and tree ready for analysis. Filter the features by
abundance and prevalence, normalize or rarefy the counts, handle zeros,
take log ratios, remove contaminants and batch effects.

- [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md) :
  Read a moxi file
- [`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
  [`write_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
  : Read and Write BIOM Tables
- [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md) :
  Normalize a Count Table
- [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  : Library Size Factors
- [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) :
  Rarefy Observation Counts
- [`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md)
  : Sum Features into Groups
- [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
  : Filter Features by Abundance and Prevalence

### Zeros

Replace zeros before taking log ratios, instead of adding a pseudocount.
replace_zeros() runs any method by name.

- [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  : Zero Replacement
- [`replace_zeros_mult()`](https://cmmr.github.io/mieco/reference/replace_zeros_mult.md)
  : Multiplicative Zero Replacement
- [`replace_zeros_gbm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  [`replace_zeros_sq()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  [`replace_zeros_bl()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  [`replace_zeros_czm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  : Bayesian-Multiplicative and Count Zero Replacement
- [`list_zero_replacements()`](https://cmmr.github.io/mieco/reference/zero_replacements.md)
  [`match_zero_replacement()`](https://cmmr.github.io/mieco/reference/zero_replacements.md)
  : Find and Browse Zero Replacement Methods

### Log-ratio transforms

Coordinates for analyses of the transformed features themselves. For
distances, use aitchison().

- [`alr()`](https://cmmr.github.io/mieco/reference/alr.md) : Additive
  Log-Ratio Transform
- [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) : Isometric
  Log-Ratio Transform
- [`philr()`](https://cmmr.github.io/mieco/reference/philr.md) :
  Phylogenetic Isometric Log-Ratio Transform (PhILR)

### Absolute abundance

With each sample’s total microbial load measured (cell counts, qPCR, a
spike-in), estimate absolute abundances instead of ratios.

- [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md)
  [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) :
  Quantitative Microbiome Profiling: Absolute Abundances from a Measured
  Load

### Contaminants

Find the features that come from contaminating DNA, by their frequency
against each sample’s DNA concentration and their prevalence in negative
controls (decontam).

- [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md)
  [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
  : Contaminant Identification (decontam)
- [`decontam_plots`](https://cmmr.github.io/mieco/reference/decontam_plots.md)
  : Plots of decontam() Results
- [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
  : Plot Feature Frequency against DNA Concentration (decontam)

### Batch correction

Remove batch effects (study, sequencing run, extraction kit) from a
table while keeping the effects of named covariates (MMUPHin, ComBat,
ComBat-seq, ConQuR), or pool case-control studies as percentiles of the
controls of each study.

- [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
  : Batch Correction
- [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md) :
  MMUPHin Batch Correction
- [`combat()`](https://cmmr.github.io/mieco/reference/combat.md) :
  ComBat Batch Correction
- [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)
  : ComBat-seq Batch Correction
- [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md) :
  ConQuR Batch Correction
- [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md)
  : Tune ConQuR's Fitting Strategy
- [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)
  : Percentile Normalization of Cases Against Controls
- [`batch_plots`](https://cmmr.github.io/mieco/reference/batch_plots.md)
  : Plots of a Batch Correction
- [`list_batch_corrections()`](https://cmmr.github.io/mieco/reference/batch_corrections.md)
  [`match_batch_correction()`](https://cmmr.github.io/mieco/reference/batch_corrections.md)
  : Find and Browse Batch Correction Methods

### Trees

Read a phylogenetic tree, root it, and prune it to the features of a
count table.

- [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md) :
  Read a newick formatted phylogenetic tree.
- [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)
  : Root a phylogenetic tree at its midpoint
- [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md)
  : Prune a phylogenetic tree to some of its tips

## Alpha Diversity

Calculate within-sample diversity using various indices.

- [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md) :
  Alpha Diversity Wrapper Function
- [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  : Diversity Averaged over Repeated Rarefactions
- [`mieco_alpha`](https://cmmr.github.io/mieco/reference/mieco_alpha.md)
  : Alpha Diversity Values

### Richness metrics

Estimators focused on the number of species (richness).

- [`ace()`](https://cmmr.github.io/mieco/reference/ace.md) :
  Abundance-based Coverage Estimator (ACE)
- [`chao1()`](https://cmmr.github.io/mieco/reference/chao1.md) : Chao1
  Richness Estimator
- [`margalef()`](https://cmmr.github.io/mieco/reference/margalef.md) :
  Margalef's Richness Index
- [`menhinick()`](https://cmmr.github.io/mieco/reference/menhinick.md) :
  Menhinick's Richness Index
- [`observed()`](https://cmmr.github.io/mieco/reference/observed.md) :
  Observed Features
- [`squares()`](https://cmmr.github.io/mieco/reference/squares.md) :
  Squares Richness Estimator

### Diversity metrics

Indices accounting for both richness and evenness.

- [`brillouin()`](https://cmmr.github.io/mieco/reference/brillouin.md) :
  Brillouin Index
- [`fisher()`](https://cmmr.github.io/mieco/reference/fisher.md) :
  Fisher's Alpha
- [`hill()`](https://cmmr.github.io/mieco/reference/hill.md) : Hill
  Numbers
- [`inv_simpson()`](https://cmmr.github.io/mieco/reference/inv_simpson.md)
  : Inverse Simpson Index
- [`renyi()`](https://cmmr.github.io/mieco/reference/renyi.md) : Rényi
  Entropy
- [`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md) :
  Shannon Diversity Index
- [`simpson()`](https://cmmr.github.io/mieco/reference/simpson.md) :
  Gini-Simpson Index
- [`tsallis()`](https://cmmr.github.io/mieco/reference/tsallis.md) :
  Tsallis Entropy

### Dominance metrics

Indices focused on the abundance of the most dominant species.

- [`berger()`](https://cmmr.github.io/mieco/reference/berger.md) :
  Berger-Parker Index
- [`dominance()`](https://cmmr.github.io/mieco/reference/dominance.md) :
  Simpson's Dominance Index
- [`gini()`](https://cmmr.github.io/mieco/reference/gini.md) : Gini
  Index
- [`mcintosh()`](https://cmmr.github.io/mieco/reference/mcintosh.md) :
  McIntosh Index
- [`strong()`](https://cmmr.github.io/mieco/reference/strong.md) :
  Strong's Dominance Index

### Evenness metrics

Indices of how equally abundant the observed features are.

- [`heip()`](https://cmmr.github.io/mieco/reference/heip.md) : Heip's
  Evenness
- [`mcintosh_evenness()`](https://cmmr.github.io/mieco/reference/mcintosh_evenness.md)
  : McIntosh's Evenness
- [`pielou()`](https://cmmr.github.io/mieco/reference/pielou.md) :
  Pielou's Evenness
- [`simpson_evenness()`](https://cmmr.github.io/mieco/reference/simpson_evenness.md)
  : Simpson's Evenness

### Coverage metrics

Estimates of how completely a sample covers its community.

- [`goods_coverage()`](https://cmmr.github.io/mieco/reference/goods_coverage.md)
  : Good's Coverage

### Phylogenetic metrics

Diversity based on phylogenetic branch lengths.

- [`faith()`](https://cmmr.github.io/mieco/reference/faith.md) : Faith's
  Phylogenetic Diversity (PD)
- [`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md)
  : Phylogenetic Hill Numbers
- [`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md)
  : Phylogenetic Entropy
- [`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md) :
  Balance-Weighted Phylogenetic Diversity (BWPD)

### Depth and coverage

Diversity against sequencing depth and sample coverage. Rarefaction and
extrapolation of Hill numbers (iNEXT), and every sample’s Hill numbers
at one common depth or coverage, to compare or test. Species
accumulation curves over samples, and estimates of the richness of the
habitat the samples came from.

- [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  : Interpolated and extrapolated Hill numbers
- [`hill_extrapolation_plots`](https://cmmr.github.io/mieco/reference/hill_extrapolation_plots.md)
  : Plots of Interpolated and Extrapolated Hill Numbers
- [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
  : Rarefaction Curves
- [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)
  : Species Accumulation Curves
- [`species_pool()`](https://cmmr.github.io/mieco/reference/species_pool.md)
  [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md)
  : Species Pool Estimates
- [`species_accumulation_plots`](https://cmmr.github.io/mieco/reference/species_accumulation_plots.md)
  : Plots of Species Accumulation Curves and Pool Estimates

## Beta Diversity

Calculate between-sample similarity or distance.

- [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) :
  Beta Diversity Wrapper Function
- [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  : Diversity Averaged over Repeated Rarefactions

### Abundance metrics

Distance measures using quantitative abundance data.

- [`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md) :
  Aitchison distance
- [`alt_gower()`](https://cmmr.github.io/mieco/reference/alt_gower.md) :
  Alternative Gower distance
- [`bhattacharyya()`](https://cmmr.github.io/mieco/reference/bhattacharyya.md)
  : Bhattacharyya distance
- [`binomial_deviance()`](https://cmmr.github.io/mieco/reference/binomial_deviance.md)
  : Binomial deviance dissimilarity
- [`bray()`](https://cmmr.github.io/mieco/reference/bray.md) :
  Bray-Curtis dissimilarity
- [`canberra()`](https://cmmr.github.io/mieco/reference/canberra.md) :
  Canberra distance
- [`cao()`](https://cmmr.github.io/mieco/reference/cao.md) : Cao
  dissimilarity (CYd)
- [`chao_jaccard()`](https://cmmr.github.io/mieco/reference/chao_jaccard.md)
  : Chao-Jaccard dissimilarity
- [`chebyshev()`](https://cmmr.github.io/mieco/reference/chebyshev.md) :
  Chebyshev distance
- [`chisq_distance()`](https://cmmr.github.io/mieco/reference/chisq_distance.md)
  : Chi-square distance
- [`chord()`](https://cmmr.github.io/mieco/reference/chord.md) : Chord
  distance
- [`clark()`](https://cmmr.github.io/mieco/reference/clark.md) : Clark's
  divergence distance
- [`divergence()`](https://cmmr.github.io/mieco/reference/divergence.md)
  : Divergence
- [`euclidean()`](https://cmmr.github.io/mieco/reference/euclidean.md) :
  Euclidean distance
- [`gower()`](https://cmmr.github.io/mieco/reference/gower.md) : Gower
  distance
- [`hellinger()`](https://cmmr.github.io/mieco/reference/hellinger.md) :
  Hellinger distance
- [`horn()`](https://cmmr.github.io/mieco/reference/horn.md) :
  Horn-Morisita dissimilarity
- [`jensen()`](https://cmmr.github.io/mieco/reference/jensen.md) :
  Jensen-Shannon distance
- [`jsd()`](https://cmmr.github.io/mieco/reference/jsd.md) :
  Jensen-Shannon divergence (JSD)
- [`kulczynski()`](https://cmmr.github.io/mieco/reference/kulczynski.md)
  : Kulczynski dissimilarity
- [`lorentzian()`](https://cmmr.github.io/mieco/reference/lorentzian.md)
  : Lorentzian distance
- [`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md)
  : Mahalanobis distance
- [`manhattan()`](https://cmmr.github.io/mieco/reference/manhattan.md) :
  Manhattan distance
- [`matusita()`](https://cmmr.github.io/mieco/reference/matusita.md) :
  Matusita distance
- [`minkowski()`](https://cmmr.github.io/mieco/reference/minkowski.md) :
  Minkowski distance
- [`morisita()`](https://cmmr.github.io/mieco/reference/morisita.md) :
  Morisita dissimilarity
- [`motyka()`](https://cmmr.github.io/mieco/reference/motyka.md) :
  Motyka dissimilarity
- [`psym_chisq()`](https://cmmr.github.io/mieco/reference/psym_chisq.md)
  : Probabilistic Symmetric Chi-Squared distance
- [`robust_aitchison()`](https://cmmr.github.io/mieco/reference/robust_aitchison.md)
  : Robust Aitchison distance
- [`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md) :
  Soergel distance
- [`squared_chisq()`](https://cmmr.github.io/mieco/reference/squared_chisq.md)
  : Squared Chi-Squared distance
- [`squared_chord()`](https://cmmr.github.io/mieco/reference/squared_chord.md)
  : Squared Chord distance
- [`squared_euclidean()`](https://cmmr.github.io/mieco/reference/squared_euclidean.md)
  : Squared Euclidean distance
- [`topsoe()`](https://cmmr.github.io/mieco/reference/topsoe.md) :
  Topsoe distance
- [`wave_hedges()`](https://cmmr.github.io/mieco/reference/wave_hedges.md)
  : Wave Hedges distance

### Presence/Absence metrics

Distance measures using binary (presence/absence) data.

- [`hamming()`](https://cmmr.github.io/mieco/reference/hamming.md) :
  Hamming distance
- [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md) :
  Jaccard distance
- [`mountford()`](https://cmmr.github.io/mieco/reference/mountford.md) :
  Mountford dissimilarity
- [`ochiai()`](https://cmmr.github.io/mieco/reference/ochiai.md) :
  Otsuka-Ochiai dissimilarity
- [`raup_crick()`](https://cmmr.github.io/mieco/reference/raup_crick.md)
  : Raup-Crick dissimilarity
- [`sorensen()`](https://cmmr.github.io/mieco/reference/sorensen.md) :
  Dice-Sorensen dissimilarity

### Partitioned metrics

Baselga’s partition of beta diversity into turnover and nestedness, or
balanced variation and abundance gradients.

- [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)
  : Partition beta diversity into turnover and nestedness
- [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
  : Multiple-site partition of beta diversity
- [`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
  [`bray_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
  [`soergel_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
  [`soergel_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
  : Balanced variation and abundance gradients of abundance
  dissimilarity
- [`sorensen_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
  [`sorensen_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
  [`jaccard_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
  [`jaccard_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
  : Turnover and nestedness of presence/absence dissimilarity
- [`beta_partition_plots`](https://cmmr.github.io/mieco/reference/beta_partition_plots.md)
  : Plots of Partitions of Beta Diversity

### Phylogenetic metrics

Distance measures based on phylogenetic branch lengths (the UniFrac
family, and the compositional PhILR distance).

- [`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md)
  : Unweighted UniFrac
- [`weighted_unifrac()`](https://cmmr.github.io/mieco/reference/weighted_unifrac.md)
  : Weighted UniFrac
- [`normalized_unifrac()`](https://cmmr.github.io/mieco/reference/normalized_unifrac.md)
  : Normalized Weighted UniFrac
- [`generalized_unifrac()`](https://cmmr.github.io/mieco/reference/generalized_unifrac.md)
  : Generalized UniFrac (GUniFrac)
- [`variance_adjusted_unifrac()`](https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.md)
  : Variance-Adjusted Weighted UniFrac
- [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md)
  : PhILR Distance

## Ordination

Place samples on a few axes for plotting. dist_ord() runs the methods
that take beta diversity distances, and count_ord() the methods that
take the count table.

- [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md) :
  Distance-based Ordination
- [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md) :
  Count Table Ordination
- [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) : Principal
  Coordinates Analysis (PCoA)
- [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  : Biplot Arrows of a Feature Table on Any Ordination
- [`mds()`](https://cmmr.github.io/mieco/reference/mds.md) : Metric
  Multidimensional Scaling (MDS)
- [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) :
  Non-metric Multidimensional Scaling (NMDS)
- [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) :
  Isometric Feature Mapping (Isomap)
- [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) :
  t-distributed Stochastic Neighbor Embedding (t-SNE)
- [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) : Uniform
  Manifold Approximation and Projection (UMAP)
- [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md) :
  Pairwise Controlled Manifold Approximation (PaCMAP)
- [`phate()`](https://cmmr.github.io/mieco/reference/phate.md) :
  Potential of Heat-diffusion for Affinity-based Trajectory Embedding
  (PHATE)
- [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md) :
  LargeVis
- [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
  : Diffusion Map
- [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) :
  Distance-based Redundancy Analysis (db-RDA)
- [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md) :
  Constrained Analysis of Principal Coordinates (capscale)
- [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) : Redundancy
  Analysis (RDA)
- [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) : Canonical
  Correspondence Analysis (CCA)
- [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) :
  Correspondence Analysis (CA)
- [`dca()`](https://cmmr.github.io/mieco/reference/dca.md) : Detrended
  Correspondence Analysis (DCA)
- [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) : Principal
  Component Analysis (PCA)
- [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) : Robust
  Aitchison PCA (RPCA)
- [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
  : Phylogenetic Robust Aitchison PCA
- [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md) : Double
  Principal Coordinate Analysis
- [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) : Fit
  Variables or Taxa onto an Ordination
- [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
  : Smooth Surfaces of Variables over an Ordination (ordisurf)
- [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) : Best
  Subset of Environmental Variables (BIOENV)
- [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) :
  Variation Partitioning
- [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
  : Forward Selection of Explanatory Variables
- [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
  : Hierarchical Partitioning
- [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) : Variance
  Inflation Factors of a Constrained Ordination
- [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md)
  : Principal Response Curves (PRC)
- [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
  : Procrustes Rotation of One Ordination onto Another
- [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
  : Procrustes Randomization Test (PROTEST)
- [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md) :
  Co-inertia Analysis of Two Tables of the Same Samples
- [`coinertia_plots`](https://cmmr.github.io/mieco/reference/coinertia_plots.md)
  : Plots of a Co-inertia Analysis
- [`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
  [`match_dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
  : Find and Browse Distance-based Ordination Methods
- [`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md)
  [`match_count_ord()`](https://cmmr.github.io/mieco/reference/count_ords.md)
  : Find and Browse Count Table Ordination Methods

### Supervised

Ordinations that look for the axes that separate known groups. They
always find some, so validate them with a permutation test such as
permanova().

- [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) : Linear
  Discriminant Analysis (LDA)
- [`capda()`](https://cmmr.github.io/mieco/reference/capda.md) :
  Discriminant Canonical Analysis of Principal Coordinates (CAP)
- [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) : Partial
  Least Squares Discriminant Analysis (PLS-DA)
- [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md) :
  Orthogonal Partial Least Squares Discriminant Analysis (OPLS-DA)
- [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) :
  Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)
- [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  : Choose sPLS-DA's Number of Features and Components by
  Cross-Validation

### Multi-omics integration

Several tables measured on the same samples (a microbiome, a metabolome,
a host transcriptome), analysed together. DIABLO’s components separate
known groups and agree across tables; validate them by cross-validation
with diablo_tune(). Joint-RPCA ordinates the tables together without
groups, treating zeros as missing, with held-out samples to check the
fit.

- [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) :
  DIABLO: Multi-Block Sparse PLS Discriminant Analysis
- [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  : Choose DIABLO's Numbers of Features and Components by
  Cross-Validation
- [`diablo_plots`](https://cmmr.github.io/mieco/reference/diablo_plots.md)
  : Plots of a DIABLO Model
- [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)
  : Joint Robust Aitchison PCA (Joint-RPCA) of Several Tables

## Hypothesis Tests

Test whether sample metadata explain beta diversity distances, or alpha
diversity values. dist_test() runs any test of a distance matrix by
name, and alpha_test() any test of alpha diversity.

- [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) :
  Distance Test Wrapper Function
- [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md) :
  Permutational Multivariate Analysis of Variance (PERMANOVA)
- [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) :
  Mantel Test
- [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)
  : Partial Mantel Test
- [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)
  : Mantel Correlogram
- [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
  : Multiple Regression on Distance Matrices
- [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)
  : Distance Decay of Similarity
- [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md) :
  Microbiome Regression-based Kernel Association Test (MiRKAT)
- [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) :
  Multi-Response Permutation Procedure (MRPP)
- [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md) :
  Analysis of Similarities (ANOSIM)
- [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md) :
  Homogeneity of Multivariate Dispersions (PERMDISP)
- [`list_dist_tests()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
  [`match_dist_test()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
  : Find and Browse Distance Tests
- [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  : Alpha Diversity Testing
- [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  : Tests of Alpha Diversity
- [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md) :
  Generalized Additive Models of Alpha Diversity
- [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  : Order-Restricted Trend Tests of Alpha Diversity (CLME)
- [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
  : Backward Elimination of Model Terms
- [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  [`match_alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  : Find and Browse Alpha Diversity Tests
- [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
  : The Same Table from Any Alpha Diversity Test
- [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
  : Compact Letter Display of Pairwise Tests

### Power analysis

How many samples a study needs, from a pilot study or an effect size.
Power by subsampling a pilot distance matrix for PERMANOVA, in closed
form or by resampling for tests of alpha diversity, and by
Dirichlet-multinomial simulation for mean compositions.

- [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
  : Power and Sample Size for PERMANOVA
- [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)
  : Power and Sample Size for Tests of Alpha Diversity
- [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md)
  : Power and Sample Size for Comparing Mean Compositions
- [`power_plots`](https://cmmr.github.io/mieco/reference/power_plots.md)
  : Plots of Power

## Differential Abundance

Which features’ abundances differ between groups. da_test() runs any
method by name; the classical per-feature tests compare normalized
values, the others log ratios or clr values, so that the samples’ totals
don’t matter.

- [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) :
  Differential Abundance Testing
- [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)
  [`match_da_test()`](https://cmmr.github.io/mieco/reference/da_tests.md)
  : Find and Browse Differential Abundance Methods
- [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  : Sensitivity of a Differential Abundance Analysis
- [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) :
  One Table from Any Differential Abundance Result
- [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) :
  Analysis of Composition of Microbiomes (ANCOM)
- [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) :
  Analysis of Compositions of Microbiomes with Bias Correction
  (ANCOM-BC)
- [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  : Post-hoc tests for ANCOM-BC and ANCOM-BC2
- [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)
  : Structural zeros
- [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md) :
  ANCOM from Marginal Models (fastANCOM)
- [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  : Dirichlet-multinomial Welch t-tests (ALDEx2-style)
- [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)
  : Dirichlet-multinomial linear models with scale models (ALDEx3)
- [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) :
  Per-feature Wilcoxon, t and Linear Model Tests
- [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) : Linear
  Models for Differential Abundance (LinDA)
- [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md)
  [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md) :
  Negative Binomial Models for Differential Abundance (DESeq2)
- [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) :
  limma and limma-voom: Moderated t-tests per Feature
- [`edger()`](https://cmmr.github.io/mieco/reference/edger.md) : edgeR:
  Quasi-Likelihood F-tests per Feature
- [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  : edgeR: Likelihood-Ratio and Exact Tests per Feature
- [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
  : metagenomeSeq: Zero-Inflated Log-Normal and Gaussian Models
- [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md) :
  Beta-binomial Regression of Abundance and Variability (corncob)
- [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md) : Fold
  Differences Relative to the Typical Feature, with Robust Score Tests
  (radEmu)
- [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md) :
  Multivariable Association with Linear Models (MaAsLin 2)
- [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) :
  Multivariable Association with Linear Models (MaAsLin 3)
- [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) : LEfSe:
  LDA Effect Size Biomarker Discovery
- [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
  : Indicator Species Analysis
- [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) :
  Threshold Indicator Taxa Analysis (TITAN)

### Contributions to dissimilarity

Which taxa contribute most to the Bray-Curtis dissimilarity between
groups (SIMPER).

- [`simper()`](https://cmmr.github.io/mieco/reference/simper.md) :
  Similarity Percentages (SIMPER)

## Compositional Data

Log ratios between features, and the summaries of a composition that
respect them. The transforms themselves (alr, ilr, PhILR, zero
replacement) are under Data Preparation; the centered log ratios (clr
and rclr) are norm choices, see normalize().

### Log ratios

One log ratio per sample, between two groups of features, to use as a
variable in tests and models.

- [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md) :
  Log Ratio of Summed Abundances
- [`balance()`](https://cmmr.github.io/mieco/reference/balance.md) :
  Isometric Log-Ratio Balance
- [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)
  : Features for a Log Ratio from a Ranking

### Proportionality

Which features keep a constant ratio across samples, the compositionally
valid alternative to correlation. A dist over the features.

- [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md) : Variance of
  Log Ratios
- [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) :
  Proportionality Correlation
- [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) :
  Symmetric Proportionality

### Diagnostics

First looks at a composition before analysing it. variation_array()
summarizes every pair of features’ log ratios and each feature’s share
of the total variance; zero_pattern() shows which features are zero
together, before choosing a pseudocount or replace_zeros() method.

- [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md)
  : Variation Array
- [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md)
  : Zero Patterns

## Associations and Networks

Plain Spearman and Pearson correlations between features, with p-values;
correlations between their absolute abundances, estimated from relative
abundances (a dist over the features) or after removing the samples’
sequencing biases (SECOM), sparse networks of conditional dependence
(SPIEC-EASI), the pairs above a cutoff, the networks they make (with
Zi-Pi roles), their robustness and vulnerability, and cohesion.
feature_assoc() runs any association measure by name.

- [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) :
  SparCC Correlation
- [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  : SPIEC-EASI Networks
- [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  : SECOM: Bias-Corrected Correlations
- [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
  [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
  : Spearman and Pearson Correlation Networks
- [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
  : Associations Between Features
- [`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md)
  [`match_feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assocs.md)
  : Find and Browse Association Measures
- [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  : Strongly Associated Pairs of Features
- [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  : Association Network
- [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md) :
  Random-Matrix-Theory Threshold
- [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md)
  : Compare Two Association Networks
- [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  : Differential Associations
- [`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md)
  : Network robustness
- [`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md)
  : Network vulnerability
- [`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md)
  : Network Properties Against Random Networks
- [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
  : Cohesion

### Between tables

Correlations between the features of one table (taxa) and the variables
of another measured on the same samples (environmental factors,
metabolites), with adjusted p-values and a starred heatmap; and the
blocks of associated features that HAllA finds among them.

- [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  : Associations Between Two Tables
- [`cross_assoc_plots`](https://cmmr.github.io/mieco/reference/cross_assoc_plots.md)
  : Plots of Associations Between Two Tables
- [`halla()`](https://cmmr.github.io/mieco/reference/halla.md) :
  Hierarchical All-against-All Association Testing (HAllA)
- [`halla_plots`](https://cmmr.github.io/mieco/reference/halla_plots.md)
  : Plot of HAllA Blocks (the Hallagram)

## Community Ecology

What structures a community, from its types, and the processes that
assembled it to how widely its taxa range and where its members came
from.

### Community types

Assign each sample to one of a few community types. The types come back
as a data frame whose `type` column can be used as `groups` in any test
or ordination plot.

- [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md)
  : Enterotypes
- [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md) :
  VALENCIA community state types
- [`valencia_centroids`](https://cmmr.github.io/mieco/reference/valencia_centroids.md)
  : VALENCIA's reference centroids
- [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md) :
  Dirichlet-multinomial mixtures
- [`mieco_types`](https://cmmr.github.io/mieco/reference/mieco_types.md)
  : Community types

### Neutral model

How far drift and dispersal alone explain a community’s composition
(Sloan’s neutral community model).

- [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  : Sloan's Neutral Community Model
- [`neutral_model_plots`](https://cmmr.github.io/mieco/reference/neutral_model_plots.md)
  : Plots of a Neutral Community Model Fit
- [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)
  : Stochasticity Ratios (NST, MST)
- [`stochasticity_ratio_plots`](https://cmmr.github.io/mieco/reference/stochasticity_ratio_plots.md)
  : Plots of Stochasticity Ratios

### Phylogenetic community structure

How closely related the taxa in each sample are along a phylogeny (mean
pairwise and nearest taxon distances), and whether more or less than in
random communities (NRI and NTI). See also Faith’s PD, faith().

- [`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md)
  [`weighted_mpd()`](https://cmmr.github.io/mieco/reference/mpd.md)
  [`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md)
  [`weighted_mntd()`](https://cmmr.github.io/mieco/reference/mpd.md) :
  Mean Pairwise and Mean Nearest Taxon Distance
- [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
  [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) :
  Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD)

### Stegen’s framework

Which process (selection, dispersal or drift) most shaped the difference
between each pair of samples, from phylogenetic turnover against
shuffled taxa (beta NTI) and Bray-Curtis against null communities (RC
bray).

- [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
  : Community Assembly Processes (QPEN)
- [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md) :
  Beta Nearest Taxon Index
- [`beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
  [`weighted_beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
  [`beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
  [`weighted_beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
  : Beta Mean Pairwise and Mean Nearest Taxon Distance
- [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
  [`raup_crick_null()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
  : Raup-Crick Dissimilarity from Null Communities
- [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
  : Phylogenetic Signal in Niche Preferences
- [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) : iCAMP:
  Community Assembly by Phylogenetic Bin
- [`icamp_plots`](https://cmmr.github.io/mieco/reference/icamp_plots.md)
  : Plots of iCAMP Results

### Niche breadth

How evenly each taxon spreads over samples or habitats (Levins’ niche
breadth and relatives), habitat generalists and specialists against null
tables, and each sample’s community-level breadth.

- [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  [`niche_breadth_community()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  : Niche Breadth, and Generalists and Specialists
- [`niche_breadth_plots`](https://cmmr.github.io/mieco/reference/niche_breadth_plots.md)
  : Plots of Niche Breadth

### Nestedness

Whether poorer samples hold subsets of richer samples’ features (NODF
and weighted NODF), and whether more than in null tables. See also
Baselga’s partition of beta diversity, beta_partition().

- [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md)
  [`weighted_nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) :
  Nestedness: NODF and WNODF
- [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md) :
  Nestedness Against Null Models
- [`nodf_plots`](https://cmmr.github.io/mieco/reference/nodf_plots.md) :
  Plots of Nestedness

### Shared and core features

Which features most samples, or each group of samples, have in common.

- [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
  : Core Features (the Core Microbiome)
- [`core_features_plots`](https://cmmr.github.io/mieco/reference/core_features_plots.md)
  : Plots of Core Features
- [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  : Shared Features of Groups (Venn and UpSet)
- [`shared_features_plots`](https://cmmr.github.io/mieco/reference/shared_features_plots.md)
  : Plots of Shared Features
- [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md)
  : Abundant, Rare and Conditionally Rare or Abundant Taxa
- [`abundance_classes_plots`](https://cmmr.github.io/mieco/reference/abundance_classes_plots.md)
  : Plots of Abundance Classes
- [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md)
  : Abundance-Occupancy Core (Shade & Stopnisek)
- [`core_occupancy_plots`](https://cmmr.github.io/mieco/reference/core_occupancy_plots.md)
  : Plots of an Abundance-Occupancy Core

### Spatial structure

Spatial structure among samples from their positions (coordinates,
geographic distances or spatial weights). Great-circle and geodesic
distances come from longitudes and latitudes; Moran’s I tests whether a
variable is more alike at nearby sites; Moran’s eigenvector maps turn
positions into spatial variables for constrained ordination and
variation partitioning.

- [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md) :
  Great-Circle and Geodesic Distances Between Sites
- [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) :
  Moran's I Test of Spatial Autocorrelation
- [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) :
  Distance-Based Moran's Eigenvector Maps
- [`dbmem_plots`](https://cmmr.github.io/mieco/reference/dbmem_plots.md)
  : Plots of Moran's Eigenvector Maps

### Source tracking

What share of each sink sample’s community came from each of several
source environments, and from an unknown source.

- [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
  : Microbial source tracking (SourceTracker)
- [`feast()`](https://cmmr.github.io/mieco/reference/feast.md) :
  Microbial source tracking (FEAST)

## Longitudinal

Repeated measures of the same subjects over time (q2-longitudinal). One
number per subject (its mean, slope, area under the curve or change from
baseline), for an ordinary test of the subjects. Each subject’s change
from one time point to the next or from a baseline, a control chart of a
variable over time, distances between subjects in how their features
vary together (NMIT, then tested with permanova()), and the features
that change most predictably over time (feature volatility, with
random_forest()). Compositional tensor factorization (CTF) ordinates the
subjects from all their samples at once, with a trajectory over time for
each.

- [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
  : First Differences Within Subjects
- [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
  : First Distances Within Subjects
- [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
  : Volatility of a Variable Over Time
- [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) :
  Nonparametric Microbial Interdependence Test (NMIT) Distances
- [`longitudinal_plots`](https://cmmr.github.io/mieco/reference/longitudinal_plots.md)
  : Plots of Longitudinal Results
- [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  : Feature Volatility
- [`feature_volatility_plots`](https://cmmr.github.io/mieco/reference/feature_volatility_plots.md)
  : Plots of a Feature Volatility Result
- [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md)
  : One Number per Subject
- [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md)
  : Dysbiosis Score: Distance to the Controls
- [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) :
  Compositional Tensor Factorization (CTF)

## Prediction

Predict each sample’s class or a number from its features with a random
forest (q2-sample-classifier’s workflow on scikit-learn’s trees), with
cross-validated and out-of-bag accuracy, ROC curves and feature
importances; or with a compositional lasso (penalized log-contrast
regression, zeroSum’s and coda4microbiome’s), which picks out the
features whose log ratio predicts the outcome; or with the lasso or
elastic net on log or CLR abundances (the default classifier of
SIAMCAT).

- [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  : Random forests
- [`predict(`*`<mieco>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco.md)
  : Predict from a mieco Model
- [`random_forest_plots`](https://cmmr.github.io/mieco/reference/random_forest_plots.md)
  : Plots of a Random Forest
- [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  : Compositional lasso: penalized log-contrast regression
- [`coda_lasso_plots`](https://cmmr.github.io/mieco/reference/coda_lasso_plots.md)
  : Plots of a Compositional Lasso or Elastic Net
- [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
  : Elastic net: lasso and ridge regression on normalized features

## Plotting and Printing

plot() and print() for mieco’s results, the plot\_\*() functions, and
the .mieco attribute that every result carries. They show what a result
already holds, with titles, labels and legends taken from its
attributes; plots use base graphics, and printing shows a preview rather
than every value.

- [`ord_plots`](https://cmmr.github.io/mieco/reference/ord_plots.md) :
  Plots of an Ordination
- [`dist_plots`](https://cmmr.github.io/mieco/reference/dist_plots.md) :
  Plots of a Distance Matrix
- [`network_plots`](https://cmmr.github.io/mieco/reference/network_plots.md)
  : Plots of Association Networks
- [`network_robustness_plots`](https://cmmr.github.io/mieco/reference/network_robustness_plots.md)
  : Plots of Network Robustness and Vulnerability
- [`assoc_rmt_plots`](https://cmmr.github.io/mieco/reference/assoc_rmt_plots.md)
  : Plots of a Random-Matrix-Theory Threshold
- [`network_random_plots`](https://cmmr.github.io/mieco/reference/network_random_plots.md)
  : Plots of a Comparison with Random Networks
- [`assoc_pairs_plots`](https://cmmr.github.io/mieco/reference/assoc_pairs_plots.md)
  : Plots of Associated Pairs
- [`cohesion_plots`](https://cmmr.github.io/mieco/reference/cohesion_plots.md)
  : Plots of Cohesion
- [`envfit_plots`](https://cmmr.github.io/mieco/reference/envfit_plots.md)
  : Plots of Fitted Variables
- [`ord_surface_plots`](https://cmmr.github.io/mieco/reference/ord_surface_plots.md)
  : Plots of Smooth Surfaces
- [`test_plots`](https://cmmr.github.io/mieco/reference/test_plots.md) :
  Plots of a Permutation Test
- [`alpha_test_plots`](https://cmmr.github.io/mieco/reference/alpha_test_plots.md)
  : Plots of Alpha Diversity Tests
- [`alpha_gam_plots`](https://cmmr.github.io/mieco/reference/alpha_gam_plots.md)
  : Plots of Generalized Additive Models of Alpha Diversity
- [`alpha_clme_plots`](https://cmmr.github.io/mieco/reference/alpha_clme_plots.md)
  : Plots of Order-Restricted Trend Tests (CLME)
- [`simper_plots`](https://cmmr.github.io/mieco/reference/simper_plots.md)
  : Plots of SIMPER Results
- [`dirmult_ttest_plots`](https://cmmr.github.io/mieco/reference/dirmult_ttest_plots.md)
  : Plots of Dirichlet-multinomial t-tests
- [`dirmult_lm_plots`](https://cmmr.github.io/mieco/reference/dirmult_lm_plots.md)
  : Plots of Dirichlet-multinomial Linear Models
- [`ancom_plots`](https://cmmr.github.io/mieco/reference/ancom_plots.md)
  : Plots of ANCOM Results
- [`ancombc_plots`](https://cmmr.github.io/mieco/reference/ancombc_plots.md)
  : Plots of ANCOM-BC Results
- [`fastancom_plots`](https://cmmr.github.io/mieco/reference/fastancom_plots.md)
  : Plots of fastANCOM Results
- [`da_ttest_plots`](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)
  [`da_plots`](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)
  : Plots of Per-feature Test Results
- [`linda_plots`](https://cmmr.github.io/mieco/reference/linda_plots.md)
  : Plots of LinDA Results
- [`deseq2_plots`](https://cmmr.github.io/mieco/reference/deseq2_plots.md)
  : Plots of DESeq2 Results
- [`limma_voom_plots`](https://cmmr.github.io/mieco/reference/limma_voom_plots.md)
  : Plots of limma and limma-voom Results
- [`edger_plots`](https://cmmr.github.io/mieco/reference/edger_plots.md)
  : Plots of edgeR Results
- [`edger_lrt_plots`](https://cmmr.github.io/mieco/reference/edger_lrt_plots.md)
  : Plots of edgeR Likelihood-Ratio and Exact Test Results
- [`metagenomeseq_plots`](https://cmmr.github.io/mieco/reference/metagenomeseq_plots.md)
  : Plots of metagenomeSeq Results
- [`corncob_plots`](https://cmmr.github.io/mieco/reference/corncob_plots.md)
  : Plots of corncob Results
- [`rademu_plots`](https://cmmr.github.io/mieco/reference/rademu_plots.md)
  : Plots of radEmu Results
- [`maaslin2_plots`](https://cmmr.github.io/mieco/reference/maaslin2_plots.md)
  : Plots of MaAsLin 2 Results
- [`maaslin3_plots`](https://cmmr.github.io/mieco/reference/maaslin3_plots.md)
  : Plots of MaAsLin 3 Results
- [`lefse_plots`](https://cmmr.github.io/mieco/reference/lefse_plots.md)
  : Plots of LEfSe Results
- [`indicator_species_plots`](https://cmmr.github.io/mieco/reference/indicator_species_plots.md)
  : Plots of Indicator Species Analyses
- [`titan_plots`](https://cmmr.github.io/mieco/reference/titan_plots.md)
  : Plots of TITAN Results
- [`da_sensitivity_plots`](https://cmmr.github.io/mieco/reference/da_sensitivity_plots.md)
  : Plots of Differential Abundance Sensitivity Analyses
- [`varpart_plots`](https://cmmr.github.io/mieco/reference/varpart_plots.md)
  : Plot of a Variation Partitioning
- [`forward_select_plots`](https://cmmr.github.io/mieco/reference/forward_select_plots.md)
  : Plots of Forward Selections
- [`varpart_hierarchical_plots`](https://cmmr.github.io/mieco/reference/varpart_hierarchical_plots.md)
  : Plots of a Hierarchical Partitioning
- [`prc_plots`](https://cmmr.github.io/mieco/reference/prc_plots.md) :
  Plot of Principal Response Curves
- [`bioenv_plots`](https://cmmr.github.io/mieco/reference/bioenv_plots.md)
  : Plots of BIO-ENV Results
- [`types_plots`](https://cmmr.github.io/mieco/reference/types_plots.md)
  : Plots of Community Types
- [`source_plots`](https://cmmr.github.io/mieco/reference/source_plots.md)
  : Plots of Source Contributions
- [`rarefaction_curve_plots`](https://cmmr.github.io/mieco/reference/rarefaction_curve_plots.md)
  : Plots of Rarefaction Curves
- [`mantel_correlogram_plots`](https://cmmr.github.io/mieco/reference/mantel_correlogram_plots.md)
  : Plot of a Mantel Correlogram
- [`mantel_regression_plots`](https://cmmr.github.io/mieco/reference/mantel_regression_plots.md)
  : Plot of a Multiple Regression on Distance Matrices
- [`distance_decay_plots`](https://cmmr.github.io/mieco/reference/distance_decay_plots.md)
  : Plot of Distance Decay
- [`phylo_signal_plots`](https://cmmr.github.io/mieco/reference/phylo_signal_plots.md)
  : Plot of Phylogenetic Signal
- [`log_ratio_plots`](https://cmmr.github.io/mieco/reference/log_ratio_plots.md)
  : Plots of Log Ratios
- [`variation_array_plots`](https://cmmr.github.io/mieco/reference/variation_array_plots.md)
  : Plots of a Variation Array
- [`zero_pattern_plots`](https://cmmr.github.io/mieco/reference/zero_pattern_plots.md)
  : Plots of Zero Patterns
- [`is_mieco()`](https://cmmr.github.io/mieco/reference/mieco.md) :
  mieco Results
- [`plot(`*`<mieco>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco.md)
  : Plot a mieco Result
- [`save_plot()`](https://cmmr.github.io/mieco/reference/save_plot.md) :
  Save a Plot as a PDF, PNG or SVG File
- [`as.data.frame(`*`<mieco>`*`)`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  [`result_parts()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)
  : A Result as a Data Frame
- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_dispersion()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_voom()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_log_ratio()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_partition()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_detection()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_groups()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_neutral()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_binomial()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_breadth()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_signature()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_path()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_cv()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_network()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_map()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_prc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_shrinkage()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_volatility()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_diablo()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_variables()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  : mieco's Plots
- [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  : Splitting an Analysis by a Column
- [`mieco_norm`](https://cmmr.github.io/mieco/reference/mieco_norm.md) :
  Record of Normalizations
- [`print(`*`<mieco>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  : Print mieco's Results

### Compositional displays

Plots drawn straight from a count table, ordered and coloured to be
read; not compositional analyses themselves.

- [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
  : Composition Barplot
- [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
  : Abundance Heatmap
- [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
  : Ternary Plot
- [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md) :
  Draw a Phylogenetic or Taxonomic Tree with Values on Its Nodes
- [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  : CoDa-Dendrogram

## Utilities & Helpers

Tools for programmatic access and configuration.

- [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)
  [`match_metric()`](https://cmmr.github.io/mieco/reference/metrics.md)
  : Find and Browse Available Metrics
- [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)
  [`match_norm()`](https://cmmr.github.io/mieco/reference/norms.md) :
  Find and Browse the Normalizations
- [`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md)
  : Colour Gradients for Continuous Scales
- [`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
  : Find and Browse the Wrappers and Their Methods
- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  : Describe mieco's Functions for Other Programs
- [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  : Check a Request Against mieco's Function Descriptions
- [`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md) :
  The mieco Command-Line Program
- [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  : Resolve a Request Against mieco's Function Descriptions
- [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
  : Summarize Data for mieco_check() and mieco_resolve()
- [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md)
  : The References mieco Cites
- [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  : A Methods Paragraph for a Result
- [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
  [`read_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
  : Write and Read Results
- [`mieco_kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md)
  [`kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md) : How
  mieco's Functions Fit Together
- [`mieco_formula`](https://cmmr.github.io/mieco/reference/mieco_formula.md)
  : Model Formulas
- [`mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)
  : Missing Values in Sample Metadata
- [`mieco_clustering`](https://cmmr.github.io/mieco/reference/mieco_clustering.md)
  : Linkage Clustering, and Clusters That Are Equally Far Apart
- [`mieco_key_defaults`](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  [`mieco.key_defaults`](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  [`MIECO_KEY_DEFAULTS`](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)
  : Defaults from What a moxi File Says of Its Samples
- [`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_input_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_match_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_na_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_dependency_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_warning`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_na_dropped`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_sinks_dropped`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_invalid_distances`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_auto`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_keys`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  : Errors and Warnings mieco Raises
- [`mieco_seed`](https://cmmr.github.io/mieco/reference/mieco_seed.md) :
  Seeds and Random Numbers
- [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md) :
  Number of CPU Cores
- [`blas_threads()`](https://cmmr.github.io/mieco/reference/blas_threads.md)
  : Threads of the BLAS Library

## Datasets

Example data provided with the package.

- [`ex_counts`](https://cmmr.github.io/mieco/reference/ex_counts.md) :
  Example counts matrix
- [`ex_tree`](https://cmmr.github.io/mieco/reference/ex_tree.md) :
  Example phylogenetic tree
