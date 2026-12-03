# Package index

## Data Preparation

Get a count table and tree ready for analysis. Normalize or rarefy the
counts, handle zeros, take log ratios, remove contaminants and batch
effects.

- [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md) :
  Normalize a Count Table
- [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  : Library Size Factors
- [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) :
  Rarefy Observation Counts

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
- [`plot(`*`<mieco_decontam>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_decontam.md)
  [`plot(`*`<mieco_decontam_not>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_decontam.md)
  : Plot decontam() results
- [`frequency_plot()`](https://cmmr.github.io/mieco/reference/frequency_plot.md)
  : Plot Feature Frequency against DNA Concentration (decontam)

### Batch correction

Remove batch effects (study, sequencing run, extraction kit) from a
table while keeping the effects of named covariates (MMUPHin, ComBat,
ComBat-seq, ConQuR).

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
- [`plot(`*`<mieco_batch>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_batch.md)
  : Plot a batch correction
- [`list_batch_corrections()`](https://cmmr.github.io/mieco/reference/batch_corrections.md)
  [`match_batch_correction()`](https://cmmr.github.io/mieco/reference/batch_corrections.md)
  : Find and Browse Batch Correction Methods

### Trees

Read a phylogenetic tree and root it.

- [`read_tree()`](https://cmmr.github.io/mieco/reference/read_tree.md) :
  Read a newick formatted phylogenetic tree.
- [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)
  : Root a phylogenetic tree at its midpoint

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
- [`plot(`*`<mieco_hill_extrapolation>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_hill_extrapolation.md)
  : Plot interpolated and extrapolated Hill numbers
- [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
  : Rarefaction Curves
- [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)
  : Species Accumulation Curves
- [`species_pool()`](https://cmmr.github.io/mieco/reference/species_pool.md)
  [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md)
  : Species Pool Estimates
- [`plot(`*`<mieco_species_accumulation>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_species_accumulation.md)
  [`plot(`*`<mieco_species_pool_accumulation>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_species_accumulation.md)
  : Plot species accumulation curves and pool estimates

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
- [`plot(`*`<mieco_beta_partition>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_beta_partition.md)
  [`plot(`*`<mieco_beta_partition_multi>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_beta_partition.md)
  : Plot a partition of beta diversity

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
- [`pcoa_biplot()`](https://cmmr.github.io/mieco/reference/pcoa_biplot.md)
  : PCoA Biplot Scores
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
- [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) : Best
  Subset of Environmental Variables (BIOENV)
- [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) :
  Variation Partitioning
- [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
  : Forward Selection of Explanatory Variables
- [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md)
  : Principal Response Curves (PRC)
- [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
  : Procrustes Rotation of One Ordination onto Another
- [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
  : Procrustes Randomization Test (PROTEST)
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
  [`print(`*`<mieco_splsda_tune>`*`)`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  [`plot(`*`<mieco_splsda_tune>`*`)`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  : Choose sPLS-DA's Number of Features and Components by
  Cross-Validation
- [`predict(`*`<mieco_splsda>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco_splsda.md)
  : Predict the Groups of New Samples from an sPLS-DA

### Multi-omics integration

Several tables measured on the same samples (a microbiome, a metabolome,
a host transcriptome), analysed together. DIABLO’s components separate
known groups and agree across tables; validate them by cross-validation
with diablo_tune().

- [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) :
  DIABLO: Multi-Block Sparse PLS Discriminant Analysis
- [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  [`print(`*`<mieco_diablo_tune>`*`)`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  [`plot(`*`<mieco_diablo_tune>`*`)`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  : Choose DIABLO's Numbers of Features and Components by
  Cross-Validation
- [`predict(`*`<mieco_diablo>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco_diablo.md)
  : Predict the Groups of New Samples from a DIABLO Model
- [`print(`*`<mieco_diablo>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_diablo.md)
  [`as.data.frame(`*`<mieco_diablo>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_diablo.md)
  [`plot(`*`<mieco_diablo>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_diablo.md)
  : Plot a DIABLO Model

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
- [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  [`match_alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  : Find and Browse Alpha Diversity Tests
- [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
  : The Same Table from Any Alpha Diversity Test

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
- [`plot(`*`<mieco_power>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_power.md)
  : Plot a Power Curve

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
- [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md) :
  Multivariable Association with Linear Models (MaAsLin 2)
- [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) :
  Multivariable Association with Linear Models (MaAsLin 3)
- [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) : LEfSe:
  LDA Effect Size Biomarker Discovery
- [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
  : Indicator Species Analysis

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

Correlations between features’ absolute abundances, estimated from
relative abundances (a dist over the features) or after removing the
samples’ sequencing biases (SECOM), sparse networks of conditional
dependence (SPIEC-EASI), the pairs above a cutoff, the networks they
make (with Zi-Pi roles), their robustness and vulnerability, and
cohesion. feature_assoc() runs any association measure by name.

- [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) :
  SparCC Correlation
- [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  : SPIEC-EASI Networks
- [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  : SECOM: Bias-Corrected Correlations
- [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
  : Associations Between Features
- [`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md)
  [`match_feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assocs.md)
  : Find and Browse Association Measures
- [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  : Strongly Associated Pairs of Features
- [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  : Association Network
- [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md)
  : Compare Two Association Networks
- [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  : Differential Associations
- [`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md)
  : Network robustness
- [`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md)
  : Network vulnerability
- [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
  : Cohesion

### Between tables

Correlations between the features of one table (taxa) and the variables
of another measured on the same samples (environmental factors,
metabolites), with adjusted p-values and a starred heatmap.

- [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  : Associations Between Two Tables
- [`plot(`*`<mieco_cross_assoc>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_cross_assoc.md)
  : Plot Associations Between Two Tables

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
- [`plot(`*`<mieco_neutral_model>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_neutral_model.md)
  : Plot a Neutral Community Model Fit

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
  [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
  [`plot(`*`<mieco_mpd_ses>`*`)`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
  [`plot(`*`<mieco_mntd_ses>`*`)`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
  : Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD)

### Stegen’s framework

Which process (selection, dispersal or drift) most shaped the difference
between each pair of samples, from phylogenetic turnover against
shuffled taxa (beta NTI) and Bray-Curtis against null communities (RC
bray).

- [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
  [`plot(`*`<mieco_assembly>`*`)`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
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

### Niche breadth

How evenly each taxon spreads over samples or habitats (Levins’ niche
breadth and relatives), habitat generalists and specialists against null
tables, and each sample’s community-level breadth.

- [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  [`niche_breadth_community()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  : Niche Breadth, and Generalists and Specialists
- [`plot(`*`<mieco_niche_breadth>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_niche_breadth.md)
  [`plot(`*`<mieco_niche_breadth_test>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_niche_breadth.md)
  : Plot Niche Breadth

### Nestedness

Whether poorer samples hold subsets of richer samples’ features (NODF
and weighted NODF), and whether more than in null tables. See also
Baselga’s partition of beta diversity, beta_partition().

- [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md)
  [`weighted_nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) :
  Nestedness: NODF and WNODF
- [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md) :
  Nestedness Against Null Models
- [`plot(`*`<mieco_nodf>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_nodf.md)
  : Plot a Nestedness Result

### Shared and core features

Which features most samples, or each group of samples, have in common.

- [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
  : Core Features (the Core Microbiome)
- [`plot(`*`<mieco_core_features>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_core_features.md)
  : Plot core features
- [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  : Shared Features of Groups (Venn and UpSet)
- [`plot(`*`<mieco_shared_features>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_shared_features.md)
  : Plot shared features

### Spatial structure

Spatial structure among samples from their positions (coordinates,
geographic distances or spatial weights). Moran’s I tests whether a
variable is more alike at nearby sites; Moran’s eigenvector maps turn
positions into spatial variables for constrained ordination and
variation partitioning.

- [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) :
  Moran's I Test of Spatial Autocorrelation
- [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) :
  Distance-Based Moran's Eigenvector Maps
- [`plot(`*`<mieco_dbmem>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_dbmem.md)
  : Plot Moran's eigenvector maps

### Source tracking

What share of each sink sample’s community came from each of several
source environments, and from an unknown source.

- [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
  : Microbial source tracking (SourceTracker)

## Longitudinal

Repeated measures of the same subjects over time (q2-longitudinal). One
number per subject (its mean, slope, area under the curve or change from
baseline), for an ordinary test of the subjects. Each subject’s change
from one time point to the next or from a baseline, a control chart of a
variable over time, distances between subjects in how their features
vary together (NMIT, then tested with permanova()), and the features
that change most predictably over time (feature volatility, with
random_forest()).

- [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
  : First Differences Within Subjects
- [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
  : First Distances Within Subjects
- [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
  : Volatility of a Variable Over Time
- [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) :
  Nonparametric Microbial Interdependence Test (NMIT) Distances
- [`plot(`*`<mieco_first_differences>`*`)`](https://cmmr.github.io/mieco/reference/plot_longitudinal.md)
  [`plot(`*`<mieco_first_distances>`*`)`](https://cmmr.github.io/mieco/reference/plot_longitudinal.md)
  [`plot(`*`<mieco_volatility>`*`)`](https://cmmr.github.io/mieco/reference/plot_longitudinal.md)
  : Plot Longitudinal Results
- [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  : Feature Volatility
- [`plot(`*`<mieco_feature_volatility>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_feature_volatility.md)
  : Plot a Feature Volatility Result
- [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md)
  : One Number per Subject

## Prediction

Predict each sample’s class or a number from its features with a random
forest (q2-sample-classifier’s workflow on scikit-learn’s trees), with
cross-validated and out-of-bag accuracy, ROC curves and feature
importances; or with a compositional lasso (penalized log-contrast
regression, zeroSum’s and coda4microbiome’s), which picks out the
features whose log ratio predicts the outcome.

- [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  : Random forests
- [`predict(`*`<mieco_random_forest>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco_random_forest.md)
  : Predict with a random forest
- [`plot(`*`<mieco_random_forest>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_random_forest.md)
  : Plot a random forest
- [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  : Compositional lasso: penalized log-contrast regression
- [`predict(`*`<mieco_coda_lasso>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco_coda_lasso.md)
  [`predict(`*`<mieco_coda_lasso_pairwise>`*`)`](https://cmmr.github.io/mieco/reference/predict.mieco_coda_lasso.md)
  : Predictions from a compositional lasso
- [`plot(`*`<mieco_coda_lasso>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_coda_lasso.md)
  [`plot(`*`<mieco_coda_lasso_pairwise>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_coda_lasso.md)
  : Plot a compositional lasso

## Plotting and Printing

plot() and print() methods for mieco’s results. They show what a result
already holds, with titles, labels and legends taken from its
attributes; plots use base graphics, and printing shows a preview rather
than every value.

- [`plot(`*`<mieco_ord>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ord.md)
  : Plot an ordination
- [`plot(`*`<mieco_dist>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_dist.md)
  : Plot a distance matrix
- [`plot(`*`<mieco_network>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_network.md)
  [`plot(`*`<mieco_network_compare>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_network.md)
  [`plot(`*`<mieco_network_diff>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_network.md)
  : Plot an association network
- [`plot(`*`<mieco_network_robustness>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_network_robustness.md)
  [`plot(`*`<mieco_network_vulnerability>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_network_robustness.md)
  : Plot network robustness or vulnerability
- [`plot(`*`<mieco_cohesion>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_cohesion.md)
  : Plot cohesion
- [`plot(`*`<mieco_envfit>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_envfit.md)
  : Plot fitted variables
- [`plot(`*`<mieco_mirkat>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  [`plot(`*`<mieco_nodf_test>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  [`plot(`*`<mieco_test>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  [`plot(`*`<mieco_mrpp>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  [`plot(`*`<mieco_permdisp>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  [`plot(`*`<mieco_procrustes_test>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_test.md)
  : Plot a permutation test
- [`plot(`*`<mieco_alpha_wilcoxon>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_alpha_test.md)
  [`plot(`*`<mieco_alpha_ttest>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_alpha_test.md)
  [`plot(`*`<mieco_alpha_kruskal>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_alpha_test.md)
  [`plot(`*`<mieco_alpha_lm>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_alpha_test.md)
  [`plot(`*`<mieco_alpha_cor>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_alpha_test.md)
  : Plot an Alpha Diversity Test
- [`plot(`*`<mieco_simper>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_simper.md)
  : Plot a SIMPER result
- [`plot(`*`<mieco_dirmult_ttest>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_dirmult_ttest.md)
  : Plot a Dirichlet-multinomial t-test
- [`plot(`*`<mieco_dirmult_lm>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_dirmult_lm.md)
  : Plot a Dirichlet-multinomial Linear Model
- [`plot(`*`<mieco_ancom>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancom.md)
  : Plot an ANCOM result
- [`plot(`*`<mieco_ancombc>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancombc.md)
  [`plot(`*`<mieco_ancombc_pairwise>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancombc.md)
  [`plot(`*`<mieco_ancombc_dunnett>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancombc.md)
  [`plot(`*`<mieco_ancombc_global>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancombc.md)
  [`plot(`*`<mieco_ancombc_trend>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_ancombc.md)
  : Plot an ANCOM-BC result
- [`plot(`*`<mieco_fastancom>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_fastancom.md)
  : Plot a fastANCOM Result
- [`plot(`*`<mieco_da_ttest>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_da_ttest.md)
  [`plot(`*`<mieco_da_wilcoxon>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_da_ttest.md)
  [`plot(`*`<mieco_da_lm>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_da_ttest.md)
  : Plot a Per-feature Test Result
- [`plot(`*`<mieco_linda>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_linda.md)
  : Plot a LinDA Result
- [`plot(`*`<mieco_deseq2>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_deseq2.md)
  : Plot a DESeq2 Result
- [`plot(`*`<mieco_limma_voom>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_limma_voom.md)
  [`plot(`*`<mieco_limma>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_limma_voom.md)
  : Plot a limma or limma-voom Result
- [`plot(`*`<mieco_edger>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_edger.md)
  : Plot an edgeR Result
- [`plot(`*`<mieco_edger_lrt>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_edger_lrt.md)
  [`plot(`*`<mieco_edger_exact>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_edger_lrt.md)
  : Plot an edgeR Likelihood-Ratio or Exact Test Result
- [`plot(`*`<mieco_metagenomeseq>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_metagenomeseq.md)
  [`plot(`*`<mieco_metagenomeseq_zig>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_metagenomeseq.md)
  : Plot a metagenomeSeq Result
- [`plot(`*`<mieco_maaslin2>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_maaslin2.md)
  : Plot a MaAsLin 2 Result
- [`plot(`*`<mieco_maaslin3>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_maaslin3.md)
  : Plot a MaAsLin 3 Result
- [`plot(`*`<mieco_lefse>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_lefse.md)
  : Plot a LEfSe result
- [`plot(`*`<mieco_indicator_species>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_indicator_species.md)
  : Plot an Indicator Species Analysis
- [`plot(`*`<mieco_da_sensitivity>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_da_sensitivity.md)
  : Plot a Differential Abundance Sensitivity Analysis
- [`plot(`*`<mieco_varpart>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_varpart.md)
  : Plot a variation partitioning
- [`plot(`*`<mieco_forward_select>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_forward_select.md)
  : Plot a forward selection
- [`plot(`*`<mieco_prc>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_prc.md)
  : Plot principal response curves
- [`plot(`*`<mieco_bioenv>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_bioenv.md)
  : Plot a BIO-ENV result
- [`plot(`*`<mieco_types>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_types.md)
  : Plot community types
- [`plot(`*`<mieco_source>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_source.md)
  : Plot source contributions
- [`plot(`*`<mieco_rarefaction_curve>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_rarefaction_curve.md)
  : Plot rarefaction curves
- [`plot(`*`<mieco_mantel_correlogram>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_mantel_correlogram.md)
  : Plot a Mantel correlogram
- [`plot(`*`<mieco_mantel_regression>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_mantel_regression.md)
  : Plot a multiple regression on distance matrices
- [`plot(`*`<mieco_log_ratio>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_log_ratio.md)
  : Plot Log Ratios
- [`plot(`*`<mieco_variation_array>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_variation_array.md)
  : Plot a variation array
- [`plot(`*`<mieco_zero_pattern>`*`)`](https://cmmr.github.io/mieco/reference/plot.mieco_zero_pattern.md)
  : Plot zero patterns
- [`mieco_display`](https://cmmr.github.io/mieco/reference/mieco_display.md)
  : Titles of results
- [`print(`*`<mieco_batch>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_types>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_dbmem>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_hill_standardize>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_ord>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_dist>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  [`print(`*`<mieco_source>`*`)`](https://cmmr.github.io/mieco/reference/print_mieco.md)
  : Print mieco's results

### Compositional displays

Plots drawn straight from a count table, ordered and coloured to be
read; not compositional analyses themselves.

- [`composition_plot()`](https://cmmr.github.io/mieco/reference/composition_plot.md)
  : Composition Barplot
- [`abundance_plot()`](https://cmmr.github.io/mieco/reference/abundance_plot.md)
  : Abundance Heatmap
- [`ternary_plot()`](https://cmmr.github.io/mieco/reference/ternary_plot.md)
  : Ternary Plot
- [`tree_plot()`](https://cmmr.github.io/mieco/reference/tree_plot.md) :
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
- [`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
  : Find and Browse the Wrappers and Their Methods
- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  : Describe mieco's Functions for Other Programs
- [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  : Check a Request Against mieco's Function Descriptions
- [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md)
  : The References mieco Cites
- [`mieco_kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md)
  [`kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md) : How
  mieco's Functions Fit Together
- [`mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)
  : Missing Values in Sample Metadata
- [`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_input_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_match_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_na_error`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_warning`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  [`mieco_na_dropped`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)
  : Errors and Warnings mieco Raises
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
