# Analysis workflows for specialized microbiome study designs (2019-2026), after the count table exists

Scope: chains of statistical steps used downstream of a sample-by-feature table, for designs (a)-(h), with
reference methods, 3-5 example studies per design where found, dominant tools, and a mapping to mieco
exports (checked against `NAMESPACE` on 2026-12-03). "MISSING" marks steps mieco does not export.
Citation note: links marked (verified) were opened or returned by a search/API in this session; plain
DOI links are standard references whose bibliographic details are well established but whose full text
was not re-read here.

## (a) Longitudinal / time-series / intervention studies

### Takeaway
The canonical chain is: per-sample alpha and beta metrics, then within-subject change measures (paired or
first differences, first distances, volatility), then mixed models with a subject random effect for alpha
and for per-feature DA (MaAsLin2/3, LMM on CLR), then subject-aware ordination (CTF/Gemelli) or
trajectory/interdependence methods. Reviews agree the field has no settled single pipeline and that the
choice depends on whether the cohort has a natural time origin (birth, intervention) or not.

### Cited Findings
Reference methods and tutorials
- q2-longitudinal (Bokulich et al. 2018, mSystems) bundles linear mixed-effects models, paired differences
  and paired distances, first differencing/first distances, and volatility analysis; the feature-volatility
  action uses random-forest regressors to find features that predict time — [q2-longitudinal (DOAJ record)](https://doaj.org/article/ee7d3799c398446a9fb2f04d6677ff32); [bioRxiv full text](https://www.biorxiv.org/content/10.1101/223974.full.pdf) (verified)
- Paired distances are framed as the way to measure the impact of a disturbance or intervention on community
  structure; first distances on a distance matrix measure how much each individual changes between
  successive time points — [q2-longitudinal preprint](https://www.biorxiv.org/content/early/2017/11/22/223974); [QIIME 2 forum](https://forum.qiime2.org/t/volatility-stability-analysis-related-statistics/2210) (verified)
- The QIIME 2 forum notes the volatility visualizer has no built-in test of whether one group varies more
  over time, and recommends LME as the companion test — [QIIME 2 forum](https://forum.qiime2.org/t/volatility-stability-analysis-related-statistics/2210) (verified)
- The official QIIME 2 worked example of an intervention study (cancer-microbiome-intervention tutorial) has
  a dedicated longitudinal chapter after the diversity and DA chapters — [QIIME 2 tutorial, longitudinal](https://docs.qiime2.org/jupyterbooks/cancer-microbiome-intervention-tutorial/030-tutorial-downstream/080-longitudinal.html) (verified exists)
- Compositional tensor factorization (CTF; Python package Gemelli, also a QIIME 2 plugin): data are
  CLR-transformed, arranged as a subject x feature x time tensor, and factored into subject (U), feature
  (V) and time (W) loadings; applied to the ECAM and DIABIMMUNE infant cohorts to find birth-mode
  signatures, with antibiotics and feeding mode checked as confounders — [Martino et al. 2021, Nat Biotechnol (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7878194); [DOI](https://doi.org/10.1038/s41587-020-0660-7) (verified)
- coda4microbiome (Calle et al. 2023) handles longitudinal data by summarizing each subject's pairwise
  log-ratio trajectory by its area under the curve, then running penalized regression on those summaries;
  the signature is a weighted balance of two taxon groups; illustrated on ECAM — [BMC Bioinformatics 24:82](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-023-05205-3); [PMC9990256](https://pmc.ncbi.nlm.nih.gov/articles/PMC9990256) (verified)
- MaAsLin2 fits per-feature (generalized) linear mixed models with random effects (e.g. subject) and was
  showcased on the longitudinal HMP2/IBDMDB data — [Mallick et al. 2021, PLoS Comput Biol](https://doi.org/10.1371/journal.pcbi.1009442)
- MaAsLin 3 (refined generalized multivariable linear models for meta-omic association) is published in
  Nature Methods (2026) after a 2024 preprint — [Nickols et al., Nat Methods](https://doi.org/10.1038/s41592-025-02923-9); [bioRxiv 2024](https://doi.org/10.1101/2024.12.13.628459) (verified)
- Review (Kodikara, Ellul, Lê Cao 2022) organizes longitudinal analysis into three objectives:
  differential abundance over time, clustering of taxa with similar temporal profiles, and network /
  interaction modelling; it stresses compositionality + sparsity + overdispersion + within-subject
  correlation, uneven visit spacing and attrition, and concludes the methods are at an early stage — [Brief Bioinform 2022, PMC9294433](https://pmc.ncbi.nlm.nih.gov/articles/PMC9294433) (verified)
- Review (Lyu et al. 2023, Genes) describes a generic three-stage chain: (1) preprocess (normalize: CLR,
  ALDEx2, TSS/CSS/TMM, rarefaction; select variables, e.g. LASSO; reduce dimension, PCoA/sPCA; interpolate
  irregular times with loess/splines), (2) fit a model (LMM and zero-inflated mixed models ZIBR, NBZIMM,
  FZINBMM; ARIMA; state-space; generalized Lotka-Volterra e.g. MDSINE), (3) downstream analyses
  (DA over time: splinectomeR, metaDprof, block bootstrap; time-series clustering; dynamic Bayesian /
  Granger networks; LSTM classifiers). Birth cohorts suit trajectory methods; adult cohorts with varied
  treatments suit mixed models — [Lyu et al. 2023, PMC11154524](https://pmc.ncbi.nlm.nih.gov/articles/PMC11154524/) (verified)

Example study chains
- iHMP/IBDMDB (Lloyd-Price et al. 2019, Nature; 132 subjects, 1 year, 2,965 specimens): PCoA (Bray-Curtis)
  and t-SNE ordination -> PERMANOVA and Mantel to partition inter- vs intra-individual variance across
  omics -> dysbiosis score = median Bray-Curtis distance of a sample to non-IBD samples, threshold defines
  dysbiotic samples -> within-subject Bray-Curtis vs time-lag fitted with a power law, "shifts" defined as
  large successive dissimilarities -> per-feature DA (FDR) -> Spearman correlations on residuals of
  mixed-effects models with subject random effects (HAllA) to build cross-omics networks — [PMC6650278 (Europe PMC full text)](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6650278/fullTextXML); [DOI](https://doi.org/10.1038/s41586-019-1237-9) (verified)
- Fermented-food vs high-fiber diet RCT (Wastyk et al. 2021, Cell): 17-week randomized prospective design,
  n = 18 per arm, microbiome and host -omics combined with extensive immune profiling over time — [DOI 10.1016/j.cell.2021.06.019 (Europe PMC record, PMC9020749)](https://doi.org/10.1016/j.cell.2021.06.019) (verified abstract only)
- ECAM / DIABIMMUNE infant cohorts as re-analysed by CTF: CLR -> tensor factorization -> subject loadings
  tested for birth mode -> feature loadings ranked -> log-ratio of top vs bottom ranked features plotted
  over time — [Martino et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7878194) (verified for CTF + birth mode; the log-ratio follow-up step is standard Gemelli practice, see Gaps)
- ECAM again in coda4microbiome: pairwise log-ratio trajectories -> AUC summaries -> penalized regression
  -> balance signature — [Calle et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9990256) (verified)

### Inferences
- Order in practice: (1) alpha/beta per sample; (2) change scores (paired/first differences, first
  distances, volatility) for display and per-subject summaries; (3) inferential mixed models (alpha_lm,
  da_lm/maaslin2/maaslin3 with `(1|subject)`), with PERMANOVA restricted by subject strata for beta;
  (4) subject-aware ordination (CTF) or trajectory/interdependence tests; (5) optional prediction of time
  or group from features (feature-volatility RF).
- mieco coverage: `volatility`, `feature_volatility`, `first_differences` (with `baseline` = paired
  differences from baseline), `first_distances`, `nmit`, `subject_summary`, `principal_response_curves`
  (+ `plot_prc`), `alpha_lm`, `da_lm` (lme4-style random terms, e.g. `(day | mouse)`), `maaslin2`,
  `maaslin3`, `dirmult_lm`, `permanova` (strata), `procrustes`.
- MISSING in mieco: CTF/Gemelli (`ctf` is planned); a dysbiosis score (median distance to a reference group;
  trivially derivable from `beta_div` but no helper); spline trajectory tests (splinectomeR / metaSplines);
  zero-inflated mixed models (ZIBR, NBZIMM, FZINBMM); coda4microbiome's longitudinal AUC-of-log-ratio mode
  (check whether `coda_lasso_pairwise` could accept per-subject AUC summaries); gLV/MDSINE dynamics;
  time-lag (distance vs lag) decay fitting; CST/enterotype transition (Markov) matrices.

### Gaps
- I could not open the Wastyk 2021 statistical-methods section (Europe PMC full text returned HTTP 500), so
  its exact step chain (which mixed models, which DA test) is not verified here.
- No 2023-2026 empirical paper explicitly running the full q2-longitudinal chain was retrieved by search.
- NMIT (Zhang et al. 2017) and principal response curves (van den Brink & ter Braak 1999) were not
  re-verified this session; cite from the mieco Rd files.

## (b) Multi-cohort meta-analysis and batch-effect correction

### Takeaway
Two dominant patterns: (1) "analyse per study, then pool" (blocked/stratified tests, random-effects
meta-analysis of per-study effects, MMUPHin_MetaDA) and (2) "correct then pool" (ComBat-family, ConQuR,
MMUPHin_Correct, percentile normalization), followed by cross-study ML validation (study-to-study transfer
and leave-one-study-out, LOSO). Recent work says correction is often optional for DA if study is modelled
as a random effect or block, but matters for pooled ordination and ML.

### Cited Findings
Reference methods
- MMUPHin (Ma et al. 2022, Genome Biol): batch/study correction adapted from ComBat for zero-inflated
  profiles (MMUPHin_Correct) and meta-analysed DA (MMUPHin_MetaDA); showcased on ten 16S IBD studies — [Genome Biol](https://link.springer.com/doi/10.1186/s13059-022-02753-4); [PMC9531436](https://pmc.ncbi.nlm.nih.gov/articles/PMC9531436) (verified)
- The MMUPHin Bioconductor vignette walks through five CRC metagenome studies (from Thomas et al. 2019), with
  CRC status as covariate, and says batch correction is standard but not necessary for the analysis shown — [MMUPHin vignette](https://bioconductor.org/packages/release/bioc/vignettes/MMUPHin/inst/doc/MMUPHin.html) (verified via search summary)
- The OMA book (Bioconductor microbiome data science) has an appendix running an MMUPHin meta-analysis on
  five public cancer microbiome datasets — [OMA appendix B](https://microbiome.github.io/OMA/docs/devel/pages/mmuphin_meta_analysis.html) (verified)
- ConQuR (Ling et al. 2022, Nat Commun 13:5418): two-part model, logistic for presence and quantile
  regression for the count percentiles given presence; taxon-by-taxon, sample-by-sample correction toward a
  chosen reference batch; corrects higher-order batch effects beyond mean and variance — [PMC9477887](https://pmc.ncbi.nlm.nih.gov/articles/PMC9477887) (verified)
- Batch-effect review and PLSDA-batch from the Lê Cao lab — [Wang & Lê Cao 2020, Brief Bioinform](https://doi.org/10.1093/bib/bbz105); [PLSDA-batch, Brief Bioinform 2023](https://doi.org/10.1093/bib/bbac622) (verified)
- Percentile normalization (convert case abundances to percentiles of within-study controls, then pool) — [Gibbons et al. 2018, PLoS Comput Biol](https://doi.org/10.1371/journal.pcbi.1006102)

Example study chains
- CRC meta-analysis (Wirbel et al. 2019, Nat Med; 8 studies, N = 768): mOTUs profiles -> filter species
  below 1e-3 max relative abundance in fewer than 3 studies -> confounder check (variance explained by CRC
  vs each confounder, on ranks) -> per-species blocked Wilcoxon test with study as block (R `coin`), FDR ->
  generalized fold change (mean difference over quantiles 0.1-0.9 of log abundances) -> log-ratio-based
  check against compositional artefacts -> LASSO logistic regression (log + pseudocount, z-score),
  10x repeated 10-fold CV, study-to-study transfer with frozen normalization, and LOSO; all in SIAMCAT — [Europe PMC full text PMC7984229](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7984229/fullTextXML); [DOI](https://doi.org/10.1038/s41591-019-0406-6) (verified)
- Companion CRC meta-analysis (Thomas et al. 2019, Nat Med): pooled cohorts, random-forest classifiers
  validated cross-cohort and leave-one-dataset-out — [DOI](https://doi.org/10.1038/s41591-019-0405-7)
- Parkinson's disease 16S re-analysis (Romano et al. 2021, npj Parkinson's Dis; 10 datasets): same
  standardized workflow run per study, then random-effects meta-analysis to pool estimates — [npj PD](https://link.springer.com/10.1038/s41531-021-00156-z) (verified via search summary; batch-correction details not confirmed)
- PD ML meta-analysis (Nat Commun 2025; 4,489 samples): within-study models did not generalize (average
  cross-study AUC 61%); training on multiple datasets improved LOSO AUC to 68% — [PubMed 40335465](https://pubmed.ncbi.nlm.nih.gov/40335465/); [IDEAS record](https://ideas.repec.org/a/nat/natcom/v16y2025i1d10.1038_s41467-025-56829-3.html) (verified via search summary)
- SIAMCAT meta-analysis (Wirbel et al. 2021, Genome Biol; 10,803 fecal metagenomes): naive cross-study
  transfer lost accuracy and disease specificity, fixed by training-set augmentation with control samples
  from other studies; includes confounder exploration (e.g. country) — [Genome Biol](https://link.springer.com/doi/10.1186/s13059-021-02306-1) (verified)
- A TU Delft thesis on CRC shotgun data found batch effects present and some correction tools reduced while
  others strengthened them — [TU Delft repository](https://repository.tudelft.nl/record/uuid:70cb5a26-93e4-4d1c-9b0f-d625f4fa875e) (verified via search summary; grey literature)

### Inferences
- Canonical order: harmonize taxonomy/features across studies -> prevalence filter across studies ->
  quantify study vs disease variance (PERMANOVA with study term, `varpart`) -> either (i) per-study DA +
  pooling, or (ii) batch correction then pooled DA/ordination -> cross-study ML (LOSO).
- mieco coverage: `combat`, `combat_seq`, `conqur` (+ `conqur_tune`), `mmuphin`, `batch_correct`
  (dispatcher), `permanova`/`varpart` for the study-variance check, `random_forest`/`coda_lasso` with
  `folds = study` for LOSO-style validation, `maaslin2`/`maaslin3`/`da_lm` with `(1|study)`.
- MISSING in mieco: blocked (stratified) Wilcoxon / van Elteren (`da_wilcoxon` has no strata/block
  argument); generalized fold change; percentile normalization; PLSDA-batch; generic random-effects pooling
  of per-study effect sizes (metafor-style) outside MMUPHin; L1-logistic (LASSO) classifier on CLR/log
  features as used by SIAMCAT (coda_lasso is log-ratio constrained, not the same); SIAMCAT-style
  training-set augmentation.

### Gaps
- The Romano 2021 methods (whether ComBat/MMUPHin were used) could not be opened (Europe PMC timed out).
- No source quantified how often published meta-analyses use correction vs per-study pooling.

## (c) Multi-omics integration (microbiome + metabolome / host transcriptome / clinical)

### Takeaway
Typical chain: per-omic preprocessing (CLR or log for taxa; log/autoscale for metabolites) -> per-omic
univariate/DA analysis -> global concordance (Mantel, Procrustes, co-inertia) -> pairwise feature
association screens (HAllA, Spearman on mixed-model residuals, MMvec) -> supervised multi-block
integration with feature selection (DIABLO/sPLS-DA, tuned by CV) -> networks / circos plots of selected
features -> optional mediation or prediction. DIABLO is the most commonly named supervised tool in recent
small-to-medium clinical studies.

### Cited Findings
Reference methods
- DIABLO: multi-block sparse PLS-DA for supervised integration with variable selection — [Singh et al. 2019, Bioinformatics](https://doi.org/10.1093/bioinformatics/bty1054)
- HAllA (Ghazi et al. 2022): high-sensitivity block-wise association discovery in paired multi-omic data — [Bioinformatics, DOI 10.1093/bioinformatics/btac232](https://doi.org/10.1093/bioinformatics/btac232) (verified)
- MMvec: neural-network co-occurrence model of microbe-metabolite interactions — [Morton et al. 2019, Nat Methods](https://doi.org/10.1038/s41592-019-0616-3) (verified)
- MintTea (2024, Nat Commun): newer intermediate-integration method for multi-omic microbiome modules — [Nat Commun 2024](https://link.springer.com/10.1038/s41467-024-46888-3) (verified via search)
- Review of statistical/computational integration of microbiome, host genomics and metabolomics — [eLife 88956](https://elifesciences.org/articles/88956) (verified exists)

Example study chains (DIABLO-centred, 2020-2024, from Europe PMC abstracts, verified)
- Early-onset CRC (Jayakrishnan et al. 2024, npj Precis Oncol): tumour 16S + untargeted plasma
  metabolomics -> DIABLO supervised classifier -> circular correlation (circos) -> differential association
  network — [DOI 10.1038/s41698-024-00647-1](https://doi.org/10.1038/s41698-024-00647-1)
- Alzheimer's / aMCI (Qiu et al. 2024, Alzheimers Res Ther): subgingival 16S + LC-MS/MS crevicular
  metabolomics -> DIABLO -> diagnostic accuracy — [DOI 10.1186/s13195-024-01402-1](https://doi.org/10.1186/s13195-024-01402-1)
- Childhood obesity (Rafiq et al. 2023, Heliyon): infant 16S ASVs + serum metabolome -> DIABLO
  discriminant features -> logistic regression against anthropometric outcomes — [DOI 10.1016/j.heliyon.2023.e16651](https://doi.org/10.1016/j.heliyon.2023.e16651)
- Periodontal inflammation (Lee et al. 2021, Front Immunol): lipid-mediator metabololipidomics + qRT-PCR +
  16S -> DIABLO and sPLS correlation — [DOI 10.3389/fimmu.2021.691216](https://doi.org/10.3389/fimmu.2021.691216)
- Hepatitis B vaccine response (Shannon et al. 2020, Front Immunol): cellular, epigenomic, transcriptomic,
  proteomic and fecal microbiome blocks -> DIABLO -> correlation with antibody titres — [DOI 10.3389/fimmu.2020.578801](https://doi.org/10.3389/fimmu.2020.578801)
- iHMP IBD (Lloyd-Price 2019): integration via residualized (mixed-model) Spearman/HAllA association
  networks rather than a joint latent model; partial Spearman between 16S OTUs and host transcripts
  conditioned on disease, BMI, age, sex — [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6650278/fullTextXML) (verified)
- Environmental example of global concordance: drinking-water study used SourceTracker, then Mantel,
  Procrustes and variance partitioning — [Han et al. 2020, Water Res, DOI 10.1016/j.watres.2020.115469](https://doi.org/10.1016/j.watres.2020.115469) (verified abstract)

### Inferences
- mieco coverage: `diablo`/`diablo_tune` (+ `plot_diablo`, `plot_circos`, `plot_loadings`),
  `splsda`/`splsda_tune`, `plsda`, `oplsda`, `cross_assoc` (HAllA-like), `procrustes`/`procrustes_test`,
  `mantel`/`mantel_partial`, `mirkat` (kernel test of microbiome vs outcome), `rpca`, `assoc_network*`,
  `varpart`, `envfit`, `bioenv`.
- MISSING in mieco: no exported co-inertia analysis (only mentioned in `diablo.r` docs; the brief listed
  "coinertia-like" methods but `NAMESPACE` has none); MMvec; MintTea; MOFA-style unsupervised factor
  models; regularized CCA / unsupervised sPLS (mixOmics `rcc`/`spls`) as distinct functions; mediation
  analysis (microbe -> metabolite -> outcome); residualize-on-mixed-model-then-correlate helper as used in
  iHMP.

### Gaps
- No systematic count found of DIABLO vs HAllA vs MMvec usage frequency; the Europe PMC sample above is
  ranked by citations, not representative.

## (d) Compositional data analysis (CoDA): log-ratios, balances, selbal / coda-lasso biomarkers

### Takeaway
CoDA workflows chain: zero handling (multiplicative / count-zero-multiplicative / GBM / Bayesian-
multiplicative replacement, or structural-zero detection) -> CLR/ILR/ALR/PhILR transform -> Aitchison or
robust Aitchison distance (PCA/RPCA biplots) -> proportionality (rho) instead of correlation for networks
-> DA on log-ratios (ALDEx2, ANCOM/ANCOM-BC) -> signature selection as balances (selbal, coda-lasso,
clr-lasso, coda4microbiome) -> validation of the signature by CV/AUC.

### Cited Findings
- selbal: forward selection of a balance (log-ratio of geometric means of two taxon groups) as a
  biomarker — [Rivera-Pinto et al. 2018, mSystems](https://doi.org/10.1128/msystems.00053-18) (verified)
- Comparison of selbal, clr-lasso and coda-lasso (penalized regression for compositional data) — [Susin et al. 2020, NAR Genom Bioinform, DOI 10.1093/nargab/lqaa029](https://doi.org/10.1093/nargab/lqaa029) (verified via Europe PMC)
- coda4microbiome: penalized regression on the all-pairs log-ratio model; signature expressed as a weighted
  balance; cross-sectional (Crohn's) and longitudinal (ECAM) modes; CRAN package — [BMC Bioinformatics 2023](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-023-05205-3) (verified)
- Reference frames (log-ratios against a reference) reduce false positives without measuring total load
  and allow reanalysis of relative-abundance data — [Morton et al. 2019, Nat Commun, DOI 10.1038/s41467-019-10656-5](https://doi.org/10.1038/s41467-019-10656-5) (verified)
- CoDA primer for microbiome data — [Gloor et al. 2017, Front Microbiol](https://doi.org/10.3389/fmicb.2017.02224)
- Proportionality (propr; rho) — [Quinn et al. 2017, Sci Rep](https://doi.org/10.1038/s41598-017-16520-0)
- Robust Aitchison PCA (DEICODE), the basis for RPCA — [Martino et al. 2019, mSystems](https://doi.org/10.1128/mSystems.00016-19)
- PhILR phylogenetic ILR — [Silverman et al. 2017, eLife](https://doi.org/10.7554/eLife.21887)
- Zero replacement (zCompositions: multiplicative, CZM, GBM, BL) — [Palarea-Albaladejo & Martín-Fernández 2015](https://doi.org/10.1016/j.chemolab.2015.02.019)

Example study chains (verified abstracts, Europe PMC)
- Celiac disease on gluten-free diet (Palmieri et al. 2022, Nutrients): QIIME2 -> coda-lasso, clr-lasso and
  selbal signatures -> PICRUSt2 functional inference -> ALDEx2 -> dissimilarity-overlap analysis ->
  dysbiosis detection tests; alpha diversity restored but composition differs — [DOI 10.3390/nu14122452](https://doi.org/10.3390/nu14122452)
- ICU mortality (Salameh et al. 2023, Gut Pathog): rectal-swab 16S -> selbal balance -> 28-day mortality
  hazard ratios with adjustment — [DOI 10.1186/s13099-023-00567-8](https://doi.org/10.1186/s13099-023-00567-8)
- Immunotherapy response (Liang et al. 2022, Oncotarget): 16S meta-analysis across cohorts -> multivariate
  selbal (two genus groups) -> predictive models -> cross-platform validation on shotgun data — [DOI 10.18632/oncotarget.28252](https://doi.org/10.18632/oncotarget.28252)
- CRC meta-analysis (Wirbel 2019) used a log-ratio-based test as a robustness check of its Wilcoxon
  results — [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7984229/fullTextXML) (verified)

### Inferences
- In empirical papers CoDA is usually added on top of the standard backbone (alpha + Bray-Curtis + a DA
  tool) rather than replacing it; selbal/coda-lasso appear as a "biomarker signature" step after DA.
- mieco coverage: `replace_zeros` (+ `_mult`, `_czm`, `_gbm`, `_bl`, `_sq`), `structural_zeros`,
  `zero_pattern`, `normalize`/`alr`/`ilr`/`philr`, `aitchison`/`robust_aitchison`, `rpca`/`rpca_phylo`,
  `log_ratio`, `balance`, `log_ratio_features`, `vlr`/`rho_p`/`phi_s`, `coda_lasso`,
  `coda_lasso_pairwise` (coda4microbiome-like), `coda_dendrogram`, `variation_array`, `ancom`,
  `ancombc`/`ancombc2`, `linda`, `da_sensitivity` (ALDEx2-style scale uncertainty).
- MISSING in mieco: selbal's forward balance search itself (`balance` computes balances, docs cite selbal,
  but no selection function); ALDEx2 Monte-Carlo Dirichlet instances as a DA test; songbird/multinomial
  regression differentials + Qurro-style ranked log-ratio exploration; gneiss-style hierarchical balances
  as a regression framework (partly covered by `coda_dendrogram`/`philr`).

### Gaps
- No usage-frequency data found for coda-lasso vs selbal vs clr-lasso in empirical literature.

## (e) Machine-learning / biomarker discovery pipelines

### Takeaway
Best-practice chain (Topçuoğlu 2020; SIAMCAT): filter low-prevalence features -> transform (log/CLR,
z-score) -> check confounders -> nested/repeated CV with held-out test splits -> model (L1/L2 logistic,
elastic net, random forest) -> AUROC/AUPRC with CIs -> feature importance/interpretation -> external or
LOSO validation. Cross-study transfer is the main failure point.

### Cited Findings
- A framework for applying ML to microbiome classification (repeated train/test splits, nested CV,
  comparison of model families, interpretation) — [Topçuoğlu et al. 2020, mBio, DOI 10.1128/mbio.00434-20](https://doi.org/10.1128/mbio.00434-20) (verified)
- SIAMCAT addresses overoptimistic evaluation and poor cross-study generalization; includes confounder
  exploration — [Wirbel et al. 2021, Genome Biol](https://link.springer.com/doi/10.1186/s13059-021-02306-1); [SIAMCAT Bioconductor](https://bioconductor.org/packages/SIAMCAT) (verified)
- Wirbel 2019 ML chain: log + pseudocount, z-score, LASSO logistic, lambda maximizing AUPRC with at least 5
  non-zero coefficients, 10x10 CV, study-to-study transfer, LOSO; pROC for AUROC CIs — [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7984229/fullTextXML) (verified)
- Preterm-birth DREAM challenge (Golob et al. 2024, Cell Rep Med): alpha diversity, VALENCIA CSTs and
  composition were important features; top AUROC 0.69 (PTB) and 0.87 (early PTB) — [search-provided PMC link](https://pmc.ncbi.nlm.nih.gov/articles/PMC11128838) (verified via search summary only)
- PD meta-analysis: models study-specific, cross-study AUC ~61%, multi-study training raises LOSO AUC to
  ~68% — [PubMed 40335465](https://pubmed.ncbi.nlm.nih.gov/40335465/) (verified via search summary)
- selbal used as the feature selector feeding a predictive model, validated cross-platform — [Liang et al. 2022](https://doi.org/10.18632/oncotarget.28252) (verified)
- DIABLO used as a multi-omic classifier with diagnostic accuracy reported — [Qiu et al. 2024](https://doi.org/10.1186/s13195-024-01402-1); [Jayakrishnan et al. 2024](https://doi.org/10.1038/s41698-024-00647-1) (verified)
- Sample-size caution: in high-dimensional simulation no single classifier was best; random forests did
  best with skewed features and unbalanced classes (not microbiome-specific) — [Guo et al. 2010, BMC Bioinformatics](https://doi.org/10.1186/1471-2105-11-447) (verified)

### Inferences
- In empirical papers ML follows (not replaces) the DA step: DA lists are reported, then a classifier is
  trained on all or DA-filtered features (the latter is a leakage risk unless selection is inside CV).
- mieco coverage: `random_forest` (+ `folds` for LOSO; `plot_roc`, `plot_importance`, `plot_cv`,
  `plot_confusion`), `lda`, `capda`, `plsda`/`splsda`(+ `_tune`), `oplsda`, `diablo`, `coda_lasso`,
  `mirkat` (association test rather than predictor).
- MISSING in mieco: penalized logistic regression (LASSO/elastic net) on CLR/log features, i.e. the
  SIAMCAT/Topçuoğlu default; gradient boosting / SVM; AUPRC reporting (check `plot_roc`); SIAMCAT-style
  confounder-vs-label variance plot; calibration; formal nested-CV wrapper across arbitrary models.

### Gaps
- Could not verify Topçuoğlu's exact numeric recommendations (e.g. split ratios) beyond the paper's identity.

## (f) Community typing: DMM, enterotypes, vaginal CSTs

### Takeaway
Chain: fit DMM for k = 1..K (or PAM on JSD for classic enterotypes; nearest-centroid VALENCIA for vaginal
CSTs) -> choose k by Laplace approximation/BIC/AIC -> assign samples -> describe type drivers -> test type
vs covariates (chi-square, logistic/multinomial, mixed models) -> in longitudinal designs, type
transitions over time. Absolute (QMP) profiling changed the enterotype picture (Bact2 = low cell load).

### Cited Findings
- DMM (Holmes, Harris, Quince 2012): each community a draw from one of a finite set of Dirichlet
  components; Laplace approximation of model evidence selects k; obese/lean twins best fit by 4 clusters,
  obese twins over-represented in high-variance clusters — [PLoS ONE, PMC3272020](https://pmc.ncbi.nlm.nih.gov/articles/PMC3272020); [DOI](https://doi.org/10.1371/journal.pone.0030126) (verified)
- Enterotype landscape (Costea et al. 2018): DMM gives 4 enterotypes, distance-based clustering 3, a
  gradient view 2; clustering can be useful even when weakly supported statistically — [Nat Microbiol, DOI 10.1038/s41564-017-0072-8](https://doi.org/10.1038/s41564-017-0072-8) (verified via search summary)
- Extensions: Dirichlet-tree multinomial mixtures using phylogeny (Ann Appl Stat 2022) — [par.nsf.gov 10342672](https://par.nsf.gov/servlets/purl/10342672) (verified via search)
- QMP (Vandeputte et al. 2017): flow-cytometry cell counts scale sequencing profiles to absolute
  abundance; introduced the low-cell-count Bacteroides2 (Bact2) enterotype — [Nature, DOI 10.1038/nature24460](https://doi.org/10.1038/nature24460)
- Statins and Bact2 (Vieira-Silva et al. 2020, Nature): quantitative faecal metagenomes in an obesity
  cohort; Bact2 prevalence stratified by BMI in non-users, then lower prevalence in statin users;
  replicated in two further cohorts — [DOI 10.1038/s41586-020-2269-x](https://doi.org/10.1038/s41586-020-2269-x) (verified abstract)
- Depression and gut-brain modules (Valles-Colomer et al. 2019, Nat Microbiol; FGFP n = 1,054):
  module-based functional framework, confounder adjustment (antidepressants), validation cohorts — [DOI 10.1038/s41564-018-0337-x](https://doi.org/10.1038/s41564-018-0337-x) (verified abstract; its enterotype result not re-verified)
- VALENCIA (France et al. 2020): nearest-centroid classifier against reference centroids built from about
  13,000 profiles from more than 1,900 women; validated on three test sets; CSTs related to pH, Nugent
  score, demographics — [Microbiome, PMC7684964](https://pmc.ncbi.nlm.nih.gov/articles/PMC7684964); [DOI](https://doi.org/10.1186/s40168-020-00934-6) (verified)
- 2022 network meta-analysis: low-lactobacilli states carry the highest preterm-birth risk, L. crispatus
  dominance the lowest; few and conflicting studies — [Sci Rep 2022, PMC9106729](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9106729/) (verified via search summary)
- VALENCIA CSTs used as features in the preterm-birth DREAM challenge — [Golob et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11128838) (verified via search summary)
- Classic CST longitudinal studies of pregnancy — [DiGiulio et al. 2015, PNAS](https://doi.org/10.1073/pnas.1502875112); [Fettweis et al. 2019, Nat Med](https://doi.org/10.1038/s41591-019-0450-2)

### Inferences
- Typing is a front-end that feeds the backbone: types become a grouping variable for alpha, PERMANOVA and
  DA, or an outcome for covariate testing.
- mieco coverage: `dmm`, `enterotype`, `valencia`, `qmp_rarefy`/`qmp_scale`, plus `alpha_test`,
  `permanova`, `da_test` on the resulting labels; `plot_tiles`/`composition_plot` for type profiles.
- MISSING in mieco: CST/type transition matrices and Markov tests for longitudinal typing; Dirichlet-tree
  or DMM regression (covariate-dependent mixing); explicit cluster-strength diagnostics recommended in the
  enterotype debate (prediction strength, silhouette) — check whether `enterotype` reports them.

### Gaps
- I did not retrieve a 2022-2026 empirical paper whose methods explicitly chain DMM -> Laplace k selection ->
  association tests; the 2016 cohort mentioned by search (PMC6456936) is outside the window.

## (g) Low-biomass contamination handling and source tracking

### Takeaway
Chain: design with extraction blanks, PCR/no-template negatives and mock positives (randomized plate
layout, biomass quantification) -> compare samples vs controls (ordination/PERMANOVA, read counts) ->
statistical contaminant identification (decontam frequency with DNA concentration, prevalence with
negatives; SCRuB for well-to-well leakage) -> remove -> optionally estimate contamination fraction with
SourceTracker/FEAST -> standard backbone. SourceTracker/FEAST are far more cited for environmental source
attribution than for contamination.

### Cited Findings
- decontam: prevalence method (contaminants more prevalent in negative controls) and frequency method
  (contaminant frequency inversely related to DNA concentration); validated on amplicon and metagenomic data;
  does not detect cross-contamination — [Davis et al. 2018, Microbiome, PMC6298009](https://pmc.ncbi.nlm.nih.gov/articles/PMC6298009) (verified)
- SourceTracker: Bayesian estimate of the fraction of a sample from known sources; does not name contaminant
  taxa — [Knights et al. 2011, Nat Methods](https://doi.org/10.1038/nmeth.1650); characterization from [Davis et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6298009) (verified)
- FEAST: fast expectation-maximization source tracking — [Shenhav et al. 2019, Nat Methods, DOI 10.1038/s41592-019-0431-x](https://doi.org/10.1038/s41592-019-0431-x) (verified)
- Dilution-series benchmark (Karstens et al. 2019, mSystems): SourceTracker removed over 98% of
  contaminants when environments were well defined but misclassified expected sequences when not; removing
  every sequence seen in a negative control wrongly removed over 20% of expected sequences — [PMC6550369](https://pmc.ncbi.nlm.nih.gov/articles/PMC6550369) (verified via search summary)
- SCRuB (Austin et al. 2023, Nat Biotechnol): probabilistic decontamination sharing information across
  samples and controls, models plate-position well-to-well leakage; improved melanoma-response prediction
  from plasma/tumour microbiome data — [PMC10504420](https://pmc.ncbi.nlm.nih.gov/articles/PMC10504420); [DOI](https://doi.org/10.1038/s41587-023-01696-w) (verified)
- MicrobIEM (2023) benchmarked six decontamination approaches (incl. decontam prevalence and SourceTracker)
  on mock communities and a skin dataset using Youden's index — [PMC pmid 37996810](https://pmc.ncbi.nlm.nih.gov/articles/pmid/37996810) (verified via search summary)
- RIDE minimum standards for low-biomass studies — [Eisenhofer et al. 2019, Trends Microbiol](https://doi.org/10.1016/j.tim.2018.11.003)

Example study chains
- Placenta (Olomu et al. 2020, BMC Microbiol): 53 negative controls plus positive controls -> switch to an
  ultraclean extraction kit -> re-sequencing with empty wells separating high- and low-biomass samples to
  remove "splashome" -> no placental microbiome distinguishable from controls — [DOI 10.1186/s12866-020-01839-y](https://doi.org/10.1186/s12866-020-01839-y) (verified abstract)
- Placenta (Gschwind et al. 2020, PLoS ONE): culture + qPCR + shotgun vs negative controls; chorionic-villi
  communities similar to negatives — [DOI 10.1371/journal.pone.0237232](https://doi.org/10.1371/journal.pone.0237232) (verified abstract)
- Multi-sample-type controls (Ducarmon et al. 2020, mSystems): positive and negative controls across eight
  sample types, three extraction methods, two pipelines -> richness, diversity, composition; low-biomass
  samples overlapped negatives — [DOI 10.1128/msystems.00547-19](https://doi.org/10.1128/msystems.00547-19) (verified abstract)
- Tumour/plasma (Austin 2023): controls -> SCRuB -> ML prediction of treatment response — [PMC10504420](https://pmc.ncbi.nlm.nih.gov/articles/PMC10504420) (verified)
- Placental systematic review: 33 studies at high risk of bias, e.g. lacking negative controls — [Zakis et al. 2022, J Reprod Immunol, DOI 10.1016/j.jri.2021.103455](https://doi.org/10.1016/j.jri.2021.103455) (verified abstract)
- SourceTracker in environmental source attribution (top-cited 2020-2022 uses): drinking water (Han 2020;
  then Mantel, Procrustes, varpart), manure-soil-lettuce resistome (Sun 2021; then ADONIS), Meta-
  SourceTracker for shotgun data (McGhee 2020), fermentation starters (Huang 2022; PCoA, ANOSIM, then
  SourceTracker, Spearman with metabolites) — [Han 2020](https://doi.org/10.1016/j.watres.2020.115469); [Sun 2021](https://doi.org/10.1021/acs.est.1c02985); [McGhee 2020](https://doi.org/10.7717/peerj.8783); [Huang 2022](https://doi.org/10.1016/j.foodres.2021.110900) (verified abstracts)

### Inferences
- mieco coverage: `decontam` (+ `decontam_not`, `frequency_plot`), `sourcetracker`, plus backbone
  functions to compare samples against blanks (`beta_div`, `permanova`, `plot_ord`).
- MISSING in mieco: FEAST; SCRuB (well-to-well leakage with plate positions); decontam "combined"/"either"
  modes and batch-wise thresholds (verify in `decontam`); a helper to summarize control vs sample read depth
  and overlap; MicrobIEM-style ratio filters.

### Gaps
- Europe PMC abstract searches did not surface 2020-2025 human low-biomass papers naming decontam in the
  abstract (it is normally in Methods only), so frequency of decontam use is not quantified here.
- The tumour-microbiome controversy (Nejman 2020; Gihawi 2023 critique of Poore 2020) was not re-verified
  this session.

## (h) Power and sample-size analysis

### Takeaway
Power is computed per planned endpoint, usually from pilot or public data: alpha diversity via standard
t/ANOVA/mixed-model power on an effect size; beta diversity via simulated distance matrices and PERMANOVA
(micropower, omega-squared); DA or whole-composition via Dirichlet-multinomial (HMP package) or
feature-level simulation (powmic). Effect size and therefore required n depends strongly on the metric
chosen, and DM-mixture simulation can overestimate power.

### Cited Findings
- PERMANOVA power (Kelly et al. 2015): simulate distance matrices with set within-group parameters and
  group effects as omega-squared; pseudo-F is not F-distributed, so ANOVA formulas do not apply; R package
  micropower — [Bioinformatics, PMC4514928](https://pmc.ncbi.nlm.nih.gov/articles/PMC4514928); [DOI 10.1093/bioinformatics/btv183](https://doi.org/10.1093/bioinformatics/btv183) (verified)
- Dirichlet-multinomial hypothesis testing and power for taxonomic composition (HMP R package) — [La Rosa et al. 2012, PLoS ONE, PMC3527355](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3527355/) (verified exists)
- powmic (Bioinformatics 2020): feature-level simulation-based power for case-control DA: estimate
  parameters -> simulate -> assess power — [Bioinformatics 36(11):3563](https://academic.oup.com/bioinformatics/article/36/11/3563/5809228) (verified via search summary)
- MPrESS (2023): simulation by Dirichlet mixture modelling consistently overestimates power except when
  restricted to highly discriminating taxa — [PMC10223547](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10223547/) (verified via search summary)
- IMPACTT review (Ferdous et al. 2022, Mucosal Immunol): sample-size methods for scenarios where microbiome
  is outcome, exposure or mediator; supplies R scripts; stresses a priori power — [DOI 10.1038/s41385-022-00548-1](https://doi.org/10.1038/s41385-022-00548-1) (verified abstract)
- Kers & Saccenti 2022 (Front Microbiol): beta metrics more sensitive than alpha; Bray-Curtis generally
  most sensitive; recommends power calculations, multiple metrics as outcomes and a pre-published
  statistical plan to avoid p-hacking — [DOI 10.3389/fmicb.2021.796025](https://doi.org/10.3389/fmicb.2021.796025) (verified abstract)
- Clinical sample size/power editorial — [Casals-Pascual et al. 2020, Gastroenterology, DOI 10.1053/j.gastro.2019.11.305](https://doi.org/10.1053/j.gastro.2019.11.305) (verified exists; content not read)
- 2026 preprint on sample-size estimation specifically for DA studies — [arXiv 2606.16726](https://arxiv.org/pdf/2606.16726) (verified exists only)

### Inferences
- Chain: pick primary endpoint -> obtain pilot/public data of similar sample type -> estimate effect (Cohen's
  d for alpha; omega-squared/R-squared from PERMANOVA; DM or NB parameters and fold changes for DA) ->
  simulate at candidate n -> power curve -> inflate for attrition (longitudinal) and multiple testing.
- mieco coverage: `alpha_power`, `permanova_power`, `composition_power` (+ `plot_power`).
- MISSING in mieco: per-feature DA power by simulation (powmic-like) with FDR; power for mixed-model /
  longitudinal designs (repeated measures, attrition); power for classifiers (learning curves); MiRKAT
  kernel-test power.

### Gaps
- Uptake: no source quantified how often published studies report a priori power; Kers & Saccenti imply
  it is rare but give no count in the abstract.

## Which designs co-occur most with the standard alpha/beta/DA backbone?

### Takeaway
Nearly all specialized designs keep the backbone; the specialized steps sit either before it
(contamination removal, batch correction, community typing, power planning) or after it (CoDA signatures,
ML, multi-omic integration), while longitudinal designs swap the backbone's tests for mixed-model versions.

### Cited Findings
- Longitudinal + multi-omics with full backbone (PCoA, PERMANOVA, DA, then mixed-model association
  networks) — [Lloyd-Price et al. 2019](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6650278/fullTextXML) (verified)
- Meta-analysis with backbone-like DA (blocked Wilcoxon, gFC) then ML — [Wirbel et al. 2019](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7984229/fullTextXML) (verified)
- CoDA signatures alongside alpha diversity and ALDEx2 — [Palmieri et al. 2022](https://doi.org/10.3390/nu14122452) (verified abstract)
- Community typing used together with alpha diversity as predictive features — [Golob et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11128838) (verified via search summary)
- Low-biomass controls evaluated with richness/diversity/composition — [Ducarmon et al. 2020](https://doi.org/10.1128/msystems.00547-19) (verified abstract)
- Source tracking combined with PCoA/ANOSIM/ADONIS/Mantel/Procrustes — [Huang 2022](https://doi.org/10.1016/j.foodres.2021.110900); [Sun 2021](https://doi.org/10.1021/acs.est.1c02985); [Han 2020](https://doi.org/10.1016/j.watres.2020.115469) (verified abstracts)
- Power studies themselves are framed around the backbone metrics (alpha, beta, PERMANOVA) — [Kers & Saccenti 2022](https://doi.org/10.3389/fmicb.2021.796025); [Kelly et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4514928) (verified)

### Inferences
- Strongest co-occurrence (by the examples gathered): longitudinal/intervention and ML/biomarker designs,
  followed by multi-omics (DIABLO papers almost always report per-omic alpha/beta/DA first) and
  CoDA. Contamination handling and batch correction are pre-processing for the backbone; typing provides
  a grouping variable for it.
- For mieco user guides: write each specialized guide as "backbone + insertions", naming where the
  specialized step goes (before vs after vs replacing the backbone test).

### Gaps
- No bibliometric source quantified co-occurrence rates; the ordering above is an inference from the
  examples, not a measured frequency.
