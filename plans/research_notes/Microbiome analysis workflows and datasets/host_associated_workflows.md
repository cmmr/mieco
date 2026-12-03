# Host-associated microbiome analysis workflows (post count-table), 2019-2026

Scope: what happens after a sample-by-feature count table exists, in human gut / oral / vaginal / skin and animal-model studies (16S amplicon and shotgun taxonomic profiles). Read processing, denoising and taxonomy assignment are out of scope.

Evidence base used in these notes:

1. **Guides, reviews and benchmarks**: Kleine Bardenhorst et al. 2021 systematic review, Nearing et al. 2022, Wirbel et al. 2024, Pelto et al. 2025, Schloss 2024, the OMA book, MicrobiomeAnalyst 2.0, and the LOCOM2 preprint usage survey.
2. **A new corpus survey run for these notes.** I ran a Europe PMC REST query for open-access research articles from 2021-2025 with "gut/oral/vaginal/skin microbiome/microbiota" in the title, in *Gut Microbes, Microbiome, mSystems, Nat Commun, ISME J, Gut, Cell Host Microbe, Nat Med* and *Cell*. The query returned 897 hits. I drew a random sample of 350 (seed 42) and downloaded the full-text XML. 312 had a body. **257 of these analysed a diversity or count profile, and they are the denominator.**
   - By journal: Gut Microbes 91, Microbiome 65, mSystems 47, Nat Commun 42, ISME J 8, Gut 4. None of the sampled Cell Host Microbe, Nat Med or Cell papers came through.
   - By year: 2021 n=45, 2022 n=39, 2023 n=50, 2024 n=54, 2025 n=69.
   - For each step I ran a regex over the body text (references removed). A hit means the paper *mentions* the method, not that it was verified to be applied. Caveats appear where they matter.
   - Source of the corpus: [Europe PMC REST API](https://www.ebi.ac.uk/europepmc/webservices/rest/search). The scripts are in the session scratchpad and are not kept in the repo.

## What do best-practice, tutorial and review sources recommend as the standard pipeline?

### Takeaway
No single authoritative pipeline exists, but every source converges on the same skeleton:

1. QC, filtering and decontamination.
2. Choose a depth-control or normalization strategy: rarefy for diversity, CLR or a model-internal normalization for differential abundance (DA).
3. Alpha diversity, then a univariate test or model.
4. Beta diversity distances, then ordination (PCoA dominant), then PERMANOVA, ideally with a dispersion (PERMDISP) check.
5. Per-taxon DA with FDR control and covariates.
6. Optionally: community typing, prediction (random forest), networks and functional inference.

Recent guidance (2022-2025) has moved away from "pick one sophisticated DA tool". It now favours either several DA methods for robustness (Nearing 2022) or simple, well-calibrated tests with covariate adjustment: Wilcoxon or linear models on relative or log abundance, limma, fastANCOM (Wirbel 2024; Pelto 2025; OMA).

### Cited Findings
- The OMA book (Bioconductor *mia* ecosystem) is ordered as follows. It prescribes no step order beyond this chapter order. — [OMA book, Bioconductor](https://bioconductor.org/books/release/OMA/)
  - Data containers, then wrangling.
  - QC and preprocessing: exploration/QC, subsetting, agglomeration, transformation. Rarefaction is section 10.5, under Transformation.
  - Diversity and similarity: community composition, alpha diversity, community similarity, community typing.
  - Association: differential abundance, differential prevalence, correlation, mediation.
  - Multi-omics.
- OMA's DA chapter, section 15.2 "Recommendations":
  - It recommends analysing relative (TSS) abundances with a non-parametric method (Wilcoxon or ordinal regression), or log-transformed abundances with a t-test or linear regression.
  - It calls benchmark conclusions "very discordant" and warns against trying several methods and reporting the most significant one.
  - It suggests benchdamic for testing methods on your own data.
  - The worked example filters genera at 10% prevalence.
  - It demonstrates LimROTS, MaAsLin2 and MaAsLin3. ANCOM-BC is named, but ANCOM-BC2 is described as having "some problems", with LinDA as an alternative. — [OMA DA chapter](https://bioconductor.org/books/release/OMA/pages/differential_abundance.html)
- Nearing et al. (Nat Commun 2022) compared 14 DA approaches on 38 two-group 16S datasets:
  - The share of ASVs called significant varied from 0.8% to 40.5% across tools.
  - ALDEx2 and ANCOM-II gave the most consistent results.
  - limma-voom had high FDR on unfiltered data; edgeR and LEfSe had high FDR on filtered data.
  - 10% prevalence filtering increased agreement between tools.
  - Rarefied tests "did not perform substantially worse".
  - The authors recommend "a consensus approach" and that "users employ several methods", and advise avoiding edgeR and LEfSe for 16S DA. — [Nearing et al. 2022 (bioRxiv full text)](https://www.biorxiv.org/content/10.1101/2021.05.10.443486v1.full); published as [Nat Commun 13:342](https://www.nature.com/articles/s41467-022-28034-z)
- Wirbel et al. (Genome Biology 2024) implanted signals into real profiles to benchmark 19 DA methods:
  - Only classical tests (linear models, Wilcoxon, t-test), limma and fastANCOM controlled false discoveries at relatively high sensitivity.
  - Confounding worsened error control, and covariate-adjusted testing mitigated it.
  - In a cardiometabolic cohort, omitting covariates such as medication produced spurious associations. — [Wirbel et al. 2024](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03390-9); [DOAJ abstract](https://doaj.org/article/3c475cf29c064a6598e260d535a4baaa)
- Pelto et al. (Brief Bioinform 2025) tested 14 DA methods on 53 16S and shotgun datasets for replicability:
  - Relative abundances with Wilcoxon or ordinal regression, or with a t-test or linear regression, gave the best combination of consistency and sensitivity.
  - Logistic regression on presence/absence performed comparably.
  - Some widely used methods produced many conflicting findings. — [Pelto et al., arXiv 2404.02691](https://arxiv.org/abs/2404.02691)
- Schloss (mSphere 2024) used null models built from 12 datasets:
  - Rarefaction was the only method that controlled for uneven sequencing effort across common alpha and beta metrics.
  - It also gave the highest power. — [Schloss 2024, PMC10900887](https://pmc.ncbi.nlm.nih.gov/articles/PMC10900887)
  - A companion paper re-examined McMurdie and Holmes' 2014 "inadmissible" claim. — [Schloss 2023 mSphere, PMC10826360](https://pmc.ncbi.nlm.nih.gov/articles/PMC10826360)
- Hong et al. (Bioinformatics 2022) analysed robustness and efficiency trade-offs of rarefying. — [Hong et al. 2022](https://doi.org/10.1093/bioinformatics/btac127)
- MicrobiomeAnalyst 2.0, a widely used web pipeline:
  - Multi-factor DA via MaAsLin2, with covariates as fixed or random effects.
  - Correlation analysis with seven methods, including SECOM.
  - PCoA with PERMANOVA, ANOSIM, PERMDISP and MiRKAT (mentioned in its meta-analysis module).
  - Functional prediction with PICRUSt, Tax4Fun and Tax4Fun2, plus taxon-set enrichment. — [Lu et al. 2023, NAR 51:W310](https://academic.oup.com/nar/article/51/W1/W310/7146617)
- Kleine Bardenhorst et al. (mSystems 2021, studies from 2018-19) gave these recommendations:
  - Use permutation tests instead of rank tests.
  - Restrict permutations within clusters for clustered or longitudinal data.
  - Fit models that can adjust for confounders.
  - Their Table 4 rates LEfSe as "not possible" for confounder adjustment, and MaAsLin, ANCOM and parametric GLMs as "possible". — [Kleine Bardenhorst et al. 2021, PMC8573962](https://pmc.ncbi.nlm.nih.gov/articles/PMC8573962/)
- Background canonical references, not re-fetched this session (bibliographic identity only):
  - Knight et al. 2018, "Best practices for analysing microbiomes" — [Nat Rev Microbiol 16:410](https://doi.org/10.1038/s41579-018-0029-9)
  - Callahan et al. 2016, Bioconductor workflow (phyloseq, DESeq2 and related tools) — [F1000Research 5:1492](https://doi.org/10.12688/f1000research.8986.2)
  - Gloor et al. 2017, "Microbiome datasets are compositional" — [Front Microbiol 8:2224](https://doi.org/10.3389/fmicb.2017.02224)
  - McMurdie and Holmes 2014, "Waste not, want not" — [PLoS Comput Biol 10:e1003531](https://doi.org/10.1371/journal.pcbi.1003531)
  - STORMS reporting checklist, Mirzayi et al. 2021 — [Nat Med 27:1885](https://doi.org/10.1038/s41591-021-01552-x)
  - QIIME 2, Bolyen et al. 2019 — [Nat Biotechnol 37:852](https://doi.org/10.1038/s41587-019-0209-9)
- QIIME 2 `core-metrics-phylogenetic`:
  - It rarefies to a user-chosen depth, then computes observed features, Shannon, Pielou evenness and Faith PD (alpha), and Jaccard, Bray-Curtis, unweighted UniFrac and weighted UniFrac (beta), with PCoA and Emperor plots.
  - This comes from prior knowledge of the QIIME 2 docs. The plugin pages I tried returned 404 (docs.qiime2.org/2024.10/... and the amplicon-docs redirect), so it is **not re-verified this session**. — [QIIME 2 docs](https://docs.qiime2.org/)

### Inferences

#### Canonical pipeline, mapped to mieco
| Step | Typical choices | mieco function(s) |
|---|---|---|
| Decontaminate (low-biomass sites: skin, vaginal, oral, tissue) | decontam (frequency/prevalence) | `decontam`, `decontam_not`, `frequency_plot` |
| Prevalence / abundance filter | 10% prevalence common (Nearing; OMA; MaAsLin2/LinDA/ANCOM-BC2 defaults) | **No standalone exported filter seen in NAMESPACE.** Filtering exists only inside some functions (e.g. `rpca(min_feature_frequency=)`; `core_features`/`shared_features` take `prevalence`). This is a gap for user guides. |
| Taxonomic agglomeration (genus/phylum) | genus is the most common analysis level | **No exported agglomeration function seen** (verify; may live inside phyloseq/TSE import). |
| Depth check | rarefaction curves, Good's coverage | `rarefaction_curve`, `goods_coverage`, `species_accumulation` |
| Depth control | rarefy (diversity); TSS; CLR; CSS/TMM inside DA | `rarefy`, `alpha_div_rarefied`, `beta_div_rarefied`, `normalize` (clr/tss/css/tmm…), `replace_zeros*` |
| Batch correction (multi-cohort) | ComBat, ComBat-seq, ConQuR, MMUPHin | `combat`, `combat_seq`, `conqur`, `mmuphin`, `batch_correct` |
| Alpha diversity | Shannon, observed, Chao1, Simpson, Faith PD, Pielou | `alpha_div`, `shannon`, `observed`, `chao1`, `simpson`, `inv_simpson`, `faith`, `pielou`, `ace`, `hill` |
| Alpha test | Wilcoxon / Kruskal; LM / LMM with covariates; correlation | `alpha_test`, `alpha_wilcoxon`, `alpha_kruskal`, `alpha_lm`, `alpha_cor` |
| Beta distance | Bray-Curtis ≫ UniFrac (weighted, then unweighted) > Jaccard > Euclidean/Aitchison | `beta_div`, `bray`, `jaccard`, `weighted_unifrac`, `unweighted_unifrac`, `generalized_unifrac`, `aitchison`, `robust_aitchison` |
| Ordination | PCoA ≫ PCA > NMDS > constrained (db-RDA/RDA/CCA); RPCA in QIIME | `pcoa`, `pca`, `nmds`, `dbrda`, `capscale`, `rda`, `cca`, `rpca`, `tsne`, `umap` |
| Global test | PERMANOVA (adonis2) ≫ ANOSIM > Mantel; PERMDISP as check | `permanova`, `permdisp`, `anosim`, `mrpp`, `mantel`, `dist_test` |
| Post hoc drivers | envfit, Procrustes; SIMPER is rare in host papers | `envfit`, `procrustes`, `simper` |
| DA | LEfSe ≫ DESeq2 > MaAsLin2 > ANCOM/ANCOM-BC(2) > limma, ALDEx2, edgeR, corncob | `lefse`, `deseq2`, `maaslin2`, `maaslin3`, `ancom`, `ancombc`, `ancombc2`, `limma_voom`, `edger`, `linda`, `metagenomeseq`, `fastancom`, `da_wilcoxon`, `da_lm`, `da_sensitivity` |
| Community typing | enterotypes / DMM (gut), CST / VALENCIA (vaginal) | `dmm`, `enterotype`, `valencia` |
| Prediction | random forest + ROC/AUC | `random_forest`, `plot_roc`, `coda_lasso`, `plsda`, `splsda`, `oplsda` |
| Networks / correlation | SparCC, SPIEC-EASI, Spearman | `sparcc`, `spiec_easi_*`, `assoc_network`, `assoc_pairs`, `cross_assoc` |
| Plots | stacked bar, heatmap, ordination, box plots, volcano | `composition_plot`, `plot_bar`, `plot_heatmap`, `plot_ord`, `plot_box`, `plot_volcano` |

#### Steps the literature uses that have no mieco equivalent
- **DA methods**: ALDEx2 (a Nearing 2022 top performer), corncob, Songbird/BIRDMAn, ZicoSeq, LOCOM/LOCOM2, STAMP/metastats, LimROTS, ordinal regression for DA.
- **Functional profiling**: PICRUSt2, Tax4Fun, HUMAnN. This is out of scope for a count-matrix package, but it is very common.
- **Modelling and analysis**: GEE models, formal mediation analysis, gradient boosting/SVM/SIAMCAT pipelines, differential prevalence via logistic regression (OMA chapter 16; Pelto 2025).

### Gaps
- The QIIME 2 core-metrics page could not be fetched (404s), so its exact metric list is from memory.
- I did not fetch the Knight 2018, Callahan 2016, Gloor 2017 or STORMS full texts this session. Their specific recommendations are not quoted here.
- I did not review the microViz, MicrobiotaProcess and amplicon-package tutorials (tool budget).

## In recent high-impact empirical papers, what sequence of analyses appears? (Corpus of 257 papers, 2021-2025)

### Takeaway
The modal host-associated paper (16S, mouse or human) runs this chain:

1. Relative abundance stacked bar plots.
2. Shannon plus observed richness, tested with Wilcoxon or Kruskal-Wallis.
3. Bray-Curtis (with or without UniFrac) on PCoA, tested with PERMANOVA.
4. LEfSe or DESeq2 for DA, with BH-FDR.
5. Then Spearman correlation heatmaps with host metabolites or phenotypes, PICRUSt-style function prediction, and in many papers a random forest or ROC classifier.

PERMDISP is mentioned in only about 1 in 9 PERMANOVA papers. Aitchison/CLR distances remain a small minority (about 6%), and rarefying is mentioned in about 28% of papers, declining after 2023.

### Cited Findings

#### Step frequencies
All percentages are of 257 papers (mentions in full text), from a corpus pulled through [Europe PMC REST](https://www.ebi.ac.uk/europepmc/webservices/rest/search).

- **Data type**: amplicon terms 80.5%; shotgun terms (shotgun / MetaPhlAn / Kraken / HUMAnN) 38.5%. 144 papers were amplicon-only and 36 shotgun-only.
- **Pre-processing**:

  | Step | Mentioned in |
  |---|---|
  | rarefy | 28.0% |
  | rarefaction curve | 7.4% |
  | prevalence filter (explicit % threshold) | 13.2% |
  | decontam | 7.4% |
  | CLR | 15.6% |
  | pseudocount / zero replacement | 5.4% |
  | CSS | 1.9% |
  | TMM | 2.3% |
  | batch correction (ComBat / ConQuR / MMUPHin / removeBatchEffect) | 8.2% |

- **Alpha diversity**: any alpha 82.1%.

  | Index | Mentioned in |
  |---|---|
  | Shannon | 75.5% |
  | observed / richness | 60.7% |
  | Chao1 | 29.6% |
  | Simpson | 24.9% |
  | Pielou / evenness | 18.3% |
  | Faith PD | 14.0% |
  | ACE | 5.4% |
  | inverse Simpson | 5.1% |
  | Good's coverage | 1.9% |
  | Hill numbers | 0.4% |

- **Beta diversity**: any beta 75.5%.

  | Distance | Mentioned in |
  |---|---|
  | Bray-Curtis | 62.3% |
  | any UniFrac | 28.0% (weighted 19.1%, unweighted 12.5%, generalized 1.6%) |
  | Euclidean | 12.8% |
  | Jaccard | 10.1% |
  | Aitchison | 5.8% |
  | robust Aitchison / RPCA / DEICODE | 1.2% |
  | Hellinger | 0.4% |

- **Ordination**:

  | Method | Mentioned in |
  |---|---|
  | PCoA / MDS | 69.3% |
  | PCA | 36.6% (includes PCA of metabolomics data) |
  | NMDS | 12.8% |
  | constrained (db-RDA / RDA / CCA / CAP) | 11.3% |
  | t-SNE | 1.6% |
  | UMAP | 0.4% |

- **Distance-based tests**:

  | Test | Mentioned in |
  |---|---|
  | PERMANOVA / adonis | 55.6% |
  | ANOSIM | 10.1% |
  | Mantel | 7.0% |
  | PERMDISP / betadisper / dispersion test | 6.2% |
  | Procrustes | 3.5% |
  | envfit | 2.7% |
  | MRPP | 1.2% |
  | SIMPER | 0% |

  Only 16 of 143 PERMANOVA papers (11%) mention a dispersion test. 31 of 312 papers mention strata, blocks or restricted permutation.
- **Univariate tests and models**:

  | Item | Mentioned in |
  |---|---|
  | Wilcoxon / Mann-Whitney | 59.5% |
  | Kruskal-Wallis | 36.6% |
  | mixed models (LMM/GLMM/lme4/random effects) | 23.0% |
  | GEE | 1.9% |
  | FDR / BH / q-value / Bonferroni | 69.3% |
  | "covariate / adjusted for / confounder" language | 47.5% |

- **DA tools**:

  | Tool | Mentioned in |
  |---|---|
  | LEfSe | 33.9% |
  | DESeq2 | 19.1% (inflated by host RNA-seq in multi-omic papers) |
  | MaAsLin2 | 10.5% |
  | MaAsLin3 | 0% |
  | any ANCOM | 9.7% |
  | ANCOM-BC / ANCOM-BC2 | 7.0% / 2.7% |
  | limma / voom | 4.7% (also inflated by host transcriptomics) |
  | edgeR | 3.5% |
  | ALDEx2 | 3.1% |
  | STAMP / metastats | 2.7% |
  | corncob | 2.3% |
  | metagenomeSeq | 1.6% |
  | LinDA | 0.4% |
  | Songbird | 0.4% |
  | ZicoSeq / LOCOM | 0% |

- **Other steps**:

  | Step | Mentioned in |
  |---|---|
  | heat map | 59.5% |
  | Spearman correlation | 45.9% |
  | PICRUSt/HUMAnN/Tax4Fun-type function | 31.5% |
  | stacked bar / bar plots | 30.4% |
  | ROC/AUC | 25.3% |
  | co-occurrence / correlation networks (SparCC, SPIEC-EASI, WGCNA…) | 21.8% |
  | PLS-DA / OPLS-DA | 20.6% (largely metabolomics; "opls" alone in 30 of 312) |
  | community typing (enterotype / DMM / CST / VALENCIA) | 19.1% (terms hit: enterotype 22, VALENCIA 19, CST 15+8, DMM 15) |
  | random forest | 17.5% |
  | core microbiome | 9.3% |
  | other ML (LASSO / SVM / XGBoost / SIAMCAT) | 5.8% |
  | neutral model / assembly processes | 5.8% |
  | mediation analysis | 4.7% |
  | power / sample-size calculation | 4.7% |
  | SourceTracker / FEAST | 1.9% |

  The VALENCIA count may include the Spanish city or university.
- **Software**:

  | Software | Mentioned in |
  |---|---|
  | vegan | 52.5% |
  | QIIME (any) | 44.4% (QIIME 2: 34.6%) |
  | phyloseq | 23.0% |
  | mothur | 8.2% |
  | microeco | 7.4% |
  | MicrobiomeAnalyst | 2.7% |
  | microViz | 1.6% |
  | ampvis2 | 0.8% |
  | microbiomeMarker | 0.8% |
  | MicrobiotaProcess | 0.4% |
  | mia / TreeSummarizedExperiment | 0% |

  QIIME 2 "core-metrics" was named in only 2 papers.

#### By data type
| Data type | Papers | rarefy | Bray | UniFrac | Aitchison | MaAsLin | LEfSe |
|---|---|---|---|---|---|---|---|
| Amplicon-only | 144 | 30% | 65% | 33% | 3% | 7% | 43% |
| Shotgun-only | 36 | 17% | 58% | 3% | 8% | 19% | 11% |

#### Order of steps
Median relative position of each step's first mention within the Methods text runs:

- data type (0.19)
- QIIME / mothur / phyloseq (0.27-0.33)
- PCoA (0.33), prevalence filter (0.35)
- alpha, Bray, rarefy, CLR (0.37)
- Shannon, UniFrac, PERMANOVA, Wilcoxon (0.39)
- LEfSe (0.40), MaAsLin2 (0.43), batch correction (0.44), Faith/Pielou (0.44)
- mixed models (0.45), FDR (0.47), heatmap (0.49), PERMDISP (0.49)
- random forest (0.55), mediation (0.57), Mantel (0.69), neutral models (0.71)

Some tools (DESeq2 0.28, NMDS 0.28) come first because they are often named in an early software paragraph, so the ordering is noisy.

#### Examples of step chains
20 randomly drawn papers from Microbiome / Nat Commun / Gut / ISME J / mSystems. Detection is by regex; "covariate_adjust" means confounder or adjustment language appears.

| Paper | Pre-process | Alpha | Beta / ord | Test | DA | Other |
|---|---|---|---|---|---|---|
| [PMC10165778](https://europepmc.org/article/PMC/PMC10165778) Microbiome 2023, gut across generations | rarefy | observed, Shannon, Faith | Bray, GUniFrac, Euclid / PCoA | PERMANOVA; Wilcoxon; FDR; covariates | – | DMM, ML |
| [PMC7802287](https://europepmc.org/article/PMC/PMC7802287) Microbiome 2021, saccharin | rarefy, CLR | observed, Chao1, Shannon, Simpson, Pielou | Bray, wUniFrac, GUniFrac / NMDS, PCA | PERMANOVA; Kruskal; FDR | LEfSe | PLS-DA |
| [PMC11951550](https://europepmc.org/article/PMC/PMC11951550) Microbiome 2025, TAS2R38 oral | rarefaction curve, rarefy | observed, Shannon, Simpson | PCoA | PERMANOVA; covariates; FDR | LEfSe + DESeq2 + ANCOM-BC2 | – |
| [PMC11681650](https://europepmc.org/article/PMC/PMC11681650) Microbiome 2024, vaginal amplicon+metagenome | – | Shannon | Bray / PCoA | PERMANOVA | – | CST/VALENCIA, DMM, PICRUSt |
| [PMC11019918](https://europepmc.org/article/PMC/PMC11019918) mSystems 2024 | – | observed, Chao1, Shannon, Pielou | Bray / PCoA, PCA | PERMANOVA, Mantel; Wilcoxon | – | RF, PLS-DA, network, PICRUSt |
| [PMC11282663](https://europepmc.org/article/PMC/PMC11282663) Microbiome 2024, diet at birth | – | Simpson, invSimpson, Pielou | Bray, Jaccard, GUniFrac | PERMANOVA; Wilcoxon, Kruskal | LEfSe | – |
| [PMC12042535](https://europepmc.org/article/PMC/PMC12042535) Microbiome 2025, patient cohort | prevalence filter, rarefy, CLR | – | uUniFrac / PCoA | PERMANOVA; Wilcoxon, Kruskal, LMM; covariates; FDR | MaAsLin2 + ANCOM-BC | PICRUSt |
| [PMC12550072](https://europepmc.org/article/PMC/PMC12550072) Nat Commun 2025, metaproteomics | batch correction | observed | PCoA, PCA | Wilcoxon; FDR | DESeq2 | PLS-DA |
| [PMC10714487](https://europepmc.org/article/PMC/PMC10714487) Microbiome 2023, mouse ALA | – | Chao1, Shannon | Bray, Jaccard, u/wUniFrac / PCoA, NMDS, PCA | PERMANOVA, Mantel; Wilcoxon, Kruskal | LEfSe | PLS-DA |
| [PMC9388534](https://europepmc.org/article/PMC/PMC9388534) Nat Commun 2022, Blautia obesity | – | observed | Bray / PCoA | envfit; covariates; FDR | LEfSe | – |
| [PMC12618616](https://europepmc.org/article/PMC/PMC12618616) Nat Commun 2025, vaginal STI | decontam, rarefaction curve, rarefy, CLR | Shannon, Faith | Bray / PCoA | PERMANOVA; Wilcoxon; covariates; FDR | MaAsLin2 | CST/VALENCIA |
| [PMC10165798](https://europepmc.org/article/PMC/PMC10165798) Microbiome 2023, mouse metabolite | rarefaction curve | observed, Chao1, Shannon | Bray, wUniFrac / PCoA, PCA | Wilcoxon, Kruskal | LEfSe | PLS-DA, network, PICRUSt |
| [PMC7948195](https://europepmc.org/article/PMC/PMC7948195) Gut 2021, cholesterol / liver cancer | – | observed, Chao1, Shannon | wUniFrac / PCoA, PCA, RDA | – | – | – |
| [PMC11575419](https://europepmc.org/article/PMC/PMC11575419) mSystems 2024 | – | observed, Shannon, Simpson | PCoA | PERMANOVA; Kruskal; FDR | – | ML, PLS-DA, PICRUSt |
| [PMC12066410](https://europepmc.org/article/PMC/PMC12066410) ISME J 2025, dietary protein (shotgun) | decontam, CLR | observed, Shannon | Bray, Euclid / PCA | PERMANOVA; LMM; FDR | – | – |
| [PMC8549152](https://europepmc.org/article/PMC/PMC8549152) Microbiome 2021, antibiotics | CLR, pseudocount | Shannon | Aitchison / PCA | PERMANOVA, Procrustes; Wilcoxon; LMM; covariates | LEfSe | – |
| [PMC11453046](https://europepmc.org/article/PMC/PMC11453046) Microbiome 2024, visceral adiposity | – | Chao1, Shannon | Bray / PCoA | PERMANOVA | LEfSe | DMM |
| [PMC8138933](https://europepmc.org/article/PMC/PMC8138933) Microbiome 2021, fiber and host metabolism | prevalence filter, rarefy, TMM | observed, Faith, Shannon | Jaccard, u/wUniFrac, Bray / PCoA | PERMANOVA; Wilcoxon | LEfSe, edgeR/limma-voom | PICRUSt, network, mediation |
| [PMC10503196](https://europepmc.org/article/PMC/PMC10503196) Microbiome 2023, household / animal faeces | – | Shannon, Pielou, observed | Bray / NMDS | PERMANOVA; Wilcoxon, Kruskal | LEfSe + MaAsLin2 | DMM |
| [PMC8050287](https://europepmc.org/article/PMC/PMC8050287) Nat Commun 2021, buffalo enterotypes | rarefy | observed | Bray / PCoA, PCA, constrained | PERMANOVA + PERMDISP; LMM | LEfSe | enterotype / DMM |

#### Earlier baseline: Kleine Bardenhorst et al. (419 human studies, June 2018 to June 2019)
— [PMC8573962](https://pmc.ncbi.nlm.nih.gov/articles/PMC8573962/)

| Item | Value |
|---|---|
| alpha diversity used | 87.1% |
| Shannon (of alpha studies) | 88.5% |
| Chao1 | 41.9% |
| Simpson | 28.2% |
| observed | 19.2% |
| alpha compared without a statistical test | about 38% |
| beta diversity used | 87.1% |
| Bray-Curtis (of beta studies) | 45.8% |
| weighted UniFrac | 44.1% |
| unweighted UniFrac | 41.6% |
| other indices | under 5% each |
| one beta index / two / more than two | 51% / 30.4% / 9.6% |
| PCoA | 63% |
| NMDS | 10.8% |
| PCA | 9.0% |
| PERMANOVA | 45.2% |
| ANOSIM | 13.4% |
| DA performed | 77.1% |
| DA with multiple-testing correction | 58.1% (BH 84.8% of those) |
| combined several DA methods | 44.3% |
| LEfSe (among nonparametric-DA studies) | 58.9% |
| ANCOM | 5.8% |
| MaAsLin (among studies with microbiome as independent variable) | 18.3% |
| predictive models | 18.9% |
| random forest (of predictive models) | 44.9% |
| predictive models using LEfSe for feature selection | 37.7% |
| clustering (DMM, PAM, k-means) | about 7% of beta studies; DMM 36% of those |
| software: R / mothur / PICRUSt / SPSS | 48.6% / 14.8% / 18.9% / 16.2% |
| genus / phylum level analysed | 75.7% / 55.3% |

### Inferences
- **The 2021-2025 chain is essentially the 2018-19 chain.** LEfSe remains the most-named DA tool (34% of all papers; 43% of amplicon-only papers). PCoA plus Bray-Curtis plus PERMANOVA is the default beta pipeline. Shannon is the default alpha index. In my corpus Bray-Curtis (62%) now clearly outranks UniFrac (28%), whereas in 2018-19 they were roughly level (about 45% each).
- **Order** (supported by mention-position medians and the example table):
  1. Rarefaction curve or depth check, then rarefy or filter.
  2. Composition bar plot.
  3. Alpha indices with a Wilcoxon or Kruskal test (LMM when longitudinal).
  4. Beta distance, then PCoA, then PERMANOVA. PERMDISP is optional and rare.
  5. DA, with LEfSe often paired with DESeq2 or MaAsLin2.
  6. Correlation heatmap with host or metabolite data.
  7. Function prediction.
  8. Random forest with ROC.
  9. Network.

  A mieco user guide should follow this order and introduce the better-supported alternatives at each step: PERMDISP after PERMANOVA, Aitchison/RPCA beside Bray, ANCOM-BC2/LinDA/MaAsLin3/da_lm beside LEfSe.
- **Mouse-model papers** (many in Gut Microbes and Microbiome) skew toward LEfSe, PICRUSt and PLS-DA, with little covariate modelling. **Human cohort papers** more often use MaAsLin2, mixed models, prevalence filtering and batch correction.
- **Vaginal papers** typically add CST assignment (VALENCIA) after the alpha/beta steps. **Low-biomass sites** add decontam at the start.

### Gaps
- Detection is keyword-based, not manual curation. DESeq2, limma, edgeR, PCA, PLS-DA and mixed models are inflated by host transcriptomics or metabolomics in multi-omic papers. "Relative abundance" (92%) is too generic to count as a TSS choice. "Richness" inflates "observed".
- Cell, Cell Host Microbe and Nat Med were barely represented: only 6 hits in the 897-paper pool, because open-access full text in Europe PMC is limited for Cell Press. High-impact Cell-family practice is therefore under-sampled.
- Step order is inferred from mention position, which is a weak proxy.
- Skin and oral papers are few. The title filter picked up mainly gut papers.

## Which differential-abundance methods are most used now, and is the multi-method consensus approach common?

### Takeaway
LEfSe and the MaAsLin family dominate actual use, followed by DESeq2 and ANCOM-BC(2). The newer compositional or robust tools (LinDA, ALDEx2, ZicoSeq, LOCOM, MaAsLin3) are still rare in empirical papers up to 2025. Running two or more DA tools is common (about a third of DA papers), but it is usually an ad hoc pairing such as LEfSe+DESeq2, not a formal consensus.

### Cited Findings
- **My corpus** (257 papers; [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search)):
  - 164 of 257 (64%) named at least one DA tool.
  - Of these, 107 named one, 46 two, 7 three, 3 four and 1 five. So 57 of 164 (35%) used two or more.
  - Commonest pairs: LEfSe+DESeq2 (10), LEfSe+MaAsLin (5), MaAsLin+ANCOM (5), LEfSe+ANCOM (3).
- Year trends in the corpus:

  | Item | 2021 | 2022 | 2023 | 2024 | 2025 |
  |---|---|---|---|---|---|
  | LEfSe | 31% | 26% | 40% | 30% | 39% |
  | MaAsLin (any) | 4% | 5% | 16% | 9% | 16% |
  | ANCOM-BC (any) | 0% | 3% | 6% | 13% | 10% |
  | DESeq2 | 13% | 18% | 8% | 31% | 22% |
  | ALDEx2 | 2% | 8% | 2% | 2% | 3% |
  | LinDA | 0% | 0% | 0% | 0% | 1% |
  | MaAsLin3 | 0% | 0% | 0% | 0% | 0% |

- The LOCOM2 preprint (He, Satten, Hu, bioRxiv April 2026), Fig. 1, covers method use in clinical research 2022-2025:
  - It shows "LEfSe and MaAsLin dominate in practice". It groups LEfSe, MaAsLin, MaAsLin2 and MaAsLin3 as one family, and compares them with ANCOM-BC(2), LinDA and LOCOM.
  - It notes that LEfSe and MaAsLin2 "have been superseded by MaAsLin3".
  - The bar heights were not extractable from the PDF. — [LOCOM2 preprint](https://www.biorxiv.org/content/10.64898/2026.04.07.716976v1.full.pdf)
  - Its reference list gives MaAsLin3 as Nickols et al., Nature Methods 2026, and cites ANCOM-BC2 at [doi 10.1038/s41592-023-02092-7](http://dx.doi.org/10.1038/s41592-023-02092-7). — same source
- In 2018-19, 44.3% of DA studies combined several DA methods, and LEfSe was used in 58.9% of nonparametric-DA studies. — [Kleine Bardenhorst 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8573962/)
- Arguments for multiple methods:
  - Nearing 2022 argued that users needing sensitivity "should use a consensus approach". They want the use of multiple DA tools "reported explicitly". — [Nearing et al.](https://www.biorxiv.org/content/10.1101/2021.05.10.443486v1.full)
  - The dar package (bioRxiv 2025) implements a consensus framework, noting that no single approach consistently wins. — [dar preprint](https://www.biorxiv.org/content/10.1101/2025.02.07.637000.full.pdf)
- Arguments against picking among multiple methods:
  - OMA warns against trying several methods and reporting the most significant. — [OMA DA chapter](https://bioconductor.org/books/release/OMA/pages/differential_abundance.html)
  - Wirbel 2024 and Pelto 2025 favour simple, calibrated tests (Wilcoxon or LM on relative/log abundance, limma, fastANCOM). — [Wirbel](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03390-9); [Pelto](https://arxiv.org/abs/2404.02691)

### Inferences
- **mieco already covers the methods that dominate use** (LEfSe, MaAsLin2/3, DESeq2, ANCOM/ANCOM-BC/ANCOM-BC2, limma-voom, edgeR, metagenomeSeq, LinDA, fastANCOM, Wilcoxon/LM). `da_sensitivity` fits the "consensus / robustness" practice.
- **ALDEx2 is the most notable missing DA method.** It is a Nearing 2022 top performer and is used in a few percent of papers.
- **User guide recommendation**: run one primary covariate-adjusted model (e.g. `maaslin2`/`maaslin3`/`ancombc2`/`linda`/`da_lm`), then report agreement with one or two others via `da_sensitivity`. Do not lead with LEfSe. Keep LEfSe available for replicating legacy analyses and figures (`plot_cladogram`).

### Gaps
- No peer-reviewed bibliometric count of DA tool usage for 2022-2025 was found. The LOCOM2 Fig. 1 counts are not readable as text, and the search confirmed that no newer systematic review has replaced Kleine Bardenhorst 2021.
- I could not determine how many multi-method papers formally intersected results (true consensus) rather than simply reporting different tools for different questions.

## How common are covariate-adjusted models, confounder handling and batch correction?

### Takeaway
Confounder handling is mentioned often (about half of papers), but formal covariate-adjusted DA (MaAsLin2, mixed models) appears in only about 10-25% of papers. Batch correction is rare (about 8%) and concentrated in multi-cohort or meta-analysis work. Restricted permutations for clustered data appear in about 10%.

### Cited Findings
- **My corpus** (257 papers; [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search)):
  - Covariate / adjustment / confounder language: 47.5%, falling from 62% (2021-22) to about 41% (2023-25).
  - Mixed models: 23.0%. GEE: 1.9%.
  - MaAsLin2: 10.5%. Only 4 of 312 papers mention MaAsLin with random effects nearby.
  - Batch correction: 8.2%, rising from 4% (2021) to 12% (2025).
  - Strata / blocks / restricted permutation: 31 of 312.
  - Longitudinal / repeated-measures language: 129 of 312.
- **2018-19 baseline**: among studies with clustered data, only 13.2-21.2% of alpha analyses accounted for clustering. 39% of PERMANOVA/ANOSIM users had clustered data. Only 39.8% of DA studies with clustered data used dependency-aware methods (Wilcoxon signed-rank 40% of those, LMM 22.2%). 10 of 22 LEfSe users with clustered data treated repeated observations as independent. — [Kleine Bardenhorst 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8573962/)
- Omitting covariates such as medication creates spurious DA associations, and covariate-adjusted testing mitigates the inflation from confounding. — [Wirbel et al. 2024](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03390-9)
- MicrobiomeAnalyst 2.0 added MaAsLin2-based multi-factor analysis with fixed or random covariates. — [Lu et al. 2023](https://academic.oup.com/nar/article/51/W1/W310/7146617)

### Inferences
- User guides should show these, because the literature under-uses them:
  - `alpha_lm` with random effects.
  - `permanova` with strata or covariates.
  - `maaslin2`/`maaslin3`/`ancombc2`/`linda`/`da_lm` with covariates and random effects.
  - `batch_correct` (ComBat/ConQuR/MMUPHin) only for multi-batch or multi-cohort data, and only after checking with PERMANOVA on batch.
- **A natural chain for meta-analysis or pooled cohorts**: `permanova(~batch)`, then `mmuphin`/`conqur`, then re-check with PCoA and PERMANOVA, then DA.

### Gaps
- Regex counts cannot tell whether "adjusted for" applies to the microbiome analyses or to host outcomes.
- I found no 2022-2025 survey quantifying confounder adjustment in microbiome DA.

## Which choices are contentious, and what do guides say?

### Takeaway
Three choices are contested:

- **Rarefying.** Schloss 2023-24 says rarefy for diversity, against McMurdie and Holmes 2014. In practice its use is declining, and QIIME 2 still rarefies by default.
- **DA method choice.** Benchmarks disagree: consensus (Nearing) versus simple calibrated tests (Wirbel, Pelto), with LEfSe criticised by most.
- **Compositional versus classical distances.** Gloor and the Aitchison/RPCA camp versus Bray/UniFrac. Aitchison is still about 6% of papers.

A fourth, under-discussed issue is the near-absence of PERMDISP after PERMANOVA.

### Cited Findings
- **Rarefying, for**: Schloss (2024) found rarefaction was the only approach controlling uneven effort across alpha and beta metrics, with the highest power. — [PMC10900887](https://pmc.ncbi.nlm.nih.gov/articles/PMC10900887)
- **Rarefying, against or nuanced**:
  - McMurdie and Holmes 2014 called rarefying "inadmissible" (background). — [doi](https://doi.org/10.1371/journal.pcbi.1003531)
  - Nearing 2022 "cannot definitively conclude" rarefying before DA is always inadvisable. — [Nearing et al.](https://www.biorxiv.org/content/10.1101/2021.05.10.443486v1.full)
  - Hong et al. 2022 describe a robustness and efficiency trade-off. — [doi](https://doi.org/10.1093/bioinformatics/btac127)
- **Rarefying in practice**: mentioned in 42% (2021), 41% (2022), 34% (2023), 11% (2024) and 20% (2025) of corpus papers. Amplicon-only 30%, shotgun-only 17%. — [Europe PMC corpus](https://www.ebi.ac.uk/europepmc/webservices/rest/search)
- **DA method choice**:
  - edgeR and LEfSe have inflated FDR, ALDEx2 and ANCOM-II are consistent. — [Nearing](https://www.biorxiv.org/content/10.1101/2021.05.10.443486v1.full)
  - Classical tests, limma and fastANCOM control FDR. — [Wirbel](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03390-9)
  - Elementary methods are most replicable. — [Pelto](https://arxiv.org/abs/2404.02691)
  - Compositional tools with pseudo-counts (LinDA, ANCOM-BC2, MaAsLin2) "lack a solid statistical foundation". — [LOCOM2 preprint](https://www.biorxiv.org/content/10.64898/2026.04.07.716976v1.full.pdf) (from an interested party, the LOCOM authors)
  - OMA notes that benchmark conclusions are "very discordant". — [OMA](https://bioconductor.org/books/release/OMA/pages/differential_abundance.html)
- **Compositional versus not**: CLR appears in 15.6% of corpus papers, Aitchison in 5.8% and RPCA/DEICODE in 1.2%, against Bray-Curtis in 62.3%. — [Europe PMC corpus](https://www.ebi.ac.uk/europepmc/webservices/rest/search). The compositional position is Gloor et al. 2017 (background). — [doi](https://doi.org/10.3389/fmicb.2017.02224)
- **PERMANOVA without a dispersion check**: 16 of 143 PERMANOVA papers (11%) in the corpus mention PERMDISP, betadisper or a dispersion test. — [Europe PMC corpus](https://www.ebi.ac.uk/europepmc/webservices/rest/search)
- **Tests on clustered data**: Kleine Bardenhorst recommend restricted permutations and permutation tests over rank tests. — [PMC8573962](https://pmc.ncbi.nlm.nih.gov/articles/PMC8573962/)

### Inferences
- **The mieco guides should present both sides of the rarefying debate.** A defensible default:
  - Rarefy (or `alpha_div_rarefied`/`beta_div_rarefied`, which average many rarefactions) for alpha and beta diversity.
  - Do not rarefy before DA; let each DA method normalize internally.
  - Pair Bray-Curtis or UniFrac with an Aitchison or `robust_aitchison`/`rpca` view.
  - Always follow `permanova` with `permdisp`.
- **Interesting mieco features with no literature uptake**: SIMPER (0% in host papers) and Hill numbers (0.4%). The guides could position Hill numbers as an alpha-diversity framework, but should not overstate them.

### Gaps
- I did not fetch the Gloor 2017 or McMurdie and Holmes 2014 full texts, nor any formal PERMDISP guidance (e.g. Anderson and Walsh 2013). The arguments are summarised from bibliographic knowledge only.
- No source quantified how often PERMANOVA results in host studies are confounded by dispersion.
