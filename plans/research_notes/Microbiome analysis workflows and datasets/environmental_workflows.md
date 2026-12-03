# Environmental microbial ecology: canonical analysis chains after the count table (2019-2026)

Scope: what is done to a sample-by-feature table (amplicon ASV/OTU or shotgun
taxonomic profile) from soil, rhizosphere, marine, freshwater, sediment, built
environment and wastewater studies, in what order, and how each step maps to
mieco. Read processing is out of scope.

Method used for these notes (so the reader can judge the evidence):

1. Reviews, textbooks and tutorials (Paliy & Shankar 2016; Ramette 2007;
   Roettjers & Faust 2018; Zhou & Ning 2017; Ning et al. 2020 iCAMP; Shade &
   Stopnisek 2019; microeco tutorial).
2. Twenty open-access empirical papers (2019-2026; Microbiome, ISME J,
   Nat Commun, mSystems, mBio, Sci Rep, Front Microbiol) whose Methods sections
   were pulled as JATS XML from NCBI PMC (efetch) and scanned with a script that
   records the order in which ~70 analysis keywords first appear in the Methods.
   First-mention order approximates, but is not identical to, the order of the
   analysis chain (a keyword can first appear in an overview sentence; "Spearman"
   may be an alpha-diversity correlation rather than a network). Two papers
   (Gao et al. 2020, Kang et al. 2023) were also read in full by a summarizer.
3. Europe PMC full-text section search: counts of 2019-2026 papers whose
   **Methods** section mentions each analysis, restricted to environmental
   abstracts (soil, rhizosphere, sediment, seawater, marine, lake, river,
   wastewater, activated sludge, wetland, built environment). Denominator: 12,777
   papers whose Methods mention Bray-Curtis, UniFrac, Shannon or PERMANOVA (i.e.
   community-ecology analyses of a count table). Counts are of text mentions, so
   they are upper bounds for "used" and lower bounds for papers without
   indexed full text (paywalled papers are mostly absent). Query script:
   `epmc_counts.sh` (scratch; queries listed inline below where relevant).

---

## Q1. What do textbooks, tutorials and reviews recommend, and in what order?

### Takeaway
Reviews converge on a three-stage chain: (1) prepare data (filter, rarefy or
transform: Hellinger/chord for linear methods, CLR for compositional ones),
(2) exploratory unconstrained ordination (PCoA/NMDS on Bray-Curtis/UniFrac;
PCA only after Hellinger/chord; CA/DCA for long gradients) plus clustering,
(3) interpretive/hypothesis-testing steps (PERMANOVA/ANOSIM/Mantel; RDA/CCA/
db-RDA with forward selection; variation partitioning; Procrustes; PRC for
time series), then optionally (4) discriminatory/predictive steps (LDA,
PLS-DA, random forest). Ecological-process modules (null-model assembly,
neutral model, networks) are newer add-ons that tutorials (microeco, iCAMP)
place after diversity and environment analyses.

### Cited Findings
- Paliy & Shankar (Mol Ecol 2016) organise multivariate methods as exploratory
  (PCA, CA/DCA, PCoA, NMDS, clustering), interpretive (CCorA, CIA, Procrustes;
  RDA, CCA, db-RDA, PRC; partial ordination and variation partitioning;
  Mantel, ANOSIM, PERMANOVA) and discriminatory (DFA/LDA, OPLS-DA, SVM, random
  forest) — [Paliy & Shankar 2016, PMC4769650](https://pmc.ncbi.nlm.nih.gov/articles/PMC4769650)
- Same review: Hellinger or chord transformation recommended before PCA-type
  methods on zero-rich counts (Legendre & Gallagher 2001); CLR, SparCC and CCREPE
  for compositional data; PCA's Euclidean distance produces horseshoe artefacts
  on zero-rich data; "the use of correspondence analysis is usually advocated"
  for long gradients and DCA removes the arch — [Paliy & Shankar 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4769650)
- Same review: NMDS stress <= 0.15 "generally acceptable"; RDA for linear
  responses, CCA for unimodal, db-RDA when the response is a distance matrix;
  PRC "yet to be extensively utilized in microbial ecology"; it says "true
  linear gradients are rare in nature" but defers the DCA gradient-length rule to
  Smilauer & Leps — [Paliy & Shankar 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4769650)
- Same review cites Knights et al. (2011): random forest performed best among
  supervised classifiers on microbiome data — [Paliy & Shankar 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4769650)
- Ramette (FEMS Microbiol Ecol 2007) is the earlier standard review of
  multivariate analyses in microbial ecology, cited together with Paliy &
  Shankar — [Ramette 2007, PMC2121141](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2121141/)
- microeco tutorial chapter order: microtable/filter/normalise (trans_norm) ->
  composition (trans_abund, trans_venn) -> diversity (trans_alpha, trans_beta,
  trans_rarefy) -> model-based (trans_diff, trans_network, trans_nullmodel,
  trans_classifier) -> explanatory (trans_env, trans_func FAPROTAX/PICRUSt-type
  functional prediction, trans_metab) -> niche and phylogeny (trans_niche,
  trans_phylo) -> multi-omics and source tracking (trans_mst); companion
  packages meconetcomp (network comparison: modularity, topology, node/edge
  overlap, robustness, vulnerability, cohesion), mecodev (trans_ts, trans_gamma)
  and mecoturn (betaturn/taxaturn); "Other examples" include a Mantel test with
  correlation heatmap and betaNTI per group — [microeco tutorial](https://chiliubio.github.io/microeco_tutorial/)
- microeco now has a Nature Protocols workflow paper (2025) and a microeco 2
  paper (iMeta 2026) per its CRAN reference manual — [microeco CRAN manual](https://cran.r-project.org/web/packages/microeco/refman/microeco.html)
- Roettjers & Faust (FEMS Microbiol Rev 2018) network workflow: a prevalence
  filter "is unavoidable" though no guideline sets it; account for
  compositionality (CLR, SparCC, SPIEC-EASI); permutation null plus FDR
  correction for edges; network properties change substantially with the
  correlation threshold; hubs are not necessarily keystones (needs removal
  experiments); environmental heterogeneity creates spurious edges (remedies:
  include environmental variables, split data by condition); in simulations
  less than a third of edges were shared between two inference approaches and
  hub detection was poor; Spearman did better than some compositional methods
  in simulation — [Roettjers & Faust 2018](https://academic.oup.com/femsre/article/42/6/761/5061627)
- Zhou & Ning (MMBR 2017) frame assembly as selection, dispersal,
  diversification and drift, each with deterministic and stochastic parts, and
  compare null-model and neutral-model approaches for inferring stochasticity —
  [Zhou & Ning 2017, PMC5706748](https://pmc.ncbi.nlm.nih.gov/articles/PMC5706748)
- iCAMP (Ning et al., Nat Commun 2020): bins taxa phylogenetically, then per bin
  uses betaNRI for selection and modified Raup-Crick (RC) for dispersal/drift;
  on simulated communities accuracy 0.93-0.99 vs lower for whole-community
  (Stegen/QPEN) approach; implemented as `iCAMP::icamp.big` — [Ning et al. 2020 PMC7501310](https://pmc.ncbi.nlm.nih.gov/articles/PMC7501310); [iCAMP on GitHub](https://github.com/DaliangNing/iCAMP1)
- Typical thresholds used in empirical papers: |betaNTI| > 2 selection
  (homogeneous < -2, variable > +2); |betaNTI| < 2 then RCbray > +0.95 dispersal
  limitation, < -0.95 homogenizing dispersal, otherwise "undominated"/drift — 
  [Gao et al. 2020 mSystems, PMC7762797](https://pmc.ncbi.nlm.nih.gov/articles/PMC7762797/); [Kang et al. 2023 Front Microbiol, PMC10272400](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272400/)
- Shade & Stopnisek (Curr Opin Microbiol 2019) propose abundance-occupancy
  distributions to rank core membership, with a neutral model fitted to the
  abundance-occupancy relation to flag deterministically selected core taxa;
  applied in the common-bean rhizosphere paper (ISME J 2021) — [Shade & Stopnisek 2019, PubMed 31715441](https://www.pubmed.gov/31715441/); [Stopnisek & Shade 2021, PMC8397763](https://pmc.ncbi.nlm.nih.gov/articles/PMC8397763)

### Inferences
- A user guide for mieco can follow the Paliy & Shankar staging (prepare ->
  explore -> interpret/test -> discriminate) and then add the "process" layer
  (assembly, neutral, niche breadth, networks) that the microeco tutorial puts
  after diversity/environment, which is also the order seen in papers (Q2).
- The Borcard/Legendre "Numerical Ecology with R" recipe (Hellinger-transform
  -> RDA -> global test -> forward selection with double stopping criterion ->
  varpart incl. dbMEM spatial fraction) is the template behind the
  RDA/forward-selection/varpart/dbMEM chain seen in soil and aquatic papers;
  I did not re-fetch the book in this session (see Gaps).

### Gaps
- I did not fetch Borcard, Gillet & Legendre "Numerical Ecology with R" (2nd
  ed. 2018), the vegan tutorials (Oksanen "Multivariate analysis of ecological
  communities in R"), Blanchet et al. 2008 (forward selection double stopping
  criterion), Stegen et al. 2013/2015, Sloan et al. 2006, Chao et al. 2014
  (Hill numbers/iNEXT) or ampvis2/MicrobiotaProcess vignettes; claims about
  those are from domain knowledge and should be verified before citing in
  user guides.
- Paliy & Shankar's closing method-selection guidance (second half of the
  article) was not read (page truncated).

---

## Q2. What chains do recent empirical papers actually run? (20 papers)

### Takeaway
The near-universal backbone is: rarefy (or relative abundance) -> alpha
(Shannon, Chao1) with ANOVA/Kruskal/Wilcoxon -> Bray-Curtis (and/or UniFrac)
-> PCoA or NMDS -> PERMANOVA (often ANOSIM too) -> environmental drivers
(Mantel and/or RDA/db-RDA/CCA, sometimes envfit or BIOENV; forward selection
+ varpart in a minority). From ~2020 on, papers then append a "mechanism"
block in a fairly fixed order: distance-decay -> null-model assembly
(betaNTI + RCbray, or iCAMP/NST) -> Sloan neutral model -> Levins niche
breadth -> co-occurrence network (Spearman/SparCC/RMT) with Zi-Pi keystones,
robustness/vulnerability/cohesion -> random forest -> SEM. The proposed chain
"NMDS/PCoA -> PERMANOVA -> envfit/dbRDA/CCA with forward selection -> varpart
-> Mantel" is confirmed in pieces but rarely complete; Mantel is far more
common than forward selection or varpart, and envfit is used less often than
Mantel or RDA.

### Cited Findings (per-paper chains, Methods first-mention order)

| # | Paper (habitat) | Chain extracted from Methods |
|---|---|---|
| 1 | Logares et al. 2020 Microbiome, surface ocean (Malaspina) | rarefy -> UniFrac -> PERMANOVA -> varpart -> distance-decay -> Mantel -> Mantel correlogram (phylogenetic signal) -> betaNTI/NTI -> RCbray -> SparCC — [PMC7171866](https://pmc.ncbi.nlm.nih.gov/articles/PMC7171866) |
| 2 | ISME J 2022, Pacific Ocean biogeography | distance-decay -> Bray -> SparCC -> UniFrac -> phylogenetic signal -> betaNTI -> Mantel -> PCA -> RCbray -> NMDS -> ANOSIM -> PERMANOVA — [PMC9666467](https://pmc.ncbi.nlm.nih.gov/articles/PMC9666467) |
| 3 | Microbiome 2021, urban reservoir microeukaryotes | rarefy -> core -> Shannon -> NMDS (Bray) -> ANOSIM -> partial Mantel / Mantel -> random forest -> neutral model -> niche breadth -> network (SparCC) -> Zi-Pi keystones -> robustness — [PMC8176698](https://pmc.ncbi.nlm.nih.gov/articles/PMC8176698) |
| 4 | ISME J 2020, Yangtze River comammox | Bray -> NMDS -> ANOSIM -> distance-decay -> Mantel -> db-RDA/RDA -> varpart (with VIF) -> envfit -> PCoA — [PMC7490378](https://pmc.ncbi.nlm.nih.gov/articles/PMC7490378) |
| 5 | Microbiome 2021, river-to-sea continuum | rarefy -> Shannon -> distance-decay -> NMDS (Bray) -> PERMANOVA -> BIOENV -> Mantel -> LEfSe -> network (WGCNA) — [PMC8454136](https://pmc.ncbi.nlm.nih.gov/articles/PMC8454136) |
| 6 | mBio 2023, anoxic marine sediments | rarefy -> NMDS (Bray) -> PERMANOVA -> ANOSIM -> MRPP -> LEfSe -> abundant/rare split -> beta partitioning -> network (RMT/MENA) -> Zi-Pi -> robustness -> vulnerability -> iCAMP — [PMC10128000](https://pmc.ncbi.nlm.nih.gov/articles/PMC10128000) |
| 7 | Microbiome 2021, paddy soil methanogens | Shannon -> CCA with forward selection -> distance-decay -> network -> random forest -> Zi-Pi keystones -> NTI/NRI -> betaNTI — [PMC7825242](https://pmc.ncbi.nlm.nih.gov/articles/PMC7825242) |
| 8 | mSystems 2022, soil plastisphere | rarefy -> Chao1/ACE, Shannon, Faith -> PCoA (Bray, Jaccard) -> PERMANOVA -> beta partitioning -> indicator species -> network (RMT) -> cohesion -> robustness -> vulnerability -> source tracking -> NST -> iCAMP — [PMC9426546](https://pmc.ncbi.nlm.nih.gov/articles/PMC9426546) |
| 9 | mSystems 2021, continental paddy soils | functional prediction -> random forest -> occupancy -> SparCC/RMT network -> alpha -> PCoA (Bray, UniFrac) -> PERMANOVA -> core -> LEfSe -> NST -> betaNTI -> RCbray — [PMC8547477](https://pmc.ncbi.nlm.nih.gov/articles/PMC8547477) |
| 10 | Stopnisek & Shade 2021 ISME J, bean rhizosphere | core (abundance-occupancy) -> neutral model -> iCAMP -> network — [PMC8397763](https://pmc.ncbi.nlm.nih.gov/articles/PMC8397763) |
| 11 | Microbiome 2021, switchgrass rhizosphere protists | Shannon -> rarefy -> DESeq2 -> UniFrac -> PERMANOVA -> PERMDISP -> envfit -> network (RMT) -> Zi-Pi -> iCAMP -> phylogenetic signal — [PMC8082632](https://pmc.ncbi.nlm.nih.gov/articles/PMC8082632) |
| 12 | Nat Commun 2019, building materials (built env.) | occupancy -> Mantel -> Bray -> rarefy -> random forest -> NMDS -> envfit -> network (SparCC) — [PMC6467912](https://pmc.ncbi.nlm.nih.gov/articles/PMC6467912) |
| 13 | Microbiome 2021, new hospital (built env., longitudinal) | occupancy -> PCoA (UniFrac) -> ANOSIM -> Shannon -> core -> network (SparCC) — [PMC8359561](https://pmc.ncbi.nlm.nih.gov/articles/PMC8359561) |
| 14 | Microbiome 2021, saline activated sludge, 9-year series (wastewater) | rarefaction curve -> rarefy -> PCoA (Bray) -> db-RDA/RDA — [PMC8495973](https://pmc.ncbi.nlm.nih.gov/articles/PMC8495973) |
| 15 | mSystems 2024, alpine soil diazotrophs | rarefy -> iCAMP -> NTI -> RCbray -> neutral model -> niche breadth -> network (SparCC/Spearman) -> Zi-Pi -> Chao1 -> Bray -> distance-decay -> NMDS -> PERMANOVA -> random forest — [PMC10804954](https://pmc.ncbi.nlm.nih.gov/articles/PMC10804954) |
| 16 | mSystems 2026, global marine assembly and network stability | alpha -> abundant/rare split -> PERMANOVA -> PCoA (Bray) -> PERMDISP -> CCA -> varpart -> neutral model -> niche breadth -> NST -> iCAMP -> network (SPIEC-EASI) -> Zi-Pi (robustness named first in overview) — [PMC13386998](https://pmc.ncbi.nlm.nih.gov/articles/PMC13386998) |
| 17 | Sci Rep 2026, grazed soil multifunctionality | Chao1/Shannon -> beta partitioning -> NMDS -> PERMANOVA -> ANOSIM -> network (Spearman) -> robustness -> vulnerability -> cohesion -> NTI/RCbray/iCAMP/betaNTI -> neutral model -> niche breadth -> Mantel -> random forest -> multifunctionality -> mixed model -> SEM — [PMC13201645](https://pmc.ncbi.nlm.nih.gov/articles/PMC13201645) |
| 18 | Front Microbiol 2026, desert soil under photovoltaic panels | rarefy -> Shannon -> functional prediction -> NST -> betaNTI/NTI -> RCbray -> network (Spearman, WGCNA) -> robustness -> vulnerability -> PCoA -> PERMANOVA — [PMC13793466](https://pmc.ncbi.nlm.nih.gov/articles/PMC13793466) |
| 19 | Gao et al. 2020 mSystems, coastal wetland abundant vs rare (read in full) | rarefy (24,324 reads) -> abundant/rare six-category split -> two-way ANOVA on alpha -> Spearman soil vs alpha -> PERMANOVA -> varpart (vegan) -> Mantel -> PCoA (weighted UniFrac) -> distance-decay (Sorensen) and turnover rate -> abundance-occupancy -> Podani replacement/richness-difference partitioning (adespatial) -> Levins niche breadth (spaa) -> Pagel's lambda / phylogenetic Mantel correlogram -> NTI (picante ses.mntd) -> betaNTI + RCbray -> Mantel of betaNTI vs soil -> random forest (rfPermute) -> SEM (AMOS) — [PMC7762797](https://pmc.ncbi.nlm.nih.gov/articles/PMC7762797/) |
| 20 | Kang et al. 2023 Front Microbiol, Changbai Mountain soils (read in full) | ANOVA -> ANOSIM (Bray) -> Mantel -> NMDS -> Shannon/Chao1/PD -> db-RDA -> distance-decay (Sorensen, OLS on log distance, slope comparison) -> NTI/MNTD -> betaNTI/betaMNTD -> RCbray (picante); MRM and betaNTI-vs-soil regression reported in Results; random forest in a figure — [PMC10272400](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272400/) |

Additional context:
- Wu et al. 2019 Nat Microbiol (global activated sludge, ~1,200 samples, 269
  WWTPs): small global core (28 OTUs) linked to performance; turnover
  "largely driven by stochastic processes (dispersal and drift)" with
  temperature and organic input as deterministic factors; R code public at
  github.com/Linwei-Wu/Global-bacterial-diversity-in-WWTPs (Methods not read)
  — [Wu et al. 2019](https://www.nature.com/articles/s41564-019-0426-5)
- Alpine wetland grazing study (Microbiol Spectrum 2025/26) combines
  null-model and Sloan neutral model; a grassland study combines null models
  with variation partitioning (snippets only) — [doi 10.1128/spectrum.03791-25](https://doi.org/10.1128/spectrum.03791-25); [MDPI Microorganisms 9:1929](https://www.mdpi.com/2076-2607/9/9/1929)

### Inferences
- Frequency in the 20-paper sample (counting each analysis once per paper):
  PERMANOVA 12/20; NMDS 9, PCoA 8, PCA 2 (most papers use one ordination,
  a few two); ANOSIM 7; Mantel (any form) 9; distance-decay 8;
  RDA/db-RDA/CCA 5; forward selection 1 explicit (CCA, paper 7) and VIF
  screening 1 (paper 4); varpart 4; envfit 3; BIOENV 1; any assembly null
  model (betaNTI/RCbray, iCAMP or NST) 14, of which iCAMP 7 and NST 4;
  Sloan neutral model 5; niche breadth 5; phylogenetic signal 4;
  co-occurrence network 16 (SparCC 7, RMT/MENA 4, WGCNA 2, SPIEC-EASI 1,
  plain Spearman/Pearson the rest); Zi-Pi keystones 6; robustness and/or
  vulnerability 5; cohesion 2; random forest 7; SEM 2; abundant/rare split 3;
  abundance-occupancy/core 6; beta partitioning (Baselga/Podani) 4;
  indicator species 1; LEfSe 3; PERMDISP 2; MRPP 1. The sample is biased
  toward "mechanism" papers because the PMC search terms required
  betaNTI/iCAMP or network/Mantel; the unbiased population rates are in Q3.
- Order within the mechanism block: neutral model and niche breadth are
  almost always adjacent (papers 3, 15, 16, 17) and sit next to the null-model
  step (papers 15, 16, 17), in either order; networks precede or follow that
  block; random forest and SEM close the analysis (papers 15, 17, 19). Built-environment and wastewater papers are lighter (ordination +
  PERMANOVA/ANOSIM + envfit/RDA + SparCC network or core taxa) and rarely use
  phylogenetic null models.
- The "abundant vs rare" sub-community split (thresholds on relative
  abundance, e.g. Gao et al.'s six categories) is used as a factor that the
  whole downstream chain is repeated over (papers 6, 16, 19).

### Gaps
- First-mention order is an approximation; only papers 19-20 were read
  end-to-end. Ordering for 1-18 should be spot-checked before quoting
  specific sequences in the user guide.
- No shotgun-taxonomic-profile environmental paper was examined in depth;
  sampled papers are all amplicon.
- Paywalled journals (Soil Biol Biochem, Water Research, Environ Microbiol,
  ES&T) are under-represented because full text is not indexed.

---

## Q3. How often are assembly analyses, networks and variance partitioning reported together?

### Takeaway
Rarely in the population, often in the "mechanism" sub-literature. Of 12,777
environmental community papers (2019-2026, Methods indexed in Europe PMC),
6.1% mention any phylogenetic null-model assembly analysis (betaNTI, iCAMP or
NST), 17.2% a co-occurrence network and 6.9% variation partitioning. Only 43
papers (0.3%) mention all three. But the analyses cluster: 40% of
assembly-null-model papers also build a co-occurrence network, 39% also run
Mantel tests, 20% also fit the Sloan neutral model and 13% also use variation
partitioning. The backbone "ordination + PERMANOVA" is in 37% of papers;
adding a constrained ordination drops it to 7.5%, adding Mantel to 2.1%, and
the full proposed chain "NMDS/PCoA -> PERMANOVA -> RDA/CCA/db-RDA -> Mantel ->
varpart" appears in 59 papers (0.5%).

### Cited Findings
- Europe PMC search, Methods section, 2019-2026, environmental abstracts
  (query construction in Method note above); all counts from
  [Europe PMC REST search](https://www.ebi.ac.uk/europepmc/webservices/rest/search):

| Analysis mentioned in Methods | Papers | % of 12,777 |
|---|---:|---:|
| rarefaction/rarefy | 5009 | 39.2 |
| iNEXT/Hill numbers | 413 | 3.2 |
| species accumulation | 193 | 1.5 |
| Chao1 | 3161 | 24.7 |
| Shannon | 7965 | 62.3 |
| Faith PD | 200 | 1.6 |
| Bray-Curtis | 8087 | 63.3 |
| UniFrac | 1818 | 14.2 |
| Jaccard | 950 | 7.4 |
| Hellinger | 821 | 6.4 |
| NMDS | 4150 | 32.5 |
| PCoA | 5694 | 44.6 |
| PCA | 4983 | 39.0 |
| PERMANOVA | 6547 | 51.2 |
| ANOSIM | 2052 | 16.1 |
| MRPP | 166 | 1.3 |
| PERMDISP/betadisper | 1154 | 9.0 |
| SIMPER | 543 | 4.2 |
| RDA (any) | 3447 | 27.0 |
| dbRDA | 823 | 6.4 |
| CCA | 705 | 5.5 |
| DCA | 289 | 2.3 |
| forward selection | 652 | 5.1 |
| variation partitioning | 888 | 6.9 |
| hierarchical partitioning (rdacca.hp) | 188 | 1.5 |
| envfit | 623 | 4.9 |
| BIOENV | 118 | 0.9 |
| Mantel (any) | 2364 | 18.5 |
| partial Mantel | 241 | 1.9 |
| MRM | 638 | 5.0 |
| distance-decay | 268 | 2.1 |
| dbMEM/PCNM/MEM | 1022 | 8.0 |
| Procrustes | 341 | 2.7 |
| beta partition (turnover/nestedness) | 199 | 1.6 |
| nestedness NODF | 31 | 0.2 |
| RCbray / Raup-Crick | 434 | 3.4 |
| iCAMP | 240 | 1.9 |
| NST | 244 | 1.9 |
| Sloan neutral model | 349 | 2.7 |
| niche breadth | 378 | 3.0 |
| NRI/NTI | 532 | 4.2 |
| phylogenetic signal | 275 | 2.2 |
| co-occurrence network | 2194 | 17.2 |
| SparCC | 369 | 2.9 |
| RMT (MENA) | 286 | 2.2 |
| WGCNA | 401 | 3.1 |
| Gephi | 1816 | 14.2 |
| Zi-Pi | 329 | 2.6 |
| keystone | 581 | 4.5 |
| network robustness | 1520 | 11.9 |
| network vulnerability | 311 | 2.4 |
| cohesion | 800 | 6.3 |
| indicator species | 850 | 6.7 |
| LEfSe | 2236 | 17.5 |
| DESeq2 | 1853 | 14.5 |
| ANCOM | 321 | 2.5 |
| ALDEx2 | 200 | 1.6 |
| core microbiome | 466 | 3.6 |
| abundant vs rare | 525 | 4.1 |
| random forest | 2769 | 21.7 |
| SEM | 1198 | 9.4 |
| multifunctionality | 231 | 1.8 |
| functional prediction | 2683 | 21.0 |
| source tracking | 214 | 1.7 |
| PRC | 9 | 0.1 |
| Procrustes/PROTEST | 363 | 2.8 |
| Wilcoxon | 2910 | 22.8 |
| mixed models | 3221 | 25.2 |
| Spearman heatmap | 344 | 2.7 |
| C-score | 176 | 1.4 |
| abundance-occupancy | 244 | 1.9 |
| phyloseq | 2830 | 22.1 |
| vegan | 8909 | 69.7 |
| microeco | 442 | 3.5 |
| ampvis2 | 172 | 1.3 |
| picante | 624 | 4.9 |
| adespatial | 133 | 1.0 |
| igraph | 1227 | 9.6 |
| Hmisc | 698 | 5.5 |
| linkET/ggcor | 407 | 3.2 |
| ANY assembly null model (betaNTI/iCAMP/NST) | 779 | 6.1 |
| assembly null + neutral | 155 | 1.2 |
| assembly null + network | 315 | 2.5 |
| assembly null + varpart | 98 | 0.8 |
| network + varpart | 161 | 1.3 |
| assembly null + network + varpart | 43 | 0.3 |
| assembly null + neutral + network | 84 | 0.7 |
| assembly null + neutral + niche breadth | 43 | 0.3 |
| assembly null + Mantel | 307 | 2.4 |
| network + SEM | 217 | 1.7 |
| assembly null + SEM | 67 | 0.5 |
| NMDS/PCoA + PERMANOVA | 4713 | 36.9 |
| ordination + PERMANOVA + RDA/CCA/dbRDA | 961 | 7.5 |
| ordination + PERMANOVA + constrained + Mantel | 267 | 2.1 |
| ... + varpart | 59 | 0.5 |
| constrained + forward selection | 464 | 3.6 |
| constrained + varpart | 433 | 3.4 |
| correlogram | 82 | 0.6 |
| betaNTI | 542 | 4.2 |
| SPIEC-EASI | 224 | 1.8 |
| network + random forest | 368 | 2.9 |
| network + keystone | 380 | 3.0 |

- A narrower query (betaNTI in Methods AND "neutral community model" in Methods
  AND "network" in Methods, 2019-2026, any habitat) returned 69 papers —
  [Europe PMC REST search](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=(METHODS:%22betaNTI%22%20OR%20METHODS:%22%CE%B2NTI%22)%20AND%20METHODS:%22neutral%20community%20model%22%20AND%20METHODS:%22network%22%20AND%20PUB_YEAR:[2019%20TO%202026]&format=json&pageSize=1&resultType=idlist)

### Inferences
- Tier 1 (in roughly a third or more of papers): rarefy (39%), Shannon
  (62%), Bray-Curtis (63%), PCoA (45%) / PCA (39%) / NMDS (33%), PERMANOVA
  (51%), vegan (70%). These define the default chain any user guide should
  open with.
- Tier 2 (10-30%): RDA (27%), Chao1 (25%), mixed models (25%), Wilcoxon
  (23%), random forest (22%), functional prediction (21%), Mantel (18.5%),
  LEfSe (17.5%), co-occurrence networks (17%), ANOSIM (16%), DESeq2 (14.5%),
  UniFrac (14%), Gephi (14%).
- Tier 3 (3-10%): SEM (9%), PERMDISP (9%), dbMEM/PCNM (8%, inflated by
  "MEM"), Jaccard (7%), variation partitioning (7%), indicator species (7%),
  db-RDA (6%), Hellinger (6%), CCA (5.5%), forward selection (5%), MRM (5%,
  inflated by "MRM"), envfit (5%), keystone (4.5%), SIMPER (4%), betaNTI
  (4%), NRI/NTI (4%), abundant-vs-rare (4%), core microbiome (3.6%), RCbray
  (3.4%), iNEXT/Hill (3%), niche breadth (3%), WGCNA (3%), SparCC (3%).
- Tier 4 (< 3%): Sloan neutral model (2.7%), Zi-Pi (2.6%), ANCOM (2.5%),
  network vulnerability (2.4%), DCA (2.3%), RMT/MENA (2.2%), phylogenetic
  signal (2.2%), distance-decay phrase (2.1%, under-counted: many papers write
  "distance-decay relationship" only in Results), iCAMP (1.9%), NST (1.9%),
  partial Mantel (1.9%), SPIEC-EASI (1.8%), multifunctionality (1.8%), source
  tracking (1.7%), beta partitioning (1.6%), Faith PD (1.6%), rdacca.hp
  (1.5%), species accumulation (1.5%), C-score (1.4%), MRPP (1.3%), BIOENV
  (0.9%), Mantel correlogram (0.6%), NODF (0.2%), PRC (0.1%).
- Forward selection is reported with a constrained ordination in 464 papers,
  about 13% of the 3,447 RDA papers: the Borcard/Legendre recipe is a
  minority practice; most papers run RDA/CCA on all (or VIF-pruned) variables
  and then Mantel.
- iCAMP + NST together (484 mentions) are now about as common as whole-
  community betaNTI (542), consistent with the post-2020 shift seen in the
  20-paper sample (7 iCAMP, 4 NST vs 9 betaNTI/RCbray).
- "Robustness" (11.9%) and "cohesion" (6.3%) counts are inflated by
  unrelated uses of those words; true network-robustness/cohesion use is
  probably close to the vulnerability figure (2.4%).
- Tool mentions: microeco 442 (3.5%) vs phyloseq 2,830 (22%) and ampvis2 172
  (1.3%); linkET/ggcor (Mantel-heatmap figures) 407 (3.2%); Hmisc (rcorr
  Spearman network edges) 698 (5.5%); igraph 1,227 (9.6%).

### Gaps
- Text-mention counts: "MEM", "MRM", "NST", "VPA", "RDA" and "Sloan" can match
  unrelated text; "Mantel" includes partial Mantel and Mantel correlograms.
  Treat these as approximate.
- No time trend computed (per-year counts would show the post-2020 rise of
  iCAMP/NST and cohesion).

---

## Q4. Mapping every step to mieco, and what mieco lacks

### Takeaway
mieco covers the whole classical backbone and most of the "mechanism" block.
The commonly used steps it lacks are: iCAMP-style phylogenetic-bin
assembly and NST/MST stochasticity ratios; RMT (MENA) thresholding and plain
Spearman/Pearson correlation networks with p-values/FDR; WGCNA modules;
abundant/rare sub-community classification; hierarchical partitioning
(rdacca.hp); DCA / gradient length; distance-decay slope regression and
comparison; SEM; multifunctionality indices; phylogenetic signal of niche
preferences (Blomberg K/Pagel lambda); functional prediction (FAPROTAX,
PICRUSt2 - likely out of scope); FEAST source tracking.

### Cited Findings
Step-by-step mapping (evidence of use = papers in Q2 table, counts in Q3):

| Step (as written in papers) | Typical tool in papers | mieco | Notes |
|---|---|---|---|
| Rarefaction to even depth | vegan rrarefy, QIIME2 | `rarefy` | Paper 19: 24,324 reads — [PMC7762797](https://pmc.ncbi.nlm.nih.gov/articles/PMC7762797/) |
| Rarefaction curves | vegan rarecurve | `rarefaction_curve` | Paper 14 — [PMC8495973](https://pmc.ncbi.nlm.nih.gov/articles/PMC8495973) |
| Coverage-based Hill extrapolation | iNEXT | `hill_extrapolation` | |
| Species accumulation / pool | vegan specaccum, specpool | `species_accumulation`, `species_pool` | |
| Alpha (Shannon, Chao1, ACE, Faith PD) + ANOVA/Kruskal/Wilcoxon/LMM | vegan, picante, base R | `alpha_div`, `shannon`, `chao1`, `ace`, `faith`, `alpha_test`, `alpha_lm` | |
| Bray-Curtis, Jaccard/Sorensen, UniFrac (w/uw) | vegan, phyloseq, GUniFrac | `bray`, `jaccard`, `sorensen`, `weighted_unifrac`, `unweighted_unifrac`, `generalized_unifrac` | |
| PCoA / NMDS / PCA | vegan, ape | `pcoa`, `nmds`, `pca` | |
| DCA (gradient length check before RDA vs CCA) | vegan decorana | **missing** (plan `plans/dca.md` exists) | Used by ~2% of papers (Q3) |
| PERMANOVA / ANOSIM / MRPP / PERMDISP | vegan adonis2, anosim, mrpp, betadisper | `permanova`, `anosim`, `mrpp`, `permdisp` | |
| SIMPER | vegan simper | `simper` | |
| RDA / CCA / db-RDA / CAP | vegan | `rda`, `cca`, `dbrda`, `capscale` | |
| VIF screening before constrained ordination | vegan vif.cca | check whether `rda`/`cca` report VIF | Paper 4 — [PMC7490378](https://pmc.ncbi.nlm.nih.gov/articles/PMC7490378) |
| Forward selection (ordiR2step / forward.sel) | vegan, adespatial | `forward_select` | Paper 7 — [PMC7825242](https://pmc.ncbi.nlm.nih.gov/articles/PMC7825242) |
| Variation partitioning | vegan varpart | `varpart` | Papers 1, 4, 16, 19 |
| Hierarchical partitioning of constrained R2 | rdacca.hp | **missing** | 1.5% of papers (Q3) |
| envfit / BIOENV | vegan | `envfit`, `bioenv` | |
| Mantel / partial Mantel / Mantel correlogram / MRM | vegan, ecodist | `mantel`, `mantel_partial`, `mantel_correlogram`, `mantel_regression` | |
| Mantel "heatmap" (env vs community Mantel r with env-env correlations) | linkET/ggcor | `mantel` (+ plotting) | microeco tutorial example — [microeco tutorial](https://chiliubio.github.io/microeco_tutorial/) |
| Distance-decay (similarity vs log geographic distance, OLS slope, slope comparison) | vegan + lm/lsmeans | partial: distances + `mantel`; **no dedicated DDR slope/comparison** | Paper 20 — [PMC10272400](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272400/) |
| dbMEM/PCNM spatial eigenvectors, Moran's I | adespatial, ape | `dbmem`, `moran_i` | |
| Procrustes / PROTEST | vegan | `procrustes`, `procrustes_test` | |
| Turnover vs nestedness (Baselga) / replacement vs richness difference (Podani) | betapart, adespatial beta.div.comp | `beta_partition`, `beta_partition_multi` | Paper 19 used adespatial (Podani) |
| NODF nestedness | vegan nestednodf | `nodf`, `weighted_nodf`, `nodf_test` | |
| NRI/NTI (ses.mpd/ses.mntd) | picante | `mpd_ses`, `mntd_ses` | |
| betaNTI + RCbray (Stegen) | picante + Stegen scripts, iCAMP qpen | `beta_nti`, `raup_crick_bray`, `assembly_processes` | |
| iCAMP bin-level process fractions | iCAMP icamp.big | **missing** (bin level) | 7 of 20 papers; claimed higher accuracy — [Ning et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7501310) |
| NST / MST stochasticity ratio | NST (tNST, pNST) | **missing** | Papers 8, 9, 16, 18 |
| Mantel of betaNTI vs environmental differences | vegan mantel | `mantel` on `beta_nti` output | Paper 19 |
| Sloan neutral community model | Burns et al. script, MicEco, iCAMP | `neutral_model` | |
| Levins niche breadth; generalist/specialist permutation | spaa, EcolUtils spec.gen | `niche_breadth`, `niche_breadth_test` | |
| Phylogenetic signal of niche preferences (Mantel correlogram, Pagel lambda, Blomberg K) | vegan mantel.correlog, phytools, picante | partial: `mantel_correlogram`; **no K/lambda** | Papers 1, 2, 11, 19 |
| Abundant vs rare (conditionally rare/abundant) classification | custom thresholds | **missing** | Papers 6, 16, 19 |
| Abundance-occupancy core | Shade & Stopnisek code | `core_features`, `core_abundance` (check abundance-occupancy ranking + neutral fit) | Paper 10 |
| Co-occurrence network: Spearman/Pearson r + p (FDR) thresholds | Hmisc rcorr, psych, WGCNA corAndPvalue, igraph | partial: `assoc_network` accepts a correlation matrix; **no built-in Spearman/Pearson edge test** | most common inference (Q3) |
| SparCC / SPIEC-EASI / SECOM | FastSpar, SpiecEasi, ANCOMBC | `sparcc`, `spiec_easi_mb`, `spiec_easi_glasso`, `secom_*` | |
| RMT threshold (MENA/iNAP) | MENAP, iNAP | **missing** | Papers 6, 8, 9, 11 |
| WGCNA modules | WGCNA | **missing** | Papers 5, 18 |
| Topology (modularity, degree, clustering, path length), vs random networks | igraph, Gephi | `assoc_network` (check random-network comparison) | |
| Zi-Pi roles, keystones/hubs | igraph + custom | `assoc_network` roles, `plot_roles` | |
| Robustness / vulnerability | Yuan et al. 2021 scripts | `assoc_network_robustness`, `assoc_network_vulnerability` | |
| Cohesion | Herren & McMahon scripts | `assoc_cohesion` | |
| Network comparison | meconetcomp, NetCoMi | `assoc_network_compare`, `assoc_network_diff` | |
| Indicator species, LEfSe, DESeq2, ANCOM(-BC) | indicspecies, LEfSe, DESeq2 | `indicator_species`, `lefse`, `deseq2`, `ancom`, `ancombc` | |
| Random forest (predict env or rank taxa) | randomForest, rfPermute | `random_forest` | |
| SEM / piecewiseSEM / PLS-PM | lavaan, piecewiseSEM, AMOS, plspm | **missing** | Papers 17, 19 |
| Multifunctionality index | averaging / multifunc | **missing** | Paper 17 |
| Functional prediction | FAPROTAX, PICRUSt2, FUNGuild | **missing** (likely out of scope) | Papers 9, 18 |
| Source tracking | SourceTracker, FEAST | `sourcetracker` (FEAST missing) | Paper 8 |
| Principal response curves | vegan prc | `principal_response_curves` | rare in practice (Q3) |

### Inferences
- Highest-value gaps by observed use: (1) a plain correlation network with
  permutation/FDR edges (Hmisc-style Spearman networks are mentioned in more
  papers than SparCC or SPIEC-EASI; the usual cut-offs, often quoted as
  |r| > 0.6 and p < 0.01, were not tallied here) and optionally RMT
  thresholding; (2) iCAMP bin-level
  and NST stochasticity ratios, now as common as whole-community
  betaNTI/RCbray in recent papers; (3) abundant/rare classification helper;
  (4) rdacca.hp-style hierarchical partitioning; (5) distance-decay helper
  (slope, permutation test of slope differences); (6) DCA; (7) SEM is common
  but is a general statistics tool outside mieco's niche.

### Gaps
- I did not verify from source code whether mieco's `rda`/`cca` report VIF,
  whether `assoc_network` compares topology against random networks, or
  whether `core_features` implements the Shade & Stopnisek abundance-occupancy
  ranking; these are marked "check" above.
