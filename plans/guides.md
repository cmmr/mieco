# Workflow guides: pkgdown article outlines

Sixteen pkgdown articles (not vignettes) are outlined in
`vignettes/articles/_guide_<slug>.Rmd`. Each runs one end-to-end analysis
with mieco on a public dataset and, where a paper is the source,
reproduces that paper's analysis. They come from the workflow literature
review in
[reports/Microbiome analysis workflows and datasets.md](reports/Microbiome%20analysis%20workflows%20and%20datasets.md)
(2026-12-03).

pkgdown skips files whose names start with `_`, so the outlines stay off
the site. **To publish one,** finish it, then
`git mv vignettes/articles/_guide_<slug>.Rmd vignettes/articles/guide_<slug>.Rmd`.


## Where the data live

The guides' data will be hosted on **atima**
(<https://atima.research.bcm.edu>) once its revamp is complete. The guides'
code will fetch each table from atima's public REST API with
`download.file()` (or another URL fetch) as `.csv.gz` or a similarly easy
format, and readers who follow a guide start the same way. mieco never
ships the data: neither the R package nor the GitHub repository carries it.
So the data add nothing to mieco's size, and the data licences do not bind
mieco's package or repository.

This supersedes what the outlines say about committing data files to
`vignettes/articles/guide_<slug>/`, the ~5 MB size budget, trimming for
size, and redistributing data in this repository. Ignore those parts of
each outline. Their facts about sources, filtering and gotchas still hold.
Each source's licence still governs how atima hosts and credits it
(attribution for CC BY, the terms of CC BY-NC and GPL deposits, and
deposits with no licence), so the outlines' licence notes become questions
for atima's hosting, not for mieco.

The session that writes a guide still does the first data acquisition and
preparation. Its output is the files that atima will host.


## How each guide gets finished

1. **Data session.** Read the outline's "Data preparation" section. Write
   `vignettes/articles/guide_<slug>/prepare_data.r`, which downloads the
   sources and writes plain files for atima to host, so neither the
   article nor its readers need rbiom. The script is code and belongs in
   the repository. The files it writes do not: write them outside the
   repository and never commit them. Produce the tables the outline lists,
   in the format atima's API will serve (`.csv.gz` or similar):
   - counts: **samples x features** (mieco's default `margin = 1L`),
     first column `sample`, integer counts. The outlines call this file
     `counts.rds`.
   - `metadata`: one row per sample, first column `sample`.
   - `taxonomy`, `tree.nwk`, and any other tables the outline lists.

   Keep the full data the paper used. Do not trim for size. The prep
   script may use any package, because it runs once and is not part of
   mieco. Record each source's licence and citation beside the files, for
   atima to show.
2. **Prerequisites.** Implement the guide's blocking prerequisites (table
   below) before compiling the article. Optional ones become sections
   that are added once they exist.
3. **Writing session.** Turn the outline's "Analysis chain" and "Article
   outline" into executable chunks. They start by fetching each table
   from atima, e.g.
   `tmp <- tempfile(fileext = '.csv.gz'); download.file(url, tmp, mode = 'wb')`,
   then `read.csv(tmp)` and `as.matrix()` for the counts. Until atima
   serves the files, develop against the local copies the data session
   wrote, and switch to the atima URLs before the article is renamed for
   publishing. Compare each result with the published value the outline
   gives. Building these articles with pkgdown then needs network access
   to atima. R CMD check is unaffected, because `vignettes/articles` is
   build-ignored.


## The guides

| Slug | Workflow | Source paper and data | Kind | Blocking prerequisites | Data licence (for atima hosting) / size |
|:-----|:---------|:----------------------|:-----|:-----------------------|:---------------------------|
| `host_backbone` | Host core chain: rarefaction, composition, alpha + tests, Bray/UniFrac, PCoA, PERMANOVA + PERMDISP, DA | Caporaso 2011; QIIME 2 Moving Pictures tutorial (release 2026.10) | both | none | Tutorial data have no stated licence |
| `community_typing` | `valencia()` CSTs; `dmm()`, `enterotype()` | France 2020 (VALENCIA training set); Holmes 2012 twins; Arumugam 2011 | both | none | VALENCIA MIT; `Twins.csv` LGPL; EMBL enterotype tables have no licence |
| `low_biomass` | `decontam()`, `sourcetracker()` | Callahan 2017 / Davis 2018 (SDR yb681vm1809); Karstens 2019 mock dilutions | both | none | SDR CC BY-SA 3.0; DNA concentrations only in an unlicensed GitHub repo |
| `power` | `alpha_power()`, `permanova_power()`, `composition_power()` | ECAM month 6 as pilot data; La Rosa 2012, Kelly 2015 | guide | none | Tutorial data have no stated licence |
| `longitudinal` | Mixed models, first differences/distances, volatility, NMIT, feature volatility, maturity index | Bokulich 2016, 2018; QIIME 2 longitudinal tutorial | both | none | Tutorial data have no stated licence |
| `meta_analysis` | Blocked Wilcoxon + gFC, batch correction, LASSO with study transfer and LOSO | Wirbel 2019 (Zenodo 3517209; integer mOTU counts) | both | **98** (stratified Wilcoxon, gFC), **100** (`elastic_net()`) | CC BY 4.0 |
| `multi_omics` | Taxa x metabolites: DA, `cross_assoc()`, Procrustes/Mantel, `diablo()`, random forest | Franzosa 2019 (borenstein-lab curated repo) | both | none | Repo MIT; metabolite table 12.5 MB (over budget) |
| `machine_learning` | `random_forest()`, `coda_lasso()`, classifier evaluation | Duvallet 2017 (MicrobiomeHD: Gevers, Baxter, Schubert) | both | none for the reproduction; 100 and 101 for the best-practice half | MicrobiomeHD CC BY-NC 4.0 |
| `coda` | Zeros, log ratios, Aitchison/RPCA, ALDEx2-style and ANCOM-family DA, MD-index, signatures, proportionality | Gevers 2014 RISK (MicrobiomeHD stool) + selbal/coda4microbiome `Crohn` biopsy table | both | none | MicrobiomeHD CC BY-NC; selbal GPL-3; coda4microbiome MIT |
| `env_backbone` | Alpha vs drivers, PERMANOVA per variable, RDA, Mantel distance-decay, core and CRAT taxa | Dueholm 2022 MiDAS 4 (figshare 16566408 + authors' scripts) | both | none | figshare shows no licence; ASV level may exceed budget |
| `env_assembly` | betaNTI/RCbray, iCAMP, NST, neutral model, niche breadth, networks | Ning 2020 grassland warming (iCAMP1 GitHub) | both | **117** (`icamp()`) for the headline result | Repo GPL-2 |
| `marine_gradient` | Alpha vs temperature, ordination, CCA/RDA + forward selection, varpart with dbMEM, Mantel | Sunagawa 2015 Tara miTAG (Zenodo 24029786) | both | none | CC BY 4.0 |
| `global_survey` | Alpha by habitat and vs pH/temperature, UniFrac PCoA, nestedness, core | Thompson 2017 EMP 2k subset | both | none | CC BY / BSD-3; 7-9 MB, needs a `dgCMatrix` |
| `plant_timeseries` | PERMANOVA, PRC, neutral model per compartment, random-forest plant age | Edwards 2018 rice (Dryad 7q7k1) | both | none | CC0; Dryad needs a manual download |
| `freshwater_networks` | Time series and networks (SparCC, SPIEC-EASI, roles, comparison, robustness) | Linz 2017 bog lakes (CRAN OTUtable) | both | none | OTUtable GPL-3 |
| `coral_phylosymbiosis` | Faith PD, UniFrac, Mantel against host phylogeny | Pollock 2018 GCMP Australia | both (partial) | none for phylosymbiosis; cophylogeny needs Bayesian GLMMs (out of scope) | figshare and GitHub have no licence |

"Kind" is *both* when the article is a workflow guide and a reproduction
of the paper.

With the data on atima, size no longer matters for mieco, and the licence
column only shapes how atima hosts and credits each source. Guides with
no blocking prerequisite and an open licence are still the easiest
place to start: `marine_gradient`, `plant_timeseries`, `global_survey`
and `community_typing` (VALENCIA part).


## Prerequisites by TODO item

Planned items the outlines use. **Bold** marks a guide that is blocked
without the item.

| Item | Function | Guides |
|--:|:--|:--|
| 86 | `assoc_spearman()`, `assoc_pearson()` | coda, env_assembly, freshwater_networks, multi_omics |
| 98 | paired and stratified tests, gFC | **meta_analysis**, host_backbone |
| 100 | `elastic_net()` | **meta_analysis**, machine_learning, coda, marine_gradient |
| 101 | precision-recall, `plot_pr()` | machine_learning, meta_analysis, multi_omics |
| 103 | `abundance_classes()` | env_backbone |
| 104 | ✓ `varpart_hierarchical()` (done 2026-12-21) | env_backbone, marine_gradient |
| 105 | `distance_decay()` | env_backbone, env_assembly, freshwater_networks, marine_gradient |
| 106 | `dysbiosis_score()` | coda |
| 107 | ✓ `vif()` (done 2026-12-15) | env_backbone, marine_gradient |
| 108 | `feast()` | low_biomass |
| 109 | `assoc_rmt()` | env_assembly, freshwater_networks |
| 110 | `stochasticity_ratio()` | env_assembly |
| 111 | `phylo_signal()` | env_assembly, coral_phylosymbiosis (its patristic-distance helper) |
| 112 | `assoc_network_random()` | env_assembly, freshwater_networks |
| 113 | `core_occupancy()` | env_backbone, global_survey, host_backbone |
| 114 | `percentile_norm()` | meta_analysis |
| 115 | `coinertia()` | multi_omics |
| 117 | `icamp()` | **env_assembly** |
| 119 | `halla()` | multi_omics |
| 120 | `ctf()` | longitudinal |
| 123 | `dca()` | marine_gradient |

Suggested build order for the blocked guides: 98 and 100 unblock
`meta_analysis`; 111 then 117 unblock `env_assembly`.


## Gaps the outlines found that are not planned

In scope for mieco but not yet in `TODO.md`. None blocks a guide; each
outline gives a workaround.

| Gap | Guide | Workaround in the outline |
|:----|:------|:--------------------------|
| Whole-subject (whole-plot) permutations in `permanova()` for unbalanced repeated measures | longitudinal | Test between-subject factors per month and with `nmit()` |
| Permutation test for `cca()`; CCA in `forward_select()` | marine_gradient | Test with RDA / db-RDA |
| Mantel / MRM on a subset of pairs, with restricted permutations | env_assembly | Base R on the pair table |
| `rfcv()`-style recursive feature elimination for `random_forest()` | plant_timeseries | A loop in the article |
| ROC results and `plot_roc()` for `coda_lasso()` / `elastic_net()`; repeated CV folds; SIAMCAT's lambda rule | machine_learning, meta_analysis | Base R on out-of-fold predictions; loop over seeds |
| One-sided `alternative` in `da_wilcoxon()` | low_biomass | Halve the two-sided p |
| ~~Great-circle (haversine) distances between sites~~ **Closed 2026-12-16: `geo_dist()` (item 131)** | env_backbone | Was: a 4-line helper |
| ~~Compact letter display for pairwise tests~~ **Closed 2026-12-15: `pairwise_letters()` (item 126), and `plot_box(letters = TRUE)`** | env_backbone | Was: presentation only; leave out |
| Time-lagged associations (LSA) | freshwater_networks | SparCC and SPIEC-EASI instead |
| mdFDR for pooled pairwise tests | global_survey | `alpha_kruskal(pairwise =)` |
| Simulation-based DA power; repeated-measures power | power | Named as a gap in the article |
| Moran's I correlogram by phylogenetic distance class | coral_phylosymbiosis | A loop over `moran_i()` |
| Per-class DMM likelihoods (DMM as a classifier); prediction strength; Davies-Bouldin | community_typing | `random_forest()`; `hclust()` |

Smooth curves whose smoothness the data choose (GAMs): `alpha_gam()`
(item 134, mgcv, 2026-12-16) fits them where a guide fits a spline with
`alpha_lm(~ splines::ns(x, 3))` (global_survey's richness along pH and
temperature, marine_gradient's along temperature, plant_timeseries' along
age); the guides keep their `ns()` steps and may show `alpha_gam()`
beside them.

Trends across ordered groups: `alpha_clme()` (item 135, 2026-12-22), for
the human_macs_hiv case study's CLME tests (still to be added to the
article: plans/clme.md, section 7).

Out of scope (general statistics or excluded by TODO.md's history), so
the guides leave these out or use base R: logistic and Bayesian GLMMs
(community_typing, coral_phylosymbiosis cophylogeny), beta regression
and per-OTU binomial GLM splines (plant_timeseries), Laplace/Gaussian
curve fits (global_survey: base `nls()`), functional prediction
(PICRUSt copy-number correction).


## Notes for every guide

- `.qza` files are zip archives; the BIOM inside is HDF5 BIOM 2.1. The
  prep script reads it with any HDF5 or BIOM reader. Only the prep script
  needs one.
- Package-bundled data (OTUtable, DirichletMultinomial, selbal,
  coda4microbiome) must not become new Suggests (no-new-dependencies
  rule). The prep script converts their files, with their licence, for
  atima to host.
- Several outlines record discrepancies between a paper's text and its
  code or supplement, and errors in authors' scripts. They propose
  reproducing the published value first, then showing the corrected
  analysis.
- `R/data.r` documents `ex_counts` as "4 samples (columns) x 6 genera
  (rows)", but the matrix is 4 samples (rows) x 6 genera (columns).


## Case studies (published 2026-12-15)

Four articles, `vignettes/articles/case_<slug>.Rmd`, each repeat a recent
CC BY paper's analysis with mieco and check it against the paper and the
reference packages the authors used. They are separate from the sixteen
guides above. Each has a `case_<slug>/reference.r` (any package; run once)
and its `reference_output.txt`, the provenance of the reference values
hard-coded in the article. The articles use only base R and mieco, and end
with `stopifnot(all.equal())` checks, so the site build fails if mieco
drifts from the reference.

**Data hosting.** atima does not serve files yet, so these articles
download from the original deposits at build time (figshare file URLs,
GitHub raw URLs pinned to a commit). Switch them to atima with the guides.

| Slug | Paper | Data | Methods checked |
|:-----|:------|:-----|:----------------|
| `soil_succession` | Saltonstall 2025, Microbiol Spectr, doi:10.1128/spectrum.01931-24 | figshare 10.25573/data.27934533.v1, CC BY 4.0 | rarefaction, Shannon, Kruskal-Wallis, compact letters, PCoA, PERMANOVA with soil terms, pairwise PERMANOVA, PERMDISP, ANOSIM |
| `animal_elephants` | Keady 2021, Anim Microbiome, doi:10.1186/s42523-021-00146-9 | figshare collection 5433837, CC BY 4.0 | core ASVs, PERMANOVA with strata, PERMDISP, PCoA, Mantel, envfit, Faith PD, UniFrac, TITAN |
| `aquatic_saline_lakes` | Szabo 2025, Limnol Oceanogr Lett, doi:10.1002/lol2.70088 | GitHub attiszabo/MatterOfSalt, MIT | PERMANOVA, Mantel, NMDS, envfit, ordisurf, dbMEM, forward selection, varpart, indicator species |
| `human_macs_hiv` | Lin 2024, Commun Biol, doi:10.1038/s42003-024-06816-z | GitHub FrederickHuangLin/Gut-Microbiome-and-Sexual-Behavior, MIT | richness models, PCoA, pairwise PERMANOVA, ANCOM-BC2 (status and trend) |

### Gaps the case studies found

None is a wrong result. Each article works around its gap in base R.

| Gap | Case study | Note |
|:----|:-----------|:-----|
| ~~`ancombc2()` cannot take sampling fractions or a bias estimate from another table~~ **Closed 2026-12-15: `ancombc2(bias_counts =)`** | human_macs_hiv | ANCOMBC's `tax_level` estimates both from the ASV table and fits the aggregated table with them, and estimates bias before dropping structural zeros. Aggregating first, as the docs advised, moved lfc by about 0.11 here and changed the significant taxa (15 against the paper's 10, 9 shared). With the ASVs as `bias_counts` the article now reproduces the authors' saved status result (lfc to 5e-7, the same 10 BY taxa, 38 with p < 0.05) and the trend test's W to 4e-5 (ANCOMBC's CVXR precision); the 20 published trend taxa all have p < 0.05, and 2 of the 3 BY taxa pass (B. uniformis has bootstrap p 0.002 against the paper's 0). Fitting the 109 non-structural-zero taxa with the 119 as `bias_counts` reproduces ANCOMBC's `tax_level = NULL` run (W to 9e-5, was 2e-3). |
| No exported tree pruning; the root kept by `faith()` and UniFrac is undocumented | animal_elephants | **Done (2026-12-15):** `prune_tree()` (`root = "mrca"`, the default, roots at the kept tips' MRCA as ape, phyloseq and picante do; `"keep"` keeps the root and the stem), and the `tree` docs and `?root_midpoint` say that absent tips don't move the root; the article uses `prune_tree()`. Was: phyloseq prunes to the table's tips and re-roots, so results differ when the tree has extra tips. `read_tree('((A:1,B:1):1,C:5);')` with only A and B present: `unweighted_unifrac()` 0.667 against phyloseq's 1. |
| ~~No TITAN (threshold indicator taxa analysis)~~ **Closed 2026-12-15: `titan()` (item 125)** | animal_elephants | The paper's Fig. 5 (African elephants along prolactin, 257 ASVs, default settings) was "not attempted: not in mieco". The article now reruns it from the authors' code and compares with TITAN2 2.4.4 (`reference_titan.r`); the other hormones' TITAN runs are not in the authors' code. |
| `?permdisp` understates how far `vegan::betadisper()`'s spatial median is off | animal_elephants, soil_succession | Distances off by up to 1e-4 and F by 2.4e-4 here; the docs say about 1e-5. |
| ~~No great-circle distance helper (already listed above)~~ **Closed 2026-12-16: `geo_dist()` (item 131)** | animal_elephants, aquatic_saline_lakes | Both articles now use it. The saline-lakes article gives `radius = 6378.137` (geosphere's `distHaversine()` default; `geo_dist()`'s is the mean radius, 6371.0088 km), so the distance-decay slope still matches vegan/geosphere to 1e-8 and the Mantel r to 2e-11. The elephant article now also reproduces the authors' geodist geodesic Mantel tests with `geo_dist(method = 'geodesic')` (GeographicLib, as geodist), besides the haversine ones. Was: a base-R haversine in both. |
| ~~No `vif()` (item 107)~~ **Closed 2026-12-15: `vif()`** | aquatic_saline_lakes | The article now takes the VIFs from `vif(rda(counts, ~ ., data = vars))` and checks all four sets against `vif.cca()` in `reference_output.txt`: the 14 variables of the 115 complete samples to 4e-11 relative (VIFs up to 3.3e5, from a nearly singular design), and the three sets of the 332 samples to the 7 digits printed there. Was: `diag(solve(cor(x)))`. |
| ~~No `ordisurf()` (Fig. 2A's salinity contours)~~ **Closed 2026-12-16: `ord_surface()` (item 133)** | aquatic_saline_lakes | The article now draws the contours with `ord_surface()` and `plot(add = TRUE)` on the NMDS, and checks the surface on the PCoA of the same distances against `ordisurf()` in `reference_output.txt` (n, edf, F, R², deviance explained, REML score, scale and the fitted range, to the 10 digits printed). The authors' `MDSrotate()` is still not in mieco; in vegan it moves the surface's edf by 0.001 (7.959 against 7.958). Was: listed as not reproduced. |
| No permutation `anova()` for `rda()` | aquatic_saline_lakes | `permanova(euclidean(x, norm = 'hellinger'), ~ X + Condition(Z))` gives the same F. |
| `envfit()` returns p = NA for a constant column; vegan gives 1 | aquatic_saline_lakes | |
| `alpha_kruskal(unname(x), ...)` labels the metric "x" | soil_succession | |
| ~~No compact letter display~~ **Closed 2026-12-15: `pairwise_letters()` (item 126)** | soil_succession | Fig. 3a's letters (a, ab, b) disagree with the text and the FDR-adjusted pairwise Wilcoxon tests (a, a, b). The article now shows mieco's letters next to the figure's, and that Bonferroni adjustment (the paper's choice for pairwise PERMANOVA) gives the figure's letters. |
| ~~`alpha_lm()` and `da_lm()` fit mixed models by REML only: no maximum likelihood, no likelihood for `ranova`-style tests of the random term~~ **Closed 2026-12-15: `reml = FALSE`, the `log_lik` / `aic` / `bic` attributes and `by = 'random'` (item 127).** **Closed 2026-12-16 too: `statistic = 'lrt'` and `'wald'` (item 128); and `backward_select()` (item 129), `lmerTest::step()`'s backward elimination, which replaces the article's 25-line `lmm_step()` helper.** | animal_elephants | The article now reproduces the paper's `ranova()` tests of zoo in both species (log-likelihoods to 1e-9) and `lmerTest::step()`'s ML selections of Tables S5 and S6 (same terms in the same order; F and p to 3e-7 relative, the final African model to 1e-9). The per-ASV models (ML fits with `car::Anova()` Wald chi-square tests) are now reproduced with `da_lm(by = 'margin', statistic = 'wald', reml = FALSE, norm = 'none')` on log(proportion + 1): the paper's 78 African and 285 Asian ASV-variable pairs exactly, plus 17 Asian pairs where lme4's default fit of ASV112 stopped on the boundary 4.2 log-likelihood units below the maximum (polished lme4 agrees with mieco). |
| ~~No feature filter by abundance and prevalence~~ **Closed 2026-12-16: `filter_features()` (item 132, the owner's request)** | aquatic_saline_lakes, human_macs_hiv, animal_elephants | The articles filtered features with base R: `colSums(x > 25) >= 1 & colSums(x > 0) >= 3` (aquatic_saline_lakes, the owner's example: two calls, `filter_features(filter_features(x, detection = 26), prevalence = 3)`), ANCOM-BC's `prv_cut`, `colMeans(x > 0) >= 0.1` (human_macs_hiv: `prevalence = 0.1`), and `colSums(x) > 0` (the default). They now call `filter_features()`, with the same results. animal_elephants' summed proportions above 0.05 in at least five samples stayed base R until item 136 (2026-12-17) gave `filter_features()` a `total`: `filter_features(p, total = 0.05 / nrow(p), prevalence = 5)` on the proportions, checked against the authors' rule. Filtering samples by depth (ANCOM-BC's `lib_cut`) stays base R. |
| CLME constrained trend tests | human_macs_hiv | Not in mieco. **Planned 2026-12-16: `alpha_clme()` (item 135, [clme.md](clme.md)).** CLME 2.0-13 with the authors' seed reproduces every published CLME p-value of the alpha diversity and main cytokine figures but Shannon's increasing one (0.806 against 0.804) ([clme_reference_output.txt](clme_reference_output.txt)). The increasing-trend p-values for richness and Shannon (0.793, 0.804) are rounding noise from a fit that pools all four groups, where the exact p is 1; and CRP's G4 − G3 "p = 0.049" is 0.063 with 10,000 bootstrap samples. The article still lists CLME's values. |
