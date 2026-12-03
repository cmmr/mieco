# Host-associated microbiome datasets with downloadable counts + metadata (for mieco user guides)

Verification date: 2026-12-03. "Verified" below means the file or listing was reached
over HTTP in this session (HTTP 200/206 on the exact URL, a Zenodo API file list, a
GitHub API directory list, or the head of a small metadata file). Nothing large was
downloaded. Statements marked "(background, not re-verified)" come from prior knowledge
of the papers and should be checked before a guide quotes them.

mieco functions referenced are taken from the current `NAMESPACE` exports
(D:/Dropbox/Baylor/GitHub/mieco/NAMESPACE), e.g. `alpha_div`, `alpha_test`, `alpha_lm`,
`beta_div`, `unweighted_unifrac`, `weighted_unifrac`, `aitchison`, `pcoa`, `nmds`,
`permanova`, `permdisp`, `ancombc`/`ancombc2`, `deseq2`, `maaslin2`/`maaslin3`, `lefse`,
`linda`, `dirmult_ttest`/`dirmult_lm` (closest to ALDEx2), `random_forest`,
`volatility`, `first_differences`, `first_distances`, `nmit`, `feature_volatility`,
`dmm`, `enterotype`, `valencia`, `assoc_network`, `sparcc`, `spiec_easi_mb`,
`batch_correct`/`combat_seq`/`conqur`/`mmuphin`, `diablo`, `splsda`, `cross_assoc`,
`faith`, `rarefy`, `decontam`. No exported ALDEx2 or HAllA function exists by those names
(`cross_assoc` is the nearest HAllA-like tool).

## Is the count table actually downloadable today?

### Takeaway
Yes for at least 20 host-associated datasets: the strongest, verified-today sources are the
QIIME 2 tutorial data (Moving Pictures, ECAM), the VALENCIA training set on GitHub, the
Wirbel 2019 CRC Zenodo record, MicrobiomeHD (Duvallet 2017) on Zenodo, IBDMDB/HMP2 via
Globus, DIABIMMUNE, the Borenstein-lab curated microbiome-metabolome repo (Franzosa 2019 and
13 others), and R data packages (mia, microbiome, HMP2Data, curatedMetagenomicData,
SIAMCAT). Two QIIME 2 tutorials (PD mice, FMT) ship only demultiplexed reads, and the
Callahan 2017 Stanford deposit is reachable but its file list could not be read automatically.

### Cited Findings

#### A. Vaginal / CST
1. **VALENCIA training data (France et al. 2020, Microbiome)**: GitHub repo
   `ravel-lab/VALENCIA` holds `CST_centroids_012920.csv`, `Valencia.py`, `convert_qiime.py`
   and an MIT license. Required input is a CSV with `sampleID`, `read_count`, then taxa
   read counts named `Genus_species` (Lactobacillus, Gardnerella, Prevotella, Atopobium,
   Sneathia) or `g_Genus`/`f_Family` — [GitHub VALENCIA](https://github.com/ravel-lab/VALENCIA)
   - `Publication_materials/Data_and_metadata/` contains `all_samples_taxonomic_composition_data.csv`
     (8.3 MB) and `all_samples_metadata.csv` (0.88 MB) (GitHub API listing, verified).
     Composition header: `Sample_number_for_SRA, Subject_number, HC_CST, HC_subCST,
     Val_CST, Val_subCST, total_reads, Lactobacillus_iners, Lactobacillus_crispatus,
     Gardnerella_vaginalis, ...`; metadata header: `Sample_number, Subject_number, CST,
     subCST, total_reads, age, Race, city, ph, pH_cat, nugent_cat` (file heads read
     directly) — [VALENCIA Data_and_metadata](https://github.com/ravel-lab/VALENCIA/tree/master/Publication_materials/Data_and_metadata)
   - The README states centroids were built from "more than 13,000" vaginal profiles from
     "more than 1,900" North American women — [GitHub VALENCIA](https://github.com/ravel-lab/VALENCIA)
2. **Callahan et al. 2017 PNAS, "Replication and refinement of a vaginal microbial
   signature of preterm birth in two racially distinct cohorts of US women"**,
   DOI 10.1073/pnas.1705899114. Stanford Digital Repository item `yb681vm1809`
   ("Supplementary Data from article"), CC BY-SA 3.0, described as 2,179 prospectively
   collected vaginal swabs profiled by 16S — [SDR landing page](https://purl.stanford.edu/yb681vm1809).
   The landing page as fetched shows no file list; automated `curl` to the purl failed.
   A Relman-lab page says analysis files are hosted at the SDR — [Relman lab](https://med.stanford.edu/relmanlab/projects/pregnancy-and-human-microbiome.html).
   The decontam manuscript re-analysis loads `preg_w_negs.rda` (sample data `dfn` with
   `Run`, `BodySite`; count tables `stn`, `ftn`; 2,470 samples incl. EC/Mock/NTC controls)
   but does not say where it was downloaded — [DecontamManuscript callahan_ptb](https://benjjneb.github.io/DecontamManuscript/Analyses/callahan_ptb.html)
3. **DiGiulio et al. 2015 PNAS** (pregnancy microbiota, preterm birth): separate SDR deposit
   `hg140kw6221`, described in search results as R programs + RData + R Markdown — [SDR hg140kw6221](https://purl.stanford.edu/hg140kw6221) (search snippet only; not opened).
4. **HMP2Data (Bioconductor 3.24, v1.28.0)**: not deprecated; ships phyloseq /
   SummarizedExperiment / MultiAssayExperiment objects — [Bioconductor HMP2Data](https://bioconductor.org/packages/release/data/experiment/html/HMP2Data.html).
   Data files: `momspi16S_mtx/_samp/_tax` (MOMS-PI vaginal pregnancy 16S),
   `momspiCyto_mtx/_samp` (cytokines; `momspiMultiAssay`), `IBD16S_*`, `T2D16S_*` (GitHub API
   listing of `jstansfield0/HMP2Data` `data/` and `man/`, verified) — [HMP2Data GitHub](https://github.com/jstansfield0/HMP2Data)

#### B. Gut, human, case-control / meta-analysis
5. **MicrobiomeHD (Duvallet et al. 2017, Nat Commun; "Meta-analysis of gut microbiome
   studies identifies disease-specific and shared responses")**: Zenodo record 569601, 29
   `.tar.gz` archives, 143.1 MB total, CC BY-NC 4.0. Each archive has
   `datasetID.metadata.txt`, `RDP/datasetID.otu_table.100.denovo.rdp_assigned` (100% OTUs
   with RDP taxonomy), `otu_seqs.100.fasta`, `summary_file.txt`. Datasets include
   `ibd_gevers_2014` (13.3 MB), `crc_zeller`, `crc_baxter` (17.8 MB), `ob_goodrich`
   (22.2 MB), `cdi_schubert`, `hiv_noguerajulian`, `par_scheperjans`, `t1d_alkanani`,
   `edd_singh`, `asd_son`, etc. No tree file — [Zenodo 569601](https://zenodo.org/records/569601)
6. **Wirbel et al. 2019 Nat Med, "Meta-analysis of fecal metagenomes reveals global
   microbial signatures that are specific for colorectal cancer"**, DOI
   10.1038/s41591-019-0406-6. Zenodo 3517209 (CC-BY-4.0), via Zenodo API: 
   `species_profiles_g2_l75_motus2.0.0.tsv` (73 MB), `meta_all.tsv` (148 kB),
   `KEGG_profiles_crc_meta.tsv` (54 MB), `KEGG_profiles_crc_external.tsv`,
   `eggNOG_profiles_crc_meta.tsv` (183 MB), `eggNOG_profiles_crc_external.tsv` (214 MB) —
   [Zenodo 3517209](https://zenodo.org/records/3517209). Meta-analysis covered 386 CRC cases
   and 392 controls across eight studies (search-result summary of the record/paper) —
   [Zenodo 3517209](https://zenodo.org/records/3517209)
7. **SIAMCAT built-in data (Zeller et al. 2014, Mol Syst Biol)**: `data/` has
   `feat_crc_zeller.RData`, `meta_crc_zeller.RData`, `siamcat_example.RData` (GitHub API
   listing) — [SIAMCAT GitHub](https://github.com/zellerlab/siamcat)
8. **curatedMetagenomicData**: `returnSamples(sampleMetadata, dataType, counts = FALSE, ...)`;
   the `counts` parameter documents that FALSE returns relative-abundance proportions
   (TRUE returns read-count estimates) — [returnSamples.R](https://raw.githubusercontent.com/waldronlab/curatedMetagenomicData/devel/R/returnSamples.R).
   The study table is generated from `sampleMetadata` at build time (the article page did
   not render in fetch) — [available-studies.Rmd](https://github.com/waldronlab/curatedMetagenomicData/blob/devel/vignettes/articles/available-studies.Rmd)
9. **mia::Tito2024QMP**: TreeSE, 676 species x 589 samples; colData `diagnosis`
   (ADE/CRC/CTL), `colonoscopy`; quantitative microbiome profiling of CRC stages — [mia Tito2024QMP.Rd](https://github.com/microbiome/mia/blob/devel/man/Tito2024QMP.Rd)
10. **phyloseq/mia `enterotype`** (Arumugam et al. 2011): 280 samples x 551-553 genera, colData
    includes Enterotype, Age, ClinicalStatus; no tree — [mia vignette](https://bioconductor.org/packages/release/bioc/vignettes/mia/inst/doc/mia.html); [mia datasets](https://microbiome.github.io/mia/reference/mia-datasets.html)

#### C. Gut, IBD and multi-omics
11. **IBDMDB / HMP2 (Lloyd-Price et al. 2019 Nature)**: the `/results` page links Globus
    files; verified HTTP 200 today:
    `https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/metadata/hmp2_metadata_2018-08-20.csv`,
    `.../ibdmdb/products/HMP2/MGX/2018-05-04/taxonomic_profiles.tsv.gz`,
    `.../ibdmdb/products/HMP2/16S/2018-01-07/taxonomic_profiles.tsv.gz` and `taxonomic_profiles.biom.gz`.
    Product pages exist for 16S, MGX, MTX, MBX, HTX, proteomics, virome, serology and the
    HMP2 pilot; the site notes bioBakery 3 profiles are available. No registration was
    needed for these files — [IBDMDB results](https://ibdmdb.org/results)
12. **Borenstein-lab curated gut microbiome-metabolome data** (MIT license): 14 studies
    under `data/processed_data/`: ERAWIJANTARI_GASTRIC_CANCER_2020, FRANZOSA_IBD_2019,
    HE_INFANTS_MFGM_2019, JACOBS_IBD_FAMILIES_2016, KANG_AUTISM_2017, KIM_ADENOMAS_2020,
    KOSTIC_INFANTS_DIABETES_2015, MARS_IBS_2020, POYET_BIO_ML_2019, SINHA_CRC_2016,
    WANDRO_PRETERMS_2018, WANG_ESRD_2020, YACHIDA_CRC_2019, iHMP_IBDMDB_2019 — [GitHub repo](https://github.com/borenstein-lab/microbiome-metabolome-curated-data)
    - FRANZOSA_IBD_2019 files: `genera.counts.tsv` (7.2 MB), `species.counts.tsv` (34 MB),
      `genera.tsv`, `species.tsv`, `mtb.tsv` (12.5 MB), `mtb.map.tsv`, `metadata.tsv` (40 kB),
      `.RData` (37 MB). Metadata columns: Dataset, Sample, Subject, Study.Group (CD/UC/Control),
      Age, Fecal.Calprotectin, antibiotic, immunosuppressant, mesalamine, steroids; DOI
      10.1038/s41564-018-0306-4 (file head read directly) — [FRANZOSA_IBD_2019 folder](https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/FRANZOSA_IBD_2019)
    - iHMP_IBDMDB_2019 has the same file set (`mtb.tsv.zip` 58 MB) — [iHMP_IBDMDB_2019 folder](https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/iHMP_IBDMDB_2019)
13. **mia::HintikkaXOData** (rat, Hintikka et al. 2021): MultiAssayExperiment with 3
    experiments: microbiota (12,706 OTUs, taxonomy Phylum..Species/OTU), 38 NMR metabolites,
    39 biomarkers; 40 cecum samples; colData Rat, Diet, Fat (Low/High), XOS (0/1) — [mia HintikkaXOData.Rd](https://github.com/microbiome/mia/blob/devel/man/HintikkaXOData.Rd)
14. **microbiome::peerj32** (Lahti et al. 2013 PeerJ, probiotic intervention): 130 genus-like
    taxa (HITChip) and 389 serum lipids across 44 samples; meta has time point, sex,
    subjectID; phyloseq version included — [microbiome peerj32.Rd](https://github.com/microbiome/microbiome/blob/master/man/peerj32.Rd)

#### D. Longitudinal / intervention / infant
15. **ECAM (Bokulich et al. 2016 Sci Transl Med, "Antibiotics, birth mode, and diet shape
    microbiome maturation during early life")**, used by the QIIME 2 longitudinal tutorial.
    Verified today: `https://data.qiime2.org/2024.10/tutorials/longitudinal/sample_metadata.tsv`
    (876 lines incl. header and type row, i.e. 874 samples) with columns `anti-exposed-all,
    day-of-life, delivery, diet, diet-3, mom-or-child, month, month-of-life, sex, studyid`;
    `ecam_table_maturity.qza`, `ecam_shannon.qza`, `unweighted_unifrac_distance_matrix.qza`
    all return HTTP 206 (exist) — [QIIME 2 data server](https://data.qiime2.org/2024.10/tutorials/longitudinal/sample_metadata.tsv)
16. **DIABIMMUNE three-country cohort (Vatanen et al. 2016 Cell)**: download pages link
    `diabimmune_karelia_16s_data.rdata`, `diabimmune_karelia_16s_otu_table.txt` (verified HTTP 206),
    `diabimmune_karelia_metaphlan_table.txt`, `DIABIMMUNE_Karelia_metadata.RData`; the
    antibiotics cohort (Yassour 2016) links `all.relative_abundance.txt`; site also has T1D
    and combined cohorts — [DIABIMMUNE](https://diabimmune.broadinstitute.org/diabimmune/)
17. **microbiome::dietswap (O'Keefe et al. 2015 Nat Commun 6:6342)**: phyloseq; source data
    on Dryad doi:10.5061/dryad.1mn1n — [microbiome dietswap.Rd](https://github.com/microbiome/microbiome/blob/master/man/dietswap.Rd)
18. **microbiome::atlas1006 (Lahti et al. 2014 Nat Commun, "Tipping elements of the human
    intestinal ecosystem")**: HITChip atlas, 1006 Western adults, phyloseq; Dryad
    doi:10.5061/dryad.pk75d — [microbiome atlas1006.Rd](https://github.com/microbiome/microbiome/blob/master/man/atlas1006.Rd)

#### E. Teaching datasets (QIIME 2) and other body sites
19. **Moving Pictures (Caporaso et al. 2011 Genome Biol)**: tutorial uses a subset (2
    subjects, 4 body sites gut/tongue/left palm/right palm, 5 timepoints); files at
    `https://moving-pictures-tutorial.readthedocs.io/en/latest/data/moving-pictures/`:
    `sample-metadata.tsv`, `table.qza` (DADA2), `table-deblur.qza`, `rep-seqs.qza`,
    `rooted-tree.qza`, `unrooted-tree.qza`; analyses: core alpha/beta at depth 1103,
    alpha/beta group significance incl. PERMANOVA, Emperor PCoA, alpha rarefaction,
    taxonomy barplots, ANCOM-BC on gut samples at ASV and genus level. The page recommends
    the newer "gut-to-soil" tutorial — [QIIME 2 Moving Pictures](https://docs.qiime2.org/en/latest/tutorials/moving-pictures.html).
    `table.qza` and `rooted-tree.qza` URLs verified (HTTP 206); metadata (34 samples) has
    `body-site, year, month, day, subject, reported-antibiotic-usage, days-since-experiment-start`
    — [metadata](https://data.qiime2.org/2024.10/tutorials/moving-pictures/sample_metadata.tsv)
20. **QIIME 2 PD-mice tutorial**: metadata verified (48 samples) with `mouse_id, genotype,
    cage_id, donor, donor_status, days_post_transplant, genotype_and_donor_status`; data
    file `demultiplexed_seqs.zip` exists (HTTP 206) — [metadata](https://data.qiime2.org/2024.10/tutorials/pd-mice/sample_metadata.tsv).
    The tutorial HTML (docs.qiime2.org/2024.5 and /2024.10 paths) now returns 404, so a
    ready-made feature table could not be confirmed.
21. **QIIME 2 FMT tutorial**: metadata verified (120 samples) with `sequencing-run,
    sample-type, treatment-group, subject-id, week, gsrs, gsrs-diff, administration-route,
    age, gender, weight, height, bmi`; data is `fmt-tutorial-demux-1-10p.qza` (demultiplexed,
    10% subsample) — [metadata](https://data.qiime2.org/2024.10/tutorials/fmt/sample_metadata.tsv)
22. **mia::Tengeler2020** (mouse; Microbiome 2020, DOI 10.1186/s40168-020-00816-x per the
    supplementary URLs): TreeSE, 151 features x 27 germ-free C57BL/6 mice humanised with
    stool from ADHD vs control donors; rowData Kingdom..Genus; colData `patient_status`,
    `cohort`, `patient_status_vs_cohort` — [mia Tengeler2020.Rd](https://github.com/microbiome/mia/blob/devel/man/Tengeler2020.Rd)
23. **mia::peerj13075** (skin; Potbhare et al. 2022 PeerJ 10.7717/peerj.13075): 674 genera x 58
    individuals, V3-V4; colData Geographical_location, Gender, Age, Diet — [mia peerj13075.Rd](https://github.com/microbiome/mia/blob/devel/man/peerj13075.Rd)
24. **mia::GlobalPatterns** (Caporaso 2011 PNAS; mixed host + environmental): 19,216 OTUs x 26
    samples with tree and 7-rank taxonomy — [mia vignette](https://bioconductor.org/packages/release/bioc/vignettes/mia/inst/doc/mia.html)
25. **MicrobiomeBenchmarkData** (v1.16.0): TreeSE datasets with known biological truth for DA
    benchmarking (e.g. `Stammler_2016_16S_spikein`); individual dataset list not shown on the
    landing page — [Bioconductor MicrobiomeBenchmarkData](https://bioconductor.org/packages/release/data/experiment/html/MicrobiomeBenchmarkData.html)
26. **HMP16SData** (HMP phase 1 V1-3 / V3-5 16S): package R code includes `V13.R`, `V35.R`,
    `as_phyloseq.R`, dbGaP helpers (GitHub API listing) — [HMP16SData GitHub](https://github.com/waldronlab/HMP16SData)

### Inferences
- Datasets that ship a phylogenetic tree (enabling UniFrac/Faith PD): Moving Pictures
  (`rooted-tree.qza`), GlobalPatterns, HMP16SData (background: tree included), ECAM (tutorial
  ships precomputed UniFrac distances; a tree for the maturity table was not confirmed).
  MicrobiomeHD supplies representative OTU sequences (could build a tree), but no tree.
  Shotgun profiles (Wirbel, IBDMDB MGX, curatedMetagenomicData) can use a MetaPhlAn species
  tree (curatedMetagenomicData's TreeSE carries one, background, not re-verified).
- Relative-abundance-only caveats: Wirbel mOTUs profiles are relative (background) and need
  `meta_all.tsv` library sizes or rounding for count methods; SIAMCAT Zeller features are
  relative abundances; DIABIMMUNE MetaPhlAn tables and antibiotics `all.relative_abundance.txt`
  are relative; curatedMetagenomicData can return estimated counts (`counts = TRUE`).
  HITChip data (atlas1006, dietswap, peerj32) are microarray signal intensities, not read
  counts (background) — fine for Aitchison/Bray/PCoA/DMM, weak for count-model DA.
- PD-mice and FMT tutorials fail the "processed counts" requirement unless the guide first
  runs DADA2 (out of scope for mieco); keep them as optional.
- `.qza` files are zip archives containing a BIOM/Newick payload, so a guide must unzip them
  (e.g. `unzip` + `biomformat`/plain parsing) — mieco has `read_tree`, but no qza reader was
  seen in the exports.
- Paper OA status (background, not re-verified): Caporaso 2011 Genome Biol (OA), Callahan
  2017 PNAS (PMC, OA), France 2020 Microbiome (OA), Duvallet 2017 Nat Commun (OA), Lahti 2014
  and O'Keefe 2015 Nat Commun (OA), Lahti 2013 PeerJ (OA), Potbhare 2022 PeerJ (OA), Tengeler
  2020 Microbiome (OA), Vatanen 2016 Cell (PMC free), Lloyd-Price 2019 Nature (PMC free),
  Franzosa 2019 Nat Microbiol (PMC free), Wirbel 2019 Nat Med (PMC free), Bokulich 2016 STM
  (PMC author manuscript), Gevers 2014 Cell Host Microbe (free/PMC).

### Gaps
- Callahan 2017 SDR file names could not be listed (landing page shows no file table to the
  fetcher; curl to purl/stacks failed). Needs a manual browser check.
- Qiita public study pages (1629 Halfvarson 2017; 10249 ECAM; 1939 Gevers RISK) returned no
  usable content to curl (JavaScript/login-gated). Halfvarson 2017 BIOM availability is
  therefore unverified; Gevers is covered through MicrobiomeHD.
- PD-mice tutorial source paper and whether a ready DADA2 table is published were not
  confirmed (tutorial HTML is 404 at the tried URLs).
- curatedMetagenomicData per-study sample counts were not retrieved (the article page did
  not render); MicrobiomeBenchmarkData dataset list not retrieved.
- VALENCIA composition file: whether taxa columns are read counts or proportions was not
  confirmed (only the header was read; `total_reads` is present).
- American Gut / Microsetta, MLRepo, HMP2 Pilot were not checked.

## Does the metadata include the variables the paper's main analyses used?

### Takeaway
For the top candidates, yes: the verified metadata headers carry the paper's primary
variables (ECAM: delivery/diet/antibiotics/age; VALENCIA: CST/subCST/pH/Nugent/race;
Franzosa: diagnosis/calprotectin/medications; PD-mice: genotype/donor status/time; FMT:
GSRS/week; Tengeler: ADHD status/cohort; HintikkaXO: fat x XOS diet). Wirbel, IBDMDB and
DIABIMMUNE metadata were confirmed to exist but their columns were not inspected.

### Cited Findings
- ECAM columns `anti-exposed-all, day-of-life, delivery, diet, diet-3, mom-or-child,
  month-of-life, sex, studyid` cover the paper's title factors (antibiotics, birth mode,
  diet) and the subject/time keys needed for longitudinal models — [ECAM metadata](https://data.qiime2.org/2024.10/tutorials/longitudinal/sample_metadata.tsv)
- VALENCIA metadata has `CST, subCST, total_reads, age, Race, city, ph, pH_cat, nugent_cat`,
  and the composition file carries both `HC_CST` (hierarchical-clustering CST) and `Val_CST`
  (VALENCIA-assigned) labels per sample — [VALENCIA Data_and_metadata](https://github.com/ravel-lab/VALENCIA/tree/master/Publication_materials/Data_and_metadata)
- Franzosa 2019 curated metadata: `Study.Group` (CD/UC/Control), `Age`, `Fecal.Calprotectin`,
  `antibiotic`, `immunosuppressant`, `mesalamine`, `steroids` — [FRANZOSA_IBD_2019 metadata.tsv](https://github.com/borenstein-lab/microbiome-metabolome-curated-data/blob/main/data/processed_data/FRANZOSA_IBD_2019/metadata.tsv)
- PD-mice: `genotype`, `donor`, `donor_status`, `cage_id`, `mouse_id`, `days_post_transplant` — [PD-mice metadata](https://data.qiime2.org/2024.10/tutorials/pd-mice/sample_metadata.tsv)
- FMT: `treatment-group`, `subject-id`, `week`, `gsrs`, `gsrs-diff`, `administration-route`, `bmi` — [FMT metadata](https://data.qiime2.org/2024.10/tutorials/fmt/sample_metadata.tsv)
- Moving Pictures: `body-site`, `subject`, `reported-antibiotic-usage`, `days-since-experiment-start` — [Moving Pictures metadata](https://data.qiime2.org/2024.10/tutorials/moving-pictures/sample_metadata.tsv)
- Tengeler2020: `patient_status` (ADHD/Control), `cohort` — [mia Tengeler2020.Rd](https://github.com/microbiome/mia/blob/devel/man/Tengeler2020.Rd)
- HintikkaXOData: `Rat`, `Diet`, `Fat`, `XOS` across microbiota/metabolite/biomarker experiments — [mia HintikkaXOData.Rd](https://github.com/microbiome/mia/blob/devel/man/HintikkaXOData.Rd)
- Tito2024QMP: `diagnosis` (ADE/CRC/CTL), `colonoscopy` — [mia Tito2024QMP.Rd](https://github.com/microbiome/mia/blob/devel/man/Tito2024QMP.Rd)
- peerj13075: location, gender, age group, diet — [mia peerj13075.Rd](https://github.com/microbiome/mia/blob/devel/man/peerj13075.Rd)
- peerj32: time point, sex, subjectID (+ lipids) — [microbiome peerj32.Rd](https://github.com/microbiome/microbiome/blob/master/man/peerj32.Rd)
- MicrobiomeHD: every archive ships `datasetID.metadata.txt`; some samples may lack sequence
  data and vice versa — [Zenodo 569601](https://zenodo.org/records/569601)
- Callahan PTB data (as used by decontam re-analysis) carries `Run`, `BodySite` and negative
  control labels (EC/Mock/NTC) — [DecontamManuscript callahan_ptb](https://benjjneb.github.io/DecontamManuscript/Analyses/callahan_ptb.html)

### Inferences
- ECAM: paper/tutorial analyses map to `alpha_div` (Shannon/Faith) -> `alpha_lm` (linear
  mixed effects with `month` x `delivery`, random effect `studyid`) -> `volatility` ->
  `first_differences`/`first_distances` -> `nmit` -> `feature_volatility`/`random_forest`
  (maturity index regression) -> `beta_div(unweighted_unifrac)` + `pcoa` + `permanova`
  stratified by month.
- VALENCIA set: `valencia()` on the composition file -> compare with `Val_CST`/`subCST`
  columns; then `alpha_test` across CSTs, `beta_div(jsd/bray)` + `pcoa`, and associations of
  CST with `ph`/`nugent_cat`/`Race` (`alpha_kruskal`, `permanova`).
- Callahan 2017 PTB: `decontam` (controls present) -> `valencia`/CST -> `alpha_test` by
  term vs preterm -> `da_test` (`ancombc2`, `deseq2`) for Lactobacillus crispatus / Gardnerella
  signature; cohort (Stanford vs UAB) as a batch/stratification variable.
- Franzosa 2019: `normalize`/`log_ratio` -> `random_forest` (diagnosis from microbes and from
  metabolites, AUC) -> `diablo`/`splsda` (microbes + metabolites) -> `cross_assoc` (HAllA-like)
  -> `maaslin2` adjusting for medications.
- Wirbel 2019: `da_wilcoxon`/blocked by study -> `batch_correct`/`mmuphin` -> `random_forest`
  or `coda_lasso` with leave-one-study-out (LOSO) validation -> `assoc_network` not used in paper.
- Tengeler2020 / PD-mice: `alpha_test` by donor status -> `beta_div(bray/unifrac)` + `pcoa` ->
  `permanova` with cage/donor strata -> `permdisp` -> `ancombc` / `lefse`.
- dietswap: crossover (African vs African-American diet swap; background): `alpha_lm` with
  subject random effect, `dmm`/`enterotype`, `first_differences` around diet switch.

### Gaps
- Wirbel `meta_all.tsv`, IBDMDB `hmp2_metadata_2018-08-20.csv` and DIABIMMUNE metadata
  columns were not opened (size limits); their coverage of `Study`, `Group`, `diagnosis`,
  `week_num`, `country`, `allergy` variables is assumed from the papers, not verified.
- The exact analyses in each paper (tests, covariates) were not re-read in this session;
  step chains above are from background knowledge.

## Which datasets give results we could compare against the paper's published numbers/figures?

### Takeaway
Best for numeric comparison: VALENCIA (published CST labels per sample are inside the data
file), ECAM and Moving Pictures (QIIME 2 tutorials ship precomputed Shannon vectors and UniFrac
distance matrices, and publish PERMANOVA/LME outputs), MicrobiomeHD and Wirbel (published
per-dataset AUCs/meta-analysis effect sizes with the exact processed tables), and Franzosa
2019 (published random-forest AUCs). Recommended top 8 for end-to-end mieco guides are below.

### Cited Findings
- VALENCIA composition data holds both `HC_CST`/`HC_subCST` and `Val_CST`/`Val_subCST` per
  sample, so mieco's `valencia()` output can be checked label-for-label — [VALENCIA Data_and_metadata](https://github.com/ravel-lab/VALENCIA/tree/master/Publication_materials/Data_and_metadata)
- ECAM tutorial ships `ecam_shannon.qza` and `unweighted_unifrac_distance_matrix.qza`,
  allowing direct comparison of mieco Shannon and UniFrac against QIIME 2 — [QIIME 2 data server, ECAM](https://data.qiime2.org/2024.10/tutorials/longitudinal/ecam_shannon.qza)
- Moving Pictures tutorial runs core metrics at depth 1103, PERMANOVA group significance,
  and ANCOM-BC at ASV and genus level on gut samples — [QIIME 2 Moving Pictures](https://docs.qiime2.org/en/latest/tutorials/moving-pictures.html)
- Wirbel Zenodo record "encompasses all data needed to reproduce the analyses" (record
  description, per search summary) and is linked to the paper DOI — [Zenodo 3517209](https://zenodo.org/records/3517209)
- MicrobiomeHD tables are the exact processed inputs of the Duvallet meta-analysis
  (dataset info in `db/dataset_info.yaml` on GitHub) — [Zenodo 569601](https://zenodo.org/records/569601)

### Inferences
Recommended top 8 (variety of designs), with rationale:
1. **ECAM infant longitudinal (Bokulich 2016; QIIME 2 longitudinal data)** — longitudinal,
   observational. Compare Shannon/UniFrac exactly against shipped QIIME 2 artifacts;
   exercises `alpha_lm`, `volatility`, `first_differences`, `nmit`, `feature_volatility`,
   `random_forest`. Caveat: `.qza` unpacking; tree for the table not confirmed.
2. **VALENCIA training set (France 2020)** — vaginal CST. Label-level validation of
   `valencia()` on ~13k samples; pH/Nugent/race associations. Caveat: confirm counts vs
   proportions; large-ish (8 MB) but fine.
3. **Callahan 2017 PTB (SDR)** — vaginal case-control/prospective with negative controls
   (`decontam`) and two cohorts (replication). Caveat: file list must be confirmed manually.
   Alternative if blocked: HMP2Data `momspi16S` (MOMS-PI pregnancy).
4. **Franzosa 2019 IBD (Borenstein curated repo)** — multi-omics (microbes + metabolites):
   `diablo`, `splsda`, `cross_assoc`, `random_forest`, `maaslin2`. Caveat: shotgun species
   counts, no tree; metabolite table 12.5 MB.
5. **Wirbel 2019 CRC meta-analysis (Zenodo) or curatedMetagenomicData CRC studies** —
   meta-analysis/batch: `mmuphin`, `batch_correct`, `random_forest`/`coda_lasso` with LOSO,
   blocked Wilcoxon. Caveat: relative abundance (mOTUs2), 73 MB species table.
6. **MicrobiomeHD: Gevers 2014 RISK pediatric IBD (`ibd_gevers_2014`)** — large 16S
   case-control: rarefaction, `alpha_test`, `beta_div`, `permanova`/`permdisp`,
   `ancombc2`/`deseq2`/`lefse`/`linda`, `random_forest` vs Duvallet's published AUCs.
   Caveat: no tree; CC BY-NC license (check redistribution of derived fixtures).
7. **Mouse: mia::Tengeler2020** (humanised germ-free mice, ADHD vs control, 27 samples) — or
   QIIME 2 PD-mice if a processed table is accepted. Small, loads instantly; cage/cohort
   structure for `permanova` strata. Caveat: genus-level only, no tree. Rat multi-omics
   alternative: `HintikkaXOData` (2x2 factorial diet).
8. **Intervention: microbiome::dietswap (O'Keefe 2015)** or **Moving Pictures** for the
   phylogenetic/teaching guide. dietswap gives a dietary crossover (`alpha_lm`, `dmm`,
   `first_differences`); Moving Pictures gives UniFrac/Faith PD with a real tree and
   published QIIME 2 outputs. Caveat: dietswap is HITChip (not reads).
- Honourable mentions: IBDMDB/HMP2 (Lloyd-Price 2019; longitudinal multi-omics, very rich
  but large), DIABIMMUNE (Vatanen 2016; three-country infant 16S OTU table + metadata RData),
  Tito2024QMP (quantitative profiles, tests `qmp_scale`/`qmp_rarefy`), atlas1006 (DMM/
  tipping elements), peerj13075 (skin), FMT tutorial (needs DADA2 first).

### Gaps
- Published numeric targets (e.g. exact PERMANOVA R2, AUCs, LME coefficients) were not
  extracted from the papers in this session; a guide author must pull them from each
  paper's figures/tables.
- Whether QIIME 2 tutorial outputs are stable across QIIME 2 releases (2024.10 vs later)
  was not checked; pin the release in any guide.
