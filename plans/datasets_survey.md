# Redistributable microbiome datasets for a BIOM collection: survey

Research date 2026-12-18. Read-only research: nothing in `/home/user/mieco` was changed.

## How to read this file

**Licence verification levels** (the "Verified?" column):

- **API**: licence read this session from the repository's machine-readable metadata: Zenodo REST API `license.id`, DataCite `rightsList` (`api.datacite.org/dois/<doi>`), figshare API `license`, or a `LICENSE` file fetched from `raw.githubusercontent.com` at the stated commit or branch.
- **Page**: licence wording read this session on a web page (quoted).
- **Policy**: inferred from the repository's blanket policy (for example Dryad = CC0 for everything), plus API where available.
- **Repo notes**: taken from mieco's own earlier research (`vignettes/articles/_guide_*.Rmd`, `plans/research_notes/...`), not re-checked this session.
- **Not verified**: could not open the source.

**Access notes from this sandbox.** zenodo.org (REST API, landing pages and file downloads) answered 200 this session, both with curl and with R 4.3.3's `download.file()` and its default user agent. Earlier mieco sessions got 403 from Zenodo, so access is intermittent. Dryad's API and file endpoints answered 403, so I read Dryad records through DataCite and through Zenodo's index (Dryad datasets show up in Zenodo search with their `10.5061/dryad.*` DOI and `cc-zero`). The GitHub REST API was blocked for this session; raw.githubusercontent.com worked. hmpdacc.org returned 403/404. ebi.ac.uk pages returned 503 to WebFetch but 200 to curl.

**Work estimate scale** (to get one BIOM with counts, embedded metadata and taxonomy, plus a Newick tree):

- **S**: the files are already BIOM, phyloseq or qza with a tree. Convert, then check the sample IDs match.
- **M**: TSV/CSV/xlsx tables with separate taxonomy and metadata, or the tree needs relabelling. Some ID matching or tidying.
- **L**: no tree. One would have to be built from representative sequences, which is sequence processing.
- **XL**: only raw reads, or a very large table that needs subsetting.

## A. Datasets already used in mieco (case studies)

| # | Name | Env | Paper (licence) | Deposit | Data licence at source | Verified? | Files | Size | Tree | Work |
|---|---|---|---|---|---|---|---|---|---|---|
| A1 | Zoo elephants, Keady et al. 2021 | animal gut (2 host species, 50 zoos) | Animal Microbiome 3:85, doi:10.1186/s42523-021-00146-9 (CC BY 4.0) | figshare collection doi:10.6084/m9.figshare.c.5433837.v3 | **CC BY 4.0** (DataCite rightsList: "Creative Commons Attribution 4.0 International") | API | ASV counts, taxonomy, Newick tree, metadata, Rmd (about 2.7 MB) | 117 samples × 6,781 ASVs (after filtering) | yes | S |
| A2 | Saline lakes, Szabó et al. 2025 ("A matter of salt") | freshwater to hypersaline lakes, gradient | L&O Letters, doi:10.1002/lol2.70088 (CC BY 4.0) | GitHub attiszabo/MatterOfSalt @ d53b466 | **MIT** ("MIT License Copyright (c) 2023 Attila Szabó") | API (LICENSE file) | mothur `.shared` (17.5 MB) + `V4_meta.csv`; rarefied 99% OTUs | 375 samples, 130 lakes | no tree found; taxonomy file not confirmed | L |
| A3 | MACS HIV / sexual behaviour, Lin et al. 2024 | human gut, ordered groups, case/control | Commun Biol 7:1145, doi:10.1038/s42003-024-06816-z (CC BY 4.0) | GitHub FrederickHuangLin/Gut-Microbiome-and-Sexual-Behavior @ 4c3c634 | **MIT** ("MIT License Copyright (c) 2023 Huang (Frederick) Lin") | API (LICENSE file) | ASV counts, taxonomy, metadata (about 6 MB) | 243 men | not seen | M–L |
| A4 | Panama tropical soils | soil, land-use gradient | Microbiol Spectrum, doi:10.1128/spectrum.01931-24 (CC BY 4.0) | Smithsonian figshare doi:10.25573/data.27934533.v1 | **CC BY 4.0** (DataCite rightsList) | API | 16S and ITS ASV tables, metadata, R scripts | 71 samples (16S) | no | L (or M without a tree) |

**Human-subject note on A3.** The metadata hold HIV serostatus and sexual-behaviour group for MACS participants. The MIT licence permits re-hosting, and the data are already public, but I would ship only the minimal columns the case study needs.

## B. Datasets mieco's earlier research already identified (re-checked here where possible)

| # | Name | Env | Paper | Deposit | Data licence | Verified? | Files / size | Tree | Work |
|---|---|---|---|---|---|---|---|---|---|
| B1 | Earth Microbiome Project release 1, Thompson 2017 | global, all environments (EMPO ontology) | Nature 551:457, doi:10.1038/nature24621 (CC BY 4.0) | Zenodo 890000 (concept 889999); also https://ftp.microbio.me/emp/release1/ | **CC BY 4.0** (`license.id = cc-by-4.0`) | API | deblur 90/100/150 bp BIOMs (167–287 MB), closed-ref GG/SILVA BIOMs, mapping files for the 2k/5k/10k subsets, `emp_observation_info_*.tar.gz` ("trees and taxonomies"), alpha/beta results | yes (in the observation-info archives) | M (subset 2k: 2,000 samples × tens of thousands of features); XL for the full table |
| B2 | Tara Oceans miTAG, Sunagawa 2015 | marine, global (139 prokaryote samples) | Science 348:1261359 (not OA) | Zenodo 24029786 "ocean-microbiome v1" (published 2026-11-07) | **CC BY 4.0** | API | `miTAG.taxonomic.profiles.release.tsv.gz` (1.5 MB), `16S.OTU.SILVA.reference.sequences.fna.gz` (10.7 MB), `OM.CompanionTables.xlsx` (environment) | no; reference sequences available | L |
| B3 | Rice root life cycle, Edwards 2018 | plant (rhizosphere/endosphere), dense time series, 2 sites | PLOS Biol 16:e2003862 (CC BY 4.0) | Dryad doi:10.5061/dryad.7q7k1 | **CC0 1.0** (DataCite) | API | OTU table TSV (5.98 MB), mapping file, `gg_otus_tax.rds`; Greengenes 13_8 closed-ref 97% OTUs | 1,588 samples (repo notes) | no; GG 13_8 reference tree could be pruned (check Greengenes' own licence) | M; Dryad files need a browser download |
| B4 | CRC meta-analysis, Wirbel 2019 | human gut shotgun, 14 studies, case/control | Nat Med 25:679 (author manuscript, not CC) | Zenodo 3517209 | **CC BY 4.0** | API | mOTUs 2.0 counts (73 MB), `meta_all.tsv` (1,892 rows), KEGG/eggNOG profiles | no (shotgun mOTUs) | M (no tree) |
| B5 | VALENCIA training set, France 2020 | human vaginal, CST labels | Microbiome 8:166 (CC BY) | GitHub ravel-lab/VALENCIA | **MIT** ("Copyright (c) 2023 ravel-lab") | API (LICENSE file) | composition CSV (8.3 MB) + metadata; species-level names; counts vs proportions unconfirmed | no | L |
| B6 | Franzosa 2019 IBD (curated) | human gut shotgun + metabolome | Nat Microbiol (author manuscript) | GitHub borenstein-lab/microbiome-metabolome-curated-data | **MIT** (repo); the upstream Springer supplementary tables carry no open licence | API (LICENSE file) | genera/species counts, metadata (220 samples) | no | M; licence chain is weaker than it looks |
| B7 | HITChip diet swap (O'Keefe 2015) and atlas1006 (Lahti 2014) | human gut intervention / cross-sectional | Nat Commun | Dryad doi:10.5061/dryad.1mn1n and doi:10.5061/dryad.pk75d | **CC0 1.0** | API | HITChip **microarray signals, not sequence counts** | no | M; poor fit for a "counts" collection |

## C. Qiita-hosted classics: licence BSD-3-Clause per Qiita's FAQ

Qiita FAQ, "Software and Data Licensing" (https://qiita.ucsd.edu/static/doc/html/faq.html, read this session):

> "All data downloaded from qiita.ucsd.edu and redbiom, including raw and processed data and metadata, are distributed under the BSD 3-Clause License."

Qiita's download guide (https://qiita.ucsd.edu/static/doc/html/downloading.html) documents login-free endpoints, marked "no log required / wget or curl friendly". Examples:

- `https://qiita.ucsd.edu/public_download/?data=biom&study_id=<id>` (all BIOMs plus mapping files)
- `...&data=sample_information&study_id=<id>`
- per-artifact downloads

Archive files, "for example, deblur trees", are also offered. Without a login I confirmed the `sample_information` endpoint for studies 550, 721, 850, 1939, 10249, 10317, 10394 and 11740.

Caveats:

1. **The per-study BIOM zip can be huge.** For study 550 it is 3.36 GB (Content-Length), so use per-artifact downloads.
2. **Qiita's BSD-3 statement is the platform's licence.** For studies Qiita imported from EBI ("Qiita-EBI Import"), the original submitters never chose a licence. EMBL-EBI's terms say: "EMBL-EBI itself places no additional restrictions on the use or redistribution of the data … other than those provided by the original data owners". I would treat Qiita data as redistributable under BSD-3 with attribution, but with moderate rather than high confidence for imported studies.
3. **BSD-3 needs the copyright notice and licence text kept** alongside the redistributed files.

| # | Qiita study | Name / paper | Env, design | What I confirmed | Tree | Work |
|---|---|---|---|---|---|---|
| C1 | 550 | Moving Pictures (Caporaso 2011, Genome Biol, CC BY 2.0) | human gut/tongue/palms, 2 people, daily time series | sample info: 3,939 rows; per-study BIOM zip 3.36 GB | deblur/SEPP trees likely (Qiita archive); the QIIME 2 tutorial subset ships `rooted-tree.qza` | M |
| C2 | 721 | Global Patterns (Caporaso 2011 PNAS); the source of phyloseq's `GlobalPatterns` | 9 environment types | sample info title "Global patterns of 16S rRNA diversity at a depth of millions of sequences per sample", 393 rows | via Qiita archive (not checked) | M |
| C3 | 850 | Global Gut (Yatsunenko 2012 Nature) | human gut, 3 countries, age/family | sample info title "Human gut microbiome differentiation viewed across cultures, ages and families", 1,057 rows | not checked | M |
| C4 | 10317 | American Gut / Microsetta (McDonald 2018 mSystems) | human gut/oral/skin, citizen science | sample-info zip alone is 727 MB, so tens of thousands of samples | deblur trees (not checked) | XL (subset it) |
| C5 | 10249 | ECAM infants (Bokulich 2016) | infant gut, longitudinal | sample info 1.48 MB zip | not checked | M |
| C6 | 1939 | RISK Crohn's (Gevers 2014) | human gut biopsies + stool, case/control | sample info 1.86 MB zip | not checked | M–XL |
| C7 | 10394 | Song 2016 preservation methods (also microbiomeDataSets `SongQAData`) | stool QA, method comparison | sample info 1.78 MB zip | not checked | M |

**Related: QIIME 2 tutorial files** (bucket `qiime2-data`, behind data.qiime2.org). The AWS Data Exchange listing "QIIME 2 Tutorial Data" (Caporaso Lab; https://aws.amazon.com/marketplace/pp/prodview-h3q4mtdnooubw) states "License: BSD 3-Clause License" and "This is a publicly available data set. No subscription is required." That covers the Moving Pictures, Atacama soil, Parkinson's mouse, FMT and ECAM tutorial files.

However, the new Moving Pictures tutorial *text* (moving-pictures-tutorial.readthedocs.io) says "The Moving Pictures Tutorial (©2025) is licensed under CC BY-NC-ND 4.0". I read that as covering the prose, not the data. This **updates** mieco's earlier notes, which say these files carry "no stated licence". Confidence is moderate: the BSD-3 statement is on a third-party listing page, not inside the bucket. Asking the Caporaso lab once would settle it. Note that the Atacama, PD-mice and FMT tutorials ship reads plus metadata, not tables (repo notes).

## D. New candidates: Dryad deposits, CC0

Dryad publishes everything under CC0 by policy: its terms say the submitter grants "irrevocable permission to make the Dataset available to the public under a CC0 instrument". Each DOI below also carries `cc0-1.0` / `cc-zero` in DataCite or the Zenodo index, which I read this session. Dryad's own download endpoints returned 403/401 to scripts, which is a reason to re-host them.

| # | Name, paper | Env / design | Deposit (DOI) | Files (from file listing) | Samples × features | Tree | Human data? | Work |
|---|---|---|---|---|---|---|---|---|
| D1 | Root microbiome across 30 angiosperms, Fitzpatrick 2018 PNAS (doi:10.1073/pnas.1717617115) | plant rhizosphere/endosphere, host phylogeny, drought | 10.5061/dryad.5p414 | `Root_microbiome_seqtab.rds` (DADA2), `Root_microbiome_RDP_taxa.rds`, `16S_Root_Microbiome.tre` (14.9 MB), `meta.data.csv`, host tree, traits, R code | about 658 metadata rows | **yes** (plus a host tree) | no | S–M |
| D2 | Antarctic fur seal skin, Grosser 2019 Mol Ecol (doi:10.1111/mec.15070) | wild mammal skin, 2 colonies, mother–pup pairs | 10.5061/dryad.cj05t65 | OTU table (S9), rarefied table, SINTAX/RDP taxonomy, metadata (S11), **`.tre`**, Rmd | about 96 samples | yes | no | M |
| D3 | Commensal vs wild *Rattus*, Varudkar 2018 Ecol Evol (doi:10.1002/ece3.4040) | wild rodent gut, 10 locations | 10.5061/dryad.5gj7056 | `otu_table_biomv1.biom` (10 MB), `tree_filtered.tre`, `filtered_nochim_rep_set.fasta`, mapping | mapping has 25 rows (pools?); paper reports 112 animals | yes | no | S |
| D4 | Rapamycin and oral microbiome of aged mice, An/Kerns 2020 | mouse oral, treatment × age | 10.5061/dryad.f4qrfj6sn | `An_feature_table_w_taxonomy.biom`, `tree.nwk`, `An_metadata.txt` | 43 samples | yes | no | S |
| D5 | Human ear-piercing microbiome, Xu et al. 2024 | human skin, longitudinal, disturbance/assembly | 10.5061/dryad.gqnk98svk | DADA2 table (19 MB), taxonomy, `tree.nwk`, `metadata_full.tsv` (421 rows), decontam metadata, README | about 420 samples | yes | yes: age, sex, ethnicity, height, weight, published CC0 | M |
| D6 | Field vole *Microtus agrestis*, Fenn 2023 | wild rodent gut, longitudinal + cull | 10.5061/dryad.08kprr559 | `OTU_Read_Counts.xlsx` (counts, taxonomy, metadata sheets; 1,321 OTUs), `vole_mb_phylo.tree`, README | hundreds of samples (not counted) × 1,321 OTUs | yes | no | M |
| D7 | Tick ontogeny, Zolnik 2016 Mol Ecol (doi:10.1111/mec.13832) | arthropod, life stages | 10.5061/dryad.mt6m0 | 2 BIOM tables, RAxML EPA `.jplace` (placement, not a plain Newick) | not counted | placement tree (convert with guppy/gappa) | no | M |
| D8 | Bathypelagic free-living vs particle-attached prokaryotes (Malaspina), Salazar 2015 Mol Ecol (doi:10.1111/mec.13419) | deep ocean, 30 stations, 2 size fractions | 10.5061/dryad.t6hh8 | `OTUtable_*.txt` (1.3 MB), `Metadata_*.txt` (60 rows), `FinalTree_*.nwk`, alignment | 60 samples | yes | no | S–M |
| D9 | Coral-reef animal surface microbiomes, Chiarello 2020 | marine host-associated (many species) | 10.5061/dryad.wh70rxwjw | one phyloseq `.rData` (5.5 MB) | not opened | not known | no | S–M |
| D10 | Cichlid gut diet shift, Baldo 2015 PLOS ONE | freshwater fish gut, 5 species | 10.5061/dryad.2rq05 | OTU "biom" tables as **xlsx** (V12, V34), OTU alignments (fasta) | small | no; alignment provided, so a tree is easy | no | L (small) |
| D11 | Chimpanzee beds, Thoemmes 2018 R Soc Open Sci | built env analogue (nests vs ground) | 10.5061/dryad.7cp50 | rarefied OTU table (txt), mapping file, reads | about 56 | no | no | L |
| D12 | Salicaceae soils, Erlandson 2018 Mol Ecol | soil, split-plot field experiment, 16S + ITS | 10.5061/dryad.5f24ks4 | `raw16S_otus_tax.biom`, `rawITS_otus_tax.biom`, sample CSVs, RData, README | not counted | no | no | M (no tree) |
| D13 | Wild baboon "microbiome clock", Dasari et al. (cites Grieneisen 2021 Science) | primate gut, 14-year longitudinal | 10.5061/dryad.b2rbnzspv | ASV table ("lightly processed", per search snippet), metadata | 13,563 profiles from 479 baboons (DataCite abstract) | not confirmed | no | M–XL |
| D14 | House fly microbiome, 10.5061 DOI via Zenodo index (record 4968034) | insect, geography/habitat, 16S + ITS | Zenodo 4968034 (cc-zero) | QIIME 2 `.qza` tables, rep seqs, taxonomy, CSVs | not counted | no; rep seqs available | no | L |

Dryad DOIs whose licence I read directly in DataCite (all `cc0-1.0`): 7q7k1, 1mn1n, pk75d and b2rbnzspv. For 5tb2rbphw (baboon reproductive states, a phyloseq subset of Grieneisen 2021), I read `cc0-1.0` as well. The others show `cc-zero` in the Zenodo index, consistent with Dryad's policy.

## E. New candidates: Zenodo deposits, CC BY 4.0

Every licence below was read from the Zenodo API this session (`license.id = cc-by-4.0`).

| # | Name, paper | Env / design | Record | Files | Size | Tree | Human data? | Work |
|---|---|---|---|---|---|---|---|---|
| E1 | MicrobiomeBenchmarkData (Gamboa, Ramos, Waldron) | HMP 2012 gingival (V13, V35, WMS), Ravel 2011 vaginal BV, Stammler 2016 spike-in (mock/absolute) | Zenodo 6911027 (concept 6911026) | per dataset: `*_count_matrix.tsv`, `*_sample_metadata.tsv`, `*_taxonomy_table.tsv`, `*_taxonomy_tree.newick` | HMP gingival V35: about 300+ samples (not counted) | **"taxonomy_tree"**: likely a taxonomy-derived tree, not a phylogeny (unverified) | HMP: public HMP fields only | S |
| E2 | Meerkat diurnal dynamics, Risely 2021 Nat Commun | wild mammal gut, diurnal/seasonal/lifetime longitudinal | Zenodo 5337076 | `processed_data_phyloseq.RDS` (4.5 MB), pilot and technical-replicate phyloseq, code; reads 19 GB (skip) | not opened | unknown (phyloseq may hold one) | no | S |
| E3 | Etosha herbivore community, Jensen et al. 2025 | wild ungulate gut, host phylogeny | Zenodo 17382208 (concept 15208098) | `herbivoretable-*.qza`, `taxonomySILVA.qza`, `herbivorerooted-tree-filtered.qza`, `HerbivoreMeta2.tsv` (311 samples), phyloseq RDS; raw fastq 15 GB (skip) | 311 samples | **yes** (rooted) | no | S |
| E4 | Ovariectomy mice, Olmstead & Kelley 2020 J Endocr Soc | mouse gut, treatment × time | Zenodo 4203456 | `table.sham.ovex.biom`, `tree.nwk`, taxonomy CSV, `ovex_mapping.tsv` (248 rows) | about 248 samples | **yes** | no | S |
| E5 | Head-and-neck cancer oral mucositis (Zhang 2023 Cancer; Mao/Kodikara 2025) | human oral, longitudinal, clinical | Zenodo 17179980 | `OTU_table.csv`, `taxonomy_table.csv`, `FeatureTable.tre`, `patientdata_3obs_allresponses.csv` (1,145 rows), phyloseq RDS | about 1,145 visit rows | **yes** | **yes**: exact visit dates and symptom scores for cancer patients. CC BY permits re-hosting; I would drop or shift the dates | S–M |
| E6 | Infant gut and malaria, DR Congo, Dutton et al. 2026 | infant gut, longitudinal cohort, full-length 16S PacBio | Zenodo 19634459 | `psCombinedCongo_V5.rds` (4 MB) + risk-score CSV | 47 dyads, multiple time points | not known | yes, infants; check for dates or locations | S |
| E7 | Glacier forefield succession, Sugden et al. 2026 GCB | soil chronosequence, 5 forefields | Zenodo 20160005 | zipped clean data objects (106 MB), modelling data, scripts | not opened | not known | no | M |
| E8 | Stordalen Mire survey, Cronin & Rich 2025 | permafrost peatland | Zenodo 15047596 (+ metadata record 15047156) | `mire-wide_ASV_table.tsv` (10 MB), `mire-wide_taxonomy.tsv` | not counted | no | no | L |
| E9 | Petrochemical activated sludge, Li et al. 2026 | wastewater (WWTPs) | Zenodo 22077707 | `otu_table.biom`, `otu_phylo.tre`, `otu_reps.fasta`, `sample_metadata.xlsx` | small (biom 131 kB) | **yes** | no | S |
| E10 | Residential airborne microbiota and childhood LRTI, Fakunle 2023 Environ Res | built environment (homes), 16S + ITS | Zenodo 7599214 | phyloseq RDS (bacteria 11 MB, fungi), metadata xlsx | not opened | not known | household / child health metadata; check | S–M |
| E11 | Hemlock phyllosphere, Burke et al. 2024 | plant leaf, species × pesticide | Zenodo 10480607 | zOTU tables CSV, SINTAX taxonomy, metadata (16S and ITS) | small | no | no | M (no tree) |
| E12 | Gerbil defaunation, 2025 | wild rodent gut, exclosure experiment | Zenodo 17743788 | `asv.abundance.table.csv`, rarefied/unrarefied RDS | not opened | not known | no | M |
| E13 | GloSED soil eukaryome, Mikryukov/Tedersoo 2026 | global soil, full-length ITS (fungi, protists…) | Zenodo 17827890 | `GloSED__BIOM.biom` (907 MB), phyloseq RData, OTU sequences | 4,147 sites × 988,824 OTUs | no | no | XL. Also carries `DRI.json`/`DRI.csv` (a "Data Reuse Information" tag: a non-binding request to contact the creators) |
| E14 | NOAA GOMECC-4 Gulf of Mexico eDNA | marine water column 16S/18S | Zenodo 13102580 | `16S-tax-files.zip`, metadata; 10 GB total | not opened | no | no | M–L |

## F. Bioconductor and other repackaged collections

| # | Collection | Licence as stated | Verified? | What it offers | Caveat |
|---|---|---|---|---|---|
| F1 | **microbiomeDataSets** (Lahti, Ernst, Shetty) | DESCRIPTION: `License: CC0` | API (raw DESCRIPTION) | `GrieneisenTSData` (baboon, 585 hosts, 16,234 profiles, **613 taxa with tree**); `SprockettTHData` (Tsimane/Finland/Bangladesh, 2,086 samples × 2,319 ASVs, **tree + ASV sequences**); `SilvermanAGutData` (artificial gut time series, 639 × 413, **tree**); `SongQAData`; `OKeefeDSData`, `LahtiMLData` (HITChip) | CC0 was declared by the package maintainers, not by the data creators. The Sprockett paper (Nat Commun) and Silverman (Microbiome) are CC BY journals, and Song is in Qiita (BSD-3), so this is plausible but second-hand. Data come through ExperimentHub, so extraction needs Bioconductor once. |
| F2 | **MLRepo** (Knights lab, Vangay 2019) | GitHub `LICENSE`: MIT ("Copyright (c) 2018 Pajau Vangay"); the datasets live inside the repo (`datasets/<study>/gg/otutable.txt`, `taxatable.txt`, task mapping files) | API (LICENSE) | about 30 learning tasks from many public studies (Gevers ileum, Yatsunenko, Claesson, David, Cho antibiotics, Bushman diet…); GG 97% and RefSeq OTU tables | no tree (Greengenes OTU IDs, so the GG 13_8 tree could be pruned); MIT is a software licence placed on data, but it is permissive |
| F3 | MicrobiomeBenchmarkData | Bioconductor: Artistic-2.0 (package); data on Zenodo CC BY 4.0 (E1) | API | see E1 | the HMP/Ravel upstream data carry no explicit licence; CC BY was applied by the repackagers |
| F4 | curatedMetagenomicData, HMP16SData, HMP2Data | Bioconductor: Artistic-2.0 (package licence only) | Page | shotgun MetaPhlAn profiles for 90+ studies; HMP1 16S V13/V35 with public metadata | no data licence stated; see the "unclear" list |

## G. Unusable or unclear (the owner will otherwise wonder)

| Dataset | Problem | Source of the finding |
|---|---|---|
| MicrobiomeHD (Duvallet 2017), Zenodo 569601 | **CC BY-NC 4.0** (`license.id = cc-by-nc-4.0`) | API, this session |
| MalaMix (Malaspina 16S/18S metabarcoding), Zenodo 8363877 | **CC BY-NC 4.0** | API, this session |
| MiDAS 4 global wastewater (Dueholm 2022), figshare 16566408 | figshare API `license: {value: None}`: **no licence** | API, this session |
| GCMP Australia corals (Pollock 2018), figshare 5326870 v2 | figshare API: **no licence**; GitHub repo has no licence | API, this session |
| phyloseq built-ins (`GlobalPatterns`, `enterotype`, `esophagus`, `soilrep`) | The package is AGPL-3, a software licence that does not settle the data. The enterotype tables at EMBL state no licence (repo notes). Upstream papers are not CC. **Workaround:** GlobalPatterns is Qiita study 721 (BSD-3). | Bioconductor page (AGPL-3); repo notes |
| HMP2 / IBDMDB (ibdmdb.org) | landing and results pages state **no licence or terms** (only a funding acknowledgment); some HMP2 metadata are dbGaP-controlled | Page, this session |
| HMP1 via the HMP DACC | DACC policy page **could not be opened** (403/404). The NIH Common Fund summary says clinical data go to controlled access (dbGaP phs000228). HMP16SData ships only the public fields. Usable route: MicrobiomeBenchmarkData's HMP gingival subsets (CC BY, as repackaged). | Not verified |
| DIABIMMUNE (Broad) | landing page states **no licence or terms** | Page, this session |
| curatedMetagenomicData | Artistic-2.0 is a package licence; no explicit data licence found | Bioconductor page |
| Callahan 2017 preterm-birth vaginal data, Stanford Digital Repository yb681vm1809 | **CC BY-SA 3.0**: redistributable, but share-alike would bind the derived BIOM. Use only if the collection accepts SA for that record. | Repo notes (not re-checked) |
| OTUtable (Linz 2017 bog lakes, CRAN) | **GPL-3** on data: redistributable under GPL, but copyleft and awkward for data | Repo notes |
| McMahon lab North Temperate Lakes repo | README "All rights reserved" | Repo notes |
| FEAST example data | CC BY-NC-SA | Repo notes |
| Borenstein curated Franzosa data (B6) | the repo is MIT, but the upstream Springer supplementary files carry no open licence | Repo notes + LICENSE read |
| Moving Pictures tutorial *text* | CC BY-NC-ND 4.0 for the prose. The data are BSD-3 (qiime2-data listing) or available from Qiita 550 (BSD-3). | Page, this session |
| MGnify analysis results | No dataset licence. The EMBL-EBI Terms of Use say: "EMBL-EBI itself places no additional restrictions on the use or redistribution of the data … other than those provided by the original data owners". EMBL-EBI's licensing page commits to moving resources to CC0 ("CC0 is preferred over CC-BY"). Usable with care, per study. | Page (curl), this session |
| Zenodo record 24779147 (renal cell carcinoma microbiota) and some other new records | `license: None` and no files | API |

## H. Hosting: Zenodo and alternatives

### Zenodo (findings this session)

- **Size limits.** The Zenodo policies page (https://about.zenodo.org/policies/) says: "Total files size limit per record is 50GB. Higher quotas can be requested and granted on a case-by-case basis." The developer docs say the current file API has "a limit of 50GB total in the record (and any given file), and up to 100 files in the record".
- **Downloads without a login** for open records all returned 200 this session, with curl and with R's `download.file()` using its default user agent:
  - `https://zenodo.org/records/<recid>/files/<filename>` (optionally `?download=1`)
  - `https://zenodo.org/api/records/<recid>/files/<filename>/content`
- **Versioning.**
  - Every version has its own record ID and DOI. A published version's files cannot be changed, so a version-specific file URL is the stable, reproducible one to hard-code (pin with the MD5 Zenodo lists).
  - The concept DOI resolves to the latest version: `doi.org/10.5281/zenodo.889999` → `zenodo.org/records/890000`. So do `zenodo.org/records/<conceptid>/latest` (302) and `api/records/<conceptid>/versions/latest` (301).
  - Files are **not** addressable through the concept ID: `records/<conceptid>/files/README.md` returned 404. To follow "latest", resolve the latest record through the API first, then build file URLs.
- **Rate limits** (developers.zenodo.org): "Global limit for guest users 60 requests per minute, 2000 requests per hour"; authenticated users 100/min, 5000/h; search endpoints 30/min. Responses carry `X-RateLimit-*` headers; going over gives HTTP 429. The docs recommend a descriptive User-Agent on every request. Earlier mieco sessions saw 403s from Zenodo (bot protection), so CI should cache, retry with back-off, and send a descriptive UA. Do not spoof a browser.
- **Licences.** Zenodo help (help.zenodo.org/docs/deposit/describe-records/licenses, via search result) says the default is CC BY 4.0, any SPDX licence can be chosen, and a custom licence is possible. Each record carries its own licence, so a collection can mix CC0 and CC BY records.
- **Communities.** A community is a curated collection of records that the owner moderates. One record per dataset, all in a community, gives each dataset its own DOI and citation, while the community page lists them all. Community features were not checked in detail this session.
- **Re-hosting etiquette.**
  - For CC BY sources, put attribution (paper DOI plus source deposit DOI) and the licence in each record, and inside the BIOM's metadata if practical. Use `related_identifiers` "isDerivedFrom".
  - BSD-3 (Qiita) and MIT need their licence text and copyright notice included.
  - The new record's own licence cannot be looser than its source's: re-license CC0 sources as anything; keep CC BY sources as CC BY.

### Alternatives

| Host | Limits (as found) | Anonymous direct URL | DOI / versioning | Notes for this use |
|---|---|---|---|---|
| **Figshare** | free account: "storage quota: 20GB", "max individual file size: 20GB", 500 items, 500 files per item (info.figshare.com account-limits; older pages say 5 GB) | `https://ndownloader.figshare.com/files/<fileid>` (already used by mieco's elephant and soil case studies) | DOI per item plus version DOIs (`.v1`, `.v2`) | Good. mieco already downloads from it in vignettes. The API sometimes returns `license: null` on legacy items. |
| **OSF** | public projects 50 GB, private 5 GB; individual files ≤ 5 GB (OSF help) | `https://osf.io/<guid>/download` | DOIs for registrations/projects; file versions | Fine, but DOIs are per project rather than per file. |
| **Dryad** | CC0 compulsory; Data Publishing Charge unless sponsored by an institution or partner (fee table not read) | **No.** API and file endpoints returned 401/403 to scripts (this session and earlier) | curated DOIs | Poor fit for auto-loading, and for re-hosting it costs money. |
| **GitHub releases** | "Up to 1000 release assets … Each file … must be under 2 GiB. There is no limit on the total size of a release, nor bandwidth usage." (docs.github.com) | `https://github.com/<o>/<r>/releases/download/<tag>/<file>` | no DOI unless the Zenodo–GitHub integration archives each release (that gives a Zenodo DOI) | Convenient for development, but not a persistence guarantee. Pair it with Zenodo. |
| **Hugging Face datasets** | not established (forum reports of 429/403 throttling) | `https://huggingface.co/datasets/<repo>/resolve/<revision>/<path>` | DOIs can be generated per revision (HF Hub docs) | ML-oriented. Rate limits are less documented; a less natural home for a biology data collection. |

**Recommendation.**

- **Host:** Zenodo, one record per dataset plus a community. Hard-code version-specific file URLs with MD5s in atima, and check for new versions through the concept ID → `/latest`.
- **Mirror (optional):** a GitHub release can serve as a secondary download URL. The Zenodo–GitHub integration only archives releases into Zenodo, so if both are used, avoid creating duplicate records.

### CRAN policy angle (CRAN Repository Policy, read this session)

- "Packages which use Internet resources should fail gracefully with an informative message if the resource is not available or has changed (and not give a check warning nor error)."
- "Packages should not write in the user's home filespace … nor anywhere else on the file system apart from the R session's temporary directory". The exception is caches under `tools::R_user_dir()`, which R ≥ 4.0 packages may use "provided that by default sizes are kept as small as possible and the contents are actively managed (including removing outdated material)". Writing elsewhere needs the user's confirmation in interactive sessions.
- "As a general rule, neither data nor documentation should exceed 5MB". For large data, consider a separate, rarely updated data package.

So atima should:

- download to `tempdir()` or `tools::R_user_dir("atima", "cache")`;
- verify the MD5;
- wrap downloads in `tryCatch()` with an informative message;
- keep examples and tests offline, or skip them when offline (`\donttest{}` / skip-on-CRAN).

## I. What I could not verify

- Licences of HMP DACC data (pages 403/404), and of IBDMDB and DIABIMMUNE beyond "no licence stated on the landing page".
- Exact contents of Dryad files (the Dryad API is blocked); file lists come from the Zenodo index of Dryad DOIs. D13's (baboon clock) file list is not confirmed.
- Whether the Qiita per-artifact downloads include a Newick tree for each study listed in C. The docs mention "deblur trees" in archive files.
- Whether MicrobiomeBenchmarkData's `*_taxonomy_tree.newick` files are phylogenies or taxonomy-derived trees.
- Feature counts for most new candidates, and the contents of the phyloseq RDS files (E2, E6, E10, D9). Nothing large was downloaded.
- Ages, versions and licences of reference trees (Greengenes 13_8 for B3 and F2).
- The CC BY-SA licence of the Callahan SDR item and the GPL-3 of OTUtable come from mieco's earlier notes, not re-checked.
- Zenodo community features and the per-file vs per-record limits beyond the two quoted statements.
- This is not legal advice. Several licences were declared by repackagers (Qiita, microbiomeDataSets, MicrobiomeBenchmarkData, MLRepo) rather than by the data creators. Treat those as "permissive with moderate confidence", and keep full attribution to the original study in every record.
