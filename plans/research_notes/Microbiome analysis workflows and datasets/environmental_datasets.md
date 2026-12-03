# Environmental microbial ecology datasets with downloadable counts + metadata (for mieco user guides)

Scope: open-access environmental papers (soil, rhizosphere, marine, freshwater, wastewater/built, global surveys)
whose processed sample-by-feature count table and environmental metadata can be downloaded today, so the
paper's analysis can be redone in mieco. Checked 2026-12-03 by landing pages, APIs and file headers only
(no large downloads). "Verified" means the file list or header was seen in this session.

Note on sourcing: file locations, sizes, column names and sample counts below were seen in this session and are
cited. Descriptions of what a paper's analysis did are cited where a source was read; where they come from
background knowledge of the paper and were NOT re-read here, they are marked "(unverified, from background
knowledge)" and listed again under Gaps.

## Is the count table actually downloadable today?

### Takeaway
Twelve candidates have a processed count (or abundance) table that is confirmed to be online now. Eight of them
are strong. MiDAS 4 (global wastewater), the Earth Microbiome Project, Tara Oceans miTAG, Edwards 2018 rice, the
GCMP Australia coral repo, the OTUtable bog lakes and the microeco wetland data all ship real counts plus metadata,
and most have taxonomy. Several famous papers are raw-reads-only or could not be confirmed: Walters 2018 maize,
Lauber 2009, Ramirez 2014 Central Park, Bahram 2018, Stegen 2013 Hanford, Leff 2015 NutNet and Ning 2020 iCAMP
grassland. iCAMP's bundled example data is randomly generated, so it can't be used.

### Cited Findings

#### A. Verified candidates (count table confirmed online)

**1. MiDAS 4 global wastewater survey (Dueholm et al. 2022)**
- Citation: Dueholm MKD et al. 2022. "MiDAS 4: A global catalogue of full-length 16S rRNA gene sequences and taxonomy for studies of bacterial communities in wastewater treatment plants." *Nat Commun* 13:1908. DOI 10.1038/s41467-022-29438-7. OA (in PMC: PMC8989995) — [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML)
- Design: 740 WWTPs in 425 cities, 31 countries, 6 continents, two biological replicates per plant. After dropping samples with fewer than 10,000 reads, 861 V1-V3 and 666 V4 samples remain — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML)
- Data availability: "Raw data files for the R scripts are available at Figshare [10.6084/m9.figshare.16566408.v1]". The R scripts are at https://github.com/msdueholm/MiDAS4, and raw reads are under SRA PRJNA728873 — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML)
- The figshare item 16566408 is "Raw data for analysis in R": one file, `Dueholm2021a_data.zip`, 129,619,266 bytes, published 2021-09-03 — [figshare API](https://api.figshare.com/v2/articles/16566408)
- The GitHub scripts read `data/V13_ASVtab.txt`, `data/V13_OTUtab.txt`, `data/V13ASV_vs_MiDAS_4.8.sintax` (taxonomy), `data/DataS1_210413.txt` (WWTP metadata) and `data/2020-07-03_Sequencing_metadata.txt`, and load them with ampvis2 `amp_load()` — [MiDAS4 Figure5 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/Figure5_S5_V13_Beta-diversity.Rmd); [FigureS4 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/FigureS4_Distance_decay_rates.Rmd)
- Analyses in the paper: (1) rarefy to 10,000 reads, then observed taxa and inverse Simpson, compared with Kruskal-Wallis and Dunn post hoc (Bonferroni). (2) Genus-level Bray-Curtis and Soerensen, ordinated by PCoA. (3) One-variable PERMANOVA (adonis R²); continent and temperature explained the most, with process type, industrial load and climate zone also significant. (4) Distance decay: similarity falls with geographic distance only within about 2,500 km. (5) RDA to find genera that indicate process type and temperature. (6) Core taxa: >0.1% relative abundance in 80% (strict), 50% (general) or 20% (loose) of plants, plus conditionally rare or abundant taxa (CRAT) — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML)
- The scripts call `adonis(bc.dist.matrix ~ Temp_range / ClimateZone2 / Continent / ind_text / Process_type)` and write RDA scores to `output/DataS3_V13.csv` — [Figure5 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/Figure5_S5_V13_Beta-diversity.Rmd)
- The distance-decay script runs `mantel(dist.bray, dist.geo, method="spearman", permutations=999)` and fits `lm((1-community) ~ geo_km)` separately for distances below and at or above 2,500 km — [FigureS4 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/FigureS4_Distance_decay_rates.Rmd)
- Other scripts in the repo: FigureS3_Alpha_diversity.Rmd, Figure6a_6b_S7_Core_analysis.Rmd, FigureS6_V4_Beta-diversity.Rmd and others — [GitHub tree](https://github.com/msdueholm/MiDAS4)

**2. Earth Microbiome Project release 1 (Thompson et al. 2017)**
- Files: Zenodo record 890000 (CC BY 4.0, 47.3 GB in total). It holds `emp_deblur_90bp/100bp/150bp.release1.biom` (167-287 MB each), closed-reference GG/SILVA BIOMs, the mapping files `emp_qiime_mapping_{release1,qc_filtered,subset_2k,subset_5k,subset_10k}_20170912.tsv` (1.6 MB for the 2k subset), and `emp_observation_info_*.tar.gz`, which contain sequences, trees and taxonomies — [Zenodo 890000](https://zenodo.org/records/890000)
- Subset and rarefied BIOMs are on the FTP: `emp_deblur_90bp.subset_2k.rare_5000.biom`, `emp_cr_gg_13_8.subset_2k.rare_10000.biom`, and so on. Deblur placement trees are `emp90.5000_1000_rxbl_placement_pruned75.tog.tre` and similar — [EMP ftp_contents.txt](https://raw.githubusercontent.com/biocore/emp/master/data/ftp_contents.txt); [EMP data README](https://github.com/biocore/emp/blob/master/data/README.md)
- Mapping-file columns, read from the 2k-subset header in this session: `latitude_deg, longitude_deg, depth_m, altitude_m, elevation_m, env_biome/feature/material, envo_biome_0..5, empo_0..3, adiv_observed_otus, adiv_chao1, adiv_shannon, adiv_faith_pd, temperature_deg_c, ph, salinity_psu, oxygen_mg_per_l, phosphate_umol_per_l, ammonium_umol_per_l, nitrate_umol_per_l, sulfate_umol_per_l`, plus host taxonomy and study_id — [Zenodo mapping file header](https://zenodo.org/records/890000/files/emp_qiime_mapping_subset_2k_20170912.tsv?download=1)
- Precomputed alpha diversity (`emp_alpha_div.tar.gz`) and UniFrac distance and PC archives are also posted, so mieco results can be checked against them — [Zenodo 890000](https://zenodo.org/records/890000)

**3. Tara Oceans miTAG (Sunagawa et al. 2015, *Science* 348:1261359)**
- Files on the companion site: `miTAG.taxonomic.profiles.release.tsv.gz` (annotated 16S OTU count table, 1.5 MB), `mOTU.linkage-groups.relab.release.tsv`, `16S.OTU.SILVA.reference.sequences.fna.gz` (11 MB), and `OM.CompanionTables.xlsx`. The workbook holds Table W1 (sample description) and Table W8 ("associated metadata used for analysis"). There are 243 samples from 68 stations; 139 prokaryote-enriched samples were used for the miTAG profiles — [Tara companion page](https://ocean-microbiome.org/v1/companion.html)
- The files are now hosted on Zenodo record 24029786, "ocean-microbiome v1" (CC BY 4.0, published 2026-11-07). The miTAG file returns HTTP 200 with content-length 1,475,037; the companion xlsx is 1,223,407 bytes — [Zenodo API 24029786](https://zenodo.org/api/records/24029786)
- The old URL ocean-microbiome.embl.de now redirects (301) to ocean-microbiome.org/v1 — [redirect observed](http://ocean-microbiome.embl.de/companion.html)

**4. Rice root microbiome across the plant life cycle (Edwards et al. 2018, *PLOS Biol*)**
- Citation: Edwards JA et al. 2018. "Compositional shifts in root-associated bacterial and archaeal microbiota track the plant life cycle in field-grown rice." *PLOS Biol*. DOI 10.1371/journal.pbio.2003862 (OA journal). The data are at Dryad doi:10.5061/dryad.7q7k1 — [Dryad](https://datadryad.org/dataset/doi:10.5061/dryad.7q7k1)
- Dryad files (64.5 MB in total): `lc_study_otu_table.tsv.gz` (97% OTUs, 5.98 MB), `lc_study_mapping_file.tsv` (155 KB), `gg_otus_tax.rds` (Greengenes 13_8 taxonomy), `organelle.rds`, and tidy `cal_2016.rds` and `cal_ark_data.rds`. The study has 1,588 samples from three seasons (California 2014-2015, California 2016, Arkansas 2016) and root compartments — [Dryad](https://datadryad.org/dataset/doi:10.5061/dryad.7q7k1)
- Analysis code is at github.com/bulksoil/LifeCycleManuscript (`diversity2.rmd`, `random_forests2.Rmd`, `arbuckle_2016_2.Rmd`, `data_clean.rmd`) — [GitHub API listing](https://api.github.com/repos/bulksoil/LifeCycleManuscript/contents); repo named in the paper's data statement per [search result summary](https://datadryad.org/dataset/doi:10.5061/dryad.7q7k1)
- The earlier Edwards et al. 2015 *PNAS* rice paper (DOI 10.1073/pnas.1414592112) had no confirmed processed-table deposit — [search](https://pmc.ncbi.nlm.nih.gov/articles/PMC4345613/)

**5. Global Coral Microbiome Project, Australia (Pollock et al. 2018, *Nat Commun*)**
- Citation: Pollock FJ et al. 2018. "Coral-associated bacteria demonstrate phylosymbiosis and cophylogeny." *Nat Commun* 9. DOI 10.1038/s41467-018-07275-x — [GBIF/citation](https://gbif.org/dataset/c6f2c42a-2ac9-442d-81da-aa076771bc39)
- The GitHub repo zaneveld/GCMP_Australia_Coevolution holds `1_canonical_starting_files/input/otu_table_mc2_wtax_no_pynast_failures_no_organelles.biom` (38.8 MB, with taxonomy), `gcmp16S_map_r25.txt` (1.28 MB mapping file), `gg_constrained_rep_set_fastttree.tre` and `rep_set.tre` (microbial trees, about 7 MB), `host_tree_from_step_11.newick` (coral host tree), and rarefied subsets (`..._even1000.biom`) — [GitHub tree API](https://api.github.com/repos/zaneveld/GCMP_Australia_Coevolution/git/trees/HEAD?recursive=1)
- A figshare collection "The Global Coral Microbiome Project - Australia" (3855466) also exists. It returned 403 to the fetcher, so its contents were not checked — [figshare](https://figshare.com/collections/The_Global_Coral_Microbiome_Project_-_Australia/3855466)
- The zaneveld/GCMP_Neutral_Theory repo holds only a README (134 bytes), so it has no usable neutral-model data — [GitHub API](https://api.github.com/repos/zaneveld/GCMP_Neutral_Theory/git/trees/HEAD?recursive=1)

**6. North Temperate Lakes bog-lake time series (Linz et al. 2017, *mSphere*), CRAN package OTUtable**
- `otu_table`: 1,387 samples × 6,208 OTUs from 8 bog lakes over 4 years (the package title says 4 years; the paper title says five). It includes replicates, and every column is rarefied to 2,500 reads. Sample names encode lake, epilimnion or hypolimnion, date and replicate — [OTUtable otu_table.Rd](https://raw.githubusercontent.com/cran/OTUtable/master/man/otu_table.Rd)
- `taxonomy`: 7 ranks × 6,208 OTUs, classified with the freshwater database and then Greengenes — [taxonomy.Rd](https://raw.githubusercontent.com/cran/OTUtable/master/man/taxonomy.Rd)
- `metadata`: temperature and oxygen depth profiles, 6 columns × 13,607 rows. Dates may not match samples exactly — [metadata.Rd](https://raw.githubusercontent.com/cran/OTUtable/master/man/metadata.Rd)
- Source repo: McMahonLab/North_Temperate_Lakes-Microbial_Observatory. Paper: Linz A et al. 2017, "Bacterial community composition and dynamics spanning five years in freshwater bog lakes," *mSphere* — [search summary / CRAN](https://packages.oit.ncsu.edu/cran/web/packages/OTUtable/citation.html); [PMC5489657](https://pmc.ncbi.nlm.nih.gov/articles/PMC5489657)

**7. microeco example data: Chinese wetland soils (An et al. 2019, *Geoderma*)**
- The microeco package ships `otu_table_16S` (13,628 features), `taxonomy_table_16S`, `phylo_tree_16S` (Newick), `sample_info_16S` (SampleID, Group, Type, Saline) and `env_data_16S`. The tutorial preview of `env_data_16S` shows Latitude, Longitude, Altitude, Temperature and Precipitation. There are 90 samples from inland (IW), coastal (CW) and Tibetan Plateau (TW) wetlands in regions NE, NW, NC, YML, SC, YU and QTP — [microeco tutorial](https://chiliubio.github.io/microeco_tutorial/basic-class.html)
- Source: An J et al. 2019. "Soil bacterial community structure in Chinese wetlands." *Geoderma* 337:290-299 — [microeco tutorial](https://chiliubio.github.io/microeco_tutorial/basic-class.html)

**8. Atacama Desert soils, QIIME 2 tutorial (Neilson et al. 2017, *mSystems*)**
- The sample metadata TSV (Google-Sheet backed via data.qiime2.org) has these columns: `elevation, extract-concen, amplicon-concentration, extract-group-no, transect-name, site-name, depth, ph, toc, ec, average-soil-relative-humidity, relative-humidity-soil-high, relative-humidity-soil-low, percent-relative-humidity-soil-100, average-soil-temperature, temperature-soil-high, temperature-soil-low, vegetation, percentcover`. The file has 76 lines, so about 74-75 samples — [data.qiime2.org sample_metadata.tsv](https://data.qiime2.org/2024.10/tutorials/atacama-soils/sample_metadata.tsv)
- The old docs.qiime2.org Atacama page now returns 404 for 2024.5 and 2024.10. Docs moved to amplicon-docs.qiime2.org with release 2025.4 — [search summary](https://docs.qiime2.org/2024.10/tutorials/atacama-soils/)

**9. phyloseq built-in GlobalPatterns (Caporaso et al. 2011, *PNAS* 108:4516-4522)**
- 26 samples × 19,216 OTUs, with a tree and a taxonomy table. Sample data include SampleType (soil, ocean, freshwater, sediment, feces, skin, tongue, mock) — [phyloseq allData.R](https://raw.githubusercontent.com/joey711/phyloseq/master/R/allData.R)

**10. phyloseq built-in soilrep (Zhou et al. 2011, *ISME J* 5:1303-1313)**
- 56 samples × 16,825 OTUs; the design variable is soil Treatment (warming × clipping). No tree — [phyloseq allData.R](https://raw.githubusercontent.com/joey711/phyloseq/master/R/allData.R)

**11. ampvis2 built-in MiDAS (McIlroy et al. 2015, *Database* bav062)**
- Activated sludge from 55 Danish WWTPs, 2006-2013, 16S Illumina; loaded with `data("MiDAS")`. The help page gives no sample count, OTU count, metadata columns or tree status — [ampvis2 reference](https://kasperskytte.github.io/ampvis2/reference/MiDAS.html)

**12. Global atlas of dominant soil bacteria (Delgado-Baquerizo et al. 2018, *Science* 359:320-325)**
- Figshare 5611321 (v4, DOI 10.6084/m9.figshare.5611321, 2022-01-20) holds `Dataset_figshare.xlsx` (543,825 bytes). It has four sheets: Dominant_taxa (abundance of the dominant bacterial taxa), its metadata, Environmental_data ("all the environmental data used in this study") and its metadata. Three raw-sequence zips (`16s_Science_1..3_of_3.zip`, about 13.2 GB) sit alongside — [figshare API](https://api.figshare.com/v2/articles/5611321)
- 237 soil samples from six continents; about 500 phylotypes (about 2%) make up nearly half of soil bacterial communities — [search summary of paper](https://researchers.westernsydney.edu.au/en/publications/a-global-atlas-of-the-dominant-bacteria-found-in-soil/)
- A private-link copy (figshare.com/s/82a2d3f5d38ace925492) returned 403 to the fetcher. The public article 5611321 is the one to use — [figshare](https://figshare.com/s/82a2d3f5d38ace925492)
- An author manuscript copy is at Zenodo 1318753 — [Zenodo PDF](https://zenodo.org/records/1318753/files/Manuscript_Zenodo_MDB.pdf)

**13. NEON soil microbe community taxonomy (DP1.10081.002)**
- DP1.10081.001 is deprecated; the January 2025 revision DP1.10081.002 re-infers ASVs and taxonomy across all samples (16S with RDP trainset 19, ITS with UNITE v10). Per-sample OTU and taxonomy tables are linked from the sampleMetadata tables, and neonUtilities stacks them into a `perSampleTaxonomy` table per marker — [NEON blog](https://www.neonscience.org/impact/observatory-blog/new-microbe-community-taxonomy-data-products)
- neonMicrobe (R) links NEON amplicon data to soil chemistry and plant data products — [NEON search summary](https://par.nsf.gov/biblio/10361906)

#### B. Excluded or unconfirmed (no processed table found)

- **iCAMP `example.data`** is "randomly generated, just for test" — [iCAMP help](https://search.r-project.org/CRAN/refmans/iCAMP/html/example.data.html). The iCAMP1 GitHub `Examples/SimpleOTU` folder is also a toy: `otus.txt` 1,452 bytes, `tree.nwk` 985 bytes, `environment.txt` 278 bytes. It does ship expected outputs (QPEN, NST, neutral-model statistics) that could serve as unit-test fixtures — [GitHub tree](https://api.github.com/repos/DaliangNing/iCAMP1/git/trees/HEAD?recursive=1)
- **Walters et al. 2018 maize rhizosphere** (PNAS, DOI 10.1073/pnas.1800918115; 4,866 samples, 27 NAM lines, weekly sampling, weather covariates): the paper's data deposition gives only ENA raw reads (PRJEB21985 for 2010, PRJEB21590 for 2015). No processed table was found — [OSTI PDF](https://www.osti.gov/pages/servlets/purl/1482534)
- **Lauber et al. 2009 soil pH** (AEM 75:5111; 88 soils; UniFrac correlated with pH difference, r = 0.79): no Qiita or figshare deposit could be confirmed — [PMC2725504](https://pmc.ncbi.nlm.nih.gov/articles/PMC2725504)
- **Ramirez et al. 2014 Central Park** (Proc R Soc B 281:20141988; 596 soils): only an MGnify reprocessing (GBIF DOI 10.15468/ompozy) and the journal's DC1 supplement turned up, and the supplement's contents are unknown — [GBIF](https://gbif.org/dataset/4a2b864b-f3b8-4964-8147-c28e7f73499e)
- **Bahram et al. 2018 global topsoil** (Nature 560:233; 189 sites, 7,560 subsamples): no OTU table link found — [PubMed](https://pubmed.ncbi.nlm.nih.gov/30069051/)
- **Stegen et al. 2013 Hanford** (ISME J, DOI 10.1038/ismej.2013.93): no OTU table found; a PNNL data node exists but was not inspected — [PNNL](https://data.pnnl.gov/group/nodes/publication/18689)
- **Leff et al. 2015 NutNet** (PNAS 112:10967; 25 grassland sites, N and P additions): only raw reads via MGnify/GBIF (DOI 10.15468/xglez0) were found — [GBIF](https://gbif.org/dataset/dabb020c-9e4e-4e61-b058-bec11779f71b)
- **Ning et al. 2020 grassland warming (iCAMP paper)**, Nat Commun, DOI 10.1038/s41467-020-18560-z: 18,123 OTUs in 658 bins, warming vs control over 5 years, 4 samples per treatment per time point. Environmental variables: soil temperature, drought, precipitation, moisture, soil C and N, plant richness, plant biomass and C4 biomass. Analyses: iCAMP, βNRI, RC, NST, neutral taxa percentage, Mantel, partial Mantel, MRM and varpart. The data-availability statement was not reached in the text that was read — [Europe PMC PMC7501310](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7501310/fullTextXML)
- **Lake Mendota**: JGI lists a McMahon-lab Mendota series with 16S data, but no public processed table was found — [JGI](https://jgi.doe.gov/?p=22839)

### Inferences
- For six candidates (MiDAS 4, EMP, Tara, Edwards 2018, GCMP, Delgado-Baquerizo), the stable, citable route is a DOI-bearing archive (Zenodo, Dryad, figshare). For three (OTUtable, microeco, phyloseq), it is a CRAN or Bioconductor package. Both routes are fine for tests under the "no new dependencies" rule only if mieco stores trimmed copies in data-raw/expected rather than adding Suggests.
- For EMP, use the 2k subset (`emp_deblur_90bp.subset_2k.rare_5000.biom` + `emp_qiime_mapping_subset_2k_20170912.tsv`); the full release BIOMs are 167-313 MB. The deblur placement tree is in the FTP otu_info directory.
- Delgado-Baquerizo gives relative abundances of only the ~500 dominant phylotypes, not full counts. It suits gradient and constrained-ordination demos (it has rich environmental data) but not rarefaction or Hill extrapolation.
- Atacama is borderline: the metadata are confirmed, but the counts must come from running the tutorial's DADA2 step on the subsampled reads, unless the amplicon-docs site still offers a downloadable `table.qza`. This was not confirmed.
- In the paper analyses listed below, the "mieco function" names are my mapping to the method families listed in the task. The exact mieco function names should be checked against NAMESPACE.

### Gaps
- Tara `OM.CompanionTables.xlsx` Table W8 columns were not opened. The variables (temperature, oxygen, nutrients, depth, coordinates) are expected from the paper but not seen here.
- The contents of the MiDAS figshare zip (129.6 MB) were not listed. The file names above come from the scripts that read them.
- The column names of the Edwards 2018 mapping file and the GCMP `gcmp16S_map_r25.txt` were not read. Whether GCMP has seawater temperature, depth and coordinates is unconfirmed.
- The full `env_data_16S` column list in microeco beyond the five previewed (a full list would add soil chemistry such as pH, TOC and N) was not confirmed.
- Sample and OTU counts and metadata columns for the ampvis2 MiDAS dataset were not confirmed.
- Qiita-hosted BIOMs (for example Lauber 2009, Walters 2018, the GCMP global set) could not be checked without browsing Qiita; public Qiita studies may still provide BIOM downloads.

## Does the metadata include the environmental variables used in the paper's main analyses?

### Takeaway
Yes for MiDAS 4 (temperature, climate zone, continent, process type, industrial load: the PERMANOVA variables),
EMP (pH, temperature, salinity, O2, nutrients, coordinates, EMPO), Atacama (pH, TOC, EC, humidity, temperature,
elevation, vegetation), Delgado-Baquerizo (the environmental sheet "used in this study"), and OTUtable (temperature
and O2 profiles). Partly or unconfirmed for Tara (Table W8 not opened), Edwards (design factors rather than
chemistry), GCMP (map not opened) and microeco (climate and geography confirmed, soil chemistry not seen). Trees are
present for EMP, GCMP, microeco and GlobalPatterns; Tara gives SILVA OTU reference sequences, so a tree can be
built.

### Cited Findings
- MiDAS 4 PERMANOVA variables `Temp_range, ClimateZone2, Continent, ind_text (industrial load), Process_type` all come from the WWTP metadata file DataS1 — [Figure5 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/Figure5_S5_V13_Beta-diversity.Rmd). The distance decay uses geographic distance computed from plant coordinates — [FigureS4 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/FigureS4_Distance_decay_rates.Rmd)
- EMP mapping has `ph, temperature_deg_c, salinity_psu, oxygen_mg_per_l, phosphate/ammonium/nitrate/sulfate_umol_per_l, latitude_deg, longitude_deg, depth_m, elevation_m, empo_1..3`. These fields are blank for many samples; the first data row, a human stool sample, has them empty — [mapping header](https://zenodo.org/records/890000/files/emp_qiime_mapping_subset_2k_20170912.tsv?download=1)
- Atacama metadata: 19 environmental and design columns, including pH, TOC, EC, soil humidity and temperature summaries, elevation, transect and site, vegetation and percent cover — [sample_metadata.tsv](https://data.qiime2.org/2024.10/tutorials/atacama-soils/sample_metadata.tsv)
- Delgado-Baquerizo: the "Environmental_data" sheet contains "all the environmental data used in this study" plus a variable and unit dictionary — [figshare API](https://api.figshare.com/v2/articles/5611321)
- OTUtable metadata: temperature and oxygen depth profiles — [metadata.Rd](https://raw.githubusercontent.com/cran/OTUtable/master/man/metadata.Rd)
- Trees: EMP observation-info archives contain "sequences, trees, and taxonomies" — [Zenodo 890000](https://zenodo.org/records/890000). GCMP provides microbial and host trees — [GitHub](https://api.github.com/repos/zaneveld/GCMP_Australia_Coevolution/git/trees/HEAD?recursive=1). microeco provides `phylo_tree_16S` — [microeco tutorial](https://chiliubio.github.io/microeco_tutorial/basic-class.html). GlobalPatterns has a tree; soilrep has none — [phyloseq allData.R](https://raw.githubusercontent.com/joey711/phyloseq/master/R/allData.R). Tara provides `16S.OTU.SILVA.reference.sequences.fna.gz` — [companion](https://ocean-microbiome.org/v1/companion.html)

### Inferences
- The EMP environmental columns are sparse across the whole release. Gradient analyses (pH, temperature, salinity) should first subset to samples with non-missing values, for example the soil (EMPO "Soil (non-saline)") or saline-water subsets.
- MiDAS 4 has no continuous soil-chemistry style variables apart from temperature. Its strength is mixed categorical and continuous PERMANOVA, RDA, distance decay and core taxa, with geographic coordinates available for dbMEM.
- OTUtable's metadata are depth profiles, not one row per sample. A guide would need to derive per-sample epilimnion temperature and O2 by matching lake and date.

### Gaps
- No column list was read for Tara Table W8, the Edwards mapping file or the GCMP map.
- Whether the Delgado-Baquerizo environmental sheet includes coordinates (needed for distance decay and dbMEM) was not confirmed.

## Which datasets give published numbers or figures we could compare against?

### Takeaway
MiDAS 4 is the best "reproduce the numbers" target. The exact R scripts (adonis R², RDA scores, Mantel
distance decay, core definitions) are public alongside the data. EMP is second: it posts precomputed alpha
diversity, UniFrac distances and PCoA. Edwards 2018 and GCMP also publish their analysis code. Tara, Atacama,
Delgado-Baquerizo and OTUtable give figure-level targets only.

### Cited Findings
- MiDAS 4: the scripts run `adonis(...)` per variable, write RDA scores to `output/DataS3_V13.csv`, run a Spearman Mantel on Bray vs geographic distance with 999 permutations, and fit split linear distance-decay models at 2,500 km. The paper reports that continent and temperature explained the most variance — [Figure5 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/Figure5_S5_V13_Beta-diversity.Rmd); [FigureS4 Rmd](https://raw.githubusercontent.com/msdueholm/MiDAS4/main/FigureS4_Distance_decay_rates.Rmd); [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML)
- EMP: `emp_alpha_div.tar.gz` (6.3 MB), `emp_deblur_unifrac_dist.tar.gz` (23.9 GB), `emp_deblur_unifrac_pc.tar.gz` (8.8 GB) and per-sample `adiv_observed_otus/adiv_chao1/adiv_shannon/adiv_faith_pd` columns in the mapping file — [Zenodo 890000](https://zenodo.org/records/890000); [mapping header](https://zenodo.org/records/890000/files/emp_qiime_mapping_subset_2k_20170912.tsv?download=1)
- Edwards 2018: Rmd analysis notebooks (`diversity2.rmd`, `random_forests2.Rmd`) with rendered `.nb.html` outputs — [GitHub API](https://api.github.com/repos/bulksoil/LifeCycleManuscript/contents)
- GCMP: precomputed alpha-rarefaction output (`3a_adiv_australia_analysis/input/alpha_rarefaction_1000_9.txt`) and a summary `BiologicalMatter_stats.txt` — [GitHub tree](https://api.github.com/repos/zaneveld/GCMP_Australia_Coevolution/git/trees/HEAD?recursive=1)
- Walters 2018 (not usable, no table) reports seven 100%-prevalence core OTUs, 251 OTUs at 95% prevalence, and 143 heritable OTUs. These would have been good core-microbiome targets — [OSTI PDF](https://www.osti.gov/pages/servlets/purl/1482534)
- Lauber 2009 (table not confirmed) reports UniFrac vs pH-difference r = 0.79 — [PMC2725504](https://pmc.ncbi.nlm.nih.gov/articles/PMC2725504)
- Ning 2020 (table not confirmed) reports homogeneous selection at 38% and drift at 59% — [OmicsDI summary](https://omicsdi.org/dataset/biostudies-literature/S-EPMC7501310)

### Inferences
- MiDAS 4 uses vegan `adonis` and `mantel`. Because mieco aims to match reference packages, a MiDAS guide can show mieco's PERMANOVA R² and Mantel r beside the published script outputs, differing only by permutation p-value draws.
- The EMP-posted UniFrac distances are huge. For comparisons, recompute on the 2k subset and compare against the subset alpha-diversity columns in the mapping file.

### Gaps
- The exact published statistics (R² values, Mantel r) for MiDAS 4, Tara and Edwards were not extracted in this session. Pull them from the papers and supplements when writing the guides.

## Ranking: top 8 for end-to-end mieco user guides

### Takeaway
Ranked for variety and confidence: (1) MiDAS 4 global wastewater; (2) EMP 2k subset; (3) Tara Oceans miTAG;
(4) Edwards 2018 rice life cycle; (5) microeco Chinese wetlands; (6) OTUtable bog lakes; (7) Atacama soils;
(8) GCMP Australia coral. Alternates: Delgado-Baquerizo global soil atlas (dominant taxa only), phyloseq soilrep
(warming × clipping experiment), GlobalPatterns (teaching).

### Cited Findings
(The facts behind each pick are cited in the first section. Paper-analysis steps that were not re-read in this session are marked unverified.)

1. **MiDAS 4: global survey, distance decay, core taxa, constrained ordination.** Step chain from the verified scripts and paper: rarefy to 10k → observed and inverse Simpson + Kruskal-Wallis/Dunn → genus Bray and Soerensen PCoA → one-variable PERMANOVA (temperature, continent, climate, process, industrial load) → RDA (process, temperature) → Spearman Mantel distance decay with a 2,500 km breakpoint → core taxa (80/50/20% prevalence, >0.1%) and CRAT — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8989995/fullTextXML); [MiDAS4 GitHub](https://github.com/msdueholm/MiDAS4). mieco: rarefaction, alpha diversity and tests, beta distances, PCoA, PERMANOVA, RDA/dbRDA with forward selection, Mantel / Mantel correlogram, distance decay, dbMEM on coordinates, core features, indicator species (process type), Baselga partitioning of Soerensen.
2. **EMP 2k subset: global survey, nestedness, alpha vs pH and temperature.** Files and metadata are verified ([Zenodo 890000](https://zenodo.org/records/890000)). The step chain is unverified, from background knowledge: alpha diversity vs pH and temperature, EMPO-stratified beta diversity (UniFrac PCoA), NODF nestedness across habitats, taxon specificity. mieco: alpha, UniFrac, PCoA, PERMANOVA by EMPO, NODF nestedness, Levins niche breadth across EMPO habitats.
3. **Tara Oceans miTAG: marine gradient and constrained ordination.** Files are verified ([companion](https://ocean-microbiome.org/v1/companion.html)). The step chain is unverified, from background knowledge: temperature as the main driver of composition, depth-layer (SRF, DCM, MES) differences, ordination and varpart against environment, which the Lima-Mendez 2015 network paper reused. mieco: CCA/RDA with forward selection, envfit, bioenv, varpart (environment vs space via dbMEM), Mantel and partial Mantel, co-occurrence networks.
4. **Edwards 2018 rice: experimental time series.** Files are verified ([Dryad](https://datadryad.org/dataset/doi:10.5061/dryad.7q7k1)). Dense temporal sampling across compartments, sites and seasons. The step chain is unverified beyond the notebook names (diversity, random forests for plant age). mieco: principal response curves over plant age by compartment, PERMANOVA (compartment × age × site), alpha over time, Sloan neutral model per compartment, PCoA trajectories.
5. **microeco Chinese wetlands: gradient, constrained ordination, assembly processes.** It has a tree and environmental data ([microeco tutorial](https://chiliubio.github.io/microeco_tutorial/basic-class.html)). The microeco tutorials themselves run RDA/dbRDA, Mantel, βNTI/RCbray, neutral model and networks on these data, so microeco outputs give a direct cross-check (unverified which outputs are published). mieco: Stegen βNTI and RCbray assembly processes, NRI/NTI, Sloan neutral model, RDA with envfit, Mantel, SparCC/SPIEC-EASI networks.
6. **OTUtable bog lakes: freshwater time series and networks.** 1,387 samples × 6,208 OTUs plus temperature and O2 profiles ([CRAN Rd](https://raw.githubusercontent.com/cran/OTUtable/master/man/otu_table.Rd)). mieco: temporal turnover, co-occurrence networks per layer, neutral model, Hill-number alpha over time, epilimnion vs hypolimnion PERMANOVA.
7. **Atacama soils: aridity gradient, bioenv, distance decay along transects.** Rich numeric metadata ([sample_metadata.tsv](https://data.qiime2.org/2024.10/tutorials/atacama-soils/sample_metadata.tsv)). The counts must come from the tutorial's DADA2 run (caveat). mieco: bioenv, envfit, dbRDA with forward selection on humidity, temperature, pH, EC and TOC; Mantel correlogram along transects; alpha vs humidity.
8. **GCMP Australia coral: host-associated marine, phylogeny-heavy.** BIOM, map, microbial tree and host tree on GitHub ([GitHub tree](https://api.github.com/repos/zaneveld/GCMP_Australia_Coevolution/git/trees/HEAD?recursive=1)). The step chain is unverified, from background knowledge: alpha by compartment (tissue, mucus, skeleton), UniFrac beta, phylosymbiosis via Mantel of host-phylogeny distance vs microbiome distance. mieco: Faith PD, UniFrac, PERMANOVA by compartment, Mantel / partial Mantel with host patristic distance, NRI/NTI.

### Inferences
- Variety coverage: global survey (1, 2), marine gradient (3), experimental time series (4, 6), assembly processes plus neutral model (5, with 4 and 6 as secondary), networks (3, 5, 6), spatial and distance decay (1, 7), phylogenetic and host-associated (8).
- MiDAS 4 should be the flagship guide: its open R scripts let every mieco result be checked against a published vegan or ampvis2 call.
- None of the verified datasets is a clean assembly-processes target with published βNTI numbers. The Ning 2020 warming data would be ideal if its data statement points to a processed table. Following that up is the main open lead.

### Gaps
- Paper step chains for EMP, Tara, Edwards 2018, GCMP and An 2019 were not re-read in this session; confirm them against the papers before writing guides.
- Open-access status was confirmed only for MiDAS 4 (PMC). PLOS Biol (Edwards) and Nat Commun (Pollock) are OA journals. Thompson 2017 (Nature) and Sunagawa 2015 (Science) OA status was not checked here, and Delgado-Baquerizo 2018 (Science) has a Zenodo author manuscript.
- Data-availability statements still to check: Ning 2020 (PMC7501310, beyond the first 100k characters), Bahram 2018, Stegen 2013 (PNNL node), Ramirez 2014 (Royal Society DC1 supplement), and Qiita studies for Lauber 2009 and Walters 2018.
