# Reference results for vignettes/articles/case_aquatic_saline_lakes.Rmd
#
# Reproduces the analyses of
#   Szabo A, Szekely AJ, Boros E, et al. (2025) A matter of salt: Global
#   assessment of the effect of salt ionic composition as a driver of aquatic
#   bacterial diversity. Limnology and Oceanography Letters 11: e70088.
#   https://doi.org/10.1002/lol2.70088  (CC BY 4.0)
# with the reference implementations the authors used (vegan, adespatial,
# indicspecies, geosphere), following the authors' scripts in
# https://github.com/attiszabo/MatterOfSalt (MIT licence), commit d53b466.
#
# Run with a UTF-8 locale, e.g.
#   LANG=C.UTF-8 Rscript reference.r > reference_output.txt 2>&1
# The reference packages were installed in a private library, put first on
# the library path here.

.libPaths(c('/opt/rlib-aquatic_saline_lakes', '/opt/mieco-rlib', .libPaths()))
suppressPackageStartupMessages({
  library(vegan)
  library(adespatial)
  library(indicspecies)
  library(geosphere)
})

for (p in c('vegan', 'permute', 'adespatial', 'indicspecies', 'geosphere'))
  cat(sprintf('%-13s %s\n', p, packageVersion(p)))
cat(R.version.string, '\n\n')

options(width = 120, warn = 1)
sha  <- 'd53b46648f191dc1abd308e41afc7d10a68be8a1'
base <- paste0('https://raw.githubusercontent.com/attiszabo/MatterOfSalt/', sha, '/data/')
f_otu  <- tempfile(fileext = '.shared')
f_meta <- tempfile(fileext = '.csv')
download.file(paste0(base, 'V4_otutable99.shared'), f_otu,  mode = 'wb', quiet = TRUE)
download.file(paste0(base, 'V4_meta.csv'),          f_meta, mode = 'wb', quiet = TRUE)
cat('md5 V4_otutable99.shared', tools::md5sum(f_otu), '\n')
cat('md5 V4_meta.csv         ', tools::md5sum(f_meta), '\n\n')

# --- Data, as the authors read it ------------------------------------------
otu_raw <- read.table(f_otu, header = TRUE, row.names = 2, sep = '\t')
otu_raw <- otu_raw[, -(1:2)]                        # drop label, numOtus
meta    <- read.csv(f_meta, header = TRUE, na.strings = '?', row.names = 1,
                    encoding = 'latin1')
cat('Samples x OTUs:', dim(otu_raw), '\n')
cat('Same sample order in both files:', identical(rownames(otu_raw), rownames(meta)), '\n')

# The two files list the samples in different orders. vegan does not match
# rows by name, so align the OTU table to the metadata.
otu <- as.matrix(otu_raw[rownames(meta), ])
cat('Reads per sample:', unique(rowSums(otu)), '\n')
# 1428 OTUs have no reads in any sample (left over from rarefaction). They
# make wisconsin() divide by zero, so they are dropped; no other result
# depends on them.
cat('OTUs with no reads:', sum(colSums(otu) == 0), '\n')
otu <- otu[, colSums(otu) > 0]
cat('OTUs kept:', ncol(otu), '\n')
cat('Samples per ionic composition type:\n'); print(table(meta$type))
cat('Samples per continent:\n');             print(table(meta$Continent))
cat('Distinct SiteID values:', length(unique(meta$SiteID)), '\n')
cat('Distinct Region values:', length(unique(meta$Region)), '\n\n')

# --- Figure 2: NMDS (stress) -----------------------------------------------
set.seed(14560722)                                   # the authors' seed
otu_mds <- metaMDS(otu, trace = 0)
cat('== metaMDS (Bray-Curtis on Wisconsin + sqrt transformed counts)\n')
cat('stress:', otu_mds$stress, ' converged:', otu_mds$converged, '\n\n')

# --- Figure 2B: envfit -------------------------------------------------------
env_vars <- meta[, 2:17]          # Salinity ... DOC, as in the authors' code
# On the 58 samples with all 16 variables, SamplingDepth is constant, and
# envfit() warns 'the standard deviation is zero' once per permutation.
# Those warnings are counted rather than printed.
quiet_sd <- function (expr) {
  n <- 0
  r <- withCallingHandlers(expr, warning = function (w) {
    if (grepl('standard deviation is zero', conditionMessage(w))) {
      n <<- n + 1; invokeRestart('muffleWarning') } })
  cat(n, "warnings 'the standard deviation is zero' (SamplingDepth) muffled\n")
  r }
cat('Samples with all 16 variables:', sum(complete.cases(env_vars)), '\n')
set.seed(14560722)
ef <- quiet_sd(envfit(otu_mds, env_vars, permutations = 1000, na.rm = TRUE))
cat('== envfit on the metaMDS ordination (1000 permutations)\n')
print(data.frame(r2 = round(ef$vectors$r, 4), p = ef$vectors$pvals))
cat('\n')

# Deterministic check of envfit: fit the same variables on the first two
# axes of a PCoA of Bray-Curtis distances of the transformed table used by
# metaMDS (wisconsin(sqrt(x))), which has no random start.
bc_ws <- vegdist(wisconsin(sqrt(otu)), 'bray')
pc    <- cmdscale(bc_ws, k = 2)
set.seed(1)
ef_pc <- quiet_sd(envfit(pc, env_vars, permutations = 999, na.rm = TRUE))
cat('== envfit on PCoA axes 1-2 of Bray-Curtis(wisconsin(sqrt(counts)))\n')
print(sprintf('%-13s %.10f', names(ef_pc$vectors$r), ef_pc$vectors$r))
cat('\n')

# --- Figure 2A: salinity surface (ordisurf) --------------------------------
# The authors drew ordisurf(otu_mds_rot ~ V4_meta$Salinity) with vegan's
# defaults (a thin plate spline, k = 10, REML, select = TRUE), on the NMDS
# rotated by MDSrotate(). Samples without a salinity value are left out.
sal <- meta$Salinity
surf_row <- function (fit, label) {
  st <- summary(fit)$s.table
  cat(sprintf('%-28s n = %d  edf = %.10f  Ref.df = %.10f  F = %.10f  p = %.4g\n',
              label, summary(fit)$n, st[1, 'edf'], st[1, 'Ref.df'], st[1, 'F'], st[1, 'p-value']))
  cat(sprintf('%-28s R2.adj = %.10f  dev.expl = %.10f  REML = %.10f  scale = %.10f\n',
              '', summary(fit)$r.sq, summary(fit)$dev.expl, fit$gcv.ubre, summary(fit)$scale))
  cat(sprintf('%-28s fitted: sum = %.8f  min = %.10f  max = %.10f\n',
              '', sum(fitted(fit)), min(fitted(fit)), max(fitted(fit))))
}
cat('Samples without Salinity:', sum(is.na(sal)), '\n')
cat('== ordisurf(Salinity) on the metaMDS NMDS, rotated as the authors did, and not\n')
otu_mds_rot <- MDSrotate(otu_mds, sal, na.rm = TRUE)
surf_row(ordisurf(otu_mds_rot, sal, plot = FALSE), 'NMDS, MDSrotate()')
surf_row(ordisurf(otu_mds, sal, plot = FALSE), 'NMDS, not rotated')
# Deterministic check: the PCoA of the same distances (pc, above).
cat('== ordisurf(Salinity) on PCoA axes 1-2 of Bray-Curtis(wisconsin(sqrt(counts)))\n')
surf_row(ordisurf(pc, sal, plot = FALSE), 'PCoA (cmdscale)')
cat('\n')

# --- Figure 3A: three-way PERMANOVA ----------------------------------------
# The authors' formula reads `type * Site * Salinity`. The metadata have no
# `Site` column; `Region` (ten geographic regions) reproduces the published
# R2 values, so it is used here.
ms <- meta[!is.na(meta$Salinity), ]
bc <- vegdist(otu[rownames(ms), ], 'bray')
set.seed(14560722)
perm <- adonis2(bc ~ type * Region * Salinity, data = ms, by = 'terms',
                permutations = 999)
cat('== adonis2(bray ~ type * Region * Salinity, by = "terms"), n =', nrow(ms), '\n')
print(perm)
cat('R2 (10 digits):\n'); print(sprintf('%-22s %.10f', rownames(perm), perm$R2))
cat('F (10 digits):\n');  print(sprintf('%-22s %.10f', rownames(perm), perm$F))
cat('\n')

# Two variants, R2 only (no permutations): the authors' code pairs the OTU
# table in file order with the metadata in file order; and the region
# spelled two ways (North_Kazakhstan, North_Kazahstan) merged into one.
bc_file <- vegdist(otu_raw[rownames(otu_raw) %in% rownames(ms), ], 'bray')
r2_file <- adonis2(bc_file ~ type * Region * Salinity, data = ms, by = 'terms',
                   permutations = 0)$R2
ms$Region9 <- sub('North_Kazahstan', 'North_Kazakhstan', ms$Region)
r2_9 <- adonis2(bc ~ type * Region9 * Salinity, data = ms, by = 'terms',
                permutations = 0)$R2
cat('R2 with the files\' own (mismatched) row orders:', sprintf('%.4f', r2_file), '\n')
cat('R2 with the two Kazakhstan spellings merged:  ', sprintf('%.4f', r2_9), '\n\n')

# --- Supporting Fig. S8: distance decay and Mantel test --------------------
bc_all <- vegdist(otu, 'bray')
geo_km <- distm(meta[, c('Long', 'Lat')], fun = distHaversine) / 1000
set.seed(14560722)
mt <- mantel(bc_all, as.dist(geo_km), method = 'pearson', permutations = 999)
cat('== Mantel: Bray-Curtis vs Haversine distance (km), samples aligned\n')
cat(sprintf('r = %.10f  p = %.4f\n', mt$statistic, mt$signif))
dd <- lm(I(1 - as.vector(bc_all)) ~ I(as.vector(as.dist(geo_km)) / 1000))
cat(sprintf('Distance-decay slope (similarity per 1000 km) = %.10f, intercept = %.10f\n',
            coef(dd)[2], coef(dd)[1]))
# The authors' script pairs the OTU table in file order with the metadata
# in file order. Repeat that to see which pairing gives the published r.
bc_file <- vegdist(otu_raw, 'bray')
set.seed(14560722)
mt_file <- mantel(bc_file, as.dist(geo_km), method = 'pearson', permutations = 999)
cat(sprintf('Same test with the files\' own (mismatched) row orders: r = %.4f\n\n',
            mt_file$statistic))

# --- Supporting Fig. S4: variance inflation factors -------------------------
drop <- c('type', 'Continent', 'Region', 'SiteID', 'Lat', 'Long',
          'SamplingDepth', 'TOC', 'X16S_Region_Amplified')
env_data <- na.omit(meta[, setdiff(names(meta), drop)])
cat('== vif.cca of the environmental variables, n =', nrow(env_data), '\n')
v <- vif.cca(rda(env_data ~ ., data = env_data))
print(sprintf('%-12s %.10f', names(v), v))
cat('\n')

# --- Figure 3B: variance partitioning --------------------------------------
otu_hell <- decostand(otu, 'hellinger')
env   <- meta[, c('Salinity', 'pH', 'SamplingDepth')]
ionic <- meta[, c('Na', 'K', 'Ca', 'Mg', 'Cl', 'SO4', 'HCO3_CO3')]
geo   <- meta[, c('Long', 'Lat')]
keep  <- complete.cases(env) & complete.cases(ionic)
env_c <- env[keep, ];  ionic_c <- ionic[keep, ];  geo_c <- geo[keep, ]
y     <- otu_hell[keep, ]
cat('== Variance partitioning, n =', sum(keep), '\n')

# Speed: RDA statistics (R2, F, eigenvalues) depend on the centred response
# only through its cross-products, so the principal component scores of the
# Hellinger table (332 x 331) give exactly the same tests as the table itself
# (332 x 21669), many times faster. They are used for vif.cca(), anova.cca()
# and ordiR2step(); varpart() below uses the table itself, and a check shows
# that both give the same partition.
y_pc <- prcomp(y)$x

cat('vif.cca, environment:\n'); print(vif.cca(rda(y_pc ~ ., data = env_c)))
cat('vif.cca, seven ions:\n');  print(vif.cca(rda(y_pc ~ ., data = ionic_c)))
ionic_c <- ionic_c[, c('Na', 'K', 'Ca', 'Cl', 'HCO3_CO3')]
cat('vif.cca, five ions kept:\n'); print(vif.cca(rda(y_pc ~ ., data = ionic_c)))

# The authors' transformations toward normality, then standardization.
env_c$Salinity      <- log(env_c$Salinity + 1)
env_c$pH            <- log(env_c$pH + 1)
env_c$SamplingDepth <- 1 / env_c$SamplingDepth
env_c <- decostand(env_c, 'standardize')
ionic_c$Na       <- log(max(ionic_c$Na + 1) - ionic_c$Na + 1)
ionic_c$K        <- log(ionic_c$K + 1)
ionic_c$Ca       <- log(ionic_c$Ca + 1)
ionic_c$Cl       <- sqrt(ionic_c$Cl)
ionic_c$HCO3_CO3 <- log(ionic_c$HCO3_CO3 + 1)
ionic_c <- decostand(ionic_c, 'standardize')

geo_dbmem <- dbmem(geo_c, silent = TRUE)
geo_mem   <- as.matrix(geo_dbmem)
cat('dbMEM truncation threshold:', sprintf('%.10f', give.thresh(dist(geo_c))), '\n')
cat('dbMEM: number of positive MEMs:', ncol(geo_mem), '\n')
cat('dbMEM eigenvalues (first 5):', sprintf('%.10f', head(attr(geo_dbmem, 'values'), 5)), '\n')

vp <- varpart(y, env_c, ionic_c, geo_mem)
cat('varpart(Hellinger counts, environment, ions, dbMEM):\n')
print(vp)
cat('Individual fractions, adjusted R2 (10 digits):\n')
print(sprintf('%-28s %.10f', rownames(vp$part$indfract), vp$part$indfract$Adj.R.square))
cat('Testable unions, adjusted R2 (10 digits):\n')
print(sprintf('%-28s %.10f', rownames(vp$part$fract), vp$part$fract$Adj.R.square))
vp_pc <- varpart(y_pc, env_c, ionic_c, geo_mem)
cat('Largest difference of the fractions computed from the PC scores:',
    max(abs(vp_pc$part$indfract$Adj.R.square - vp$part$indfract$Adj.R.square)), '\n')
cat('\n')

# Variants tried to explain the difference from the published fractions:
# subsets of the three MEMs, and the authors' code with the OTU table and
# metadata in their files' (mismatched) row orders.
vp_frac <- function (v) sprintf('%.4f', v$part$indfract$Adj.R.square)
cat('Fractions [a]..[h] with subsets of the MEMs:\n')
for (m in list(1, 2, 3, 1:2, c(1, 3), 2:3))
  cat(sprintf('  MEM %-5s', paste(m, collapse = ',')),
      vp_frac(varpart(y, env_c, ionic_c, geo_mem[, m, drop = FALSE])), '\n')
y_file <- decostand(otu_raw, 'hellinger')
y_file <- y_file[rownames(y_file) %in% rownames(env_c), ]
cat('  file order', vp_frac(varpart(y_file, env_c, ionic_c, geo_mem)), '\n\n')

# Permutation tests of the sets, the six anova.cca() calls of the authors'
# script: each set alone, then each set given one other.
tests <- list(
  'environment'          = list(env_c,   NULL),
  'ions'                 = list(ionic_c, NULL),
  'dbMEM'                = list(geo_mem, NULL),
  'environment | ions'   = list(env_c,   ionic_c),
  'ions | dbMEM'         = list(ionic_c, geo_mem),
  'dbMEM | environment'  = list(geo_mem, env_c))
for (nm in names(tests)) {
  set.seed(14560722)
  a <- anova.cca(rda(y_pc, tests[[nm]][[1]], tests[[nm]][[2]]), permutations = 999)
  cat(sprintf('anova.cca %-22s Df %2d  F = %.10f  p = %.3f\n', nm, a$Df[1], a$F[1], a$`Pr(>F)`[1]))
}
cat('\n')

# Forward selection. The authors ran ordistep() (p-value based, forward and
# backward); mieco's forward_select() follows ordiR2step(), so ordiR2step()
# is run here for the comparison.
cat('== ordiR2step (forward selection by adjusted R2, Blanchet et al. 2008)\n')
set.seed(14560722)
s_env <- ordiR2step(rda(y_pc ~ 1, data = env_c), scope = formula(rda(y_pc ~ ., data = env_c)),
                    permutations = 999, trace = FALSE)
cat('environment, selected:', attr(terms(s_env), 'term.labels'), '\n')
print(s_env$anova)
set.seed(14560722)
s_ion <- ordiR2step(rda(y_pc ~ 1, data = ionic_c), scope = formula(rda(y_pc ~ ., data = ionic_c)),
                    permutations = 999, trace = FALSE)
cat('ions, selected:', attr(terms(s_ion), 'term.labels'), '\n')
print(s_ion$anova)
cat('\n')

# --- Figure 4: indicator OTUs ----------------------------------------------
otu_abund <- otu[, colSums(otu > 25) >= 1 & colSums(otu > 0) >= 3]
cat('== multipatt(func = "r.g", 999 permutations) on', ncol(otu_abund), 'OTUs\n')
set.seed(14560722)
ind <- multipatt(as.data.frame(otu_abund), meta$type, func = 'r.g',
                 control = how(nperm = 999))
sig <- !is.na(ind$sign$p.value) & ind$sign$p.value <= 0.05
ngr <- rowSums(ind$sign[, grep('^s\\.', names(ind$sign))])
cat('Indicator OTUs (p <= 0.05):', sum(sig), '\n')
cat('  of one type:', sum(sig & ngr == 1), '  of several types:', sum(sig & ngr > 1), '\n')
cat('  by best combination:\n')
print(table(ind$sign$index[sig]))
cat('Combinations (index):', paste(seq_len(ncol(ind$comb)), colnames(ind$comb), collapse = '; '), '\n')
cat('Best combination of every OTU (all p-values):\n')
print(table(ind$sign$index))
cat(sprintf('Sum of the statistic over all OTUs: %.10f\n', sum(ind$sign$stat)))
cat('Statistic of the 5 most abundant OTUs (10 digits):\n')
top <- names(sort(colSums(otu_abund), decreasing = TRUE))[1:5]
print(sprintf('%-10s %s %.10f', top, colnames(ind$comb)[ind$sign[top, 'index']], ind$sign[top, 'stat']))
