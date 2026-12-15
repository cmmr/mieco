# Reference results for the mixed-model section of
# vignettes/articles/case_animal_elephants.Rmd: the paper's linear mixed
# models of ASV richness and Faith's PD on health and hormone variables,
# with zoo as a random intercept (Additional file 2, Tables S5 and S6),
# rerun with lme4 and lmerTest as the authors ran them (their R Markdown
# file, IMLS_Full Model_Submit_Updated_FINAL.Rmd, chunks "African Full
# Models" and "Asian Full models"). Run it with
#
#   R_LIBS_USER=/opt/mieco-rlib Rscript reference_lmm.r > reference_lmm_output.txt
#
# with lme4, lmerTest and car in /opt/rlib-elephants_lmm and phyloseq in
# /opt/rlib-animal_elephants.
#
# The authors fitted every model by maximum likelihood (REML = FALSE) and
# reduced it with lmerTest::step(). mieco fits mixed models by REML only,
# so the script also refits some models by REML, which is NOT what the
# authors did, to check mieco's REML fit against lme4's on the same data.

.libPaths(c('/opt/rlib-elephants_lmm', '/opt/rlib-animal_elephants', .libPaths()))

suppressPackageStartupMessages({
  library(phyloseq)
  library(lme4)
  library(lmerTest)
  library(car)
})

cat('R', as.character(getRversion()), '\n')
for (p in c('phyloseq', 'lme4', 'lmerTest', 'car', 'Matrix'))
  cat(p, as.character(packageVersion(p)), '\n')

fs <- 'https://ndownloader.figshare.com/files/'
fetch <- function (id) {
  f <- tempfile()
  download.file(paste0(fs, id), f, mode = 'wb', quiet = TRUE)
  f
}
feature_tab <- read.csv(fetch(28081704), header = TRUE, row.names = 1, check.names = FALSE)
taxonomy    <- as.matrix(read.csv(fetch(28081734), row.names = 1))
meta_data   <- read.csv(fetch(28119000), header = TRUE, row.names = 1, encoding = 'UTF-8')
# The total T4 column's name holds a micro sign, which read.csv() mangles
# differently in different locales; give it a plain name.
names(meta_data)[grep('^tot\\.T4', names(meta_data))] <- 'tot.T4.ug.dl'

# The authors' phyloseq object and subsets (chunks "phyloseq" and "subset").
ps <- phyloseq(otu_table(as.matrix(feature_tab), taxa_are_rows = TRUE),
               tax_table(taxonomy), sample_data(meta_data))
ps <- subset_taxa(ps, Kingdom == 'Bacteria')
ps <- subset_taxa(ps, Phylum != 'Cyanobacteria/Chloroplast')
ps@sam_data$BCS <- as.factor(ps@sam_data$BCS)
nz <- function (p) filter_taxa(p, function(x) sum(x) != 0, TRUE)
AfrBlock   <- nz(subset_samples(nz(subset_samples(ps, Species == 'African')), Block == 'Y'))
AsianBlock <- nz(subset_samples(nz(subset_samples(ps, Species == 'Asian')), Block == 'Y'))
df.AfrBlock <- as(sample_data(AfrBlock), 'data.frame')
df.AsBlock  <- as(sample_data(AsianBlock), 'data.frame')
cat('\nAfrican elephants:', nrow(df.AfrBlock), ' zoos:', length(unique(df.AfrBlock$ZooID)), '\n')
cat('Asian elephants:  ', nrow(df.AsBlock),  ' zoos:', length(unique(df.AsBlock$ZooID)), '\n')
cat('ZooID and ZooNo define the same zoos:',
    length(unique(paste(meta_data$ZooID, meta_data$ZooNo))) == length(unique(meta_data$ZooID)), '\n')

show_fit <- function (fit) {
  cat('REML:', isREML(fit), ' logLik:', format(as.numeric(logLik(fit)), digits = 12),
      ' singular:', isSingular(fit), '\n')
  print(coef(summary(fit)), digits = 10)
  vc <- as.data.frame(VarCorr(fit))
  print(vc[, c('grp', 'vcov', 'sdcor')], digits = 10)
}
show_step <- function (st) {
  cat('-- random part\n'); print(as.data.frame(st$random), digits = 10)
  cat('-- fixed part (Eliminated 0: kept in the final model)\n')
  print(as.data.frame(st$fixed), digits = 10)
  cat('-- final model:', deparse(formula(get_model(st)), width.cutoff = 500), '\n')
}


#----------------------------------------------------------------------------
# African elephants (Table S5): log richness and PD, ML, zoo random intercept
#----------------------------------------------------------------------------
df.AfrBlock$SRlog <- log(df.AfrBlock$SR)
df.AfrBlock$GI_6wks <- as.factor(df.AfrBlock$GI_6wks)
df.AfrBlock$LameStiff_6wks <- as.factor(df.AfrBlock$LameStiff_6wks)

f_af <- ~ P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g +
  tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS + GI_6wks +
  LameStiff_6wks + Age.July.2012 + (1 | ZooID)

cat('\n== African, log(SR), full model, REML = FALSE (the authors\' m1)\n')
m1 <- lmerTest::lmer(update(f_af, SRlog ~ .), data = df.AfrBlock, REML = FALSE)
show_fit(m1)
cat('\n-- ranova(m1)\n'); print(as.data.frame(ranova(m1)), digits = 10)
cat('\n-- step(m1) (Table S5: GI_6wks kept, F(1, 54.809) = 4.336, p = 0.042)\n')
step1 <- lmerTest::step(m1)
show_step(step1)
cat('\n-- summary(final model) (paper: t(54.81) = -2.082, p = 0.042)\n')
show_fit(get_model(step1))

cat('\n== African, PD, full model, REML = FALSE (the authors\' m2)\n')
m2 <- lmerTest::lmer(update(f_af, PD ~ .), data = df.AfrBlock, REML = FALSE)
show_fit(m2)
cat('\n-- ranova(m2)\n'); print(as.data.frame(ranova(m2)), digits = 10)
cat('\n-- step(m2) (Table S5: every fixed term dropped, FSH last, F(1, 52.207) = 3.213, p = 0.079)\n')
step2 <- lmerTest::step(m2)
show_step(step2)

# Not the authors' fits: the same models by REML, to check mieco's REML
# fit, Satterthwaite degrees of freedom and F-tests on the same data.
cat('\n== Check, not the paper: log(SR) ~ GI_6wks + (1 | ZooID), REML = TRUE\n')
r1 <- lmerTest::lmer(SRlog ~ GI_6wks + (1 | ZooID), data = df.AfrBlock, REML = TRUE)
show_fit(r1)

cat('\n== Check, not the paper: full log(SR) model, REML = TRUE\n')
r2 <- lmerTest::lmer(update(f_af, SRlog ~ .), data = df.AfrBlock, REML = TRUE)
show_fit(r2)
cat('\n-- drop1(), Satterthwaite (marginal F-test of each term)\n')
print(as.data.frame(drop1(r2)), digits = 10)

cat('\n== Check, not the paper: full PD model, REML = TRUE\n')
r3 <- lmerTest::lmer(update(f_af, PD ~ .), data = df.AfrBlock, REML = TRUE)
show_fit(r3)
cat('\n-- drop1(), Satterthwaite\n')
print(as.data.frame(drop1(r3)), digits = 10)


#----------------------------------------------------------------------------
# Asian elephants (Table S6): richness and PD, ML, zoo random intercept
#----------------------------------------------------------------------------
df.AsBlock$BCS_new <- ifelse(df.AsBlock$BCS == 1, 'LESS THAN 3',
                      ifelse(df.AsBlock$BCS == 2, 'LESS THAN 3',
                      ifelse(df.AsBlock$BCS == 3, '3',
                      ifelse(df.AsBlock$BCS == 4, '4', '5'))))
df.AsBlock$NSAID_Anti <- ifelse(df.AsBlock$AntibioSampPd == 'Y', 'Y',
                         ifelse(df.AsBlock$NSAIDSampPd == 'Y', 'Y', 'N'))

f_as <- ~ P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g +
  tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS_new + GI_6wks +
  LameStiff_6wks + Age.July.2012 + NSAID_Anti

cat('\n== Asian, SR, full model, REML = FALSE (the authors\' m1)\n')
set.seed(311)
a1 <- lmerTest::lmer(update(f_as, SR ~ . + (1 | ZooID)), data = df.AsBlock, REML = FALSE)
show_fit(a1)
cat('\n-- ranova(a1) (the authors\' note: zoo p 0.486)\n'); print(as.data.frame(ranova(a1)), digits = 10)
cat('\n-- step(a1) (Table S6: zoo dropped, then 13 terms; final SR ~ tot.t3.ng.dl, F = 4.351, p = 0.044)\n')
astep1 <- lmerTest::step(a1)
show_step(astep1)
fa1 <- get_model(astep1)
cat('\n-- final model, class', class(fa1), '\n')
print(summary(fa1), digits = 10)
cat('adjusted R2 (paper: 8.3%):', format(summary(fa1)$adj.r.squared, digits = 10), '\n')
cat('-- car::Anova(final model) (Fig. 4B: p = 0.0441)\n')
print(Anova(fa1), digits = 10)

cat('\n== Asian, PD, full model, REML = FALSE (the authors\' m2; (1 | ZooNo))\n')
a2 <- lmerTest::lmer(update(f_as, PD ~ . + (1 | ZooNo)), data = df.AsBlock, REML = FALSE)
show_fit(a2)
cat('\n-- ranova(a2) (the authors\' note: zoo p = 1)\n'); print(as.data.frame(ranova(a2)), digits = 10)
cat('\n-- step(a2) (Table S6: zoo dropped, then all 14 terms)\n')
astep2 <- lmerTest::step(a2)
show_step(astep2)
