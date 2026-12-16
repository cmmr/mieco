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
# with lme4, lmerTest and car in /opt/rlib-elephants_lmm, phyloseq in
# /opt/rlib-animal_elephants, and readxl (for the paper's Additional files
# 4 and 5, read from the journal's site at the end) in /opt/mieco-rlib.
#
# The authors fitted every model by maximum likelihood (REML = FALSE) and
# reduced it with lmerTest::step(). The script also refits some models by
# REML, which is NOT what the authors did, to check mieco's REML fit
# against lme4's on the same data.
#
# The last section reruns the per-ASV models (Additional files 4 and 5),
# as the authors' loops do, and compares the ASVs they call with the
# published tables.

.libPaths(c('/opt/rlib-elephants_lmm', '/opt/rlib-animal_elephants', .libPaths()))

suppressPackageStartupMessages({
  library(phyloseq)
  library(lme4)
  library(lmerTest)
  library(car)
  library(readxl)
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


#----------------------------------------------------------------------------
# The per-ASV models (Additional files 4 and 5; the authors' chunks
# "African lmer rel abund" and "Asian lmer rel abund"): each ASV's
# log(proportion + 1) on the health and hormone variables, zoo (ZooNo) as a
# random intercept, lme4::lmer(REML = FALSE), car::Anova() (type II Wald
# chi-square tests), Benjamini-Hochberg over the ASVs for each variable,
# rounded to 4 decimals; called when below 0.05. The authors' loops name
# the variables by column position; the formulas below are the same models
# with the columns' names, in the same order.
#----------------------------------------------------------------------------
cat('\n\n== Per-ASV mixed models (Additional files 4 and 5)\n')
cat('readxl', as.character(packageVersion('readxl')), '\n')

prop_table <- function (p) {
  p <- transform_sample_counts(p, function (otu) otu / sum(otu))
  p <- filter_taxa(p, function (x) sum(x) > 0.05, TRUE)
  p <- filter_taxa(p, function (x) sum(x > 0) >= 5, prune = TRUE)
  as.data.frame(t(as(otu_table(p), 'matrix')))
}
# Each ASV's model as the authors fitted it (lmer()'s defaults), and the
# same model with lme4's deviance function minimized from three more starts
# (nlminb(), as data-raw/expected/alpha_lm_statistic.r polishes its
# fixtures): where lmer() stopped short of the maximum likelihood, the
# polished fit's Anova() is the model's.
per_asv <- function (abund, d, rhs, polish = FALSE) {
  f <- stats::as.formula(paste('log(y + 1) ~', rhs, '+ (1 | ZooNo)'))
  tabs <- lapply(colnames(abund), function (a) {
    d$y <- abund[rownames(d), a]
    fit <- suppressMessages(suppressWarnings(lme4::lmer(f, data = d, REML = FALSE)))
    if (polish) {
      dfun <- suppressMessages(lme4::lmer(f, data = d, REML = FALSE, devFunOnly = TRUE))
      best <- list(par = getME(fit, 'theta'), objective = deviance(fit))
      for (st in list(getME(fit, 'theta'), 0.5, 2)) {
        o <- nlminb(st, dfun, lower = 0, control = list(eval.max = 1e5, iter.max = 1e5, rel.tol = 1e-15, x.tol = 1e-15))
        if (o$objective < best$objective - 1e-10) best <- o
      }
      if (best$objective < deviance(fit) - 1e-10)
        fit <- suppressMessages(suppressWarnings(lme4::lmer(f, data = d, REML = FALSE, start = best$par,
                                                            control = lmerControl(optimizer = NULL))))
    }
    an  <- Anova(fit)
    data.frame(asv = a, term = rownames(an), chisq = an$Chisq, df = an$Df, p = an$`Pr(>Chisq)`,
               log_lik = as.numeric(logLik(fit)), singular = isSingular(fit), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, tabs)
  out$p_bh <- ave(out$p, out$term, FUN = function (p) p.adjust(p, 'BH'))
  out$called <- round(out$p_bh, 4) < 0.05
  out
}
show_asv <- function (res, one) {
  cat('ASVs:', length(unique(res$asv)), ' singular fits:', sum(tapply(res$singular, res$asv, any)), '\n')
  cat('-- per term: sum and max of the Wald chi-squares over the ASVs, and the ASVs called (BH, rounded to 4 decimals, < 0.05)\n')
  for (t in unique(res$term)) {
    r <- res[res$term == t, ]
    cat(sprintf('%-22s df %d  sum %.10g  max %.10g (%s)  called %d: %s\n', t, r$df[1], sum(r$chisq),
                max(r$chisq), r$asv[which.max(r$chisq)], sum(r$called), paste(r$asv[r$called], collapse = ' ')))
  }
  cat('-- the Anova() table of', one, '\n')
  print(res[res$asv == one, c('term', 'chisq', 'df', 'p')], digits = 10, row.names = FALSE)
}

# The published tables, as the journal serves them.
esm <- 'https://static-content.springer.com/esm/art%3A10.1186%2Fs42523-021-00146-9/MediaObjects/42523_2021_146_MOESM'
pub <- lapply(c(af = 4, as = 5), function (k) {
  f <- tempfile(fileext = '.xlsx')
  download.file(paste0(esm, k, '_ESM.xlsx'), f, mode = 'wb', quiet = TRUE)
  x <- as.data.frame(readxl::read_excel(f))
  names(x) <- tolower(gsub(' ', '', names(x)))
  data.frame(asv = sub('.* ', '', x$taxonomy), label = x$hormone, stringsAsFactors = FALSE)
})
compare_pub <- function (res, pb) {
  cat('-- the published ASV-variable pairs against the rerun\'s, by the published label\n')
  for (lb in unique(pb$label)) {
    want <- sort(pb$asv[pb$label == lb])
    hit  <- vapply(unique(res$term), function (t) {
      got <- res$asv[res$term == t & res$called]
      sprintf('%d/%d', length(intersect(want, got)), length(got))
    }, '')
    best <- names(hit)[which.max(vapply(unique(res$term), function (t)
      length(intersect(want, res$asv[res$term == t & res$called])) - length(setdiff(res$asv[res$term == t & res$called], want)), 1))]
    same <- setequal(want, res$asv[res$term == best & res$called])
    cat(sprintf('%-15s %3d published; best-matching term %-20s identical: %s\n', lb, length(want), best, same))
  }
}

cat('\n== African elephants: 61 samples, the ASVs with proportions summing to > 0.05 and in >= 5 samples\n')
ab_af <- prop_table(AfrBlock)
d_af  <- df.AfrBlock
d_af$ZooNo <- factor(d_af$ZooNo)
res_af <- per_asv(ab_af, d_af, paste('P4.ng.ml + PRL.ng.ml + Fecal.Cort.day.ng.g + LH.ng.ml + FSH.ng.ml +',
                                    'tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS + GI_6wks +',
                                    'LameStiff_6wks + Age.July.2012'))
show_asv(res_af, 'ASV216')
compare_pub(res_af, pub$af)

cat('\n== Asian elephants: 38 samples\n')
ab_as <- prop_table(AsianBlock)
d_as  <- df.AsBlock
d_as$ZooNo <- factor(d_as$ZooNo)
d_as$BCS_new <- factor(ifelse(d_as$BCS %in% c(1, 2), '< 3', as.character(d_as$BCS)), c('< 3', '3', '4', '5'))
res_as <- per_asv(ab_as, d_as, paste('P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g +',
                                    'tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS_new + GI_6wks +',
                                    'LameStiff_6wks + Age.July.2012 + NSAID_Anti'))
show_asv(res_as, 'ASV209')
compare_pub(res_as, pub$as)


#----------------------------------------------------------------------------
# The same models, polished: where lmer()'s default fit is not the maximum
# likelihood, and what changes.
#----------------------------------------------------------------------------
polished_asv <- function (res, abund, d, rhs) {
  pol <- per_asv(abund, d, rhs, polish = TRUE)
  ll0 <- tapply(res$log_lik, res$asv, `[`, 1)
  ll1 <- tapply(pol$log_lik, pol$asv, `[`, 1)
  up  <- names(ll1)[ll1 - ll0 > 1e-6]
  cat('ASVs whose polished log-likelihood is higher than lmer()\'s by more than 1e-6:',
      if (length(up)) paste(sprintf('%s (+%.6f)', up, (ll1 - ll0)[up]), collapse = ', ') else 'none', '\n')
  show_asv(pol, if (length(up)) up[1] else pol$asv[1])
  invisible(pol)
}
cat('\n== African elephants, polished fits\n')
pol_af <- polished_asv(res_af, ab_af, d_af, paste('P4.ng.ml + PRL.ng.ml + Fecal.Cort.day.ng.g + LH.ng.ml + FSH.ng.ml +',
                                    'tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS + GI_6wks +',
                                    'LameStiff_6wks + Age.July.2012'))
cat('\n== Asian elephants, polished fits\n')
pol_as <- polished_asv(res_as, ab_as, d_as, paste('P4.ng.ml + PRL.ng.ml + LH.ng.ml + FSH.ng.ml + Fecal.Cort.day.ng.g +',
                                    'tot.T4.ug.dl + tot.t3.ng.dl + free.t4.ng.dl + TSH.ng.ml + BCS_new + GI_6wks +',
                                    'LameStiff_6wks + Age.July.2012 + NSAID_Anti'))
