# Reference results for the case study article case_soil_succession.Rmd
#
# Paper: Saltonstall K, van Breugel M, Navia W, Castillo H, Hall JS (2025).
#   Soil microbial communities in dry and moist tropical forests exhibit
#   distinct shifts in community composition but not diversity with
#   succession. Microbiology Spectrum 13(3):e01931-24.
#   https://doi.org/10.1128/spectrum.01931-24 (CC BY 4.0)
# Data: Smithsonian figshare, https://doi.org/10.25573/data.27934533.v1
#   (CC BY 4.0)
#
# This script runs the paper's analyses with the original implementations
# (phyloseq, microbiome, vegan, ape, stats) and prints the numbers that the
# article quotes as reference values. Two passes:
#
#   A. The paper's pipeline: phyloseq::rarefy_even_depth(rngseed = 1000), as
#      in the authors' script (AS-LS_16S_Phyloseq_scripts.R on figshare),
#      then vegan. Shows how closely the published values can be reproduced
#      with the authors' own tools.
#   B. The same statistics with vegan, ape and stats on the table rarefied by
#      mieco::rarefy(seed = 1000), which is the table the article analyses.
#      mieco is used here only to draw that rarefied table, so that both
#      implementations get identical input; every statistic in this pass
#      comes from the reference packages.
#
# Run with:
#   R_LIBS_USER=/opt/mieco-rlib Rscript reference.r > reference_output.txt
# phyloseq and microbiome were installed into /opt/rlib-soil_succession.

.libPaths(c("/opt/rlib-soil_succession", .libPaths()))
suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(vegan)
  library(ape)
})
options(width = 120)

cat("R:", R.version.string, "\n")
for (p in c("phyloseq", "microbiome", "vegan", "ape", "permute", "mieco"))
  cat(sprintf("%-10s %s\n", p, as.character(packageVersion(p))))
cat("\n")


# --- Download ---------------------------------------------------------------

base <- "https://ndownloader.figshare.com/files/"
files <- c(
  meta_16S = "50896320", meta_AMF = "50896317", meta_ITS = "50896323",
  tab_AMF  = "50896386", tab_ITS  = "50896383", tab_16S  = "50896389" )
paths <- sapply(names(files), function (f) {
  path <- tempfile(f)
  download.file(paste0(base, files[[f]]), path, mode = "wb", quiet = TRUE)
  path })
cat("MD5 of downloaded files:\n")
print(tools::md5sum(paths))
cat("\n")

read_counts <- function (path) {
  # ASVs in rows, samples in columns; return samples in rows
  t(as.matrix(read.delim(path, row.names = 1, check.names = FALSE)))
}
read_meta <- function (path) {
  m <- read.csv(path, check.names = FALSE)
  rownames(m) <- m$Sample_ID
  m
}

communities <- list(
  Bacteria = list(counts = read_counts(paths[["tab_16S"]]),
                  meta   = read_meta(paths[["meta_16S"]]), depth = 18000),
  Fungi    = list(counts = read_counts(paths[["tab_ITS"]]),
                  meta   = read_meta(paths[["meta_ITS"]]), depth = 17000),
  AMF      = list(counts = read_counts(paths[["tab_AMF"]]),
                  meta   = read_meta(paths[["meta_AMF"]]), depth = 6000) )

for (nm in names(communities)) {
  cm <- communities[[nm]]
  cat(sprintf("%-8s %d samples x %d ASVs; samples per site: %s\n", nm,
              nrow(cm$counts), ncol(cm$counts),
              paste(names(table(cm$meta$Site)), table(cm$meta$Site), collapse = ", ")))
}
cat("\n")

soil <- c("pH", "P", "Al", "Ca", "Cu", "Fe", "K", "Mg", "Mn", "Zn")
fmla <- as.formula(paste("dm ~ Treatment +", paste(soil, collapse = " + ")))
sites <- c(Moist = "AS", Dry = "LS")
g <- function (x) formatC(x, digits = 10, format = "g")


# --- The statistics, run on a rarefied table --------------------------------

run_stats <- function (rare, meta, label, check_microbiome = FALSE) {

  meta <- meta[rownames(rare), ]
  cat("=====", label, "=====\n")
  cat("Samples:", nrow(rare), " ASVs with reads after rarefying:",
      sum(colSums(rare) > 0), "\n\n")

  # Alpha diversity: Shannon on the rarefied table.
  sh <- vegan::diversity(rare, "shannon")
  cat("Shannon (first 3):", g(head(sh, 3)), "\n")
  cat("Mean Shannon by site:", g(tapply(sh, meta$Site, mean)), "\n")
  kw <- kruskal.test(sh ~ meta$Site)
  cat("Kruskal-Wallis Shannon ~ Site: H =", g(kw$statistic), " p =", g(kw$p.value), "\n")
  kw_H <- c(Site = unname(kw$statistic))
  kw_p <- c(Site = kw$p.value)
  for (s in names(sites)) {
    i <- meta$Site == sites[[s]]
    kw <- kruskal.test(sh[i] ~ meta$Treatment[i])
    cat(sprintf("Kruskal-Wallis Shannon ~ stage, %s: H = %s  p = %s\n",
                s, g(kw$statistic), g(kw$p.value)))
    kw_H[s] <- unname(kw$statistic)
    kw_p[s] <- kw$p.value
  }
  i <- meta$Site == "AS"
  pw <- suppressWarnings(pairwise.wilcox.test(sh[i], meta$Treatment[i], p.adjust.method = "fdr"))
  cat("Pairwise Wilcoxon (FDR), Moist:\n"); print(signif(pw$p.value, 6))
  wil_p <- c("OSF-Pasture" = pw$p.value["Pasture", "OSF"], "OSF-YSF" = pw$p.value["YSF", "OSF"],
             "Pasture-YSF" = pw$p.value["YSF", "Pasture"])

  # Hellinger transform, Bray-Curtis, PCoA of both sites together.
  hel <- decostand(rare, "hellinger")
  dm  <- vegdist(hel, "bray")
  if (check_microbiome) {
    ps  <- phyloseq(otu_table(rare, taxa_are_rows = FALSE))
    dm2 <- phyloseq::distance(microbiome::transform(ps, "hellinger"), method = "bray")
    cat("microbiome::transform + phyloseq::distance equal to decostand + vegdist:",
        isTRUE(all.equal(as.vector(dm), as.vector(dm2))), "\n")
  }
  pc <- ape::pcoa(dm)
  cat("PCoA % variance, axes 1-3 (ape::pcoa Relative_eig):",
      g(100 * pc$values$Relative_eig[1:3]), "\n\n")

  out <- list()
  for (s in names(sites)) {
    keep <- rownames(meta)[meta$Site == sites[[s]]]
    df <- meta[keep, ]
    dm <- vegdist(decostand(rare[keep, ], "hellinger"), "bray")

    # Table S4: successional stage, then the ten soil variables, sequential
    set.seed(1911)
    a <- adonis2(fmla, data = df, permutations = 999, by = "terms",
                 na.action = na.omit)
    cat(sprintf("--- %s, %s: adonis2(%s, by = 'terms')\n", label, s, deparse(fmla, width.cutoff = 200)))
    tab <- data.frame(term = rownames(a), Df = a$Df, R2 = g(a$R2), F = g(a$F),
                      p = a$`Pr(>F)`)
    print(tab, row.names = FALSE)

    # PERMANOVA of stage alone, pairwise (Bonferroni, as pairwise.adonis)
    set.seed(1911)
    a1 <- adonis2(dm ~ Treatment, data = df, permutations = 999)
    cat(sprintf("adonis2(dm ~ Treatment): R2 = %s F = %s p = %s\n",
                g(a1$R2[1]), g(a1$F[1]), a1$`Pr(>F)`[1]))
    lev <- sort(unique(df$Treatment))
    prs <- combn(lev, 2)
    pr <- t(apply(prs, 2, function (pp) {
      k <- df$Treatment %in% pp
      set.seed(1911)
      x <- adonis2(as.dist(as.matrix(dm)[k, k]) ~ Treatment, data = df[k, ], permutations = 999)
      c(R2 = x$R2[1], F = x$F[1], p = x$`Pr(>F)`[1]) }))
    rownames(pr) <- apply(prs, 2, paste, collapse = "-")
    pr <- cbind(pr, p_bonferroni = p.adjust(pr[, "p"], "bonferroni"))
    cat("Pairwise PERMANOVA (adonis2 on each pair):\n")
    print(data.frame(pair = rownames(pr), R2 = g(pr[, "R2"]), F = g(pr[, "F"]),
                     p = pr[, "p"], p_bonferroni = pr[, "p_bonferroni"]), row.names = FALSE)

    # PERMDISP: betadisper (spatial median, bias adjusted) + permutest
    bd <- betadisper(dm, df$Treatment, bias.adjust = TRUE)
    set.seed(1911)
    pt <- permutest(bd, pairwise = TRUE, permutations = 999)
    cat("betadisper(bias.adjust = TRUE) mean distance to median:",
        paste(names(bd$group.distances), g(bd$group.distances)), "\n")
    cat("permutest F =", g(pt$tab$F[1]), " p =", pt$tab$`Pr(>F)`[1], "\n")
    cat("pairwise t:", paste(names(pt$statistic), g(pt$statistic)), "\n")
    cat("pairwise permuted p:", paste(names(pt$pairwise$permuted), pt$pairwise$permuted), "\n")
    bdc <- betadisper(dm, df$Treatment, type = "centroid", bias.adjust = TRUE)
    disp_F_centroid <- anova(bdc)$`F value`[1]
    cat("betadisper(type = 'centroid', bias.adjust = TRUE) F =", g(disp_F_centroid), "\n")

    # ANOSIM
    set.seed(1911)
    an <- anosim(dm, df$Treatment, permutations = 999)
    cat("ANOSIM R =", g(an$statistic), " p =", an$signif, "\n\n")

    out[[s]] <- list(
      R2 = setNames(a$R2[1:11], rownames(a)[1:11]),
      F  = setNames(a$F[1:11], rownames(a)[1:11]),
      Df_resid = a$Df[12],
      pair_R2 = pr[, "R2"],
      disp = bd$group.distances,
      disp_F = pt$tab$F[1],
      disp_F_centroid = disp_F_centroid,
      anosim_R = unname(an$statistic) )
  }
  invisible(list(n_asv = sum(colSums(rare) > 0),
                 shannon3 = head(sh, 3), kw_H = kw_H, kw_p = kw_p, wilcox_fdr = wil_p,
                 pcoa = 100 * pc$values$Relative_eig[1:2],
                 sites = out))
}


# --- A. The paper's pipeline (phyloseq rarefaction) --------------------------

cat("\n##############################################################\n")
cat("# A. phyloseq::rarefy_even_depth(rngseed = 1000) + vegan\n")
cat("##############################################################\n\n")

# The article redraws the same table with base R's sample(); check here that
# this draw is identical to phyloseq's.
draw_like_phyloseq <- function (counts, depth, seed) {
  counts <- counts[rowSums(counts) >= depth, , drop = FALSE]
  set.seed(seed)
  out <- t(apply(counts, 1, function (x)
    tabulate(sample(rep(seq_along(x), x), depth), nbins = length(x))))
  dimnames(out) <- dimnames(counts)
  out
}

res_A <- list()
for (nm in names(communities)) {
  cm <- communities[[nm]]
  ps <- phyloseq(otu_table(cm$counts, taxa_are_rows = FALSE), sample_data(cm$meta))
  r  <- rarefy_even_depth(ps, sample.size = cm$depth, verbose = FALSE,
                          replace = FALSE, rngseed = 1000)
  rare <- as(otu_table(r), "matrix")
  if (taxa_are_rows(r)) rare <- t(rare)
  base_draw <- draw_like_phyloseq(cm$counts, cm$depth, 1000)
  cat(nm, ": base R sample() draw identical to rarefy_even_depth():",
      identical(rownames(base_draw), rownames(rare)) &&
        all(base_draw[, colnames(rare)] == rare) &&
        all(base_draw[, setdiff(colnames(base_draw), colnames(rare))] == 0), "\n")
  res_A[[nm]] <- run_stats(rare, cm$meta, paste(nm, "(phyloseq)"), check_microbiome = TRUE)
}


# --- B. The table the article analyses (mieco::rarefy, seed = 1000) ----------

cat("\n##############################################################\n")
cat("# B. mieco::rarefy(seed = 1000) table + vegan / ape / stats\n")
cat("##############################################################\n\n")

res_B <- list()
for (nm in names(communities)) {
  cm <- communities[[nm]]
  rare <- unclass(mieco::rarefy(cm$counts, depth = cm$depth, seed = 1000L))
  rare <- matrix(rare, nrow(rare), dimnames = dimnames(rare))
  res_B[[nm]] <- run_stats(rare, cm$meta, paste(nm, "(mieco table)"))
}


# --- Values to hard-code in the article -------------------------------------

cat("\n##############################################################\n")
cat("# Values quoted in the article (dput, full precision)\n")
cat("##############################################################\n\n")

ctl <- c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")
for (pass in c("A", "B")) {
  res <- if (pass == "A") res_A else res_B
  cat("ref_", pass, " <- ", sep = "")
  dput(lapply(res, function (r) {
    c(r[c("n_asv", "shannon3", "kw_H", "kw_p", "wilcox_fdr", "pcoa")],
      lapply(r$sites, function (o) o[c("R2", "F", "Df_resid", "pair_R2", "disp", "disp_F", "disp_F_centroid", "anosim_R")])) }),
    control = ctl)
  cat("\n")
}
