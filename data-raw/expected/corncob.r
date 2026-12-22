# Writes tests/full/expected/corncob.rds: inputs and corncob's results for
# tests/full/{build,validation}/test-corncob.r, so that the tests need no reference package.
#
# Run from the package root, with corncob 0.4.2 (GPL, run for its outputs
# only; its code was not read) in the library set by CORNCOB_LIB:
#
#     CORNCOB_LIB=<lib> Rscript data-raw/expected/corncob.r
#
# Cases (written samples x features):
#   a  30 samples, 24 features, beta-binomial counts with a two-level group
#      `g` and a number `x` in both models, features 1-6 more abundant and
#      7-9 more variable in group b; feature 22 found in one sample, 23
#      absent from group b, 24 zero everywhere (corncob's discriminant
#      taxa). bbdml(~ g + x, ~ g + x) of each feature (estimates, standard
#      errors, log-likelihood); differentialTest() Wald and LRT of g and of
#      x in the abundance model, and LRT and Wald of g in the variability
#      model; bbdml() and LRT of g with phi.formula = ~ 1.
#   p  Poisson counts (no over-dispersion), 20 samples, 12 features:
#      differentialTest() LRT of g. corncob stops short of the binomial
#      limit, so these agree only to about 1e-4.

lib <- Sys.getenv('CORNCOB_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages(library(corncob))
stopifnot(packageVersion('corncob') == '0.4.2')

ref <- list(version = '0.4.2')


#--------------------------------------------------------
# a: beta-binomial counts.
#--------------------------------------------------------
set.seed(11)
n <- 30L; D <- 24L
g <- rep(c('a', 'b'), each = n / 2)
x <- round(rnorm(n), 2)
M <- rpois(n, 8000)
a <- matrix(0L, n, D)
for (j in seq_len(D)) {
  mu  <- plogis(-6 + 3 * j / D + (g == 'b') * (j <= 6) * 1 + 0.3 * x)
  phi <- plogis(-5 + (g == 'b') * (j %in% 7:9) * 2.5 + 0.2 * x)
  p   <- rbeta(n, mu * (1 - phi) / phi, (1 - mu) * (1 - phi) / phi)
  a[, j] <- rbinom(n, M, p)
}
a[-5, 22] <- 0L
a[g == 'b', 23] <- 0L
a[, 24] <- 0L
dimnames(a) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_len(D)))
meta <- data.frame(g = g, x = x, row.names = rownames(a))
ref$a_counts <- a
ref$a_meta   <- meta

Mt <- rowSums(a)
fits <- lapply(seq_len(D - 3L), function (j) {
  df <- data.frame(W = a[, j], M = Mt, g = g, x = x)
  m  <- bbdml(cbind(W, M - W) ~ g + x, phi.formula = ~ g + x, data = df)
  wt <- waldt(m)
  m1 <- bbdml(cbind(W, M - W) ~ g + x, phi.formula = ~ 1, data = df)
  list(est = unname(wt[, 1]), se = unname(wt[, 2]), loglik = m$logL,
       est1 = unname(waldt(m1)[, 1]), se1 = unname(waldt(m1)[, 2]), loglik1 = m1$logL)
})
ref$a_est     <- t(sapply(fits, `[[`, 'est'))
ref$a_se      <- t(sapply(fits, `[[`, 'se'))
ref$a_loglik  <- sapply(fits, `[[`, 'loglik')
ref$a_est1    <- t(sapply(fits, `[[`, 'est1'))
ref$a_se1     <- t(sapply(fits, `[[`, 'se1'))
ref$a_loglik1 <- sapply(fits, `[[`, 'loglik1')

dt <- function (f, pf, f0, pf0, test) {
  r <- differentialTest(
    formula = f, phi.formula = pf, formula_null = f0, phi.formula_null = pf0,
    test = test, boot = FALSE, data = as.data.frame(t(a)), sample_data = meta,
    taxa_are_rows = TRUE )
  list(p = unname(r$p), p_fdr = unname(r$p_fdr), disc_da = r$discriminant_taxa_DA,
       disc_dv = r$discriminant_taxa_DV)
}
ref$a_wald_g  <- dt(~ g + x, ~ g + x, ~ x, ~ g + x, 'Wald')
ref$a_wald_x  <- dt(~ g + x, ~ g + x, ~ g, ~ g + x, 'Wald')
ref$a_lrt_g   <- dt(~ g + x, ~ g + x, ~ x, ~ g + x, 'LRT')
ref$a_lrt_x   <- dt(~ g + x, ~ g + x, ~ g, ~ g + x, 'LRT')
ref$a_dv_lrt  <- dt(~ g + x, ~ g + x, ~ g + x, ~ x, 'LRT')
ref$a_dv_wald <- dt(~ g + x, ~ g + x, ~ g + x, ~ x, 'Wald')
ref$a_phi1    <- dt(~ g + x, ~ 1, ~ x, ~ 1, 'LRT')


#--------------------------------------------------------
# p: Poisson counts.
#--------------------------------------------------------
set.seed(1)
n <- 20L; D <- 12L
p <- matrix(rpois(n * D, 30) + rep(c(0L, 10L), each = n / 2), n, D,
            dimnames = list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_len(D))))
p[cbind(seq_len(n), rep_len(c(1L, 5L, 9L), n))] <- 0L
pm <- data.frame(row.names = rownames(p), g = rep(c('a', 'b'), each = n / 2))
r  <- differentialTest(
  formula = ~ g, phi.formula = ~ g, formula_null = ~ 1, phi.formula_null = ~ g,
  test = 'LRT', data = as.data.frame(t(p)), sample_data = pm, taxa_are_rows = TRUE )
ref$p_counts <- p
ref$p_meta   <- pm
ref$p_lrt    <- unname(r$p)

saveRDS(ref, file.path('tests', 'full', 'expected', 'corncob.rds'), version = 2)
