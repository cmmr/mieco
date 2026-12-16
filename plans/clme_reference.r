# Reference runs of CLME for plans/clme.md (item 135). Output-only use of a
# GPL-3 package: this script calls CLME's exported functions and records what
# they return; nothing here reads or copies CLME's source.
#
# What it records:
#   1. the CLME calls of Lin et al. (2024) (the human_macs_hiv case study):
#      alpha diversity (richness, Shannon; increasing and decreasing simple
#      orders) and the cytokines of the paper's main figure, with seed 123 as
#      the authors ran them, and with 10,000 bootstrap samples;
#   2. facts about CLME's estimator and statistics, from its outputs;
#   3. how CLME uses R's random number generator;
#   4. timings.
#
# Needs: CLME 2.0-13 (and its dependencies) in /opt/rlib-clme; the case
# study's packages (phyloseq, microbiome, ...) in /opt/rlib-human_macs_hiv, for
# the authors' rarefied table, which the first 150 lines of
# vignettes/articles/case_human_macs_hiv/reference.r build. Run from the
# repository root in an English locale (see that script):
#   LC_ALL=en_US.UTF-8 R_LIBS_USER=/opt/mieco-rlib \
#     Rscript plans/clme_reference.r > plans/clme_reference_output.txt 2>&1

ref_lines <- readLines('vignettes/articles/case_human_macs_hiv/reference.r')[1:150]
invisible(capture.output(eval(parse(text = ref_lines))))   # builds df_alpha, path()
.libPaths(c('/opt/rlib-clme', .libPaths()))
suppressPackageStartupMessages(library(CLME))
options(width = 120)
cat('R', as.character(getRversion()), ' CLME', as.character(packageVersion('CLME')), '\n')
quiet <- function (expr) suppressWarnings(expr)   # lme4's findbars() notice
tm    <- function (expr) as.numeric(system.time(expr)['elapsed'])
f12   <- function (v) paste(format(v, digits = 12), collapse = ' ')


cat('\n==== 1a. Alpha diversity (authors\' table, n =', nrow(df_alpha), ') ====\n')
df_alpha$group <- factor(df_alpha$group, levels = c('G1', 'G2', 'G3', 'G4'), ordered = TRUE)
for (dec in c(FALSE, TRUE)) for (v in c('Observed', 'Shannon')) {
  cons <- list(order = 'simple', decreasing = dec, node = 1)
  fm   <- as.formula(paste(v, '~ group + abx_use'))
  f    <- quiet(clme(fm, data = df_alpha, constraints = cons, seed = 123))
  secs <- tm(s <- summary(f))
  s4   <- summary(f, nsim = 10000, seed = 1)
  fw   <- quiet(clme(fm, data = df_alpha, constraints = cons, tsf = w.stat))
  cat(sprintf('\n%s %s\n  seed 123, 1,000 draws: p = %.3f, individual p = %s (%.1f s)\n',
              if (dec) 'decreasing' else 'increasing', v, s$p.value,
              paste(sprintf('%.3f', s$p.value.ind), collapse = ' '), secs))
  cat(sprintf('  seed 1, 10,000 draws:  p = %.4f, individual p = %s\n', s4$p.value,
              paste(sprintf('%.4f', s4$p.value.ind), collapse = ' ')))
  cat('  theta:     ', f12(f$theta), '\n')
  cat('  theta.null:', f12(f$theta.null), '\n')
  cat('  se:        ', f12(sqrt(diag(f$cov.theta))), '\n')
  cat('  ssq:', f12(f$ssq), ' ts.glb (LRT type):', f12(f$ts.glb), '\n')
  cat('  ts.ind (Williams type):', f12(f$ts.ind), ' Williams global:', f12(fw$ts.glb), '\n')
}

cat('\n==== 1b. Increasing richness: p from rounding noise ====\n')
inc <- list(order = 'simple', decreasing = FALSE, node = 1)
f <- quiet(clme(Observed ~ group + abx_use, data = df_alpha, constraints = inc))
cat('ts.glb =', f$ts.glb, '(theta equals theta.null: all four means pooled)\n')
cat('p with seeds 1-8 (1,000 draws):',
    sprintf('%.3f', sapply(1:8, function (s) summary(f, nsim = 1000, seed = s)$p.value)), '\n')
# The share of null bootstrap samples whose constrained estimate pools all
# four groups (exact constrained least squares, own code, R's RNG): if p is
# 1 minus this share, p counts rounding noise, not evidence.
X  <- cbind(outer(as.integer(df_alpha$group), 1:4, '==') + 0, abx = as.numeric(df_alpha$abx_use == 'yes'))
y  <- df_alpha$Observed
b  <- qr.coef(qr(X), y); e <- drop(y - X %*% b); e <- e / sd(e)
gi <- as.integer(df_alpha$group)
pooled <- function (ys) {
  best <- Inf; one <- NA
  for (m in 0:7) {
    blk <- cumsum(c(1, (1:3) %in% which(bitwAnd(m, c(1, 2, 4)) > 0)))
    Xb  <- cbind(outer(blk[gi], 1:max(blk), '==') + 0, X[, 5])
    bb  <- qr.coef(qr(Xb), ys)
    if (any(diff(bb[blk]) < -1e-12)) next
    r <- sum((ys - Xb %*% bb)^2)
    if (r < best) { best <- r; one <- max(blk) == 1 }
  }
  one
}
set.seed(1)
mu0 <- drop(X %*% c(rep(sum(b[1:4] * tabulate(gi)) / length(gi), 4), b[5]))
pl  <- replicate(2000, pooled(mu0 + sqrt(f$ssq) * sample(e, replace = TRUE)))
cat('share fully pooled in 2,000 null draws:', mean(pl), ' 1 - share:', 1 - mean(pl), '\n')


cat('\n==== 1c. Cytokines (main figure: CRP, sCD14, sCD163; increasing) ====\n')
d <- read.csv(path('df_v1.csv'))
d <- d[d$group1 != 'missing', ]
d$group1 <- factor(toupper(d$group1), levels = c('G1', 'G2', 'G3', 'G4'), ordered = TRUE)
for (v in c('crp', 'cd14', 'cd163', 'il6', 'ip10', 'lbp')) {
  f  <- quiet(clme(as.formula(paste(v, '~ group1 + abx_use')), data = d, constraints = inc, seed = 123))
  s  <- summary(f)
  s4 <- if (v %in% c('crp', 'cd14', 'cd163')) summary(f, nsim = 10000, seed = 1)
  cat(sprintf('%-6s n = %d  seed 123: p = %.3f, individual %s', v, nrow(f$dframe), s$p.value,
              paste(sprintf('%.3f', s$p.value.ind), collapse = ' ')))
  if (!is.null(s4))
    cat(sprintf(' | 10,000 draws: p = %.4f, individual %s', s4$p.value,
                paste(sprintf('%.4f', s4$p.value.ind), collapse = ' ')))
  cat(sprintf(' | ts.glb = %.6g\n', f$ts.glb))
}


cat('\n==== 2. The estimator and statistics, from outputs ====\n')
# lrt.stat() on chosen inputs.
set.seed(1); a <- rnorm(3); z <- rnorm(3); S <- crossprod(matrix(rnorm(9), 3))
cat('lrt.stat(a, z, S) =', f12(lrt.stat(a, z, S)), '; 2 (a-z)\'S(a-z) =', f12(2 * drop(t(a - z) %*% S %*% (a - z))),
    '; (a-z)\'S^-1(a-z) =', f12(drop(t(a - z) %*% solve(S) %*% (a - z))), '\n')
# A fixed-effects model with an order violation.
set.seed(3)
ng <- c(8, 12, 10, 6)
g  <- factor(rep(paste0('G', 1:4), ng), ordered = TRUE)
x  <- rnorm(sum(ng))
y  <- c(0, 1.2, 0.4, 1.5)[as.integer(g)] + 0.5 * x + rnorm(sum(ng))
dd <- data.frame(y, g, x)
X  <- cbind(outer(as.integer(g), 1:4, '==') + 0, x)
cls <- function () {   # exact constrained least squares, every consecutive pooling
  best <- NULL
  for (m in 0:7) {
    blk <- cumsum(c(1, (1:3) %in% which(bitwAnd(m, c(1, 2, 4)) > 0)))
    Xb  <- cbind(outer(blk[as.integer(g)], 1:max(blk), '==') + 0, x)
    bb  <- qr.coef(qr(Xb), y)
    th  <- c(bb[blk], bb[length(bb)])
    if (any(diff(th[1:4]) < -1e-12)) next
    r <- sum((y - Xb %*% bb)^2)
    if (is.null(best) || r < best$rss) best <- list(rss = r, th = th)
  }
  best
}
e1 <- cls()
for (eps in c(1e-4, 1e-12)) {
  f <- quiet(clme(y ~ g + x, data = dd, constraints = inc, em.eps = eps, em.iter = 5000))
  cat(sprintf('em.eps %g: max |theta - constrained LS| = %.2g; ssq - RSS/n = %.2g\n', eps,
              max(abs(f$theta - e1$th)), f$ssq - e1$rss / length(y)))
}
cat('cov.theta / (ssq (X\'X)^-1):', unique(round(f$cov.theta / (f$ssq * solve(crossprod(X))), 10)), '\n')
cat('theta.null:', f12(f$theta.null), '; n-weighted mean of theta[1:4]:',
    f12(sum(f$theta[1:4] * ng) / sum(ng)), '\n')
# A mixed model (rat.blood, the JSS example): variance components.
data(rat.blood)
h <- quiet(clme(hct ~ time + temp + sex + (1 | id), data = rat.blood,
                constraints = list(order = 'simple', node = 1, decreasing = FALSE)))
cat('rat.blood hct: MINQUE (mq.phi):', f12(h$mq.phi), '; tsq, ssq:', f12(c(h$tsq, h$ssq)), '\n')
m <- lme4::lmer(hct ~ time + temp + sex + (1 | id) - 1, data = rat.blood)
cat('  lme4 REML variances:', f12(c(as.data.frame(lme4::VarCorr(m))$vcov)), '\n')
U  <- outer(as.integer(rat.blood$id), 1:22, '==') + 0
Xr <- cbind(outer(as.integer(rat.blood$time), 1:5, '==') + 0,
            rat.blood$temp == 'RT', rat.blood$sex == 'Male')
gls_cov <- function (tsq, ssq) solve(t(Xr) %*% solve(tsq * tcrossprod(U) + ssq * diag(nrow(Xr))) %*% Xr)
cat('  max |cov.theta - GLS cov(tsq = MINQUE, ssq = EM)| =',
    format(max(abs(h$cov.theta - gls_cov(h$mq.phi[1], h$ssq))), digits = 3), '\n')
cat('  ts.glb =', f12(h$ts.glb), '(the JSS paper, CLME 2.0-6, printed 0.17)\n')


cat('\n==== 3. R\'s random number generator ====\n')
if (exists('.Random.seed', globalenv())) rm(.Random.seed, envir = globalenv())
f <- quiet(clme(y ~ g + x, data = dd, constraints = inc))
cat('.Random.seed after clme():', exists('.Random.seed', globalenv()), '\n')
s <- summary(f, nsim = 100, seed = 7)
cat('.Random.seed after summary(seed = 7):', exists('.Random.seed', globalenv()), '\n')
set.seed(99); before <- .Random.seed
s <- summary(f, nsim = 100, seed = 7)
cat('user\'s stream unchanged by summary(seed = 7):', identical(before, .Random.seed), '\n')
cat('same seed, same p:', identical(s$p.value.ind, summary(f, nsim = 100, seed = 7)$p.value.ind), '\n')
r <- try(resid_boot(y ~ g + x, data = dd, nsim = 10, seed = 7), silent = TRUE)
cat('resid_boot() on a model without random effects:',
    if (inherits(r, 'try-error')) conditionMessage(attr(r, 'condition')) else 'ok', '\n')


cat('\n==== 4. Timings (seconds, one core) ====\n')
for (n in c(50, 200, 1000)) {
  set.seed(1)
  dt <- data.frame(g = factor(paste0('G', rep(1:4, length.out = n)), ordered = TRUE), x = rnorm(n))
  dt$y <- 0.1 * as.integer(dt$g) + rnorm(n)
  f <- quiet(clme(y ~ g + x, data = dt, constraints = inc))
  cat(sprintf('fixed effects, n = %4d, 4 groups: fit %.3f, 1,000 draws %.1f\n', n,
              tm(quiet(clme(y ~ g + x, data = dt, constraints = inc))), tm(summary(f, nsim = 1000, seed = 1))))
}
for (J in c(10, 50)) {
  set.seed(1)
  dt <- expand.grid(s = factor(1:J), g = 1:4)
  dt$g <- factor(paste0('G', dt$g), ordered = TRUE)
  dt$x <- rnorm(nrow(dt)); dt$y <- 0.1 * as.integer(dt$g) + rnorm(J)[dt$s] + rnorm(nrow(dt))
  f <- quiet(clme(y ~ g + x + (1 | s), data = dt, constraints = inc))
  cat(sprintf('random intercept, n = %d (%d subjects), 4 groups: fit %.3f, 200 draws %.1f\n', nrow(dt), J,
              tm(quiet(clme(y ~ g + x + (1 | s), data = dt, constraints = inc))), tm(summary(f, nsim = 200, seed = 1))))
}
cat(sprintf('rat.blood (n = 198, 22 rats, 5 groups), 1,000 draws: %.1f\n', tm(summary(h, nsim = 1000, seed = 42))))
set.seed(2)
dt <- data.frame(g = factor(paste0('G', rep(1:6, length.out = 120)), ordered = TRUE), x = rnorm(120))
dt$y <- c(0, .3, .6, .4, .2, 0)[as.integer(dt$g)] + rnorm(120)
f <- quiet(clme(y ~ g + x, data = dt, constraints = list(order = 'umbrella')))
cat(sprintf('umbrella, unknown peak, n = 120, 6 groups (%d orders searched), 1,000 draws: %.1f\n',
            nrow(f$search.grid), tm(summary(f, nsim = 1000, seed = 1))))
