# titan() against TITAN2 2.4.4 on TITAN2's own example (glades.taxa,
# glades.env: 126 Everglades samples, 164 macroinvertebrate taxa, total
# phosphorus). Those data are GPL package data, so they stay out of mieco's
# tests: this script prints the comparison, which plans/titan.md records.
# Run from the package root, with mieco and TITAN2 installed:
#
#     Rscript data-raw/expected/titan_glades.r
#
# 1. Deterministic parts: a TITAN2 run without bootstraps (set.seed(1)),
#    the order it drew for tied gradient values recovered from env.part()
#    with the same seed, and mieco given the gradient nudged within ties
#    into that order: IndVal and group at every split, IndVal maxima.
# 2. z scores: TITAN2's against mieco's over 10 seeds each.
# 3. The bootstrap: glades.titan (TITAN2's own run, 250 permutations, 500
#    resamples) against mieco with the same settings.

library(TITAN2)
library(mieco)    # masks TITAN2::titan(): both are called by their package
stopifnot(packageVersion('TITAN2') == '2.4.4')

quiet <- function (expr) suppressWarnings(suppressMessages(expr))
data(glades.taxa); data(glades.env); data(glades.titan)
x   <- as.matrix(glades.taxa)
env <- glades.env[[1]]
nt  <- ncol(x)


# 1. Deterministic parts. ====
set.seed(1)
t0 <- system.time(r <- quiet(TITAN2::titan(env, glades.taxa, numPerm = 250, boot = FALSE, ncpus = 1, messaging = FALSE)))
set.seed(1)
cl  <- quiet(TITAN2:::env.part(env, glades.taxa, minSplt = 5))[[7]]
ord <- order(-rowSums(cl == 1), env)
e   <- env
e[ord] <- e[ord] + (seq_along(ord) - 1) * 1e-9
t1 <- system.time(m <- mieco::titan(x, e, n_bootstraps = 0, seed = 1))

iv_t <- r$ivzScores[2 * nt + seq_len(nt), ]
gr_t <- r$ivzScores[seq_len(nt), ]
iv_m <- attr(m, 'indval')
cat(sprintf('TITAN2 without bootstraps: %.1f s; mieco: %.2f s\n', t0[[3]], t1[[3]]))
cat('IndVal, every taxon and split: largest relative difference',
    max(abs(iv_m - iv_t) / pmax(1, abs(iv_t))), '\n')
cat('Groups identical:', identical(as.vector(attr(m, 'groups')), as.vector(as.integer(gr_t))), '\n')
ki <- apply(iv_m, 1, which.max)
cat('IndVal maxima at the same split:', all(ki == apply(iv_t, 1, which.max)), '\n')
cat('ienv.cp: largest difference', max(abs(attr(m, 'splits')[ki] - r$sppmax[, 'ienv.cp'])), '(nudged ties)\n')


# 2. z scores over seeds. ====
zt <- simplify2array(lapply(1:10, function (s) {
  set.seed(100 + s)
  quiet(TITAN2::titan(e, glades.taxa, numPerm = 250, boot = FALSE, ncpus = 1, messaging = FALSE))$ivzScores[nt + seq_len(nt), ] }))
zm <- simplify2array(lapply(1:10, function (s) attr(mieco::titan(x, e, n_bootstraps = 0, seed = s), 'z')))
d  <- (apply(zm, 1:2, mean) - apply(zt, 1:2, mean)) /
      sqrt((apply(zm, 1:2, stats::var) + apply(zt, 1:2, stats::var)) / 10)
d  <- d[is.finite(d)]
cat('z, mean over 10 seeds, standardized difference: median', stats::median(d),
    '; share beyond 3:', mean(abs(d) > 3), '\n')
cat('sd of z over seeds, mieco / TITAN2, median ratio:',
    stats::median(apply(zm, 1:2, stats::sd) / apply(zt, 1:2, stats::sd), na.rm = TRUE), '\n')


# 3. The bootstrap. ====
t2 <- system.time(mb <- mieco::titan(x, env, permutations = 250, n_bootstraps = 500, seed = 1))
t3 <- system.time(mg <- mieco::titan(x, env, permutations = 250, n_bootstraps = 500, seed = 1, permute = 'gradient'))
sp <- glades.titan$sppmax
cat(sprintf('mieco with 250 permutations and 500 resamples: %.1f s; with permute = "gradient": %.1f s (%d threads)\n',
            t2[[3]], t3[[3]], n_cpus()))
cat('Indicators: TITAN2', sum(sp[, 'filter'] > 0), ' mieco', sum(mb$indicator),
    ' agree on', sum((sp[, 'filter'] > 0) == mb$indicator), 'of', nt, '\n')
print(table(TITAN2 = sp[, 'filter'], mieco = ifelse(mb$indicator, as.integer(mb$group), 0L)))
cat('purity: mean |difference|', mean(abs(sp[, 'purity'] - mb$purity)),
    '; reliability:', mean(abs(sp[, 'reliability'] - mb$reliability)), '\n')
cat('change point (z max): same split for', sum(abs(sp[, 'zenv.cp'] - mb$change_point) < 1e-9), 'of', nt, '\n')
w_t <- sp[, '95%'] - sp[, '5%']
w_m <- mb$q95 - mb$q05
cat('5%-95% width of bootstrap change points, median over indicators: TITAN2',
    stats::median(w_t[sp[, 'filter'] > 0]), ' mieco', stats::median(w_m[mb$indicator]), '\n')
cat('median change point (q50): median |difference|', stats::median(abs(sp[, '50%'] - mb$q50)), '\n')
cat('permute = "gradient": indicators', sum(mg$indicator), ', agreeing with TITAN2 on', sum((sp[, 'filter'] > 0) == mg$indicator),
    '; median 5%-95% width over indicators', stats::median((mg$q95 - mg$q05)[mg$indicator]), '\n')
print(glades.titan$sumz.cp)
print(attr(mb, 'community'))
print(attr(mg, 'community'))
