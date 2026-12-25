# What stats::wilcox.test(), pwilcox() and psignrank() return in the running
# version of R, on inputs designed to show what changed in R 4.6.0 and in
# R-devel (plans/core_wilcoxon.md). R's source is not read, only run.
#
#   <each version's>/bin/Rscript --vanilla data-raw/wilcoxon_versions.r <dir>
#   python3 data-raw/wilcoxon_exact.py <dir>
#
# The first writes <dir>/tests-<version>.csv, dist-<version>.csv and (the
# same in every version) cases.csv; the second compares every version with
# exact arithmetic. Needs nothing but R (3.6 or later).

dir <- commandArgs(TRUE)[[1L]]
ver <- if (grepl('unstable', R.version.string)) 'devel' else
  paste0(getRversion(), if (grepl('Patched', R.version.string)) 'p')
num <- function (x) sprintf('%.17g', x)


#------------------------------------------------------------------------------
# wilcox.test()
#------------------------------------------------------------------------------
set.seed(4)
z1 <- rnorm(60); z2 <- rnorm(60)
near <- c(1.3, 2.1, 3.7, 4.2, 5.9, 6.4)
cases <- list(
  # Two samples: list(x, y)
  small           = list(z1[1:8], z2[1:9] + 1),
  small_ties      = list(round(z1[1:8]), round(z2[1:9] + 1)),
  one_tie         = list(c(1, 3, 5, 7), c(3, 8, 9, 10, 11)),
  counts          = list(c(0, 0, 0, 0, 2, 5, 1, 0, 9, 3), c(0, 3, 4, 7, 7, 12, 0, 8, 20, 5)),
  all_equal       = list(rep(2, 5), rep(2, 6)),
  apart           = list(1:20 + 100, 1:20),
  apart_reversed  = list(1:20, 1:20 + 100),
  apart_49        = list(1:49 + 100, 1:49),
  apart_ties      = list(rep(11:20, 2), rep(1:10, 2)),
  large           = list(z1, z2 - 1.2),
  large_reversed  = list(z2 - 1.2, z1),
  large_ties      = list(round(z1, 1), round(z2 - 1.2, 1)),
  far             = list(z1 + 2.9, z2),
  near_1e12       = list(near, near * (1 + 1e-12)),
  near_1e8        = list(near, near * (1 + 1e-8)),
  near_1e6        = list(near, near * (1 + 1e-6)),
  offset_1e8      = list(1e8 + z1[1:10], 1e8 + z2[1:10] + 1.5),
  offset_1e5      = list(1e5 + z1[1:10] / 100, 1e5 + z2[1:10] / 100 + 0.015),
  decimals_mu     = list(c(0.3, 0.4, 0.5, 0.7, 0.8), c(0.1, 0.2, 0.3, 0.5, 0.9), mu = 0.2),
  # One sample: list(d)
  signed          = list(z1[1:12] + 0.6),
  signed_ties     = list(round(z1[1:12] + 0.6)[round(z1[1:12] + 0.6) != 0]),
  signed_zeros    = list(c(0, 0, 1, 2, 3, -1, 4)),
  signed_all      = list(1:30 + 0.5),
  signed_large    = list(z1 + 0.9),
  signed_large_rev = list(-(z1 + 0.9)),
  signed_large_0  = list(c(rep(0, 15), round(z1 + 0.5, 1))),
  signed_near     = list(c(1, -1 - 1e-12, 2, 2 + 1e-12, 3, -4, 5, 6)),
  signed_near_0   = list(c(1e-12, 1e-13, -1e-12, 1, 2, 3, -4, 5, 6)),
  signed_offset   = list(1e8 + z1[1:10] + 0.8, mu = 1e8),
  signed_wide     = list(c(1e-9, -2e-9, 3e-9, 1e-3, 2, -30, 500, 6e4)),
  paired_decimals = list(c(0.3, 0.5, 0.9, 0.4, 0.8, 0.7), c(0.1, 0.4, 0.7, 0.4, 0.7, 0.9), paired = TRUE) )
# And at random: values that tie closely, or are of very different sizes.
for (i in 1:60) {
  k <- sample(4:12, 2L, TRUE)
  v <- lapply(k, function (k) switch(i %% 4L + 1L,
    round(rnorm(k), 1) * (1 + sample(c(0, 1e-9, 1e-6, 4e-7), k, TRUE)),
    1 + round(runif(k), 6) * 1e-4,
    rnorm(k) * 10^runif(k, -9, 2),
    signif(rexp(k), 7) + sample(c(0, 1e-7, 1e-9), k, TRUE) ))
  cases[[paste0('random_', i)]] <- if (i <= 30L) v else list(v[[1L]] - (i %% 4L == 1L))
}

cases <- lapply(cases, function (k) {
  if (is.null(names(k))) names(k) <- c('x', 'y')[seq_along(k)]
  names(k)[names(k) == ''] <- c('x', 'y')[seq_len(sum(names(k) == ''))]
  utils::modifyList(list(x = NULL, y = NULL, mu = 0, paired = FALSE), k)
})
write.csv(do.call(rbind, lapply(names(cases), function (id) with(cases[[id]], data.frame(
  case = id, side = rep(c('x', 'y'), c(length(x), length(cases[[id]]$y))), value = num(c(x, cases[[id]]$y)),
  mu = num(mu), paired = paired )))), file.path(dir, 'cases.csv'), row.names = FALSE, quote = FALSE)

run <- function (id, alt, exact, correct) {
  k <- cases[[id]]
  h <- suppressWarnings(tryCatch(
    stats::wilcox.test(k$x, k$y, alternative = alt, mu = k$mu, paired = k$paired, exact = exact, correct = correct),
    error = function (e) list(statistic = NaN, p.value = NaN) ))
  data.frame(case = id, alternative = alt, exact = if (is.null(exact)) 'NULL' else as.character(exact),
             correct = as.character(correct), statistic = num(h$statistic), p = num(h$p.value), stringsAsFactors = FALSE)
}

out <- NULL
for (id in names(cases)) for (alt in c('two.sided', 'less', 'greater')) {
  for (exact in list(NULL, TRUE, FALSE)) for (correct in c(TRUE, FALSE)) out <- rbind(out, run(id, alt, exact, correct))
  # The terms of an Edgeworth series, an argument of R 4.6.0's (TRUE before).
  for (k in 0:3) out <- rbind(out, run(id, alt, FALSE, as.double(k)))
}
write.csv(out, file.path(dir, paste0('tests-', ver, '.csv')), row.names = FALSE, quote = FALSE)


#------------------------------------------------------------------------------
# The distributions: every size on its own call, and all in one call.
#------------------------------------------------------------------------------
g <- expand.grid(q = c(-1, 0:12, 24, 25, 200), m = c(1, 2, 5, 11), n = c(1, 4, 10, 30))
g <- rbind(g, data.frame(q = c(850, 1000, 1200, 1500, 0, 5000), m = c(49, 49, 49, 49, 40, 100), n = c(49, 49, 49, 49, 40, 100)))
each <- function (f, lower) vapply(seq_len(nrow(g)), function (i) f(g$q[i], g$m[i], g$n[i], lower.tail = lower), 0)
s <- expand.grid(q = c(-1, 0:3, 10, 100, 400, 700), m = c(1, 3, 12, 49, 100))
write.csv(rbind(
  data.frame(fn = 'pwilcox', g, one_lower = num(each(stats::pwilcox, TRUE)), one_upper = num(each(stats::pwilcox, FALSE)),
             all_lower = num(stats::pwilcox(g$q, g$m, g$n)), all_upper = num(stats::pwilcox(g$q, g$m, g$n, lower.tail = FALSE))),
  data.frame(fn = 'psignrank', s, n = 0, one_lower = num(mapply(stats::psignrank, s$q, s$m)),
             one_upper = num(mapply(stats::psignrank, s$q, s$m, lower.tail = FALSE)),
             all_lower = num(stats::psignrank(s$q, s$m)), all_upper = num(stats::psignrank(s$q, s$m, lower.tail = FALSE)))
  ), file.path(dir, paste0('dist-', ver, '.csv')), row.names = FALSE, quote = FALSE)

# Pairs of sizes in one call: for which is the second one's answer another
# than it is alone?
wrong <- matrix(0L, 2L, 2L, dimnames = list(second = c('fits in the first', 'does not'), c('right', 'wrong')))
one <- function (m, n) stats::pwilcox(0:(m * n), m, n)
alone <- lapply(1:7, function (m) lapply(1:7, function (n) one(m, n)))
for (m1 in 1:7) for (n1 in 1:7) for (m2 in 1:7) for (n2 in 1:7) {
  k <- m2 * n2 + 1
  p <- stats::pwilcox(c(floor(m1 * n1 / 2), 0:(m2 * n2)), c(m1, rep(m2, k)), c(n1, rep(n2, k)))[-1L]
  fits <- min(m2, n2) <= min(m1, n1) && max(m2, n2) <= max(m1, n1) && m2 * n2 < m1 * n1
  bad  <- any(abs(p - alone[[m2]][[n2]]) > 1e-9)
  wrong[2L - fits, 1L + bad] <- wrong[2L - fits, 1L + bad] + 1L
}

# The neighbours: rank(), kruskal.test(), cor.test().
v <- list(z1, round(z1, 1), 1e8 + z1, near * (1 + 1e-12)); w <- list(z2, round(z2, 1), 1e8 + z2, rev(near))
nb <- unlist(lapply(1:4, function (i) suppressWarnings(c(
  rank(v[[i]]), unlist(stats::kruskal.test(v[[i]], rep_len(1:3, length(v[[i]])))[c('statistic', 'p.value')]),
  unlist(lapply(c('kendall', 'spearman'), function (m) unlist(stats::cor.test(v[[i]], w[[i]], method = m, exact = FALSE)[c('statistic', 'p.value')]))) ))))
cat(sprintf('%-6s pairs of sizes in one pwilcox() call, the second smaller: %d of %d wrong; not smaller: %d of %d\n',
            ver, wrong[1L, 2L], sum(wrong[1L, ]), wrong[2L, 2L], sum(wrong[2L, ])))
cat(num(unname(nb)), sep = '\n', file = file.path(dir, paste0('neighbours-', ver, '.txt')))
