# Do mieco's own Wilcoxon p-values depend on the version of R it runs in, and
# on rounding? (plans/core_wilcoxon.md.) Needs mieco installed for that R:
#
#   R_LIBS=<library> Rscript --vanilla data-raw/wilcoxon_mieco.r [<dir>]
#
# Prints a line per function: a checksum of every number of its results, to
# be compared between versions of R; then what rounding does to paired tests; then, given the
# directory that data-raw/wilcoxon_versions.r wrote to (and from the repository's
# root), how many of each version's results the core gives.

library(mieco)
sum_of <- function (x) {
  x <- unlist(lapply(unclass(x), function (v) if (is.numeric(v)) v))
  f <- tempfile(); on.exit(unlink(f))
  writeLines(sprintf('%.17g', x), f)
  paste(length(x), 'numbers', unname(tools::md5sum(f)))
}
show <- function (name, x) cat(sprintf('%-6s %-34s %s\n', getRversion(), name, sum_of(x)))

set.seed(8)
D <- 300L
draw <- function (n) matrix(rnbinom(D * n, mu = rep(exp(rnorm(D, 2, 2)), n), size = 0.4), D,
                            dimnames = list(paste0('f', 1:D), paste0('s', 1:n)))
for (n in c(24L, 140L)) {
  x   <- draw(n)
  g   <- rep(c('a', 'b'), n / 2)
  x[1:60, g == 'b'] <- x[1:60, g == 'b'] * 3
  sub <- rep(seq_len(n / 2), each = 2L)
  st  <- rep(1:3, length.out = n)
  y   <- cbind(shannon = colSums(x > 0) + rnorm(n), rich = colSums(x > 0), top = apply(x, 2L, max))
  for (norm in c('clr', 'percent', 'none'))
    show(paste('da_wilcoxon', n, norm), da_wilcoxon(x, g, norm = norm, pseudocount = 0.5, margin = 2L))
  show(paste('da_wilcoxon', n, 'subjects'), da_wilcoxon(x, g, norm = 'percent', subjects = sub, margin = 2L))
  show(paste('da_wilcoxon', n, 'strata'),   da_wilcoxon(x, g, norm = 'percent', strata = st, margin = 2L))
  show(paste('alpha_wilcoxon', n),            alpha_wilcoxon(y, g))
  show(paste('alpha_wilcoxon', n, 'subjects'), alpha_wilcoxon(y, g, subjects = sub))
  show(paste('alpha_power', n), alpha_power(y[, 1L], g, test = 'alpha_wilcoxon', n_draws = 200L, sizes = c(5L, 9L, 12L), seed = 1L))
  show(paste('lefse', n), lefse(x, g, subgroups = paste0(g, st), margin = 2L, lda_threshold = 0))
}
# Sides of many sizes in one table (missing values): the case that R 4.6's
# pwilcox() gets wrong when it is given all of them at once.
z <- matrix(rnorm(200 * 40), 40L, dimnames = list(NULL, paste0('m', 1:200)))
z[sample(length(z), 3000L)] <- NA
show('alpha_wilcoxon, many sizes', alpha_wilcoxon(z, rep(c('a', 'b'), 20L)))

# The same samples, all of 1,000 reads: as counts, and as shares of 1,000.
# Their paired tests are the same tests.
cat('\npaired tests of counts at one depth against the same as shares:\n')
for (n in c(12L, 20L, 60L)) {
  x <- draw(2L * n)[1:200, ]
  x <- apply(x, 2L, function (v) rmultinom(1L, 1000L, v + 0.01))
  g <- rep(c('a', 'b'), n); sub <- rep(seq_len(n), each = 2L)
  a <- da_wilcoxon(x, g, norm = 'none', subjects = sub, margin = 2L)
  b <- da_wilcoxon(x, g, norm = 'percent', subjects = sub, margin = 2L)
  ok <- !is.nan(a$p_value) & !is.nan(b$p_value)
  d <- abs(a$p_value - b$p_value)[ok]
  cat(sprintf('%d pairs: %d of %d p-values differ, by up to %.3g; V by up to %g\n', n, sum(d > 1e-9), length(d), max(d), max(abs(a$v - b$v)[ok])))
}

cat('\ntwo-sample tests of values against the same to 7 digits (R-devel ranks those):\n')
for (n in c(24L, 140L)) for (norm in c('percent', 'clr')) {
  x <- draw(n); g <- rep(c('a', 'b'), n / 2)
  v <- as.matrix(normalize(x, norm, margin = 2L, pseudocount = 0.5))
  a <- da_wilcoxon(v, g, norm = 'none', margin = 2L); b <- da_wilcoxon(signif(v, 7), g, norm = 'none', margin = 2L)
  cat(sprintf('%d samples, %s: %d of %d p-values differ\n', n, norm, sum(abs(a$p_value - b$p_value) > 1e-9, na.rm = TRUE), nrow(a)))
}
x <- matrix(as.double(rpois(40 * 2000, 2)), 40L)
cat(sprintf('shannon() of 2,000 samples, and of their features in reverse: %d differ in a last bit\n',
            sum(shannon(x, margin = 2L) != shannon(x[40:1, ], margin = 2L))))

dir <- commandArgs(TRUE)
if (length(dir)) {
  for (n in c('C_core_stats', 'C_core_test', 'C_core_dist')) assign(n, getFromNamespace(n, 'mieco'))
  source('tests/full/core_stats.r')
  k <- split(read.csv(file.path(dir, 'cases.csv')), read.csv(file.path(dir, 'cases.csv'))$case)
  cat('\nthe core against each version (default and normal p-values):\n')
  for (f in list.files(dir, '^tests-', full.names = TRUE)) {
    t <- read.csv(f, colClasses = c(exact = 'character', correct = 'character'))
    t <- t[t$correct %in% c('TRUE', 'FALSE') & t$exact != 'TRUE', ]
    for (rule in 1:2) {
      e <- vapply(seq_len(nrow(t)), function (i) {
        c <- k[[as.character(t$case[[i]])]]
        h <- core_wilcox(c$value[c$side == 'x'], if (any(c$side == 'y')) c$value[c$side == 'y'], as.character(t$alternative[[i]]),
                         if (t$exact[[i]] == 'NULL') rule else 0, t$correct[[i]] == 'TRUE', c$mu[[1L]], isTRUE(as.logical(c$paired[[1L]])))
        c(h$statistic, h$p_value)
      }, c(0, 0))
      d <- rel_diff(e[2L, ], t$p)
      cat(sprintf('%-17s exact = %s: of %d, statistics that differ %d, p-values %d; the others by at most %.1g\n', basename(f),
                  c('MI_EXACT_UNTIED', 'MI_EXACT_ANY')[[rule]], nrow(t), sum(abs(e[1L, ] - t$statistic) > 1e-9), sum(d > 1e-10), max(d[d <= 1e-10])))
    }
  }
  for (n in c(500, 520, 1000))
    cat(sprintf('pwilcox(0.4 n^2, n, n), n = %d: core %.15g, R %s %.15g\n', n, core_dist('pwilcox', list(0.4 * n * n, n, n)), getRversion(),
                if (n < 600 && getRversion() >= '4.6.0') stats::pwilcox(0.4 * n * n, n, n) else NA))
}
