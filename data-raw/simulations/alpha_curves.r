# How often does alpha_lm(by = 'joint') say that two groups' curves over
# time differ, when they don't? A simulation of studies with 6 and 12
# subjects, written to data-raw/simulations/alpha_curves.txt.
#
# Run from the package root, with mieco installed (and lme4 / lmerTest for
# the likelihood-ratio comparison):
#
#     Rscript data-raw/simulations/alpha_curves.r
#
# Each study: S subjects (half in each group), each sampled on days 0, 3,
# 7, 14, 21 and 28. Both groups share one curve, 3 + sin(day / 9), so any
# "difference" is a false positive. Each subject shifts the curve up or
# down (a random intercept, SD 0.6) and each sample has noise (SD 0.4). In
# scenario "slopes", each subject's curve also tilts (a random slope, SD
# 0.6 over the 28 days), which the model, with only a random intercept,
# leaves out.
#
# Tests of "do the groups' curves differ at all", at the 5% level:
#
#   joint     alpha_lm(~ group * ns(day, 3) + (1 | subject), by = 'joint',
#             term = 'group'): the F-test of the group effect and every
#             group-by-spline coefficient, with Satterthwaite / Fai &
#             Cornelius degrees of freedom.
#   joint_lm  The same without the random intercept, as if every sample
#             came from a different subject.
#   lrt       anova(m0, m1) of the two lmer() models with and without the
#             group terms: a likelihood-ratio test (lme4 refits both by
#             maximum likelihood), on the first `n_lrt` studies.
#
# alpha_lm() tests every column of x on its own, so all the studies of a
# scenario are one call: a column per study.

library(mieco)
library(splines)

n_sim <- 10000L
n_lrt <- 2000L
days  <- c(0, 3, 7, 14, 21, 28)

study_design <- function (S) {
  d <- expand.grid(day = days, subject = sprintf('P%02d', seq_len(S)))
  d$subject <- as.character(d$subject)
  d$group   <- ifelse(match(d$subject, unique(d$subject)) <= S / 2, 'a', 'b')
  d
}

simulate <- function (d, S, slopes, n) {
  k <- match(d$subject, unique(d$subject))
  vapply(seq_len(n), function (i) {
    u <- rnorm(S, 0, 0.6)[k]
    s <- if (slopes) rnorm(S, 0, 0.6 / 28)[k] else 0
    3 + sin(d$day / 9) + u + s * d$day + rnorm(nrow(d), 0, 0.4)
  }, numeric(nrow(d)))
}

lrt_p <- function (y, d) {
  d$y <- y
  m1 <- suppressMessages(suppressWarnings(lme4::lmer(y ~ group * ns(day, 3) + (1 | subject), d)))
  m0 <- suppressMessages(suppressWarnings(lme4::lmer(y ~ ns(day, 3) + (1 | subject), d)))
  suppressMessages(stats::anova(m0, m1))[['Pr(>Chisq)']][[2]]
}

set.seed(2026)
rows <- list()
for (slopes in c(FALSE, TRUE)) for (S in c(6L, 12L)) {
  d <- study_design(S)
  y <- simulate(d, S, slopes, n_sim)
  colnames(y) <- paste0('s', seq_len(n_sim))

  pj <- suppressWarnings(alpha_lm(
    y, ~ group * ns(day, 3) + (1 | subject), d, term = 'group', by = 'joint' ))$p_value
  pl <- alpha_lm(y, ~ group * ns(day, 3), d, term = 'group', by = 'joint')$p_value
  pr <- if (requireNamespace('lme4', quietly = TRUE))
    vapply(seq_len(n_lrt), function (i) lrt_p(y[, i], d), numeric(1)) else NA

  rows[[length(rows) + 1L]] <- data.frame(
    scenario = if (slopes) 'slopes' else 'intercepts',
    subjects = S,
    joint    = mean(pj < 0.05),
    joint_lm = mean(pl < 0.05),
    lrt      = mean(pr < 0.05) )
}
res <- do.call(rbind, rows)
print(res, digits = 3)

out <- file.path('data-raw', 'simulations', 'alpha_curves.txt')
con <- file(out, 'wb')
writeLines(c(
  sprintf('# False positive rates at the 5%% level: %d studies per row (lrt: %d).', n_sim, n_lrt),
  sprintf('# mieco %s, R %s%s.', packageVersion('mieco'), getRversion(),
          if (requireNamespace('lme4', quietly = TRUE)) paste0(', lme4 ', packageVersion('lme4')) else ''),
  sprintf('# Monte Carlo standard error near 5%%: %.4f (joint), %.4f (lrt).',
          sqrt(0.05 * 0.95 / n_sim), sqrt(0.05 * 0.95 / n_lrt)),
  utils::capture.output(print(res, digits = 3, row.names = FALSE)) ), con)
close(con)
