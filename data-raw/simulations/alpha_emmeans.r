# How often do alpha_lm()'s pairs and slopes (`pairwise`, `at`, `trend`)
# report a difference between two groups' curves that isn't there? A
# simulation of studies with 6 and 12 subjects, written to
# data-raw/simulations/alpha_emmeans.txt.
#
# Run from the package root, with mieco installed (and lme4, emmeans and
# pbkrtest for the Kenward-Roger comparison):
#
#     Rscript data-raw/simulations/alpha_emmeans.r
#
# The studies are those of alpha_curves.r: S subjects (half in each
# group), each sampled on days 0, 3, 7, 14, 21 and 28; both groups share
# one curve, 3 + sin(day / 9), so any difference is a false positive; a
# random intercept per subject (SD 0.6) and noise (SD 0.4); in "slopes",
# each subject's curve also tilts (SD 0.6 over the 28 days), which a model
# with only a random intercept leaves out.
#
# The model: ~ group * ns(day, 3) + (1 | subject), each group a curve of
# its own. At the 5% level:
#
#   day7, day21  pairwise = TRUE, at = c(7, 21): the groups' difference on
#                day 7, and on day 21.
#   either       Either of those two, after Holm's adjustment (p_adjusted).
#   median       pairwise = TRUE without `at`: on the median day, 10.5.
#   greater      day 7, alternative = 'greater' (one-sided).
#   slope7       trend = 'day', at = 7: the difference between the groups'
#                slopes on day 7.
#   slope_med    trend = 'day' without `at`: on the median day.
#   mean7        at = 7, mu = 3 + sin(7 / 9): each group's own mean on day
#                7 against its true value (both groups' tests pooled).
#   *_lm         The same without the random intercept, as if every sample
#                came from a different subject.
#   *_kr         emmeans with Kenward-Roger's degrees of freedom (its
#                default for lmer()), on the first `n_kr` studies; the
#                same studies' Satterthwaite rates are in *_sat.
#
# alpha_lm() tests every column of x on its own, so all the studies of a
# scenario are one call: a column per study.

library(mieco)
library(splines)

n_sim <- 10000L
n_kr  <- 1000L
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

# emmeans' Kenward-Roger p-values of the pair and the slope difference on
# day 7.
kr_p <- function (y, d) {
  d$y <- y
  fit <- suppressMessages(suppressWarnings(lme4::lmer(y ~ group * ns(day, 3) + (1 | subject), d)))
  e   <- emmeans::emmeans(fit, ~ group, at = list(day = 7), lmer.df = 'kenward-roger')
  t   <- emmeans::emtrends(fit, ~ group, var = 'day', at = list(day = 7), lmer.df = 'kenward-roger', delta.var = 1e-4)
  c(summary(pairs(e))$p.value, summary(pairs(t))$p.value)
}

fm  <- ~ group * ns(day, 3) + (1 | subject)
flm <- ~ group * ns(day, 3)
mu7 <- 3 + sin(7 / 9)
rate <- function (p) mean(p < 0.05)
pair <- function (r, day = NULL, col = 'p_value') {
  pw <- attr(r, 'pairwise')
  if (!is.null(day)) pw <- pw[pw$day == day, ]
  pw[[col]]
}

set.seed(2027)
emmeans::emm_options(msg.interaction = FALSE)
rows <- list()
for (slopes in c(FALSE, TRUE)) for (S in c(6L, 12L)) {
  d <- study_design(S)
  y <- simulate(d, S, slopes, n_sim)
  colnames(y) <- paste0('s', seq_len(n_sim))
  q <- function (...) suppressWarnings(alpha_lm(y, ..., data = d, term = 'group'))

  at2  <- q(fm, pairwise = TRUE, at = c(7, 21))
  med  <- q(fm, pairwise = TRUE)
  gt   <- q(fm, pairwise = TRUE, at = 7, alternative = 'greater')
  sl   <- q(fm, pairwise = TRUE, trend = 'day', at = 7)
  slm  <- q(fm, pairwise = TRUE, trend = 'day')
  mn   <- q(fm, at = 7, mu = mu7)
  at2l <- q(flm, pairwise = TRUE, at = c(7, 21))
  sll  <- q(flm, pairwise = TRUE, trend = 'day', at = 7)

  adj <- matrix(pair(at2, col = 'p_adjusted'), 2L)
  kr  <- if (requireNamespace('pbkrtest', quietly = TRUE))
    vapply(seq_len(n_kr), function (i) kr_p(y[, i], d), numeric(2)) else matrix(NA, 2, 1)

  rows[[length(rows) + 1L]] <- data.frame(
    scenario  = if (slopes) 'slopes' else 'intercepts',
    subjects  = S,
    day7      = rate(pair(at2, 7)),
    day21     = rate(pair(at2, 21)),
    either    = mean(apply(adj < 0.05, 2, any)),
    median    = rate(pair(med)),
    greater   = rate(pair(gt)),
    slope7    = rate(pair(sl)),
    slope_med = rate(pair(slm)),
    mean7     = rate(attr(mn, 'means')$p_value),
    day7_lm   = rate(pair(at2l, 7)),
    slope7_lm = rate(pair(sll)),
    day7_sat  = rate(pair(at2, 7)[seq_len(n_kr)]),
    day7_kr   = rate(kr[1, ]),
    slope7_sat = rate(pair(sl)[seq_len(n_kr)]),
    slope7_kr = rate(kr[2, ]) )
}
res <- do.call(rbind, rows)
print(res, digits = 3)

out <- file.path('data-raw', 'simulations', 'alpha_emmeans.txt')
con <- file(out, 'wb')
writeLines(c(
  sprintf('# False positive rates at the 5%% level: %d studies per row (*_sat, *_kr: %d).', n_sim, n_kr),
  sprintf('# mieco %s, R %s%s.', packageVersion('mieco'), getRversion(),
          if (requireNamespace('pbkrtest', quietly = TRUE))
            paste0(', lme4 ', packageVersion('lme4'), ', emmeans ', packageVersion('emmeans'),
                   ', pbkrtest ', packageVersion('pbkrtest')) else ''),
  sprintf('# Monte Carlo standard error near 5%%: %.4f (%d studies), %.4f (%d).',
          sqrt(0.05 * 0.95 / n_sim), n_sim, sqrt(0.05 * 0.95 / n_kr), n_kr),
  utils::capture.output(print(res, digits = 3, row.names = FALSE, width = 200)) ), con)
close(con)
