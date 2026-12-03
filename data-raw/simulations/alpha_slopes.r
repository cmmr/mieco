# How often does alpha_lm() with random slopes, `(day | subject)`, report
# a difference between two groups' curves that isn't there? A simulation
# of studies with 6 and 12 subjects, written to
# data-raw/simulations/alpha_slopes.txt.
#
# Run from the package root, with mieco installed (and lmerTest and
# pbkrtest for the cross-check):
#
#     Rscript data-raw/simulations/alpha_slopes.r
#
# The studies are those of alpha_curves.r and alpha_emmeans.r: S subjects
# (half in each group), each sampled on days 0, 3, 7, 14, 21 and 28; both
# groups share one curve, 3 + sin(day / 9), so any difference is a false
# positive; a random intercept per subject (SD 0.6) and noise (SD 0.4); in
# "slopes", each subject's curve also tilts (SD 0.6 over the 28 days).
#
# The models, each group a curve of its own (~ group * ns(day, 3)), with
#
#   int    (1 | subject)       Satterthwaite's degrees of freedom
#   slope  (day | subject)     Kenward-Roger's
#   diag   (day || subject)    Kenward-Roger's
#
# and at the 5% level:
#
#   curve        by = 'joint', term = 'group': one F-test of the group's
#                terms (are the two curves the same?).
#   day7, day21  pairwise = TRUE, at = c(7, 21): the groups' difference on
#                day 7, and on day 21.
#   slope7       trend = 'day', at = 7: the difference between the groups'
#                slopes on day 7.
#   singular     The share of boundary fits (`random_effects`' singular).
#
# Cross-check: lmerTest's Kenward-Roger F-test of the slope model's group
# terms (contest(ddf = 'Kenward-Roger')) on the first `n_ref` studies of
# each row. lme4's optimizer sometimes stops short of the best fit (on the
# boundary): `short` counts the studies where its REML deviance is above
# alpha_lm()'s by more than 1e-6, and `max_dp` is the largest difference
# in p-value from alpha_lm()'s in the others.
#
# alpha_lm() tests every column of x on its own, so all the studies of a
# scenario are one call: a column per study.

library(mieco)
library(splines)

n_sim <- 10000L
n_ref <- 200L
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

# lmerTest's Kenward-Roger p-value of the group terms, and lme4's REML
# deviance.
ref_p <- function (y, d) {
  d$y <- y
  fit <- suppressMessages(suppressWarnings(lmerTest::lmer(y ~ group * ns(day, 3) + (day | subject), d)))
  b   <- lme4::fixef(fit)
  L   <- diag(length(b))[grepl('group', names(b)), , drop = FALSE]
  c(suppressWarnings(lmerTest::contest(fit, L, joint = TRUE, ddf = 'Kenward-Roger'))[['Pr(>F)']], lme4::REMLcrit(fit))
}

# alpha_lm()'s REML deviances (mieco's internal kernel).
own_dev <- function (y, d) {
  X <- stats::model.matrix(~ group * ns(day, 3), d)
  .Call(mieco:::C_alpha_lmm_slopes, unname(X) + 0, y, as.integer(factor(d$subject)), cbind(1, d$day), FALSE, NULL, 1L)$deviance
}

forms <- list(
  int   = ~ group * ns(day, 3) + (1 | subject),
  slope = ~ group * ns(day, 3) + (day | subject),
  diag  = ~ group * ns(day, 3) + (day || subject) )
rate <- function (p) mean(p < 0.05)
pair <- function (r, day = NULL) {
  pw <- attr(r, 'pairwise')
  if (!is.null(day)) pw <- pw[pw$day == day, ]
  pw$p_value
}

set.seed(2028)
rows <- list()
for (slopes in c(FALSE, TRUE)) for (S in c(6L, 12L)) {
  d <- study_design(S)
  y <- simulate(d, S, slopes, n_sim)
  colnames(y) <- paste0('s', seq_len(n_sim))
  q <- function (...) suppressWarnings(alpha_lm(y, ..., data = d, term = 'group'))

  for (mn in names(forms)) {
    t0  <- proc.time()[['elapsed']]
    jt  <- q(forms[[mn]], by = 'joint')
    at2 <- q(forms[[mn]], pairwise = TRUE, at = c(7, 21))
    sl  <- q(forms[[mn]], pairwise = TRUE, trend = 'day', at = 7)
    secs <- proc.time()[['elapsed']] - t0
    re  <- attr(jt, 'random_effects')
    dp <- short <- NA
    if (mn == 'slope' && requireNamespace('pbkrtest', quietly = TRUE)) {
      rp    <- vapply(seq_len(n_ref), function (i) ref_p(y[, i], d), numeric(2))
      cut   <- rp[2, ] - own_dev(y[, seq_len(n_ref)], d) > 1e-6
      short <- sum(cut)
      dp    <- max(abs(rp[1, ] - jt$p_value[seq_len(n_ref)])[!cut])
    }
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = if (slopes) 'slopes' else 'intercepts',
      subjects = S,
      model    = mn,
      curve    = rate(jt$p_value),
      day7     = rate(pair(at2, 7)),
      day21    = rate(pair(at2, 21)),
      slope7   = rate(pair(sl)),
      singular = if (is.null(re)) NA else mean(re$singular[!duplicated(re$metric)]),
      ms_fit   = 1000 * secs / (3 * n_sim),
      short    = short,
      max_dp   = dp )
    print(rows[[length(rows)]], digits = 3)
  }
}
res <- do.call(rbind, rows)
print(res, digits = 3)

out <- file.path('data-raw', 'simulations', 'alpha_slopes.txt')
con <- file(out, 'wb')
writeLines(c(
  sprintf('# False positive rates at the 5%% level: %d studies per row.', n_sim),
  sprintf('# mieco %s, R %s%s.', packageVersion('mieco'), getRversion(),
          if (requireNamespace('pbkrtest', quietly = TRUE))
            paste0(', lme4 ', packageVersion('lme4'), ', lmerTest ', packageVersion('lmerTest'),
                   ', pbkrtest ', packageVersion('pbkrtest')) else ''),
  sprintf('# Monte Carlo standard error near 5%%: %.4f.', sqrt(0.05 * 0.95 / n_sim)),
  sprintf('# ms_fit: milliseconds per fit (one thread or more). Of the first %d studies: short, those where', n_ref),
  '# lme4 stopped short of the best fit (deviance above by over 1e-6); max_dp, the largest',
  "# |p - lmerTest's| of the curve test in the others (lme4's optimizer stops near 1e-6).",
  utils::capture.output(print(res, digits = 3, row.names = FALSE, width = 200)) ), con)
close(con)
