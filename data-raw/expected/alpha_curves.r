# Writes tests/full/expected/alpha_curves.rds: a small longitudinal design
# and lmerTest's and emmeans' fits of curves over time to it, for
# test-alpha_curves.r. Base R's lm(), anova(), drop1() and summary() are
# called by the tests themselves.
#
# Run from the package root:
#
#     Rscript data-raw/expected/alpha_curves.r
#
# The data: 12 subjects, 6 in each of two groups, sampled on 4 to 6 of the
# days 0, 3, 7, 14, 21 and 28 (each day jittered by up to a day), with
# three metrics:
#
#   m1  A curve over time that differs between the groups, and a subject
#       effect.
#   m2  The same curve in both groups, and no subject effect.
#   m3  m1 with two values missing.
#
# References (output only; GPL packages run, their code not read): lme4,
# lmerTest and emmeans (versions saved in the .rds), with REML, for
#
#   int  ~ group * ns(day, 3) + (1 | subject)
#   add  ~ group + ns(day, 3) + (1 | subject)
#
# summary()'s coefficients (Satterthwaite df), drop1(), theta and sigma,
# and for `add`, pairs(emmeans(fit, ~ group, lmer.df = 'satterthwaite'),
# adjust = 'none') with confint(level = 0.9).
#
# For `int`, the joint F-tests of alpha_lm(by = 'joint'), as lmerTest's
# contest(fit, L, joint = TRUE) (Satterthwaite; Fai & Cornelius for several
# coefficients): `joint_group`, every coefficient with `group` in it (do the
# groups' curves differ at all?), and `joint_day`, every coefficient with
# ns(day) in it (does the metric change over time in either group?).
#
# The spline's knots are those of every sample's day, for every metric:
# mieco makes one design for all the metrics (see ?alpha_lm), so m3's fits
# give ns() those knots explicitly instead of letting it place them on m3's
# samples alone.

suppressPackageStartupMessages({ library(lmerTest); library(emmeans) })
library(splines)


#--------------------------------------------------------
# The data.
#--------------------------------------------------------
set.seed(4802)
S     <- 12L
days  <- c(0, 3, 7, 14, 21, 28)
seen  <- lapply(seq_len(S), function (s) sort(sample(6L, sample(4:6, 1L))))
subj  <- rep(sprintf('P%02d', seq_len(S)), lengths(seen))
group <- ifelse(as.integer(substr(subj, 2, 3)) <= S / 2, 'ctrl', 'trt')
day   <- days[unlist(seen)] + round(runif(length(subj), -1, 1), 1)
day[day < 0] <- 0
n     <- length(subj)
u     <- rnorm(S, 0, 0.6)[match(subj, sprintf('P%02d', seq_len(S)))]
curve <- sin(day / 9)
m1    <- 3 + u + curve + (group == 'trt') * (0.8 * day / 28 - 0.5 * curve) + rnorm(n, 0, 0.3)
m2    <- 2 + 0.5 * curve + rnorm(n, 0, 0.4)
m3    <- m1
m3[c(5, 30)] <- NA

samples <- sprintf('R%02d', seq_len(n))
meta <- data.frame(row.names = samples, subject = subj, group = group, day = day)
x    <- cbind(m1 = m1, m2 = m2, m3 = m3)
rownames(x) <- samples


#--------------------------------------------------------
# The fits.
#--------------------------------------------------------
basis <- ns(meta$day, 3)
knots <- attr(basis, 'knots')
bknot <- attr(basis, 'Boundary.knots')

lmm <- list()
for (f in c('int', 'add')) for (k in colnames(x)) {
  fm <- if (f == 'int') y ~ group * ns(day, knots = knots, Boundary.knots = bknot) + (1 | subject)
        else            y ~ group + ns(day, knots = knots, Boundary.knots = bknot) + (1 | subject)
  d   <- cbind(meta, y = x[, k])
  d   <- d[!is.na(d$y), ]
  fit <- suppressMessages(lmer(fm, d, REML = TRUE))
  co  <- summary(fit)$coefficients
  d1  <- drop1(fit)
  res <- list(
    theta = unname(getME(fit, 'theta')),
    sigma = sigma(fit),
    coef  = data.frame(
      estimate = co[, 1], se = co[, 2], dof = co[, 3], t = co[, 4],
      p_value = co[, 5], row.names = NULL ),
    drop1 = data.frame(
      sum_sq = d1[['Sum Sq']], mean_sq = d1[['Mean Sq']], df = d1$NumDF,
      den_df = d1$DenDF, f = d1[['F value']], p_value = d1[['Pr(>F)']],
      row.names = NULL ) )
  if (f == 'int') {
    cn    <- names(fixef(fit))
    joint <- function (cols) {
      ct <- contest(fit, diag(length(cn))[cols, , drop = FALSE], joint = TRUE)
      data.frame(
        df = ct$NumDF, den_df = ct$DenDF, f = ct[['F value']],
        sum_sq = ct[['Sum Sq']], mean_sq = ct[['Mean Sq']], p_value = ct[['Pr(>F)']] )
    }
    res$joint_group <- joint(grepl('group', cn, fixed = TRUE))
    res$joint_day   <- joint(grepl('ns(day', cn, fixed = TRUE))
  }
  if (f == 'add') {
    em <- pairs(emmeans(
      fit, ~ group, lmer.df = 'satterthwaite', data = d,
      params = c('knots', 'bknot') ), adjust = 'none')
    ed <- as.data.frame(em)
    ci <- as.data.frame(confint(em, level = 0.9))
    res$pairs <- data.frame(
      contrast = as.character(ed$contrast), estimate = ed$estimate, se = ed$SE,
      dof = ed$df, t = ed$t.ratio, p_value = ed$p.value,
      ci_lower = ci$lower.CL, ci_upper = ci$upper.CL )
  }
  lmm[[paste(f, k, sep = '_')]] <- res
}


ref <- list(
  x        = x,
  meta     = meta,
  knots    = knots,
  bknots   = bknot,
  lmm      = lmm,
  versions = c(
    R        = as.character(getRversion()),
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')),
    emmeans  = as.character(packageVersion('emmeans')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_curves.rds'), version = 2)
