# Writes tests/full/expected/da_lm.rds: a small table of repeated samples
# and lmerTest's per-feature fits of linear mixed models to its transformed
# values, for test-da_lm.r. Base R's lm(), anova() and drop1() are called
# by the tests themselves.
#
# Run from the package root:
#
#     Rscript data-raw/expected/da_lm.r
#
# The data: 10 subjects, 5 in each of two groups, sampled on days 0, 7 and
# 14 (30 samples), and 8 features of Poisson counts around per-subject
# means, with a few zeros: f1 is more abundant in group b, f2 rises with
# the day, f3 rises with the day in group b only.
#
# The values: mieco's 'clr' (log(x + 0.5) minus each sample's mean) and
# 'rclr' (the log of the non-zero counts minus each sample's mean of them;
# zeros missing, so each feature is fitted to its own samples). Computed
# here from their definitions.
#
# References (output only; GPL packages run, their code not read): lme4
# and lmerTest (versions saved in the .rds), by REML, per feature, for
#
#   add  ~ group + day + (1 | subject)
#   int  ~ group * day + (1 | subject)
#
# summary()'s coefficients (Satterthwaite df), drop1() (Satterthwaite F),
# sigma and the random intercept's standard deviation; for `int`, also
# contest(fit, L, joint = TRUE) of group and group:day together (the joint
# test of da_lm(by = 'joint')).

suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

set.seed(20261202)
meta <- data.frame(
  subject = rep(sprintf('P%02d', 1:10), each = 3),
  group   = rep(c('a', 'b'), each = 15),
  day     = rep(c(0, 7, 14), 10),
  stringsAsFactors = FALSE )
rownames(meta) <- sprintf('S%02d', 1:30)

D   <- 8L
mu  <- exp(rnorm(D, 2.5, 0.8))
sub <- matrix(rnorm(10 * D, 0, 0.4), 10, D)
eta <- matrix(log(mu), 30, D, byrow = TRUE) + sub[rep(1:10, each = 3), ]
eta[, 1] <- eta[, 1] + 0.8 * (meta$group == 'b')
eta[, 2] <- eta[, 2] + 0.05 * meta$day
eta[, 3] <- eta[, 3] + 0.06 * meta$day * (meta$group == 'b')
counts <- matrix(rpois(30 * D, exp(eta)), 30, D, dimnames = list(rownames(meta), paste0('f', 1:D)))
counts[c(2, 9, 17), 7] <- 0
counts[c(4, 21), 8]    <- 0

lx    <- log(counts + 0.5)
clr   <- lx - rowMeans(lx)
lr    <- ifelse(counts > 0, log(counts), NA)
rclr  <- lr - rowMeans(lr, na.rm = TRUE)

fits <- function (Y) {
  lapply(colnames(Y), function (f) {
    d   <- cbind(meta, y = Y[, f])
    d   <- d[!is.na(d$y), ]
    out <- list()
    for (k in c('add', 'int')) {
      fml <- if (k == 'add') y ~ group + day + (1 | subject) else y ~ group * day + (1 | subject)
      fit <- lmer(fml, data = d, REML = TRUE)
      cf  <- coef(summary(fit, ddf = 'Satterthwaite'))
      dr  <- drop1(fit, ddf = 'Satterthwaite')
      r   <- list(
        coef      = cf,
        drop1     = as.data.frame(dr),
        sigma     = sigma(fit),
        random_sd = as.data.frame(VarCorr(fit))$sdcor[[1]] )
      if (k == 'int') {
        L <- matrix(0, 2, 4, dimnames = list(NULL, names(fixef(fit))))
        L[1, 'groupb'] <- 1
        L[2, 'groupb:day'] <- 1
        r$joint <- as.data.frame(contest(fit, L, joint = TRUE, ddf = 'Satterthwaite'))
      }
      out[[k]] <- r
    }
    out
  })
}

res <- list(
  counts   = counts,
  meta     = meta,
  clr      = fits(clr),
  rclr     = fits(rclr),
  versions = c(
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')),
    R        = paste(R.version$major, R.version$minor, sep = '.') ) )

saveRDS(res, 'tests/full/expected/da_lm.rds', version = 2)
