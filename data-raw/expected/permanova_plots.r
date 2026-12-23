# Expected results for tests/full/validation/test-permanova.r: permanova()'s
# `plots`, against permute's permutations of whole plots,
# how(plots = Plots(strata = subject, type = "free"),
#     within = Within(type = "none")), and vegan::adonis2() run with them.
# Run from the package root:
#
#     Rscript data-raw/expected/permanova_plots.r
#
# Writes tests/full/expected/permanova_plots.rds (outputs only: vegan and
# permute are GPL).

library(vegan)  # and permute
library(mieco)

whole <- function (subject, nperm = 199) how(
  plots = Plots(strata = subject, type = 'free'), within = Within(type = 'none'), nperm = nperm )

# Counts whose samples of one subject are alike, and a treatment of the
# subjects.
make <- function (S, m, seed, effect) {
  set.seed(seed)
  subj <- factor(rep(seq_len(S), m))               # a subject's samples apart
  o    <- sample(S * m)
  subj <- subj[o]
  time <- rep(seq_len(m), each = S)[o]
  o2   <- order(time)                              # every subject's in time order
  subj <- subj[o2]; time <- time[o2]
  trt  <- factor(c('a', 'b')[1 + (seq_len(S) %% 2)][as.integer(subj)])
  own  <- matrix(exp(rnorm(S * 12, 2, 0.6)), S)
  mu   <- own[as.integer(subj), ] * exp(outer(trt == 'b', c(effect, rep(0, 11))))
  X    <- matrix(rpois(length(mu), mu), nrow(mu), dimnames = list(sprintf('S%02d', seq_len(S * m)), NULL))
  storage.mode(X) <- 'integer'
  list(counts = X, meta = data.frame(row.names = rownames(X), subject = subj, trt = trt, time = time))
}

# Small: every one of the 5! permutations, and adonis2()'s F of each.
s   <- make(5, 3, 1, 0.8)
all <- as.matrix(allPerms(15, whole(s$meta$subject)))  # without the observed order
all <- rbind(1:15, matrix(all, nrow(all)))
storage.mode(all) <- 'integer'
d   <- bray(s$counts)
a   <- adonis2(d ~ trt, s$meta, permutations = structure(all, control = whole(s$meta$subject)))
s$perms  <- all
s$f_perm <- unname(attr(a, 'F.perm')[, 1])
s$table  <- unname(as.matrix(a))

# Larger: adonis2()'s own random permutations of whole subjects.
l <- make(14, 4, 2, 0.75)
d <- bray(l$counts)
set.seed(1)
l$free  <- adonis2(d ~ trt, l$meta, permutations = 9999)[['Pr(>F)']][[1]]
l$plots <- adonis2(d ~ trt, l$meta, permutations = whole(l$meta$subject, 9999))[['Pr(>F)']][[1]]
l$terms <- adonis2(d ~ time + trt, l$meta, by = 'terms', permutations = whole(l$meta$subject, 9999))[['Pr(>F)']][1:2]

str(l[c('free', 'plots', 'terms')])
print(c(vegan = as.character(packageVersion('vegan')), permute = as.character(packageVersion('permute'))))
saveRDS(list(small = s, large = l), 'tests/full/expected/permanova_plots.rds', version = 2, compress = 'xz')
