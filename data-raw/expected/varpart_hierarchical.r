# Writes tests/full/expected/varpart_hierarchical.rds: inputs and
# rdacca.hp::rdacca.hp() and rdacca.hp::permu.hp() results for
# test-varpart_hierarchical.r, so that the tests need no reference package.
#
# Run from the package root:  Rscript data-raw/expected/varpart_hierarchical.r
#
# rdacca.hp and vegan are GPL: only their outputs are used, never their
# source. Generated with rdacca.hp 1.1-4, vegan 2.7.8 and permute 0.10.0.
# rdacca.hp rounds what it returns to four decimals (percentages to two).
#
# `data` holds vegan's mite, mite.env, mite.xy and mite.pcnm, varespec and
# varechem, and `noise_m`, random variables unrelated to anything.
#
# Each case of `cases` holds:
#   x          The community: list(table = name in `data`, kind), kind being
#              'hellinger' (RDA of the Hellinger-transformed table), 'bray'
#              (db-RDA of vegdist()'s Bray-Curtis distances) or 'chisquare'
#              (CCA of the counts).
#   iv         rdacca.hp's `iv`: list(table, cols) for a data frame of
#              variables (one set per column), or a named list of those for
#              sets of variables.
#   type       'adjR2' or 'R2'.
#   n_perm     For CCA with 'adjR2': rdacca.hp's n.perm.
#   expected   rdacca.hp's Total_explained_variation, Hier.part (a matrix:
#              Unique, Average.share, Individual, I.perc(%)) and Var.part
#              (Fractions, % Total), as returned (rounded).
#
# `vegan` holds, for some RDA and db-RDA cases, each union's R-squared and
# adjusted R-squared from vegan's rda() and dbrda() (RsquareAdj()), in the
# order of mieco's `unions` attribute (by size, then as combn() gives
# them), and the individual importances computed from them as Chevan &
# Sutherland (1991) define them, the average over all k! orders in which
# the sets can enter of the increase each set brings, which is not the
# formula mieco uses (sums of commonalities): an independent check at full
# precision.
#
# `permu` holds permu.hp() results (its p-values as numbers, and the
# observed individual importances) with set.seed(seed) before each call. Its
# permutations are found by replaying R's RNG (perms_of(), which the tests
# repeat): with a data frame `iv`, every permutation shuffles each column on
# its own (sample(n) for each column in turn); with a list, it shuffles the
# rows of all the tables together (one sample(n)). Replaying the draws gives
# permu.hp()'s p-values (from the rounded importances, counting
# permutations strictly greater): checked here.

library(vegan)
library(rdacca.hp)

data(mite, mite.env, mite.xy, mite.pcnm, varespec, varechem)

set.seed(20261221)
noise_m <- data.frame(row.names = rownames(mite), z1 = rnorm(70), z2 = rnorm(70))

data <- list(
  mite      = as.matrix(mite),
  mite.env  = mite.env,
  mite.xy   = mite.xy,
  mite.pcnm = mite.pcnm,
  varespec  = as.matrix(varespec),
  varechem  = varechem,
  noise_m   = noise_m )

tb <- function (t, cols = NULL) list(table = t, cols = cols)

cases <- list(
  # Each variable of mite.env (factors whole), as in rdacca.hp's examples.
  list(name = 'mite_env_hel',   x = list(table = 'mite', kind = 'hellinger'), iv = tb('mite.env'), type = 'adjR2'),
  list(name = 'mite_env_hel_r2', x = list(table = 'mite', kind = 'hellinger'), iv = tb('mite.env'), type = 'R2'),
  list(name = 'mite_env_bray',  x = list(table = 'mite', kind = 'bray'),      iv = tb('mite.env'), type = 'adjR2'),
  list(name = 'mite_env_chi_r2', x = list(table = 'mite', kind = 'chisquare'), iv = tb('mite.env'), type = 'R2'),
  list(name = 'mite_env_chi',   x = list(table = 'mite', kind = 'chisquare'), iv = tb('mite.env'), type = 'adjR2', n_perm = 5000),

  # Sets of variables: environment, coordinates, PCNM.
  list(name = 'mite_sets_hel',  x = list(table = 'mite', kind = 'hellinger'),
       iv = list(env = tb('mite.env'), xy = tb('mite.xy'), pcnm = tb('mite.pcnm')), type = 'adjR2'),
  list(name = 'mite_sets_bray', x = list(table = 'mite', kind = 'bray'),
       iv = list(env = tb('mite.env'), xy = tb('mite.xy'), pcnm = tb('mite.pcnm')), type = 'adjR2'),
  list(name = 'mite_sets_hel_r2', x = list(table = 'mite', kind = 'hellinger'),
       iv = list(env = tb('mite.env'), xy = tb('mite.xy'), pcnm = tb('mite.pcnm')), type = 'R2'),

  # Four sets, one of them noise (negative fractions).
  list(name = 'mite_sets4_hel', x = list(table = 'mite', kind = 'hellinger'),
       iv = list(water = tb('mite.env', 1:2), ground = tb('mite.env', 3:5), pcnm = tb('mite.pcnm', 1:6), noise = tb('noise_m')),
       type = 'adjR2'),

  # Six variables (more sets than varpart() takes), and five.
  list(name = 'vare6_hel',  x = list(table = 'varespec', kind = 'hellinger'), iv = tb('varechem', c(1:4, 13:14)), type = 'adjR2'),
  list(name = 'vare5_bray', x = list(table = 'varespec', kind = 'bray'),      iv = tb('varechem', c(1:3, 6, 9)), type = 'adjR2') )


rd_iv <- function (s) {
  if (!is.null(s$table)) {
    t <- data[[s$table]]
    if (!is.null(s$cols)) t <- t[, s$cols, drop = FALSE]
    return (as.data.frame(t))
  }
  lapply(s, rd_iv)
}

response <- function (x) {
  Y <- data[[x$table]]
  switch(x$kind, hellinger = decostand(Y, 'hellinger'), bray = vegdist(Y), chisquare = Y)
}

method_of <- function (x) switch(x$kind, hellinger = 'RDA', bray = 'dbRDA', chisquare = 'CCA')

for (i in seq_along(cases)) {
  cs <- cases[[i]]
  set.seed(1)
  r  <- rdacca.hp(
    response(cs$x), rd_iv(cs$iv), method = method_of(cs$x), type = cs$type,
    var.part = TRUE, n.perm = if (is.null(cs$n_perm)) 1000 else cs$n_perm )
  cases[[i]]$expected <- list(
    total     = r$Total_explained_variation,
    hier_part = unclass(r$Hier.part),
    var_part  = unclass(r$Var.part) )
}
names(cases) <- vapply(cases, `[[`, '', 'name')


#--------------------------------------------------------
# vegan's R-squared of every union, and the individual
# importances by Chevan & Sutherland's definition.
#--------------------------------------------------------
vegan_unions <- function (cs) {
  Y   <- response(cs$x)
  iv  <- rd_iv(cs$iv)
  # Sets: each column of a data frame, or each table of a list.
  sets <- if (is.data.frame(iv)) lapply(seq_along(iv), function (j) iv[, j, drop = FALSE]) else iv
  k    <- length(sets)
  subs <- unlist(lapply(seq_len(k), function (j) combn(k, j, simplify = FALSE)), recursive = FALSE)
  fit  <- lapply(subs, function (s) {
    d <- do.call(cbind, unname(sets[s]))
    m <- if (cs$x$kind == 'bray') dbrda(Y ~ ., data = d) else rda(Y ~ ., data = d)
    unlist(RsquareAdj(m))
  })
  r2  <- vapply(fit, `[[`, 0, 'r.squared')
  adj <- vapply(fit, `[[`, 0, 'adj.r.squared')
  key <- vapply(subs, function (s) paste(s, collapse = ','), '')

  # Average over the k! orders of entry.
  v <- function (s, val) if (!length(s)) 0 else val[[match(paste(sort(s), collapse = ','), key)]]
  shapley <- function (val) {
    vapply(seq_len(k), function (j) {
      others <- setdiff(seq_len(k), j)
      tot <- 0
      for (sz in 0:(k - 1)) {
        w   <- factorial(sz) * factorial(k - sz - 1) / factorial(k)
        sub <- if (sz == 0) list(integer(0)) else combn(others, sz, simplify = FALSE)
        if (sz > 0 && length(others) == 1) sub <- list(others)
        for (s in sub) tot <- tot + w * (v(c(s, j), val) - v(s, val))
      }
      tot
    }, 0)
  }
  list(r_squared = r2, adj_r_squared = adj, individual = shapley(adj), individual_r2 = shapley(r2))
}

vegan <- lapply(cases[c('mite_env_hel', 'mite_env_bray', 'mite_sets_hel', 'mite_sets_bray', 'mite_sets4_hel', 'vare6_hel', 'vare5_bray')], vegan_unions)


#--------------------------------------------------------
# permu.hp(), with the permutations it drew.
#--------------------------------------------------------
pv <- function (p) as.numeric(sub('[^0-9.eE-].*$', '', trimws(p[[2]])))



# The permutations permu.hp() draws after set.seed(seed), as an array
# (permutation, column, sample) for a data frame `iv`, or a matrix
# (permutation, sample) for a list.
perms_of <- function (seed, n_perm, n, iv) {
  set.seed(seed)
  if (!is.data.frame(iv))
    return (t(vapply(seq_len(n_perm), function (i) sample(n), integer(n))))
  perms <- array(0L, c(n_perm, ncol(iv), n))
  for (i in seq_len(n_perm)) for (j in seq_len(ncol(iv))) perms[i, j, ] <- sample(n)
  perms
}

np   <- 99L
Y    <- decostand(data$mite, 'hellinger')
iv_v <- data.frame(SubsDens = mite.env$SubsDens, noise1 = noise_m$z1, noise2 = noise_m$z2,
                   row.names = rownames(mite))
iv_s <- list(water = mite.env[, 1:2], noise = noise_m, xy = mite.xy)

permu <- list(
  # Each column on its own: three variables, two of them noise.
  vars      = list(x = list(table = 'mite', kind = 'hellinger'), iv = iv_v, seed = 7L),
  # Sets together: three tables.
  sets      = list(x = list(table = 'mite', kind = 'hellinger'), iv = iv_s, seed = 11L),
  # db-RDA, each column on its own.
  vars_bray = list(x = list(table = 'mite', kind = 'bray'),      iv = iv_v, seed = 3L) )

for (nm in names(permu)) {
  pp <- permu[[nm]]
  set.seed(pp$seed)
  p  <- suppressMessages(permu.hp(
    response(pp$x), pp$iv, method = method_of(pp$x), type = 'adjR2', permutations = np ))
  permu[[nm]]$n_perm     <- np
  permu[[nm]]$p_value    <- pv(p)
  permu[[nm]]$individual <- p[[1]]
}


# Replaying the draws gives permu.hp()'s p-values.
ind_of <- function (y, iv, method) {
  r <- rdacca.hp(y, iv, method = method, type = 'adjR2')
  r$Hier.part[, 'Individual']
}
for (nm in names(permu)) {
  pp  <- permu[[nm]]
  y   <- response(pp$x)
  met <- method_of(pp$x)
  obs <- ind_of(y, pp$iv, met)
  b   <- numeric(length(obs))
  pp$perms <- perms_of(pp$seed, pp$n_perm, nrow(data$mite), pp$iv)
  for (i in seq_len(pp$n_perm)) {
    ivp <- if (is.data.frame(pp$iv)) {
      d <- pp$iv
      for (j in seq_along(d)) d[[j]] <- d[[j]][pp$perms[i, j, ]]
      d
    } else lapply(pp$iv, function (d) d[pp$perms[i, ], , drop = FALSE])
    b <- b + (ind_of(y, ivp, met) > obs)
  }
  stopifnot(isTRUE(all.equal(unname((b + 1) / (pp$n_perm + 1)), pp$p_value)))
}


saveRDS(
  list(data = data, cases = cases, vegan = vegan, permu = permu),
  'tests/full/expected/varpart_hierarchical.rds', version = 2 )
