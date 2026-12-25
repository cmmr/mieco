# Writes tests/full/expected/vif.rds: inputs and vegan::vif.cca() results
# for test-vif.r, so that the tests need no reference package.
#
# Run from the package root:  Rscript data-raw/expected/vif.r
#
# vegan is GPL: only its outputs (and its documentation, ?vif.cca) are
# used, never its source. Generated with vegan 2.7.8 and permute 0.10.0.
#
# Each case holds:
#   method       'rda', 'cca', 'dbrda' or 'capscale'.
#   y            The response: a samples x features count matrix (rda, cca),
#                or for dbrda and capscale the table whose `dist` (below)
#                is the response.
#   dist         For dbrda and capscale: 'euclidean' or 'bray' (vegdist()).
#   data         Sample metadata.
#   formula      The right-hand side, as text: constraints and Condition().
#   expected     vif.cca() of vegan's fit: a named vector, conditions first,
#                NA for aliased columns.
#
# vegan's dbrda() and capscale() are given the distances; mieco's are given
# the same distances, computed by mieco in the tests.

library(vegan)

# mieco codes ordered factors by treatment contrasts (?mieco_formula), where
# R's default is polynomials: vegan is asked for the same.
options(contrasts = c('contr.treatment', 'contr.treatment'))

data(dune, dune.env, varespec, varechem)
dune <- as.matrix(dune)
vare <- as.matrix(varespec)

# Near-collinear numeric constraints: x3 is almost x1 + x2, and two exactly
# collinear columns (x4 = 2 * x1 - x2) in one case.
set.seed(20261215)
n   <- 60
sim <- matrix(rpois(n * 25, 4) * rbinom(n * 25, 1, 0.5), n, 25)
sim[, 1] <- sim[, 1] + 1
dimnames(sim) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', 1:25))
sim_env <- data.frame(
  row.names = rownames(sim),
  x1 = rnorm(n), x2 = rnorm(n),
  grp = factor(sample(c('a', 'b', 'c'), n, TRUE)),
  time = factor(sample(c('t1', 't2', 't3', 't4'), n, TRUE), ordered = TRUE) )
sim_env$x3 <- sim_env$x1 + sim_env$x2 + rnorm(n, sd = 0.01)
sim_env$x4 <- 2 * sim_env$x1 - sim_env$x2

cases <- list(
  list(name = 'dune rda, numeric + factor', method = 'rda', y = dune,
       data = dune.env, formula = 'A1 + Management'),
  list(name = 'dune rda, ordered factor condition', method = 'rda', y = dune,
       data = dune.env, formula = 'A1 + Management + Condition(Moisture)'),
  list(name = 'dune rda, all variables (one aliased)', method = 'rda', y = dune,
       data = dune.env, formula = 'A1 + Moisture + Management + Use + Manure'),
  list(name = 'dune rda, interaction', method = 'rda', y = dune,
       data = dune.env, formula = 'A1 * Management'),
  list(name = 'dune rda, one constraint', method = 'rda', y = dune,
       data = dune.env, formula = 'A1'),
  list(name = 'dune cca, numeric + factor', method = 'cca', y = dune,
       data = dune.env, formula = 'A1 + Management'),
  list(name = 'dune cca, ordered factor condition', method = 'cca', y = dune,
       data = dune.env, formula = 'A1 + Management + Condition(Moisture)'),
  list(name = 'dune cca, all variables (one aliased)', method = 'cca', y = dune,
       data = dune.env, formula = 'A1 + Moisture + Management + Use + Manure'),
  list(name = 'dune dbrda bray, condition', method = 'dbrda', y = dune, dist = 'bray',
       data = dune.env, formula = 'A1 + Management + Condition(Moisture)'),
  list(name = 'dune capscale bray, condition', method = 'capscale', y = dune, dist = 'bray',
       data = dune.env, formula = 'A1 + Management + Condition(Moisture)'),
  list(name = 'varespec rda, chemistry', method = 'rda', y = vare,
       data = varechem, formula = 'N + P + K + Ca + Mg + S + Al + Fe + Mn + Zn + Mo + Baresoil + Humdepth + pH'),
  list(name = 'varespec cca, chemistry', method = 'cca', y = vare,
       data = varechem, formula = 'N + P + K + Ca + Mg + S + Al + Fe + Mn + Zn + Mo + Baresoil + Humdepth + pH'),
  list(name = 'varespec cca, condition', method = 'cca', y = vare,
       data = varechem, formula = 'Al + Fe + Mn + Condition(pH + Baresoil)'),
  list(name = 'varespec dbrda euclidean', method = 'dbrda', y = vare, dist = 'euclidean',
       data = varechem, formula = 'Al + Fe + Mn + Condition(pH)'),
  list(name = 'sim rda, near-collinear', method = 'rda', y = sim,
       data = sim_env, formula = 'x1 + x2 + x3 + grp'),
  list(name = 'sim cca, near-collinear', method = 'cca', y = sim,
       data = sim_env, formula = 'x1 + x2 + x3 + grp + Condition(time)'),
  list(name = 'sim rda, exactly collinear', method = 'rda', y = sim,
       data = sim_env, formula = 'x1 + x2 + x4 + grp'),
  list(name = 'sim capscale euclidean, interaction', method = 'capscale', y = sim, dist = 'euclidean',
       data = sim_env, formula = 'x1 * grp + Condition(time)') )

fit <- function (cs) {
  env <- environment()
  lhs <- if (is.null(cs$dist)) quote(Y) else quote(D)
  Y   <- cs$y
  D   <- if (!is.null(cs$dist)) vegdist(cs$y, cs$dist)
  f   <- stats::as.formula(paste(deparse(lhs), '~', cs$formula), env = env)
  fn  <- switch(cs$method, rda = rda, cca = cca, dbrda = dbrda, capscale = capscale)
  suppressMessages(fn(f, data = cs$data))
}

for (i in seq_along(cases)) {
  cases[[i]]$expected <- vif.cca(fit(cases[[i]]))
  cat(sprintf('%-45s %s\n', cases[[i]]$name,
              paste(signif(cases[[i]]$expected, 4), collapse = ' ')))
}

dir.create('tests/full/expected', showWarnings = FALSE, recursive = TRUE)
saveRDS(list(cases = cases, vegan = as.character(packageVersion('vegan'))),
        'tests/full/expected/vif.rds', version = 2)
