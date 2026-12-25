# For test-core_random.r of both tiers: draws of the core's generator
# (src/core/random.h) from R, and mieco's functions under different states of
# R's own generator.

core_draws <- function (n, dist, param = 0, seed = 0L, stream = 0)
  .Call(mieco:::C_rng_dist, as.integer(n), match(dist, c('unif', 'norm', 'gamma', 'log_gamma', 'exp', 'pois')),
        as.double(param), as.integer(seed), as.double(stream))

core_samples <- function (n, k, w = NULL, n_draws = 1L, seed = 0L)
  .Call(mieco:::C_rng_sample, as.integer(n), as.integer(k), if (!is.null(w)) as.double(w),
        as.integer(n_draws), as.integer(seed))

# The p-value of a chi-squared test of whole numbers x against probabilities
# p of the values v, the rare ones put together.
fits <- function (x, v, p) {
  e    <- length(x) * p
  keep <- e >= 20
  o    <- tabulate(match(x, v[keep]), sum(keep))
  e    <- c(e[keep], length(x) - sum(e[keep]))
  o    <- c(o, length(x) - sum(o))
  if (e[length(e)] < 5) { m <- length(e); o <- c(o[-c(m - 1, m)], sum(o[m - 1:0])); e <- c(e[-c(m - 1, m)], sum(e[m - 1:0])) }
  stats::pchisq(sum((o - e)^2 / e), length(e) - 1, lower.tail = FALSE)
}

# States of R's generator: its kinds, and a seed (or none).
R_STATES <- list(
  function () { suppressWarnings(RNGkind('default', 'default', 'default')); set.seed(1) },
  function () { suppressWarnings(RNGkind("L'Ecuyer-CMRG", 'Box-Muller', 'Rounding')); set.seed(99); stats::rnorm(1) },
  function () { suppressWarnings(RNGkind('default', 'default', 'default'))
                rm('.Random.seed', envir = globalenv()) } )

r_state <- function () list(
  seed = if (exists('.Random.seed', globalenv(), inherits = FALSE)) get('.Random.seed', globalenv()) )

# The probe call with a seed: some wrap the function in another.
with_seed <- function (cl, fn, seed) {
  if (!is.call(cl)) return(cl)
  if (identical(cl[[1]], as.name(fn))) { cl$seed <- seed; return(cl) }
  for (i in seq_along(cl)[-1]) if (is.call(cl[[i]])) cl[[i]] <- with_seed(cl[[i]], fn, seed)
  cl
}

# Runs function fn's probe (schema_probes.r) in each state of R's generator
# and, in the first, on two threads; with `seed` where it takes one. Gives
# what is wrong, in words.
state_problems <- function (fn, fx, seed = 5L) {
  cl <- SCHEMA_PROBES[[fn]]
  if ('seed' %in% names(formals(getExportedValue('mieco', fn)))) cl <- with_seed(cl, fn, seed)
  run <- function (state, cpus = 1L) {
    fx$cpus <- cpus
    state()
    before <- r_state()
    res    <- regression_entry(suppressWarnings(suppressMessages(eval(cl, fx))))
    if (!identical(r_state(), before)) problems <<- c(problems, paste0(fn, "() changes R's .Random.seed"))
    res
  }
  problems <- character(0)
  first <- run(R_STATES[[1]])
  for (s in 2:3)
    if (!identical(run(R_STATES[[s]]), first))
      problems <- c(problems, paste0(fn, "()'s result depends on the state of R's generator"))
  if (!identical(run(R_STATES[[1]], 2L), first))
    problems <- c(problems, paste0(fn, "()'s result depends on `cpus`"))
  unique(problems)
}
