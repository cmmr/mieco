# The core's random numbers (src/core/random.h; plans/core_random.md): its
# distributions against R's, and the rule that no function of mieco reads or
# changes R's generator. The generator's known answers, its streams, and the
# same bits on every platform are checked by src/core/tests/test_core.c;
# tests/full/validation/test-core_random.r has the dense sweeps.

source('../core_random.r', local = TRUE)
source('../schema_probes.r', local = TRUE)
source('../regression.r', local = TRUE)


# Distributions. ====

ks <- function (x, ...) suppressWarnings(stats::ks.test(x, ...))$p.value
expect_true(ks(core_draws(2e4, 'unif'), 'punif') > 1e-3)
expect_true(ks(core_draws(2e4, 'norm'), 'pnorm') > 1e-3)
expect_true(ks(core_draws(2e4, 'exp'),  'pexp')  > 1e-3)
for (a in c(0.05, 0.7, 1, 12)) expect_true(ks(core_draws(2e4, 'gamma', a, 1L), 'pgamma', a) > 1e-3, info = a)
for (m in c(0.2, 9.9, 10, 250)) expect_true(fits(core_draws(2e4, 'pois', m, 2L), 0:600, dpois(0:600, m)) > 1e-3, info = m)
expect_identical(core_draws(3, 'pois', 0), c(0, 0, 0))

# Streams: the same numbers for the same (seed, stream), others for others,
# negative seeds too.
u <- function (seed, stream) core_draws(5, 'unif', 0, seed, stream)
expect_identical(u(3L, 8), u(3L, 8))
all_u <- unlist(lapply(-3:3, function (s) lapply(0:6, function (k) u(s, k))))
expect_identical(anyDuplicated(all_u), 0L)
# (Until 2026-12-25 these two streams began with the same number.)
expect_false(core_draws(1, 'unif', 0, 2L, 4) == core_draws(1, 'unif', 0, 0L, 5))

# Samples without replacement.
s <- core_samples(6, 6, n_draws = 50)
expect_true(all(apply(s, 2, sort) == 1:6))
expect_true(fits(core_samples(9, 1, n_draws = 9e3)[1, ], 1:9, rep(1 / 9, 9)) > 1e-3)
w <- c(4, 0, 2, 1, 1)
s <- core_samples(5, 3, w, 2e4)
expect_false(any(s == 2) || anyNA(s) || any(apply(s, 2, anyDuplicated) > 0))
expect_true(fits(s[1, ], 1:5, w / sum(w)) > 1e-3)
# The second given the first was 1.
expect_true(fits(s[2, s[1, ] == 1], 3:5, w[3:5] / 4) > 1e-3)
expect_identical(is.na(core_samples(5, 5, w)[, 1]), c(FALSE, FALSE, FALSE, FALSE, TRUE))


# R's generator. ====

# Every function that takes a `seed` gives the same result whatever the state
# and the kinds of R's generator, and for any number of threads, and leaves
# R's state as it was, absent too.
kinds  <- RNGkind()
state0 <- r_state()$seed
fns    <- intersect(regression_fns(), names(SCHEMA_PROBES))
seeded <- fns[vapply(fns, function (fn) 'seed' %in% names(formals(getExportedValue('mieco', fn))), NA)]
takes  <- Filter(function (fn) is.function(getExportedValue('mieco', fn)) &&
                   'seed' %in% names(formals(getExportedValue('mieco', fn))), getNamespaceExports('mieco'))
expect_identical(sort(setdiff(takes, seeded)), character(0), info = 'functions with a `seed` and no probe')

fx <- schema_fixtures()
grDevices::pdf(NULL)
for (fn in seeded) expect_identical(state_problems(fn, fx), character(0), info = fn)
grDevices::dev.off()

# The default is a fixed seed, 0: never R's state.
for (fn in seeded) expect_identical(eval(formals(getExportedValue('mieco', fn))$seed), 0L, info = fn)
expect_error(rarefy(mieco::ex_counts, seed = NULL), '`seed` must be an integer')

suppressWarnings(RNGkind(kinds[[1]], kinds[[2]], kinds[[3]]))
if (is.null(state0)) suppressWarnings(rm('.Random.seed', envir = globalenv())) else
  assign('.Random.seed', state0, envir = globalenv())
