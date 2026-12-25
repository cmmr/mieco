# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Seeds and Random Numbers
#'
#' Permutation tests, bootstraps, rarefaction, null models and random starts
#' draw random numbers. Every mieco function that does has a `seed`: a whole
#' number from -2147483647 to 2147483647, `0` by default. The same call gives
#' the same result every time, for any number of `cpus`.
#'
#' @section Another look:
#' To see how much a result owes to chance, run it again with another `seed`:
#' its draws have nothing in common with the first ones. More draws
#' (`permutations`, `n_draws`, `n_bootstraps`, `times`) make chance matter
#' less.
#'
#' @section R's own random numbers:
#' mieco never uses R's random number generator, nor changes it: [set.seed()]
#' and [RNGkind()] have no effect on a result, and `.Random.seed` is the same
#' after a call as before it. ([alpha_gam()] and [ord_surface()] call mgcv,
#' which uses it from a fixed seed; they put it back.) For a seed that does follow [set.seed()], draw
#' one: `seed = sample.int(.Machine$integer.max, 1)`, and keep it with the
#' result.
#'
#' @section The generator:
#' PCG32 (O'Neill 2014), in mieco's C library, so R, Python and the
#' command line draw the same numbers, on every platform. Each piece of work
#' (a permutation, a sample, a bootstrap draw) has a random number stream of
#' its own, made from `seed` and its position, not from the thread that does
#' it. Integers are drawn without modulo bias, and normal and gamma numbers by
#' the methods of Marsaglia and his coauthors (2000).
#'
#' @references
#' `r mieco_refs('oneill2014', 'marsaglia2000')`
#'
#' @name mieco_seed
#' @examples
#'     # The same call, the same result; another seed, another draw.
#'     identical(rarefy(ex_counts), rarefy(ex_counts))
#'     identical(rarefy(ex_counts), rarefy(ex_counts, seed = 1))
NULL
