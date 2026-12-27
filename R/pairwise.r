# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Pairwise tests (`pairwise = TRUE`) for permanova(), anosim() and mrpp():
# each pair of groups is tested by running the same test on just those two
# groups' samples, as q2-diversity's beta_group_significance(pairwise=True)
# does (BSD-3, (c) 2016-2026 QIIME 2 development team), and the pairs'
# permutation p-values are adjusted for multiple testing with
# stats::p.adjust(). permdisp() has t tests of its own, as vegan's
# permutest(pairwise = TRUE), and only shares pairwise_method() and the
# printout.



#------------------------------------------------------------------------------
# Checks `pairwise` and `p_adjust`. Returns the p.adjust() method (matched as
# p.adjust() matches it, so 'bonf' is 'bonferroni'), or NULL when `pairwise`
# is FALSE. `p_given` is !missing(p_adjust) in the caller: p_adjust means
# nothing without pairwise = TRUE, so giving it then is an error.
#------------------------------------------------------------------------------
pairwise_method <- function (pairwise, p_adjust, p_given) {

  if (!isTRUE(pairwise) && !isFALSE(pairwise))
    stop_input('`pairwise` must be TRUE or FALSE.', arg = 'pairwise')

  if (!pairwise) {
    if (p_given)
      stop_input('`p_adjust` is only used with `pairwise = TRUE`.', arg = 'p_adjust')
    return (NULL)
  }

  opts <- stats::p.adjust.methods
  m    <- if (is.character(p_adjust) && length(p_adjust) == 1 && !is.na(p_adjust))
            pmatch(p_adjust, opts)
          else NA_integer_

  if (is.na(m))
    stop_input(
      '`p_adjust` must be one of ', paste0("'", opts, "'", collapse = ', '),
      ' (see stats::p.adjust()).', arg = 'p_adjust' )

  opts[[m]]
}



#------------------------------------------------------------------------------
# The permutations of the samples `idx` (increasing) induced by a matrix of
# permutations of 1:n (one per row): each sample of `idx` is sent where the
# permutation's cycle through it first meets another sample of `idx`. This is
# a permutation of the pair's samples, uniformly distributed when the full
# one is, and it stays within strata when the full one does. Returns a
# matrix with one permutation of 1:length(idx) per row.
#------------------------------------------------------------------------------
induced_perms <- function (perms, idx) {

  n   <- ncol(perms)
  hit <- logical(n)
  hit[idx] <- TRUE

  if (nrow(perms) == 0) return (matrix(integer(0), 0, length(idx)))

  # All of a pair's samples, in every permutation, step together.
  rows <- rep(seq_len(nrow(perms)), each = length(idx))
  to   <- perms[cbind(rows, rep(idx, nrow(perms)))]
  out  <- !hit[to]
  while (any(out)) {
    to[out]  <- perms[cbind(rows[out], to[out])]
    out[out] <- !hit[to[out]]
  }

  pos <- integer(n)
  pos[idx] <- seq_along(idx)
  matrix(pos[to], nrow = nrow(perms), byrow = TRUE)
}



# The seed for pair k: see C_pair_seed() in src/core/permute.c.
pair_seed <- function (seed, k)
  .Call(C_pair_seed, as.integer(seed), as.integer(k))



#------------------------------------------------------------------------------
# Lines for test_details(): the pairs' table, naming the p.adjust() method.
#------------------------------------------------------------------------------
pairwise_details <- function (x, digits, heading = 'Pairwise comparisons') {

  if (is.null(x$pairwise)) return (character(0))

  c('',
    paste0(heading, if (x$p_adjust == 'none') ' (p-values not adjusted):'
                    else paste0(' (p-values adjusted by ', p_adjust_name(x$p_adjust), '):') ),
    utils::capture.output(print(x$pairwise, digits = digits)) )
}


p_adjust_name <- function (method) {
  switch(method,
    holm       = "Holm's method",
    hochberg   = "Hochberg's method",
    hommel     = "Hommel's method",
    bonferroni = 'Bonferroni',
    BH         = 'Benjamini-Hochberg',
    fdr        = 'Benjamini-Hochberg',
    BY         = 'Benjamini-Yekutieli',
    method )
}
