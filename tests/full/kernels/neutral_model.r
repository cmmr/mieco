# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# neutral_model(): Sloan et al.'s (2006) neutral community model, fitted by
# least squares as Burns et al. (2016) do, with src/core/neutral_model.c for the
# per-feature sums. The model function (the probability that a feature of
# metacommunity abundance p is detected above 1/N), the definitions of the
# mean abundance and the occurrence frequency, the Wilson band around the
# fit and the above / below rule follow neufit.py (Michael Sieber; notice
# below), restructured for mieco, see plans/neutral_model.md: m is fitted
# by Brent's method over log m and polished by solving for a zero of the
# gradient, without neufit's bound m <= 1; neufit's rarefaction step is
# left to the user (rarefy()). Burns et al.'s code (no licence stated) was
# used only through its outputs (iCAMP::snm(), tyRa's fit_sncm()), never
# read.
#
# neufit's notice:
#
#   neufit: Fit a neutral community model to species abundances, e.g. from
#   an OTU table
#
#   Copyright (C) 2018 Michael Sieber (sieber.ecoevo.de)
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   1. Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#   2. Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in the
#      documentation and/or other materials provided with the distribution.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# From R/neutral_model.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# The fit, for K features with mean abundances p (> 0) and occurrences occ
# (> 0), N reads per sample and n samples. `what` (" in group 'A'", or "")
# goes into warnings. Returns a list of the per-feature columns and the
# statistics.
#------------------------------------------------------------------------------
NEUTRAL_M_RANGE <- c(1e-12, 1e4)

neutral_fit <- function (p, occ, N, n, conf_level, what = '') {

  # (C_neutral_fit(), src/core/neutral_model.c.)
  fit   <- .Call(C_neutral_fit, as.double(p), as.double(occ), as.double(N), as.double(n), as.double(conf_level))
  x     <- fit[[1L]]
  stats <- fit[[3L]]
  flags <- fit[[4L]]
  m     <- stats[[1L]]

  if (flags[[1L]])
    warning(
      'The residual sum of squares', what, ' has more than one minimum in m ',
      'that fit equally well (within 1e-8); m is the best of them.', call. = FALSE )
  if (flags[[2L]])
    warning(
      'The least-squares m', what, ' is at the edge of the search interval [',
      format(NEUTRAL_M_RANGE[[1]]), ', ', format(NEUTRAL_M_RANGE[[2]]), ']: ',
      'the fit keeps improving as m ', if (flags[[2L]] < 0) 'falls' else 'grows',
      ', so m is not identifiable.', call. = FALSE )
  if (flags[[3L]])
    warning(
      'The model fits every occurrence', what, ' exactly (every feature ',
      'that is in every sample is predicted to be), so m is not identifiable: ',
      'any larger m fits as well. Its interval is NA.', call. = FALSE )
  if (flags[[4L]])
    warning(
      'Every feature', what, ' has the same occurrence (', format(occ[[1]]),
      '), so R-squared is undefined (NA).', call. = FALSE )
  if (m > 1)
    warning(
      'The fitted immigration probability m', what, ' is ', format(signif(m, 4)),
      ', above 1: the occurrences are closer to random sampling than the ',
      'model allows (near-saturated data?).', call. = FALSE )

  gof <- as.list(stats[5:16])
  names(gof) <- paste0(c('r_squared', 'rmse', 'aic', 'bic'), rep(c('', '_binomial', '_poisson'), each = 4L))
  c(
    list(
      predicted          = x[, 1L],
      lower              = x[, 2L],
      upper              = x[, 3L],
      partition          = factor(c('above', 'neutral', 'below')[fit[[2L]]], levels = c('above', 'neutral', 'below')),
      predicted_binomial = x[, 4L],
      predicted_poisson  = x[, 5L],
      m                  = m,
      m_lower            = stats[[2L]],
      m_upper            = stats[[3L]],
      m_se               = stats[[4L]],
      nm                 = N * m,
      n_individuals      = N,
      detection          = 1 / N,
      n_samples          = n ),
    gof )
}

# Above or below the band by more than NEUTRAL_EDGE, else neutral: at
# occurrence 1, the band's upper end is 1 to within rounding, and the strict
# comparison of Burns et al. and neufit would decide by the last bit.
NEUTRAL_EDGE <- 1e-12

neutral_partition <- function (occ, band) {
  ifelse(
    occ - band$upper > NEUTRAL_EDGE, 'above',
    ifelse(band$lower - occ > NEUTRAL_EDGE, 'below', 'neutral') )
}
