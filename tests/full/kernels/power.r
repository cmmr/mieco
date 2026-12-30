# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The draws of permanova_power() and alpha_power() follow scikit-bio 0.7.4's
# subsample_power() (skbio/stats/power.py: subsample_power(),
# _compare_distributions(), _calculate_power()), and alpha_power()'s effect
# sizes follow Evident 0.4.0's stats.py (calculate_pooled_stdev(),
# calculate_cohens_d(), calculate_cohens_f()) and data_handler.py,
# restructured for mieco. micropower (GPL-2) was used through its
# documentation and outputs only. scikit-bio and Evident are covered by
# these licenses:
#
#   Copyright (c) 2013--, scikit-bio development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without modification,
#   are permitted provided that the following conditions are met:
#
#   * Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright notice, this
#     list of conditions and the following disclaimer in the documentation and/or
#     other materials provided with the distribution.
#
#   * Neither the names scikit-bio, skbio, or biocore nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#   ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#   WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
#   ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
#   (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
#   LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
#   ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
#   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
#   Copyright (c) 2022, Gibs
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   1. Redistributions of source code must retain the above copyright notice, this
#      list of conditions and the following disclaimer.
#
#   2. Redistributions in binary form must reproduce the above copyright notice,
#      this list of conditions and the following disclaimer in the documentation
#      and/or other materials provided with the distribution.
#
#   3. Neither the name of the copyright holder nor the names of its
#      contributors may be used to endorse or promote products derived from
#      this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
#   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# From R/power.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# alpha_power(): the p-values of n_draws studies of one size, drawn from
# values v in groups g (a factor), tested all at once by the kernels behind
# alpha_test(), each draw as a feature.
#------------------------------------------------------------------------------
alpha_power_draws <- function (v, g, size, s, n_draws, id, seed, cpus) {

  G   <- nlevels(g)
  idx <- .Call(
    C_power_draws, as.integer(g) - 1L, as.integer(size),
    as.integer(c(s, n_draws, seed, 0L)) )
  V     <- matrix(v[idx], nrow = nrow(idx))
  codes <- rep(seq_len(G), size)

  switch(
    id,
    alpha_wilcoxon = .Call(C_da_tests, V, 1L, 0L, 0, codes, 1L, cpus)[, 4],
    alpha_ttest    = da_ttest_values(.Call(C_da_tests, V, 1L, 0L, 0, codes, 2L, cpus), FALSE, 0.95)$p,
    alpha_kruskal  = kw_stat(.Call(C_alpha_ranks, V, codes, G, cpus))$p,
    alpha_lm       = {
      dX  <- cbind(1, treatment_columns(codes, G))
      fit <- .Call(C_alpha_lm, dX, V, 1e-7, cpus)
      dfres <- as.double(fit$n - fit$rank)
      dfres[!(dfres > 0)] <- NaN
      eff <- fit$effects[, -1L, drop = FALSE]
      df  <- rowSums(!is.na(eff))
      ss  <- .Call(C_core_stats, 'rowSums', eff^2, NULL, 1)
      ss[df == 0] <- NaN
      core_pf((ss / df) / (fit$rss / dfres), df, dfres, lower.tail = FALSE)
    } )
}

# Wilson's score interval for x successes in n, as prop.test(correct =
# FALSE).
power_wilson <- function (x, n, conf_level) {
  z  <- core_qnorm(1 - (1 - conf_level) / 2)
  p  <- x / n
  z2 <- z * z
  ce <- (p + z2 / (2 * n)) / (1 + z2 / n)
  hw <- z * sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
  list(lower = pmax(0, ce - hw), upper = pmin(1, ce + hw))
}
