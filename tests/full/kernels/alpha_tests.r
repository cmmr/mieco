# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/alpha_tests.r, for the tests alone: README.md, here.

# Kruskal-Wallis' H from C_alpha_ranks()'s result: list(n, k (groups with
# values), h, p).
kw_stat <- function (rk) {
  cnt <- rk$n
  N   <- rowSums(cnt)
  k   <- rowSums(cnt > 0)
  S   <- core_row_sums(ifelse(cnt > 0, rk$rank_sum^2 / cnt, 0))
  h   <- (12 * S / (N * (N + 1)) - 3 * (N + 1)) / (1 - rk$ties / (N^3 - N))
  h[k < 2] <- NaN
  p   <- core_pchisq(h, k - 1, lower.tail = FALSE)
  list(n = N, k = k, h = h, p = p)
}

# Kenward & Roger's (1997) F-test of the contrasts L b (l x p) of one
# metric's model with random slopes, from C_alpha_lmm_slopes()'s Phi
# (Var(b)), PhiA (adjusted), PP (p x p x K: Phi P_k Phi) and W (K x K). As
# pbkrtest's (lmerTest's `ddf = 'Kenward-Roger'`): Theta = L'(L Phi L')^-1
# L, A1 = sum W_ij tr(Theta Phi P_i Phi) tr(Theta Phi P_j Phi), A2 = sum
# W_ij tr(Theta Phi P_i Phi Theta Phi P_j Phi); F scaled by lambda, with
# m denominator degrees of freedom. One contrast: F = t^2 with t's df
# (lmm_kr_df()). Returns c(f, ddf). (In C, as the next: src/core/lm_tests.c.)
lmm_ftest_kr <- function (L, b, Phi, PhiA, PP, W)
  .Call(C_lm_tests, 'ftest_kr', lapply(list(L, b, Phi, PhiA, PP, W), la_num))

# An F-test of the contrasts L b (q x p) of one metric's mixed model, as
# lmerTest's: F = (L b)' (L V L')^-1 (L b) / q, with Satterthwaite's
# denominator degrees of freedom for one contrast, and for several Fai &
# Cornelius' (1996): each eigen-direction of L V L' gets Satterthwaite's
# nu_k, E = sum nu_k / (nu_k - 2), and ddf = 2 E / (E - q); 2 when any
# nu_k <= 2, and the common nu_k when they are all equal (within 1e-6), as
# lmerTest's outputs show. Returns c(f, ddf).
lmm_ftest <- function (L, b, V, dV, A, sigma)
  .Call(C_lm_tests, 'ftest', lapply(list(L, b, V, dV, A, sigma), la_num))

# The Wald chi-square statistic of the contrasts L b (q x p) of one
# metric's mixed model, (L b)' (L V L')^-1 (L b), with V the fit's own
# Var(b), as car's Anova() and linearHypothesis() (test = 'Chisq').
lmm_wald <- function (L, b, V) .Call(C_lm_tests, 'wald', lapply(list(L, b, V), la_num))
