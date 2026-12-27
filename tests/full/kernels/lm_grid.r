# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/lm_grid.r, for the tests alone: README.md, here.

# Kenward-Roger's degrees of freedom of one contrast l b, per metric, of
# models with random slopes (V, the adjusted Var(b), gives its se): 2 (l'
# Phi l)^2 / (g' W g), g_k = l' Phi P_k Phi l, from C_alpha_lmm_slopes()'s
# vcov (Phi), kr_p and kr_w. (Kenward & Roger's for one contrast, whose F
# needs no scaling.)
lmm_kr_df <- function (l, fit) .Call(C_lm_tests, 'kr_df', list(as.double(l), fit$vcov, fit$kr_p, fit$kr_w))
