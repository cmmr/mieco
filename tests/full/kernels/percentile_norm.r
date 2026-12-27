# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# percentile_norm(): percentile normalization of cases against the controls
# of their own batch (Gibbons, Duvallet & Alm 2018), with
# src/core/percentile_norm.c, a port of q2-perc-norm (BSD-3; see that file's
# header and plans/percentile_norm.md).
#
# From R/percentile_norm.r, for the tests alone: README.md, here.

# The C code's result (see src/core/percentile_norm.c); `draws`, an n x D
# matrix of uniforms for the zeros (a test's hook, to compare with
# q2-perc-norm given its draws).
pn_core <- function (info, codes, ctrl, B, min_prevalence, seed, cpus, draws = NULL) {
  .Call(
    C_percentile_norm, info$counts, info$margin, as.integer(codes),
    as.integer(ctrl), as.integer(B), as.double(min_prevalence),
    as.integer(seed), draws, as.integer(cpus) )
}
