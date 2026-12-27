# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/lda.r, for the tests alone: README.md, here.

lda_loo <- function (x, grp, prior, cpus = 1L) {
  .Call(C_lda_loo, x, as.integer(grp), nlevels(grp), as.double(prior), as.integer(cpus))
}
