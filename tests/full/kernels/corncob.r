# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# corncob, written clean room from Martin, Witten & Willis (2020), the
# documentation of corncob 0.4.2 and its outputs; corncob's code (GPL) was
# not read. How each rule was settled from outputs is recorded in
# plans/corncob.md. The per-feature fits are in src/core/corncob.c.
#
# From R/corncob.r, for the tests alone: README.md, here.

# Whether a feature (counts w, totals M) is separated in design X, and the
# non-negative least squares behind it (src/core/corncob_separated.c).
corncob_separated <- function (w, M, X, variability)
  .Call(C_corncob_separated, as.double(w), as.double(M), la_mat(X), variability)

corncob_nnls <- function (A, b) .Call(C_corncob_separated, as.double(b), NULL, la_mat(A), NA)
