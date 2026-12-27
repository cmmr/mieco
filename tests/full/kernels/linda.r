# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# LinDA, written from Zhou et al. (2022) and from the documentation and
# outputs of MicrobiomeStat's linda() (GPL-3; its code was not read). How
# each step was settled from outputs is recorded in plans/linda.md.
#
# From R/linda.r, for the tests alone: README.md, here.

# The shorth of `x`, the mean shift's start (src/core/linda.c).
linda_shorth <- function (x) .Call(C_linda_steps, 0L, as.double(x), 0)
