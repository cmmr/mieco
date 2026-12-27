# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Ported in part from scikit-learn (BSD-3-Clause License, Copyright (c)
# 2007-2026 The scikit-learn developers); see src/core/tsne.c and
# inst/COPYRIGHTS for the license text.
#
# From R/tsne.r, for the tests alone: README.md, here.

# The power of 2 that brings the largest distance to from 1 to 2, for
# C_tsne_p() (tsne() and largevis()); of mirkat()'s outcome, too.
tsne_scale <- function (dm) {
  top <- max(dm)
  e   <- if (top > 0) floor(log2(top)) else 0
  # (Held to `top` itself: log2()'s last bit differs between platforms.)
  if (top > 0) { if (2^e > top) e <- e - 1 else if (2^(e + 1) <= top) e <- e + 1 }
  2^-min(max(e, -1000), 1000)
}
