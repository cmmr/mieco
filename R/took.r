# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# What the step of a result says in a file's history beside the call: what it ran with,
# and for how long (src/core/step_ran.h). The same call has the same result in every binding,
# so the result itself doesn't say: the durations of the last calls are kept beside (src/r_took.c).

seconds <- function () .Call(C_seconds)

# `x`, which a call that began at `began` (seconds()) made.
took_keep <- function (x, began) {
  .Call(C_took, attr(x, '.mieco', exact = TRUE), seconds() - began)
  x
}

# The seconds that the call took which made `x`; NULL: not known, as of a result that another session
# made, or many calls ago.
took <- function (x) .Call(C_took, attr(x, '.mieco', exact = TRUE), NULL)


# The versions of R and of what takes part, for the core's `binding`. `x`: a result, or NULL.
step_binding <- function (x = NULL) {
  out <- c(R = paste(R.version$major, R.version$minor, sep = '.'), mieco = as.character(utils::packageVersion('mieco')))
  # (The functions that R runs, whose fits are mgcv's.)
  if (is_mieco(x, c('alpha_gam', 'ord_surface'))) out[['mgcv']] <- as.character(utils::packageVersion('mgcv'))
  out
}
