# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/mieco.r, for the tests alone: README.md, here.

# Records the levels `lev` of the ordered variable `name`, in the order
# tested, in the history step of the exported function now running
# (alpha_clme()).
mieco_step_levels <- function (name, lev) {
  env <- mieco_step_env()
  if (is.null(env)) return (invisible())
  rec <- get('.mieco_step', envir = env, inherits = FALSE)
  rec$step$levels <- stats::setNames(list(lev), name)
  assign('.mieco_step', rec, envir = env)
  invisible()
}

# The frame of the exported function now running (the one mieco_begin()
# set up), or NULL.
mieco_step_env <- function () {
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (exists('.mieco_step', envir = env, inherits = FALSE)) return (env)
  }
  NULL
}
