# Draws the figures of tests/full/expected/plot_marks.rds again and keeps their marks,
# after a change of what a plot shows. Say which with a pattern of their names (a
# regular expression; none: only lists those that changed), and look at them first:
# most were drawn by R's own code, which is gone (plans/core_plots.md).
#
#   Rscript data-raw/plot_marks.r ['^split .* box']
#
# From the root of the repository, with the changed package installed.

pattern <- commandArgs(TRUE)
suppressMessages(attach(loadNamespace('mieco'), name = 'all_mieco'))
options(mieco.plot_note = FALSE)
setwd('tests/full/build')
source('../plot_marks.r')

file <- '../expected/plot_marks.rds'
f    <- readRDS(file)
env  <- list2env(f$x, parent = globalenv())
f$cases <- lapply(f$cases, function (case) {
  g <- case_figures(case, env)
  d <- case_differs(case, m <- case_marks(case, env))
  w <- if (is.null(case$figures)) 'new' else digests_differ(case$figures, g)
  if (isTRUE(d < 0.0201) && !nzchar(w)) return (case)
  cat(case$name, ':', format(as.vector(d)), attr(d, 'why'), attr(d, 'at'), w, '\n')
  if (length(pattern) && grepl(pattern, case$name)) {
    case$figures <- g
    if (!isTRUE(d < 0.0201)) {
      case$marks <- pack_marks(m)
      case$own   <- TRUE
    }
  }
  case
})
if (length(pattern)) saveRDS(f, file, compress = 'xz')
