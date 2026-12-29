# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The rule that a missing value wins (plans/perturbation.md, "NA against NaN"): what
# depends on an NA is NA, and NaN is only what depends on none. Every native function is
# called on a table, and metadata, with both; the same with a number in place of each NaN
# (what is missing then depends on an NA), and with one in place of each NA.
#
#   Rscript data-raw/perturb/missing.r <dir of build.sh> [<function> ...]
#
# prints each result that has NaN where it should have NA ("NaN for NA"), or NA where no NA
# has a part ("NA for NaN"), under the plain build, Clang's and the x87's. From the root of
# the repository.

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')
source('data-raw/perturb/studies.r')

# (The numbers that were there: the example's.)
filled <- function (which) function (s) {
  hit <- function (x) if (which == 'NaN') is.nan(x) else is.na(x) & !is.nan(x)
  s$counts[hit(s$counts)] <- base$counts[hit(s$counts)]
  for (nm in names(s$data)) if (is.double(s$data[[nm]])) s$data[[nm]][hit(s$data[[nm]])] <- base$data[[nm]][hit(s$data[[nm]])]
  s
}
numbers <- function (x) {   # Every double vector of a result, by its path.
  out  <- list()
  walk <- function (x, path) {
    if (is.environment(x) || is.function(x) || is.language(x)) return (invisible())
    a <- attributes(x)
    for (k in setdiff(names(a), c('names', 'dim', 'dimnames', 'row.names', 'class'))) walk(a[[k]], paste0(path, '@', k))
    if (is.list(x)) for (k in seq_along(x)) walk(.subset2(x, k), paste0(path, '$', if (is.null(names(x))) k else names(x)[[k]]))
    else if (is.double(x)) out[[path]] <<- as.vector(unclass(x))
  }
  walk(x, 'value')
  out
}
fns   <- if (length(arg) > 1L) arg[-1L]
wrong <- 0L; n <- 0L
for (study in c('missing', 'missing2', 'missing3')) {
  both  <- study_calls(study, fns)$all
  no    <- list('NaN' = study_calls(study, fns, filled('NaN'))$all, 'NA' = study_calls(study, fns, filled('NA'))$all)
  value <- function (fn, args) { o <- call_outcome(do.call(fn, args, quote = TRUE)); if ('value' %in% names(o)) numbers(o$value) }
  for (fn in names(both)) {
    ref <- lapply(no, function (a) if (!is.null(a[[fn]])) value(fn, a[[fn]]))
    for (v in c('plain', intersect(c('clang', 'x87'), names(PERTURB$routines)))) {
      now <- perturbed(v, value(fn, both[[fn]]))
      if (is.null(now)) next
      n <- n + 1L
      for (at in names(now)) {
        x <- now[[at]]
        a <- ref[['NaN']][[at]]; b <- ref[['NA']][[at]]
        if (length(a) != length(x) || length(b) != length(x)) next
        bad <- c('NaN for NA' = sum(is.nan(x) & is.na(a)  & !is.nan(a)), 'NA for NaN' = sum(is.na(x) & !is.nan(x) & !is.na(a) & is.na(b)))
        for (k in names(bad)[bad > 0]) { wrong <- wrong + 1L; cat(sprintf('%-9s %-28s %-6s %s: %d of %d%s\n', study, fn, v, k, bad[[k]], length(x), if (at != 'value') paste(' in', at) else '')) }
      }
    }
  }
}
cat(n, 'results,', wrong, 'against the rule\n')
quit(status = as.integer(wrong > 0L))
