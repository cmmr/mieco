# Writes tests/full/expected/r36_api.rds: what R's own packages have
# gained since R 3.6, the oldest R that mieco supports, for
# tests/full/build/test-r36_api.r, which refuses it in mieco's code.
#
#     functions   names of functions added
#     args        by function that R 3.6 has: the arguments added to it
#     versions    the two versions of R compared
#
# It takes two versions of R. From the package root, first with R 3.6
# (e.g. https://cdn.posit.co/r/ubuntu-2404/pkgs/r-3.6.3_1_amd64.deb), then
# with a current one:
#
#     /opt/R/3.6.3/bin/Rscript data-raw/expected/r36_api.r /tmp/api36.rds
#     Rscript data-raw/expected/r36_api.r /tmp/api36.rds compare

PACKAGES <- c('base', 'compiler', 'graphics', 'grDevices', 'grid', 'methods', 'parallel', 'splines', 'stats', 'stats4', 'tools', 'utils')

# Every exported function's arguments, by name.
api <- list()
for (p in PACKAGES) {
  ns <- asNamespace(p)
  for (f in if (p == 'base') ls(baseenv(), all.names = TRUE) else getNamespaceExports(p)) {
    v <- get0(f, ns)
    if (!is.function(v)) next
    a <- if (is.primitive(v)) args(v) else v
    api[[f]] <- union(api[[f]], as.character(names(formals(a))))
  }
}

# A generic takes its default method's arguments too: sequence(nvec, ...)
# is sequence.default(nvec, from, by, ...) since R 4.0.
for (f in names(api)) api[[f]] <- union(api[[f]], api[[paste0(f, '.default')]])

file <- commandArgs(TRUE)
if (length(file) == 1L) {
  stopifnot(getRversion() < '4.0')
  saveRDS(list(api = api, version = as.character(getRversion())), file, version = 2)
} else {
  old   <- readRDS(file[[1]])
  both  <- sort(intersect(names(api), names(old$api)))
  added <- lapply(stats::setNames(both, both), function (f) setdiff(api[[f]], c(old$api[[f]], '...')))
  saveRDS(list(
    functions = sort(setdiff(names(api), names(old$api))),
    args      = added[lengths(added) > 0L],
    versions  = c(old$version, as.character(getRversion())) ),
    file.path('tests', 'full', 'expected', 'r36_api.rds'), version = 2)
}
