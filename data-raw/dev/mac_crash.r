# Finds the stored case at which macOS stops (test-native_stored.r). Run from tests/.
suppressMessages({library(tinytest); attach(loadNamespace("mieco"), name = "all_mieco")})
rm(list = ".__NAMESPACE__.", envir = as.environment("all_mieco"))
source(file = file.path("full", "helper.r")); setwd("full/build")
a <- commandArgs(TRUE)
ref <- readRDS(file.path("..", "expected", paste0("native_", a[[1]], ".rds")))
args <- function (i) stats::setNames(lapply(ref$args[[i]], function (k) ref$pool[[k]]), ref$names[[ref$named[[i]]]])
if (length(a) > 1) { i <- as.integer(a[[2]]); cat(ref$fns[[ref$fn[[i]]]], "\n"); str(args(i)); dput(args(i)[setdiff(names(args(i)), c("counts", "x", "dm", "tree"))]); q() }
for (i in seq_along(ref$fn)) {
  cat(a[[1]], i, ref$fns[[ref$fn[[i]]]], "\n", file = stderr())
  invisible(call_outcome(value_of(ref$fns[[ref$fn[[i]]]], args(i))))
  if (i %% 25 == 0) gc()
}
