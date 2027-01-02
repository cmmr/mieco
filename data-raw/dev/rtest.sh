#!/bin/bash
export MIECO_SAME_BITS=${MIECO_SAME_BITS-1}
# usage: MIECO_SCRATCH=<a directory of your own> rtest.sh <lib dir> <regex of test file names>   -- run matching build-tier test files against the copy rt.sh last built for that lib
set -u; lib=$1; pat=$2; sp=${MIECO_SCRATCH:?name a scratch directory of your own in it}; bd=$sp/build-$(basename "$lib")
cd "$bd/tests" || exit 1
PAT="$pat" R_LIBS="$lib:/root/rlib" Rscript -e '
  attach(loadNamespace("mieco"), name = "all_mieco")
  rm(list = ".__NAMESPACE__.", envir = as.environment("all_mieco"))
  source("full/helper.r")
  options(tt.pr.limit = 30L, tt.pr.nlong = 30L)
  r <- tinytest::run_test_dir("full/build", pattern = Sys.getenv("PAT"), at_home = FALSE, verbose = 0)
  d <- as.data.frame(r)
  cat(sprintf("%d results in %d files, %d failed\n", nrow(d), length(unique(d$file)), sum(!d$result)))
  if (any(!d$result)) print(r[!d$result])
  quit(status = as.integer(any(!d$result)))' 2>&1 | grep -v '^Loading\|^$' | tail -60
