# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The test of the stored outcomes (native_stored_differ(), tests/full/helper.r), as
# test-native_stored.r runs it, under every perturbation: what it would say on another platform.
#
#   Rscript data-raw/perturb/stored_test.r <dir of build.sh> [<family> ...]
#
# From the root of the repository; MIECO_VARIANTS=near,clang for some of them. `contract`,
# whose arithmetic no platform has, isn't run, nor is the x87's.

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')
all <- sub('^native_(.*)[.]rds$', '\\1', list.files('tests/full/expected', '^native_.*[.]rds$'))
all <- if (length(arg) > 1L) arg[-1L] else setdiff(all, 'predict')
setwd('tests/full/build')
bad <- 0L
for (f in all) for (v in setdiff(names(VARIANTS), c('contract', 'x87'))) {
  d <- perturbed(v, native_stored_differ(f))
  bad <- bad + length(d)
  cat(sprintf('%-20s %-6s %s\n', f, v, if (length(d)) paste('FAILS:', paste(utils::head(d, 8L), collapse = ', ')) else 'ok'))
}
cat(bad, 'outcomes beyond their tolerance\n')
quit(status = as.integer(bad > 0L))
