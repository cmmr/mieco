# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The survey over one call of every native function (data-raw/bindings/calls.py) on the
# example study (galaxy/test-data/), on random ones, and on the study with a fault that
# the stored calls seldom have (`STUDIES`):
#
#   Rscript data-raw/perturb/study.r <dir of build.sh> <out.rds> <study> [<function> ...]
#
# From the root of the repository; it needs python3 and jsonlite.

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')
source('data-raw/perturb/studies.r')
study <- arg[[3L]]
all   <- study_calls(study, if (length(arg) > 3L) arg[-(1:3)])
lost  <- all$lost
all   <- all$all
bad  <- vapply(names(all), function (fn) { o <- call_outcome(do.call(fn, all[[fn]], quote = TRUE)); if ('value' %in% names(o)) '' else o$message }, '')
time <- system.time(res <- survey_calls(names(all), function (i) do.call(names(all)[[i]], all[[i]], quote = TRUE), id = rep(study, length(all))))
res$family <- paste0('study:', study)
res$errors <- bad[nzchar(bad)]
res$lost   <- lost
saveRDS(res, arg[[2L]])
cat(study, ':', length(all), 'calls,', sum(nzchar(bad)), 'of them errors,', length(lost), 'without their input,', length(unique(res$moved$fn)), 'moved,', round(time[[3L]]), 's\n')
