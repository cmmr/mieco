# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The survey over the stored calls of predict() (tests/full/expected/native_predict.rds):
#
#   Rscript data-raw/perturb/predict.r <dir of build.sh> <out.rds>

arg <- commandArgs(TRUE)
source('data-raw/perturb/perturb.r')
perturb_load(arg[[1L]])
source('tests/full/helper.r')
ref <- readRDS('tests/full/expected/native_predict.rds')
of  <- vapply(ref$cases, `[[`, '', 'model')
res <- survey_calls(paste0('predict_', sub('_.*', '', of)), function (i) do.call(predict, c(list(ref$fits[[of[[i]]]]), ref$cases[[i]]$args), quote = TRUE))
res$family <- 'predict'
saveRDS(res, arg[[2L]])
cat('predict :', length(of), 'calls,', length(unique(res$moved$call)), 'moved\n')
