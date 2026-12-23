# (Validation tier. The build tier's tests/full/build/test-pr_curves.r has the rest.)

#test_that("precision-recall curves and AUPRC", {

# Inputs and reference results, written by data-raw/expected/pr_curves.r
# (scikit-learn 1.9.1; PRROC 1.4, outputs only).


# --- random_forest() -----------------------------------------------------------

rf_ref  <- readRDS(file.path('..', 'expected', 'random_forest.rds'))

# Two classes: the second class's curve and AP; cpus doesn't matter.
xb <- rf_ref$bin$x; yb <- rf_ref$bin$y
rb  <- random_forest(xb, yb, n_trees = 20, n_folds = 3, cpus = 1)


# --- coda_lasso(), coda_lasso_pairwise(), elastic_net() ------------------------

cl_ref <- readRDS(file.path('..', 'expected', 'coda_lasso.rds'))
x  <- cl_ref$small$x
yl <- factor(ifelse(cl_ref$small$yb == 1, 'case', 'control'), c('control', 'case'))
fe <- elastic_net(x, yl, n_folds = 5, cpus = 1)
grDevices::pdf(NULL)
grDevices::dev.off()



# The same curves and APs for any cpus.
for (cpus in c(2L, 4L)) {
  expect_identical(random_forest(xb, yb, n_trees = 20, n_folds = 3, cpus = cpus)[c('pr', 'performance')],
                   rb[c('pr', 'performance')], info = cpus)
  e2 <- elastic_net(x, yl, n_folds = 5, cpus = cpus)
  expect_identical(attr(e2, 'pr'), attr(fe, 'pr'), info = cpus)
  expect_identical(attr(e2, 'performance'), attr(fe, 'performance'), info = cpus)
}

#})
