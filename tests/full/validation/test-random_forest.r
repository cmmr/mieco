# (Validation tier. The build tier's tests/full/build/test-random_forest.r has the rest.)

#test_that("random_forest", {

# Inputs and reference results, written by data-raw/expected/random_forest.r
# (scikit-learn 1.9.1, q2-sample-classifier 2026.10.0, randomForest, ranger).
ref <- readRDS(file.path('..', 'expected', 'random_forest.rds'))

max_cpus <- 4L



# The same forest for any number of threads, sparse or dense. ====

xb <- ref$bin$x; yb <- ref$bin$y
base <- random_forest(xb, yb, n_trees = 40, importance = 'both',
                      max_features = c('sqrt', 0.3), min_samples_leaf = 1:2, seed = 3, cpus = 1)
for (cp in unique(c(2L, max_cpus, c(3L, 8L))))
  expect_identical(
    random_forest(xb, yb, n_trees = 40, importance = 'both', max_features = c('sqrt', 0.3),
                  min_samples_leaf = 1:2, seed = 3, cpus = cp), base, info = cp )



# Like scikit-learn's forests over many seeds (distributional). ====

acc <- imp <- NULL
for (s in 0:19) {
  f <- random_forest(xb, yb, n_trees = 500, n_folds = 0, norm = 'none', seed = s, cpus = max_cpus)
  acc <- c(acc, f$performance[['oob_accuracy']])
  imp <- cbind(imp, f$importance$impurity[match(colnames(xb), f$importance$feature)])
}
sk  <- ref$dist$sklearn_oob_accuracy
ski <- ref$dist$sklearn_importance
expect_true(abs(mean(acc) - mean(sk)) < 3 * sqrt(stats::var(acc) / 20 + stats::var(sk) / 20))
se <- sqrt(apply(imp, 1, stats::var) / 20 + apply(ski, 1, stats::var) / 20)
expect_true(all(abs(rowMeans(imp) - rowMeans(ski)) <= 3 * pmax(se, 1e-12)))
# randomForest's and ranger's OOB error (500 trees, 20 seeds) is similar.
rf_err <- c(ref$dist$randomForest_oob_error, ref$dist$ranger_oob_error)
expect_true(abs(mean(1 - acc) - mean(rf_err)) < 0.03)

#})
