# (Validation tier. The build tier's tests/full/build/test-abundance_classes.r has the rest.)

# abundance_classes(): abundant, rare, and conditionally rare or abundant
# taxa.
#
# References (data-raw/expected/abundance_classes.r, written to
# expected/abundance_classes.rds): the six classes as Dai et al. (2016)
# and Chen et al. (2019) state them, applied literally, sample by sample,
# to a crafted table with every class and values exactly on both
# thresholds, and to a random table; with Dai et al.'s rare threshold
# (0.1%), the regional rule (the mean), and within groups.

E <- readRDS(file.path('..', 'expected', 'abundance_classes.rds'))
random  <- E$random


#--------------------------------------------------
# The published rules.
#--------------------------------------------------


# On the thresholds of the mean, where the mean is exact: relative
# abundances that are powers of 2.
xm <- cbind(a = c(64L, 64L, 64L, 64L), r = 1L, m = 2L, f = c(957L, 957L, 957L, 957L))   # 1024 reads
rm <- abundance_classes(xm, abundant = 0.0625, rare = 1 / 1024, rule = 'mean')
rm <- abundance_classes(xm, abundant = 0.0625 + 1e-12, rare = 1 / 1024 + 1e-12, rule = 'mean')


#--------------------------------------------------
# Identical for any cpus, dense or sparse, either margin; relative
# abundances as input.
#--------------------------------------------------
ref <- abundance_classes(random, E$random_groups, cpus = 1L)
if (requireNamespace('Matrix', quietly = TRUE)) {
  for (sp in list(
      Matrix::Matrix(random, sparse = TRUE),
      methods::as(Matrix::Matrix(random, sparse = TRUE), 'TsparseMatrix'),
      Matrix::t(Matrix::Matrix(random, sparse = TRUE)) )) {
    mg <- if (nrow(sp) == 40) 1L else 2L
    expect_identical(no_mieco(abundance_classes(sp, E$random_groups, margin = mg, cpus = 2L)), no_mieco(ref), info = class(sp)[[1]])
  }
}
